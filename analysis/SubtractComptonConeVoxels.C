#include <TAxis.h>
#include <TCanvas.h>
#include <TColor.h>
#include <TEllipse.h>
#include <TFile.h>
#include <TH2.h>
#include <TH3.h>
#include <TLatex.h>
#include <TNamed.h>
#include <TPad.h>
#include <TParameter.h>
#include <TString.h>
#include <TSystem.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

// ROOT usage from the directory containing Results/
//   .L SubtractComptonConeVoxels.C+
//   SubtractComptonConeVoxels();
// Edit fullBrainRun, holeRun and the hole geometry (global mm) in the function below.
// Either input can be a run directory, a reconstruction directory, or a ROOT file.
// The first argument scales the hole-run votes before subtraction.
// Use the same voxel grid and cone angular band for both reconstructions.

namespace ComptonConeSubtractionDetail
{
std::string WithTrailingSlash(const std::string& path)
{
    return path.back() == '/' ? path : path + '/';
}

std::string ReconstructionFile(const std::string& path)
{
    if (path.size() >= 5 && path.compare(path.size() - 5, 5, ".root") == 0) return path;

    const std::string directory = WithTrailingSlash(path);
    const std::string directFile = directory + "ComptonConeReconstruction.root";
    if (!gSystem->AccessPathName(directFile.c_str())) return directFile;
    const std::string optical = directory + "ComptonConeReconstruction/ComptonConeReconstruction.root";
    if (!gSystem->AccessPathName(optical.c_str())) return optical;
    return directory + "NoLightComptonConeReconstruction/ComptonConeReconstruction.root";
}

std::vector<double> BinEdges(const TAxis& axis)
{
    std::vector<double> edges;
    for (int bin = 1; bin <= axis.GetNbins() + 1; ++bin)
        edges.push_back(axis.GetBinLowEdge(bin));
    return edges;
}

double SquaredRadiusFraction(const TAxis& axis, int bin)
{
    const double relativeCenter = 2. * (axis.GetBinCenter(bin) - axis.GetXmin()) /
        (axis.GetXmax() - axis.GetXmin()) - 1.;
    return relativeCenter * relativeCenter;
}

double ProjectedHoleAUC(const TH2D& projection, const std::vector<double>& maxima,
                        const std::array<double, 2>& center, double radius)
{
    const double undefined = std::numeric_limits<double>::quiet_NaN();
    if (!(radius > 0.)) return undefined;

    std::vector<double> holeScores, backgroundScores;
    for (int ix = 1; ix <= projection.GetNbinsX(); ++ix)
    {
        const double dx = projection.GetXaxis()->GetBinCenter(ix) - center[0];
        for (int iy = 1; iy <= projection.GetNbinsY(); ++iy)
        {
            const double score = maxima[projection.GetBin(ix, iy)];
            // Unvisited projection bins have -infinity. Real zero and negative scores count.
            if (!std::isfinite(score)) continue;
            const double dy = projection.GetYaxis()->GetBinCenter(iy) - center[1];
            if (dx * dx + dy * dy <= radius * radius) holeScores.push_back(score);
            else backgroundScores.push_back(score);
        }
    }
    if (holeScores.empty() || backgroundScores.empty()) return undefined;

    std::sort(backgroundScores.begin(), backgroundScores.end());
    double wins = 0.;
    for (const double score : holeScores)
    {
        const auto tied = std::equal_range(backgroundScores.begin(), backgroundScores.end(), score);
        wins += (tied.first - backgroundScores.begin()) + 0.5 * (tied.second - tied.first);
    }
    return wins / (static_cast<double>(holeScores.size()) * backgroundScores.size());
}

bool FillDifference(const TH3& full, const TH3& hole, double holeScale, TH3D& difference,
                    const std::array<TH2D*, 3>& projections,
                    const std::array<std::array<double, 2>, 3>& holeCenters, double holeRadius,
                    std::array<double, 3>& holeAUC)
{
    const double outside = -std::numeric_limits<double>::infinity();
    std::array<std::vector<double>, 3> maxima;
    for (std::size_t i = 0; i < projections.size(); ++i)
        maxima[i].resize(projections[i]->GetNcells(), outside);

    const auto& x = *full.GetXaxis();
    const auto& y = *full.GetYaxis();
    const auto& z = *full.GetZaxis();
    for (int ix = 1; ix <= x.GetNbins(); ++ix)
    {
        const double x2 = SquaredRadiusFraction(x, ix);
        for (int iy = 1; iy <= y.GetNbins(); ++iy)
        {
            const double xy2 = x2 + SquaredRadiusFraction(y, iy);
            for (int iz = 1; iz <= z.GetNbins(); ++iz)
            {
                const double residual = full.GetBinContent(ix, iy, iz) -
                    holeScale * hole.GetBinContent(ix, iy, iz);
                if (!std::isfinite(residual)) return false;
                difference.SetBinContent(ix, iy, iz, residual);

                // Project only the spherical reconstruction region, as in DrawProgress.
                // Zeros outside it would otherwise hide negative residuals along a ray.
                if (xy2 + SquaredRadiusFraction(z, iz) > 1.) continue;

                const std::array<int, 3> bins = {projections[0]->GetBin(ix, iy),
                    projections[1]->GetBin(ix, iz), projections[2]->GetBin(iy, iz)};
                for (std::size_t i = 0; i < projections.size(); ++i)
                {
                    auto& maximum = maxima[i][bins[i]];
                    maximum = std::max(maximum, residual);
                }
            }
        }
    }

    for (std::size_t i = 0; i < projections.size(); ++i)
    {
        auto& histogram = *projections[i];
        for (int bin = 0; bin < histogram.GetNcells(); ++bin)
        {
            if (maxima[i][bin] != outside) histogram.SetBinContent(bin, maxima[i][bin]);
        }
        holeAUC[i] = ProjectedHoleAUC(histogram, maxima[i], holeCenters[i], holeRadius);
    }
    return true;
}
} // namespace ComptonConeSubtractionDetail

void SubtractComptonConeVoxels(
                              double holeScale = 1.,
                              const std::string& outputDirectory = "ComptonConeSubtraction")
{
    using namespace ComptonConeSubtractionDetail;
    const std::string& fullBrainRun = "Results/local_0051";
    const std::string& holeRun      = "Results/local_0052";
    const double holeRadiusMM = 50;
    const double holeXMM = 0.;
    const double holeYMM = 0.;
    const double holeZMM = 0.;
    const std::array<std::array<double, 2>, 3> holeCenters = {{
        {holeXMM, holeYMM}, {holeXMM, holeZMM}, {holeYMM, holeZMM}
    }};
    const std::string fullPath = ReconstructionFile(fullBrainRun);
    const std::string holePath = ReconstructionFile(holeRun);
    TFile fullFile(fullPath.c_str(), "READ");
    TFile holeFile(holePath.c_str(), "READ");
    TH3* full = nullptr;
    TH3* hole = nullptr;
    if (!fullFile.IsZombie()) fullFile.GetObject("hConeOverlap3D", full);
    if (!holeFile.IsZombie()) holeFile.GetObject("hConeOverlap3D", hole);
    if (!full || !hole)
    {
        std::cerr << "Cannot read hConeOverlap3D from " << (!full ? fullPath : holePath) << '\n';
        return;
    }

    const auto x = BinEdges(*full->GetXaxis());
    const auto y = BinEdges(*full->GetYaxis());
    const auto z = BinEdges(*full->GetZaxis());
    if (x != BinEdges(*hole->GetXaxis()) || y != BinEdges(*hole->GetYaxis()) ||
        z != BinEdges(*hole->GetZaxis()))
    {
        std::cerr << "The voxel grids differ. Reconstruct both runs with the same brain center, "
                     "radius and voxelsPerAxis.\n";
        return;
    }
    const int nx = full->GetNbinsX(), ny = full->GetNbinsY(), nz = full->GetNbinsZ();

    TH3D difference("hConeDifference3D", "Full brain minus scaled hole;x [mm];y [mm];z [mm]",
                    nx, x.data(), ny, y.data(), nz, z.data());
    TH2D xy("hConeDifferenceXY", "XY projection;x [mm];y [mm];#Delta compatible cones",
            nx, x.data(), ny, y.data());
    TH2D xz("hConeDifferenceXZ", "XZ projection;x [mm];z [mm];#Delta compatible cones",
            nx, x.data(), nz, z.data());
    TH2D yz("hConeDifferenceYZ", "YZ projection;y [mm];z [mm];#Delta compatible cones",
            ny, y.data(), nz, z.data());
    const std::array<TH2D*, 3> projections = {&xy, &xz, &yz};
    const std::array<const char*, 3> planeNames = {"XY", "XZ", "YZ"};
    std::array<double, 3> holeAUC{};
    difference.SetDirectory(nullptr);
    for (auto* histogram : projections)
    {
        histogram->SetDirectory(nullptr);
        histogram->SetStats(false);
    }

    if (!FillDifference(*full, *hole, holeScale, difference, projections,
                        holeCenters, holeRadiusMM, holeAUC))
    {
        std::cerr << "Non-finite voxel difference. Check the input maps and hole scale.\n";
        return;
    }

    double minimum = 0., maximum = 0.;
    for (const auto* histogram : projections)
    {
        minimum = std::min(minimum, histogram->GetMinimum());
        maximum = std::max(maximum, histogram->GetMaximum());
    }
    const double colorMax = std::max(maximum, -minimum);
    const std::string outputPath = WithTrailingSlash(outputDirectory);
    if (gSystem->AccessPathName(outputPath.c_str()) && gSystem->mkdir(outputPath.c_str(), true) != 0)
    {
        std::cerr << "Cannot create " << outputPath << '\n';
        return;
    }

    const std::string rootPath = outputPath + "ComptonConeSubtraction.root";
    TFile output(rootPath.c_str(), "RECREATE");
    if (output.IsZombie())
    {
        std::cerr << "Cannot create " << rootPath << '\n';
        return;
    }

    TCanvas canvas("cComptonConeSubtraction", "Full brain minus hole", 1450, 1100);
    canvas.Divide(2, 2);
    canvas.cd(1);
    TLatex label;
    label.SetTextSize(0.045);
    label.DrawLatexNDC(0.08, 0.93, "Full brain minus hole");
    label.SetTextSize(0.035);
    label.DrawLatexNDC(0.08, 0.85, Form("Voxel difference = full - %.6g #times hole", holeScale));
    label.DrawLatexNDC(0.08, 0.78, "Maximum difference along the omitted axis");
    label.SetTextColor(kRed);
    label.DrawLatexNDC(0.08, 0.71, Form("Hole radius %.4g mm at (%.4g, %.4g, %.4g) mm",
        holeRadiusMM, holeXMM, holeYMM, holeZMM));

    label.SetTextColor(kBlack);
    label.DrawLatexNDC(0.08, 0.61, "ROC AUC ranks hole pixels against the rest of the brain.");
    for (std::size_t i = 0; i < projections.size(); ++i)
    {
        canvas.cd(static_cast<int>(i) + 2);
        gPad->SetRightMargin(0.16);
        auto& histogram = *projections[i];
        const TString aucText = std::isfinite(holeAUC[i])
            ? TString::Format("%.3f", holeAUC[i]) : TString("n/a");
        histogram.SetTitle(Form("%s projection  (ROC AUC = %s);%s;%s;%s",
            planeNames[i], aucText.Data(), histogram.GetXaxis()->GetTitle(),
            histogram.GetYaxis()->GetTitle(), histogram.GetZaxis()->GetTitle()));
        histogram.SetMinimum(minimum < 0. ? -colorMax : 0.);
        histogram.SetMaximum(colorMax > 0. ? colorMax : 1.);
        histogram.DrawCopy("COLZ");

        if (holeRadiusMM > 0.)
        {
            const auto& center = holeCenters[i];
            auto* contour = new TEllipse(center[0], center[1], holeRadiusMM, holeRadiusMM);
            contour->SetLineColor(kRed);
            contour->SetLineWidth(3);
            contour->SetFillStyle(0);
            contour->SetBit(TObject::kCanDelete);
            contour->Draw("SAME");
        }
    }

    canvas.Modified();
    canvas.Update();
    output.cd();
    difference.Write();
    for (std::size_t i = 0; i < projections.size(); ++i)
    {
        projections[i]->Write();
        TParameter<double>(Form("HoleAUC_%s", planeNames[i]), holeAUC[i]).Write();
    }
    TNamed("FullBrainInput", fullPath.c_str()).Write();
    TNamed("HoleInput", holePath.c_str()).Write();
    TParameter<double>("HoleScale", holeScale).Write();
    canvas.Write();
    output.Close();

    const std::string imagePath = outputPath + "cone_subtraction_projections.png";
    canvas.SaveAs(imagePath.c_str());
    std::cout << "Full brain: " << fullPath << "\nHole: " << holePath
              << "\nSaved " << rootPath << "\nSaved " << imagePath << '\n';
}
