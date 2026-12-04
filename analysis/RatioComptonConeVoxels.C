#include <TAxis.h>
#include <TCanvas.h>
#include <TColor.h>
#include <TEllipse.h>
#include <TFile.h>
#include <TGraph.h>
#include <TH2.h>
#include <TH3.h>
#include <TLatex.h>
#include <TLine.h>
#include <TNamed.h>
#include <TPad.h>
#include <TParameter.h>
#include <TString.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TTree.h>
#include <TTreeReader.h>
#include <TTreeReaderArray.h>
#include <TTreeReaderValue.h>
#include <TVector3.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <string>
#include <vector>

// ROOT usage from the directory containing Results/
//   .L RatioComptonConeVoxels.C+
//   RatioComptonConeVoxels("Results/local_0067/NoLightComptonConeReconstruction/");
// The input can be a run directory, reconstruction directory, or ROOT file.
// By default the output folder is created beside the input reconstruction.
// The additional ComptonConeRatio_detrended.png removes the median voxel L/R
// at each signed z by division. To use an existing result without replaying cones:
//   PlotDetrendedConeRatio("Results/local_0067/NoLightComptonConeReconstruction/ComptonConeRatio/");
// Set options.referencePath to a matched full-sphere reconstruction to see
// log[(left/right)_run / (left/right)_reference] on central slices and versus z.
// Use the same reference and logRatioPlotLimit for both hole positions.

struct ComptonConeRatioOptions
{
    int leftSide = 1;               // Side 1 = +z, side 2 = -z.
    double coneHalfWidthDeg = 5.;   // Use the value from the input reconstruction.
    int minimumRightVotes = 1;     // Exclude poorly supported ratios by increasing this.
    double holeRadiusMM = 0.;      // Set a positive radius to draw the hole outline.
    TVector3 holeCenterMM{0., 0., 0.};
    std::string referencePath;     // Optional full-sphere reconstruction or another matched run.
    double logRatioPlotLimit = 0.1; // The reference slice colours span +/- this value.
    double detrendedHalfRange = 0.05; // Colour limits for the same-run view: 1 +/- this fraction.
};

namespace ComptonConeRatioDetail
{
// Match the angle convention used to write thetaDeg and hConeOverlap3D.
constexpr double pi = 3.14;
constexpr double radToDeg = 180. / pi;
constexpr double maskedRatio = -1.;
constexpr double maskedLogRatio = -1.e6;

using BankVotes = std::array<Long64_t, 2>;
using GridEdges = std::array<std::vector<double>, 3>;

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

    const std::string opticalFile = directory + "ComptonConeReconstruction/ComptonConeReconstruction.root";
    const std::string noLightFile = directory + "NoLightComptonConeReconstruction/ComptonConeReconstruction.root";
    const bool hasOptical = !gSystem->AccessPathName(opticalFile.c_str());
    const bool hasNoLight = !gSystem->AccessPathName(noLightFile.c_str());
    if (hasOptical && hasNoLight)
    {
        std::cerr << "Both reconstructions exist under " << directory
                  << ". Pass the chosen reconstruction directory or ROOT file.\n";
        return {};
    }
    return hasNoLight ? noLightFile : opticalFile;
}

std::string DefaultOutputDirectory(const std::string& inputPath)
{
    const auto slash = inputPath.find_last_of('/');
    const std::size_t basenameStart = slash == std::string::npos ? 0 : slash + 1;
    const auto fileName = inputPath.substr(basenameStart);
    const std::string suffix = fileName == "ComptonConeReconstruction.root"
        ? "" : "_" + fileName.substr(0, fileName.size() - 5);
    return inputPath.substr(0, basenameStart) + "ComptonConeRatio" + suffix;
}

std::vector<double> BinEdges(const TAxis& axis)
{
    std::vector<double> edges;
    for (int bin = 1; bin <= axis.GetNbins() + 1; ++bin)
        edges.push_back(axis.GetBinLowEdge(bin));
    return edges;
}

GridEdges VoxelEdges(const TH3& histogram)
{
    return {BinEdges(*histogram.GetXaxis()), BinEdges(*histogram.GetYaxis()), BinEdges(*histogram.GetZaxis())};
}

struct Voxel
{
    int ix, iy, iz;
    TVector3 point;
    BankVotes votes{}; // Left, right
};

std::vector<Voxel> MakeBrainVoxels(const TH3& grid)
{
    const auto& x = *grid.GetXaxis();
    const auto& y = *grid.GetYaxis();
    const auto& z = *grid.GetZaxis();
    const TVector3 centre(0.5 * (x.GetXmin() + x.GetXmax()),
                          0.5 * (y.GetXmin() + y.GetXmax()),
                          0.5 * (z.GetXmin() + z.GetXmax()));
    const double radius = 0.5 * (x.GetXmax() - x.GetXmin());
    std::vector<Voxel> voxels;
    for (int ix = 1; ix <= x.GetNbins(); ++ix)
    {
        for (int iy = 1; iy <= y.GetNbins(); ++iy)
        {
            for (int iz = 1; iz <= z.GetNbins(); ++iz)
            {
                const TVector3 point(x.GetBinCenter(ix), y.GetBinCenter(iy), z.GetBinCenter(iz));
                if ((point - centre).Mag2() <= radius * radius) voxels.push_back({ix, iy, iz, point});
            }
        }
    }
    return voxels;
}

bool CountVotes(TTree& tree, std::vector<Voxel>& voxels, const ComptonConeRatioOptions& opt,
                BankVotes& coneCounts)
{
    TTreeReader reader(&tree);
    TTreeReaderValue<int> side(reader, "side");
    TTreeReaderArray<double> scatterer(reader, "scattererXYZMM");
    TTreeReaderArray<double> axis(reader, "sourceFacingAxis");
    TTreeReaderValue<double> thetaDeg(reader, "thetaDeg");
    const double halfWidth = opt.coneHalfWidthDeg / radToDeg;

    while (reader.Next())
    {
        if (side.GetSetupStatus() < 0 || scatterer.GetSetupStatus() < 0 ||
            axis.GetSetupStatus() < 0 || thetaDeg.GetSetupStatus() < 0 ||
            scatterer.GetSize() != 3 || axis.GetSize() != 3)
        {
            std::cerr << "Cannot read the saved cone side, scatterer position, axis or angle.\n";
            return false;
        }
        const int bank = *side;
        const TVector3 apex(scatterer[0], scatterer[1], scatterer[2]);
        const TVector3 direction(axis[0], axis[1], axis[2]);
        const double theta = *thetaDeg / radToDeg;
        if ((bank != 1 && bank != 2) || !std::isfinite(apex.Mag2()) ||
            !std::isfinite(direction.Mag2()) || !(direction.Mag2() > 0.) ||
            !std::isfinite(theta) || theta < 0. || theta > std::acos(-1.) + 1.e-10)
        {
            std::cerr << "Invalid saved cone at entry " << reader.GetCurrentEntry() << '\n';
            return false;
        }

        const int index = bank == opt.leftSide ? 0 : 1;
        ++coneCounts[index];
        const double minCos = std::cos(std::min(pi, theta + halfWidth));
        const double maxCos = std::cos(std::max(0., theta - halfWidth));
        for (auto& voxel : voxels)
        {
            const TVector3 offset = voxel.point - apex;
            const double length = offset.Mag();
            if (length <= 0.) continue;
            const double cosine = direction.Dot(offset) / length;
            if (cosine >= minCos && cosine <= maxCos) ++voxel.votes[index];
        }
    }

    if (coneCounts[0] + coneCounts[1] != tree.GetEntries())
    {
        std::cerr << "Could not read every entry in ReconstructedCones.\n";
        return false;
    }
    return true;
}

struct ReconstructionVotes
{
    std::string path;
    GridEdges edges;
    std::vector<Voxel> voxels;
    BankVotes coneCounts{};
};

bool ReadVotes(const std::string& reconstructionPath, const ComptonConeRatioOptions& opt,
               ReconstructionVotes& result, const ReconstructionVotes* match = nullptr)
{
    result.path = ReconstructionFile(reconstructionPath);
    if (result.path.empty()) return false;
    TFile input(result.path.c_str(), "READ");
    TH3* overlap = nullptr;
    TTree* cones = nullptr;
    if (!input.IsZombie())
    {
        input.GetObject("hConeOverlap3D", overlap);
        input.GetObject("ReconstructedCones", cones);
    }
    if (!overlap || !cones)
    {
        std::cerr << "Need hConeOverlap3D and ReconstructedCones in " << result.path << '\n';
        return false;
    }

    result.edges = VoxelEdges(*overlap);
    if (match && result.edges != match->edges)
    {
        std::cerr << "The run and reference must use the same voxel bin edges. Check "
                  << result.path << '\n';
        return false;
    }

    std::cout << "Reading cone votes from " << result.path << '\n';
    if (match)
    {
        result.voxels = match->voxels;
        for (auto& voxel : result.voxels) voxel.votes = {};
    }
    else result.voxels = MakeBrainVoxels(*overlap);
    if (!CountVotes(*cones, result.voxels, opt, result.coneCounts)) return false;

    std::size_t nDisagree = 0;
    for (const auto& voxel : result.voxels)
    {
        if (voxel.votes[0] + voxel.votes[1] != overlap->GetBinContent(voxel.ix, voxel.iy, voxel.iz))
            ++nDisagree;
    }
    if (nDisagree > 0)
    {
        std::cerr << "Left plus right differs from the saved overlap in " << nDisagree << " voxels in "
                  << result.path << ". Check that coneHalfWidthDeg matches the reconstruction.\n";
    }
    return true;
}

TH3D MakeVolume(const GridEdges& edges, const char* name, const char* title)
{
    return TH3D(name, title, edges[0].size() - 1, edges[0].data(),
                edges[1].size() - 1, edges[1].data(), edges[2].size() - 1, edges[2].data());
}

void InitialiseMaskedVolume(TH3D& histogram, double mask)
{
    for (int ix = 1; ix <= histogram.GetNbinsX(); ++ix)
        for (int iy = 1; iy <= histogram.GetNbinsY(); ++iy)
            for (int iz = 1; iz <= histogram.GetNbinsZ(); ++iz)
                histogram.SetBinContent(ix, iy, iz, mask);
}

double VoteRatio(const BankVotes& votes, int minimumRightVotes)
{
    return votes[1] >= minimumRightVotes ? static_cast<double>(votes[0]) / votes[1] : maskedRatio;
}

double LogRelativeRatio(const BankVotes& votes, const BankVotes& reference, int minimumRightVotes)
{
    const double runRatio = VoteRatio(votes, minimumRightVotes);
    const double referenceRatio = VoteRatio(reference, minimumRightVotes);
    if (runRatio <= 0. || referenceRatio <= 0.) return maskedLogRatio;
    return std::log(runRatio / referenceRatio);
}

std::vector<BankVotes> SumVotesByZ(const ReconstructionVotes& run)
{
    std::vector<BankVotes> sums(run.edges[2].size());
    for (const auto& voxel : run.voxels)
    {
        auto& slab = sums[voxel.iz];
        slab[0] += voxel.votes[0];
        slab[1] += voxel.votes[1];
    }
    return sums;
}

void DrawHoleOutline(double horizontal, double vertical, double radius)
{
    if (radius <= 0.) return;
    auto* contour = new TEllipse(horizontal, vertical, radius, radius);
    contour->SetLineColor(kRed);
    contour->SetLineWidth(3);
    contour->SetFillStyle(0);
    contour->SetBit(TObject::kCanDelete);
    contour->Draw("SAME");
}

void WriteDetrendedRatio(const std::string& rawPath, const TH3& raw, const TH3& right,
                         const ComptonConeRatioOptions& opt)
{
    if (!(opt.detrendedHalfRange > 0. && opt.detrendedHalfRange < 1.))
    {
        std::cerr << "detrendedHalfRange must be between 0 and 1.\n";
        return;
    }
    const GridEdges edges = VoxelEdges(raw);
    if (edges != VoxelEdges(right))
    {
        std::cerr << "The raw ratio and right-camera votes have different voxel grids.\n";
        return;
    }
    const auto& [x, y, z] = edges;
    const int nx = raw.GetNbinsX(), ny = raw.GetNbinsY(), nz = raw.GetNbinsZ();
    auto corrected = MakeVolume(edges, "hConeRatioDetrended3D", "(L/R) / median at z;x [mm];y [mm];z [mm]");
    corrected.SetDirectory(nullptr);
    InitialiseMaskedVolume(corrected, maskedRatio);
    TH2D xy("hConeRatioDetrendedXY", "XY, pooled over z;x [mm];y [mm];Observed / expected left votes",
            nx, x.data(), ny, y.data());
    TH2D xz("hConeRatioDetrendedXZ", "XZ, pooled over y;x [mm];z [mm];Observed / expected left votes",
            nx, x.data(), nz, z.data());
    TH2D yz("hConeRatioDetrendedYZ", "YZ, pooled over x;y [mm];z [mm];Observed / expected left votes",
            ny, y.data(), nz, z.data());
    const std::array<TH2D*, 3> maps = {&xy, &xz, &yz};
    std::array<std::vector<double>, 3> expected;
    for (std::size_t i = 0; i < maps.size(); ++i)
    {
        maps[i]->SetDirectory(nullptr);
        maps[i]->SetStats(false);
        expected[i].assign(maps[i]->GetNcells(), 0.);
    }
    TGraph baseline;
    baseline.SetName("gConeRatioDepthMedian");
    baseline.SetTitle("Depth trend measured in this run;z [mm];Median voxel L/R");
    baseline.SetMarkerStyle(20);
    baseline.SetMarkerSize(0.7);

    struct Cell { int ix, iy; double ratio, rightVotes; };
    std::vector<Cell> plane;
    plane.reserve(static_cast<std::size_t>(nx) * ny);
    for (int iz = 1; iz <= nz; ++iz)
    {
        plane.clear();
        for (int ix = 1; ix <= nx; ++ix)
        {
            for (int iy = 1; iy <= ny; ++iy)
            {
                const double q = raw.GetBinContent(ix, iy, iz), r = right.GetBinContent(ix, iy, iz);
                // Keep the original support mask, including genuine zero-left voxels.
                if (std::isfinite(q) && q >= 0. && std::isfinite(r) && r > 0.) plane.push_back({ix, iy, q, r});
            }
        }
        if (plane.empty()) continue;
        std::sort(plane.begin(), plane.end(), [](const Cell& a, const Cell& b) { return a.ratio < b.ratio; });
        const auto n = plane.size();
        const double trend = 0.5 * plane[(n - 1) / 2].ratio + 0.5 * plane[n / 2].ratio;
        if (!(trend > 0.)) continue;
        baseline.SetPoint(baseline.GetN(), raw.GetZaxis()->GetBinCenter(iz), trend);
        for (const auto& cell : plane)
        {
            corrected.SetBinContent(cell.ix, cell.iy, iz, cell.ratio / trend);
            const double observedLeft = cell.rightVotes * cell.ratio;
            const double expectedLeft = cell.rightVotes * trend;
            const std::array<int, 3> bins = {xy.GetBin(cell.ix, cell.iy), xz.GetBin(cell.ix, iz), yz.GetBin(cell.iy, iz)};
            for (std::size_t i = 0; i < maps.size(); ++i)
            {
                maps[i]->AddBinContent(bins[i], observedLeft);
                expected[i][bins[i]] += expectedLeft;
            }
        }
    }

    const std::string stem = rawPath.substr(0, rawPath.size() - 5) + "_detrended";
    TFile output((stem + ".root").c_str(), "RECREATE");
    if (output.IsZombie()) { std::cerr << "Cannot write " << stem << ".root\n"; return; }
    corrected.Write();
    baseline.Write();
    TNamed("RatioInput", rawPath.c_str()).Write();
    TParameter<double>("DetrendedHalfRange", opt.detrendedHalfRange).Write();
    TCanvas canvas("cConeRatioDetrended", "Depth-corrected left/right cone vote ratio", 1450, 1100);
    canvas.Divide(2, 2);
    canvas.cd(1);
    if (baseline.GetN() > 0)
    {
        baseline.Draw("AP");
        baseline.GetXaxis()->SetLimits(z.front(), z.back());
    }
    else
    {
        TLatex label;
        label.DrawLatexNDC(0.08, 0.85, "No depth bin has a usable positive median L/R");
    }
    const auto& centre = opt.holeCenterMM;
    const std::array<std::array<double, 2>, 3> centres = {{{centre.X(), centre.Y()}, {centre.X(), centre.Z()},
                                                            {centre.Y(), centre.Z()}}};
    const double low = 1. - opt.detrendedHalfRange, high = 1. + opt.detrendedHalfRange;
    std::vector<int> previousPalette;
    for (int i = 0; i < gStyle->GetNumberOfColors(); ++i) previousPalette.push_back(gStyle->GetColorPalette(i));
    gStyle->SetPalette(kLightTemperature);
    for (std::size_t i = 0; i < maps.size(); ++i)
    {
        auto& map = *maps[i];
        for (int bin = 0; bin < map.GetNcells(); ++bin)
        {
            const double weight = expected[i][bin];
            map.SetBinContent(bin, weight > 0. ? map.GetBinContent(bin) / weight : maskedRatio);
        }
        map.SetMinimum(low);
        map.SetMaximum(high);
        map.SetContour(101);
        map.Write(); // Clip only the drawn copy. A missing value is stored as -1.
        TH2D display(map);
        display.SetDirectory(nullptr);
        for (int bin = 0; bin < display.GetNcells(); ++bin)
        {
            const double value = map.GetBinContent(bin);
            display.SetBinContent(bin, value == maskedRatio ? 0. : std::clamp(value, low, high));
        }
        canvas.cd(static_cast<int>(i) + 2);
        gPad->SetRightMargin(0.18);
        display.DrawCopy("COLZ");
        DrawHoleOutline(centres[i][0], centres[i][1], opt.holeRadiusMM);
    }
    canvas.Modified();
    canvas.Update();
    canvas.Write();
    canvas.SaveAs((stem + ".png").c_str());
    if (!previousPalette.empty()) gStyle->SetPalette(previousPalette.size(), previousPalette.data());
    std::cout << "Depth correction used " << baseline.GetN() << " / " << nz
              << " depth bins. Saved " << stem << ".png and " << stem << ".root\n";
}

void WriteRatioSlices(TFile& output, const std::string& outputPath, const TH3D& volume,
                      const ReconstructionVotes& run, const ComptonConeRatioOptions& opt,
                      double rawColorMax, const ReconstructionVotes* reference = nullptr)
{
    const bool relative = reference != nullptr;
    const double mask = relative ? maskedLogRatio : maskedRatio;
    const double lower = relative ? -opt.logRatioPlotLimit : -1.e-6;
    const double upper = relative ? opt.logRatioPlotLimit : std::max(rawColorMax, 1.e-6);
    const char* quantity = relative ? "ln[(L/R)_{run}/(L/R)_{ref}]" : "Left / right";
    const std::array<const TAxis*, 3> axes = {volume.GetXaxis(), volume.GetYaxis(), volume.GetZaxis()};
    const std::array<const char*, 3> coordinate = {"x", "y", "z"};
    const std::array<const char*, 3> plane = {"XY", "XZ", "YZ"};
    // Each row gives the horizontal, vertical and fixed coordinate of a slice.
    const std::array<std::array<int, 3>, 3> planeAxes = {{{0, 1, 2}, {0, 2, 1}, {1, 2, 0}}};
    std::array<int, 3> centreBin{};
    for (std::size_t i = 0; i < axes.size(); ++i)
    {
        const auto& axis = *axes[i];
        centreBin[i] = axis.FindFixBin(0.5 * (axis.GetXmin() + axis.GetXmax()));
    }

    const auto runSums = SumVotesByZ(run);
    const auto referenceSums = relative ? SumVotesByZ(*reference) : std::vector<BankVotes>{};
    TGraph profile;
    profile.SetName(relative ? "gConeLogRelativeRatioVsZ" : "gConeRatioVsZ");
    profile.SetTitle(Form("Ratio of votes summed in each z slice;z [mm];%s", quantity));
    profile.SetMarkerStyle(20);
    profile.SetMarkerSize(0.65);
    double profileLimit = opt.logRatioPlotLimit;
    for (int iz = 1; iz <= volume.GetNbinsZ(); ++iz)
    {
        const double value = relative ? LogRelativeRatio(runSums[iz], referenceSums[iz], opt.minimumRightVotes)
                                      : VoteRatio(runSums[iz], opt.minimumRightVotes);
        if (value == mask) continue;
        profile.SetPoint(profile.GetN(), axes[2]->GetBinCenter(iz), value);
        profileLimit = std::max(profileLimit, std::abs(value));
    }

    TCanvas canvas(relative ? "cConeRelativeRatioSlices" : "cConeRatioSlices",
                   relative ? "Reference-normalized Compton cone ratio" : "Compton cone ratio slices",
                   1450, 1100);
    canvas.Divide(2, 2);
    canvas.cd(1);
    if (profile.GetN() > 0)
    {
        const double baseline = relative ? 0. : 1.;
        profile.SetMinimum(relative ? -profileLimit : 0.);
        profile.SetMaximum(relative ? profileLimit : std::max(profileLimit, baseline) * 1.08);
        profile.Draw("AP");
        profile.GetXaxis()->SetLimits(axes[2]->GetXmin(), axes[2]->GetXmax());
        TLine equal(axes[2]->GetXmin(), baseline, axes[2]->GetXmax(), baseline);
        equal.SetLineStyle(2);
        equal.DrawClone("SAME");
    }
    else
    {
        TLatex label;
        label.SetTextSize(0.035);
        label.DrawLatexNDC(0.08, 0.86, "No z bins with sufficient votes for a ratio");
    }
    output.cd();
    profile.Write();

    const std::array<double, 3> holeCentre = {opt.holeCenterMM.X(), opt.holeCenterMM.Y(), opt.holeCenterMM.Z()};
    for (std::size_t panel = 0; panel < planeAxes.size(); ++panel)
    {
        const auto [horizontal, vertical, fixed] = planeAxes[panel];
        const double fixedPosition = axes[fixed]->GetBinCenter(centreBin[fixed]);
        const std::string name = (relative ? "hConeLogRelativeRatioSlice" : "hConeRatioSlice") +
                                 std::string(plane[panel]);
        TH2D slice(name.c_str(), Form("%s slice at %s = %.4g mm;%s [mm];%s [mm];%s",
                   plane[panel], coordinate[fixed], fixedPosition,
                   coordinate[horizontal], coordinate[vertical], quantity),
                   axes[horizontal]->GetNbins(), run.edges[horizontal].data(),
                   axes[vertical]->GetNbins(), run.edges[vertical].data());
        slice.SetDirectory(nullptr);
        slice.SetStats(false);
        for (int i = 1; i <= slice.GetNbinsX(); ++i)
        {
            for (int j = 1; j <= slice.GetNbinsY(); ++j)
            {
                auto bin = centreBin;
                bin[horizontal] = i;
                bin[vertical] = j;
                slice.SetBinContent(slice.GetBin(i, j), volume.GetBinContent(bin[0], bin[1], bin[2]));
            }
        }
        slice.SetMinimum(relative ? volume.GetMinimum() : lower);
        slice.SetMaximum(relative ? volume.GetMaximum() : upper);
        output.cd();
        slice.Write();

        // Keep the stored slice values. Clamp only the displayed bins to a common colour scale.
        TH2D displayed(slice);
        displayed.SetDirectory(nullptr);
        displayed.SetMinimum(lower);
        displayed.SetMaximum(upper);
        for (int bin = 0; bin < displayed.GetNcells(); ++bin)
        {
            const double value = slice.GetBinContent(bin);
            displayed.SetBinContent(bin, value == mask ? lower - 1. : std::clamp(value, lower, upper));
        }
        canvas.cd(static_cast<int>(panel) + 2);
        gPad->SetRightMargin(0.18);
        displayed.DrawCopy("COLZ");

        const double distance = fixedPosition - holeCentre[fixed];
        if (std::abs(distance) < opt.holeRadiusMM)
        {
            const double sliceRadius = std::sqrt(opt.holeRadiusMM * opt.holeRadiusMM - distance * distance);
            DrawHoleOutline(holeCentre[horizontal], holeCentre[vertical], sliceRadius);
        }
    }

    canvas.Modified();
    canvas.Update();
    output.cd();
    canvas.Write();
    const std::string imagePath = outputPath + (relative ? "cone_ratio_reference_slices.png" : "cone_ratio_slices.png");
    canvas.SaveAs(imagePath.c_str());
    std::cout << "Saved " << imagePath << '\n';
}

void WriteReferenceComparison(TFile& output, const std::string& outputPath, const ReconstructionVotes& run,
                              const ReconstructionVotes& reference, const ComptonConeRatioOptions& opt)
{
    auto left = MakeVolume(run.edges, "hReferenceConeVotesLeft3D",
                           "Left reference cone votes;x [mm];y [mm];z [mm]");
    auto right = MakeVolume(run.edges, "hReferenceConeVotesRight3D",
                            "Right reference cone votes;x [mm];y [mm];z [mm]");
    auto logRatio = MakeVolume(run.edges, "hConeLogRelativeRatio3D",
                               "ln[(L/R)_{run}/(L/R)_{ref}];x [mm];y [mm];z [mm]");
    auto valid = MakeVolume(run.edges, "hConeLogRelativeRatioValid3D",
                            "Valid log ratio voxel (1 = valid);x [mm];y [mm];z [mm]");
    const std::array<TH3D*, 4> maps = {&left, &right, &logRatio, &valid};
    for (auto* histogram : maps) histogram->SetDirectory(nullptr);
    InitialiseMaskedVolume(logRatio, maskedLogRatio);
    std::size_t nValid = 0;
    double dataLimit = opt.logRatioPlotLimit;
    for (std::size_t i = 0; i < run.voxels.size(); ++i)
    {
        const auto& voxel = run.voxels[i];
        const auto& ref = reference.voxels[i];
        const int ix = voxel.ix, iy = voxel.iy, iz = voxel.iz;
        left.SetBinContent(ix, iy, iz, ref.votes[0]);
        right.SetBinContent(ix, iy, iz, ref.votes[1]);
        const double value = LogRelativeRatio(voxel.votes, ref.votes, opt.minimumRightVotes);
        if (value == maskedLogRatio) continue;
        logRatio.SetBinContent(ix, iy, iz, value);
        valid.SetBinContent(ix, iy, iz, 1.);
        dataLimit = std::max(dataLimit, std::abs(value));
        ++nValid;
    }
    const double limit = opt.logRatioPlotLimit;
    logRatio.SetMinimum(-dataLimit);
    logRatio.SetMaximum(dataLimit);
    output.cd();
    for (auto* histogram : maps) histogram->Write();
    TNamed("ReferenceReconstructionInput", reference.path.c_str()).Write();
    TParameter<double>("LogRatioPlotLimit", limit).Write();
    std::cout << "Reference cones, left " << reference.coneCounts[0] << ", right " << reference.coneCounts[1]
              << "\nValid reference-normalized voxels: " << nValid << " / " << run.voxels.size() << '\n';
    WriteRatioSlices(output, outputPath, logRatio, run, opt, 0., &reference);
}
} // namespace ComptonConeRatioDetail

// Display-only entry point for a saved original ratio file or its containing directory.
void PlotDetrendedConeRatio(const std::string& savedRatioPath,
                            const ComptonConeRatioOptions& opt = ComptonConeRatioOptions{})
{
    using namespace ComptonConeRatioDetail;
    if (savedRatioPath.empty()) { std::cerr << "Pass the saved ComptonConeRatio.root path or its directory.\n"; return; }
    const bool isFile = savedRatioPath.size() >= 5 && savedRatioPath.compare(savedRatioPath.size() - 5, 5, ".root") == 0;
    const std::string path = isFile ? savedRatioPath : WithTrailingSlash(savedRatioPath) + "ComptonConeRatio.root";
    TFile input(path.c_str(), "READ");
    TH3* raw = nullptr;
    TH3* right = nullptr;
    if (!input.IsZombie())
    {
        input.GetObject("hConeRatio3D", raw);
        input.GetObject("hConeVotesRight3D", right);
    }
    if (!raw || !right)
    {
        std::cerr << "Need hConeRatio3D and hConeVotesRight3D in " << path << '\n';
        return;
    }
    WriteDetrendedRatio(path, *raw, *right, opt);
}

void RatioComptonConeVoxels(
                           const std::string& outputDirectory = "",
                           const ComptonConeRatioOptions& opt = ComptonConeRatioOptions{})
{
    using namespace ComptonConeRatioDetail;
    const std::string reconstructionPath = "Results/local_0003";
    if (reconstructionPath.empty() ||
        (opt.leftSide != 1 && opt.leftSide != 2) || opt.minimumRightVotes < 1 ||
        !(opt.coneHalfWidthDeg > 0. && opt.coneHalfWidthDeg < 180.) ||
        !std::isfinite(opt.holeRadiusMM) || opt.holeRadiusMM < 0. ||
        !std::isfinite(opt.holeCenterMM.Mag2()) ||
        !std::isfinite(opt.logRatioPlotLimit) || !(opt.logRatioPlotLimit > 0.))
    {
        std::cerr << "Invalid ratio options or input path.\n";
        return;
    }

    ReconstructionVotes run, reference;
    if (!ReadVotes(reconstructionPath, opt, run)) return;
    const bool compare = !opt.referencePath.empty();
    if (compare && !ReadVotes(opt.referencePath, opt, reference, &run)) return;
    const auto& [x, y, z] = run.edges;
    const int nx = x.size() - 1, ny = y.size() - 1, nz = z.size() - 1;
    const auto& coneCounts = run.coneCounts;

    auto left = MakeVolume(run.edges, "hConeVotesLeft3D", "Left camera cone votes;x [mm];y [mm];z [mm]");
    auto right = MakeVolume(run.edges, "hConeVotesRight3D", "Right camera cone votes;x [mm];y [mm];z [mm]");
    auto ratio = MakeVolume(run.edges, "hConeRatio3D", "Left divided by right cone votes;x [mm];y [mm];z [mm]");
    auto valid = MakeVolume(run.edges, "hConeRatioValid3D", "Valid ratio voxel (1 = valid);x [mm];y [mm];z [mm]");
    const std::array<TH3D*, 4> maps = {&left, &right, &ratio, &valid};
    for (auto* histogram : maps) histogram->SetDirectory(nullptr);
    InitialiseMaskedVolume(ratio, maskedRatio);

    TH2D xy("hConeRatioXY", "XY projection;x [mm];y [mm];Left / right",
            nx, x.data(), ny, y.data());
    TH2D xz("hConeRatioXZ", "XZ projection;x [mm];z [mm];Left / right",
            nx, x.data(), nz, z.data());
    TH2D yz("hConeRatioYZ", "YZ projection;y [mm];z [mm];Left / right",
            ny, y.data(), nz, z.data());
    const std::array<TH2D*, 3> projections = {&xy, &xz, &yz};
    for (auto* histogram : projections)
    {
        histogram->SetDirectory(nullptr);
        histogram->SetStats(false);
        for (int bin = 0; bin < histogram->GetNcells(); ++bin)
            histogram->SetBinContent(bin, maskedRatio);
    }

    std::size_t nValid = 0;
    double colorMax = 0.;
    for (const auto& voxel : run.voxels)
    {
        const int ix = voxel.ix, iy = voxel.iy, iz = voxel.iz;
        const auto [nLeft, nRight] = voxel.votes;
        left.SetBinContent(ix, iy, iz, nLeft);
        right.SetBinContent(ix, iy, iz, nRight);
        const double value = VoteRatio(voxel.votes, opt.minimumRightVotes);
        if (value == maskedRatio) continue;

        ++nValid;
        ratio.SetBinContent(ix, iy, iz, value);
        valid.SetBinContent(ix, iy, iz, 1.);
        colorMax = std::max(colorMax, value);
        const std::array<int, 3> bins = {xy.GetBin(ix, iy), xz.GetBin(ix, iz), yz.GetBin(iy, iz)};
        for (std::size_t i = 0; i < projections.size(); ++i)
        {
            auto& histogram = *projections[i];
            if (value > histogram.GetBinContent(bins[i])) histogram.SetBinContent(bins[i], value);
        }
    }

    if (nValid == 0) std::cerr << "No voxels meet the minimum right-camera vote count.\n";

    const std::string outputPath = WithTrailingSlash(outputDirectory.empty()
        ? DefaultOutputDirectory(run.path) : outputDirectory);
    if (gSystem->AccessPathName(outputPath.c_str()) && gSystem->mkdir(outputPath.c_str(), true) != 0)
    {
        std::cerr << "Cannot create " << outputPath << '\n';
        return;
    }
    const std::string rootPath = outputPath + "ComptonConeRatio.root";
    TFile output(rootPath.c_str(), "RECREATE");
    if (output.IsZombie())
    {
        std::cerr << "Cannot create " << rootPath << '\n';
        return;
    }

    TCanvas canvas("cComptonConeRatio", "Left / right Compton camera ratio", 1450, 1100);
    canvas.Divide(2, 2);
    canvas.cd(1);
    TLatex label;
    label.SetTextSize(0.045);
    label.DrawLatexNDC(0.08, 0.93, "Left / right cone votes");
    label.SetTextSize(0.035);
    const char* leftBank = opt.leftSide == 1 ? "+z" : "-z";
    const char* rightBank = opt.leftSide == 1 ? "-z" : "+z";
    label.DrawLatexNDC(0.08, 0.85, Form("Left (%s) %lld cones, right (%s) %lld cones",
        leftBank, static_cast<long long>(coneCounts[0]), rightBank, static_cast<long long>(coneCounts[1])));
    label.DrawLatexNDC(0.08, 0.78, "Maximum valid ratio along the omitted axis");
    label.DrawLatexNDC(0.08, 0.71, Form("Blank pixels have no voxel with #geq %d right votes",
        opt.minimumRightVotes));
    if (opt.holeRadiusMM > 0.)
    {
        label.SetTextColor(kRed);
        label.DrawLatexNDC(0.08, 0.64, Form("Hole outline, radius %.4g mm", opt.holeRadiusMM));
    }

    const auto& centre = opt.holeCenterMM;
    const std::array<std::array<double, 2>, 3> holeCentres = {{
        {centre.X(), centre.Y()}, {centre.X(), centre.Z()}, {centre.Y(), centre.Z()}
    }};
    for (std::size_t i = 0; i < projections.size(); ++i)
    {
        canvas.cd(static_cast<int>(i) + 2);
        gPad->SetRightMargin(0.16);
        auto& histogram = *projections[i];
        // COLZ paints true zeros with a negative minimum and hides the -1 mask.
        histogram.SetMinimum(-1.e-6);
        histogram.SetMaximum(colorMax > 0. ? colorMax : 1.);
        histogram.DrawCopy("COLZ");

        const auto& point = holeCentres[i];
        DrawHoleOutline(point[0], point[1], opt.holeRadiusMM);
    }

    canvas.Modified();
    canvas.Update();
    output.cd();
    for (auto* histogram : maps) histogram->Write();
    for (auto* histogram : projections) histogram->Write();
    TNamed("ReconstructionInput", run.path.c_str()).Write();
    TParameter<int>("LeftSide", opt.leftSide).Write();
    TParameter<int>("MinimumRightVotes", opt.minimumRightVotes).Write();
    TParameter<double>("ConeHalfWidthDeg", opt.coneHalfWidthDeg).Write();
    canvas.Write();

    const std::string imagePath = outputPath + "cone_ratio_projections.png";
    canvas.SaveAs(imagePath.c_str());
    std::cout << "Input: " << run.path << "\nLeft (" << leftBank << "): " << coneCounts[0]
              << " cones, right (" << rightBank << "): " << coneCounts[1]
              << " cones\nValid ratio voxels: " << nValid << " / " << run.voxels.size()
              << "\nSaved " << imagePath << '\n';
    if (compare) WriteReferenceComparison(output, outputPath, run, reference, opt);
    else WriteRatioSlices(output, outputPath, ratio, run, opt, colorMax > 0. ? colorMax : 1.);
    output.Close();
    std::cout << "Saved " << rootPath << '\n';
    WriteDetrendedRatio(rootPath, ratio, right, opt);
}
