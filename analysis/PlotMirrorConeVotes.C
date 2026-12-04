#include <TAxis.h>
#include <TCanvas.h>
#include <TColor.h>
#include <TFile.h>
#include <TGraph.h>
#include <TH2.h>
#include <TH3.h>
#include <TLine.h>
#include <TNamed.h>
#include <TPad.h>
#include <TParameter.h>
#include <TString.h>
#include <TStyle.h>
#include <TSystem.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <string>
#include <vector>

// ROOT 6: .L PlotMirrorConeVotes.C+
// PlotMirrorConeVotes("Results/local_0067/NoLightComptonConeReconstruction/");
// With only a path, project all voxels. Files end in _mirror_volume.png and .root.
// XY shows the +z vote fraction of each whole column. XZ and YZ show the vote
// fraction at the displayed signed z relative to its mirror, pooling the omitted axis.
// For the original slice view use (path, xyDepthMM, profileRadiusMM), e.g. (path, 50., 40.).
// Slice files end in _mirror.png and .root. All files are saved beside the input.
// The fourth argument is the map colour range about 0.50. Empty pairs are stored as -1.

namespace MirrorConeVotesDetail
{
std::string ResolveInput(const std::string& path)
{
    if (path.empty()) return {};
    if (path.size() >= 5 && path.compare(path.size() - 5, 5, ".root") == 0)
        return path;
    const std::string directory = path.back() == '/' ? path : path + '/';
    std::vector<std::string> found;
    for (const char* name : {"ComptonConeReconstruction.root", "ComptonConeRatio.root",
                             "NoLightComptonConeReconstruction/ComptonConeReconstruction.root",
                             "ComptonConeReconstruction/ComptonConeReconstruction.root"})
    {
        if (!gSystem->AccessPathName((directory + name).c_str())) found.push_back(directory + name);
    }
    if (found.size() == 1) return found.front();
    std::cerr << "Expected one reconstruction or ratio file in " << directory
              << ". Pass the desired .root path.\n";
    for (const auto& file : found) std::cerr << "  " << file << '\n';
    return {};
}

std::vector<double> Edges(const TAxis& axis)
{
    std::vector<double> edges;
    for (int i = 1; i <= axis.GetNbins(); ++i) edges.push_back(axis.GetBinLowEdge(i));
    edges.push_back(axis.GetXmax());
    return edges;
}

double PlusShare(double plus, double minus)
{
    return plus + minus > 0. ? plus / (plus + minus) : -1.;
}

double TotalVotes(const TH3& votes, const TH3* otherBank, int ix, int iy, int iz)
{
    return votes.GetBinContent(ix, iy, iz) + (otherBank ? otherBank->GetBinContent(ix, iy, iz) : 0.);
}

double FillVolumeViews(const TH3& votes, const TH3* otherBank, TH2D& xy, TH2D& xz, TH2D& yz,
                       TGraph& profile)
{
    const int nz = votes.GetNbinsZ();
    std::vector<double> votesByZ(nz + 1, 0.);
    double hemispherePlus = 0., hemisphereMinus = 0.;
    for (int ix = 1; ix <= votes.GetNbinsX(); ++ix)
    {
        for (int iy = 1; iy <= votes.GetNbinsY(); ++iy)
        {
            double plus = 0., minus = 0.;
            for (int iz = 1; iz <= nz; ++iz)
            {
                const double count = TotalVotes(votes, otherBank, ix, iy, iz);
                votesByZ[iz] += count;
                xz.AddBinContent(xz.GetBin(ix, iz), count);
                yz.AddBinContent(yz.GetBin(iy, iz), count);
                const int mirror = nz + 1 - iz;
                if (iz > mirror) plus += count;
                else if (iz < mirror) minus += count;
                else // The central bin straddles z=0 and contributes once in total.
                {
                    plus += 0.5 * count;
                    minus += 0.5 * count;
                }
            }
            xy.SetBinContent(ix, iy, PlusShare(plus, minus));
            hemispherePlus += plus;
            hemisphereMinus += minus;
        }
    }

    // XZ and YZ now contain sums of votes. Divide only after pooling each line.
    const int firstPair = (nz + 2) / 2;
    for (int iz = firstPair; iz <= nz; ++iz)
    {
        const int mirror = nz + 1 - iz;
        for (auto* map : {&xz, &yz})
        {
            for (int i = 1; i <= map->GetNbinsX(); ++i)
            {
                const int posBin = map->GetBin(i, iz), negBin = map->GetBin(i, mirror);
                const double p = map->GetBinContent(posBin), m = map->GetBinContent(negBin);
                map->SetBinContent(posBin, PlusShare(p, m));
                map->SetBinContent(negBin, PlusShare(m, p));
            }
        }
        const double fraction = PlusShare(votesByZ[iz], votesByZ[mirror]);
        const double depth = iz == mirror ? 0. : votes.GetZaxis()->GetBinCenter(iz);
        if (fraction >= 0.) profile.SetPoint(profile.GetN(), depth, fraction);
    }
    return PlusShare(hemispherePlus, hemisphereMinus);
}
} // namespace MirrorConeVotesDetail

void PlotMirrorConeVotes( double xyDepthMM = 0.,
                        double roiRadiusMM = 40., double colourHalfRange = 0.05)
{
    using namespace MirrorConeVotesDetail;
    const std::string inputPath = "Results/local_0009";
    const std::string path = ResolveInput(inputPath);
    if (path.empty()) return;
    TFile input(path.c_str(), "READ");
    if (input.IsZombie()) { std::cerr << "Cannot open " << path << '\n'; return; }

    TH3* votes = nullptr;
    TH3* otherBank = nullptr;
    input.GetObject("hConeOverlap3D", votes); // Already includes both cameras.
    if (!votes)
    {
        input.GetObject("hConeVotesLeft3D", votes);
        input.GetObject("hConeVotesRight3D", otherBank);
        if (!votes || !otherBank)
        {
            std::cerr << "Need hConeOverlap3D or the two 3D bank vote histograms.\n";
            return;
        }
    }
    const auto& x = *votes->GetXaxis();
    const auto& y = *votes->GetYaxis();
    const auto& z = *votes->GetZaxis();
    const auto ex = Edges(x), ey = Edges(y), ez = Edges(z);
    if (otherBank && (ex != Edges(*otherBank->GetXaxis()) || ey != Edges(*otherBank->GetYaxis()) ||
                      ez != Edges(*otherBank->GetZaxis())))
    {
        std::cerr << "The two bank histograms have different voxel grids.\n";
        return;
    }
    const int nz = z.GetNbins();
    const bool fullVolume = xyDepthMM == 0.;
    if (nz < 2 || !(xyDepthMM >= 0. && xyDepthMM <= z.GetXmax()) ||
        !(colourHalfRange > 0. && colourHalfRange < 0.5))
    {
        std::cerr << "Check the z grid, XY depth and colour range.\n";
        return;
    }
    if (!fullVolume && (!std::isfinite(roiRadiusMM) || roiRadiusMM < 0. ||
        !(x.GetXmin() <= 0. && x.GetXmax() > 0. && y.GetXmin() <= 0. && y.GetXmax() > 0.)))
    {
        std::cerr << "Check the slice profile radius and whether x=y=0 is in the grid.\n";
        return;
    }
    const double tolerance = 1.e-9 * std::max(1., std::abs(z.GetXmax()));
    for (int i = 0; i <= nz; ++i)
    {
        if (std::abs(ez[i] + ez[nz - i]) > tolerance)
        {
            std::cerr << "Depth bins must be mirror images about z=0.\n";
            return;
        }
    }
    const int nd = nz / 2;
    const int first = nz - nd + 1; // First strictly positive bin in the slice view.
    int xyBin = first;
    if (!fullVolume)
    {
        for (int iz = first + 1; iz <= nz; ++iz)
            if (std::abs(z.GetBinCenter(iz) - xyDepthMM) < std::abs(z.GetBinCenter(xyBin) - xyDepthMM))
                xyBin = iz;
    }
    const int ix0 = x.FindFixBin(0.), iy0 = y.FindFixBin(0.);
    const int verticalBins = fullVolume ? nz : nd;
    const double* depths = fullVolume ? ez.data() : ez.data() + first - 1;
    const std::string prefix = fullVolume ? "hFullMirrorShare" : "hMirrorShare";
    TH2D xy((prefix + "XY").c_str(), fullVolume ? "XY, summed over depth;x [mm];y [mm];+z share of votes" :
            Form("XY at z = #pm%.2f mm;x [mm];y [mm];+z share of votes", z.GetBinCenter(xyBin)),
            x.GetNbins(), ex.data(), y.GetNbins(), ey.data());
    TH2D xd((prefix + "XZ").c_str(), fullVolume ? "XZ, summed over y;x [mm];z [mm];Vote share at shown z" :
            Form("XZ at y = %.2f mm;x [mm];|z| [mm];+z share of votes", y.GetBinCenter(iy0)),
            x.GetNbins(), ex.data(), verticalBins, depths);
    TH2D yd((prefix + "YZ").c_str(), fullVolume ? "YZ, summed over x;y [mm];z [mm];Vote share at shown z" :
            Form("YZ at x = %.2f mm;y [mm];|z| [mm];+z share of votes", x.GetBinCenter(ix0)),
            y.GetNbins(), ey.data(), verticalBins, depths);
    for (auto* map : {&xy, &xd, &yd}) { map->SetDirectory(nullptr); map->SetStats(false); }
    TGraph profile;
    profile.SetName(fullVolume ? "gFullMirrorPlusShareVsDepth" : "gMirrorPlusShareVsDepth");
    double wholeShare = -1.;
    std::string title;
    if (fullVolume)
    {
        wholeShare = FillVolumeViews(*votes, otherBank, xy, xd, yd, profile);
        title = wholeShare >= 0. ? Form("Depth profile (whole sphere +z share %.3f)", wholeShare)
                                 : "Depth profile (empty volume)";
    }
    else
    {
        const std::string region = roiRadiusMM > 0. ? Form("r_{xy} #leq %.1f mm", roiRadiusMM) : "whole XY plane";
        title = "Paired depth profile (" + region + ")";
        for (int iz = first; iz <= nz; ++iz)
        {
            const int mirror = nz + 1 - iz;
            const int id = iz - first + 1;
            double plusSum = 0., minusSum = 0.;
            for (int ix = 1; ix <= x.GetNbins(); ++ix)
            {
                for (int iy = 1; iy <= y.GetNbins(); ++iy)
                {
                    const double plus = TotalVotes(*votes, otherBank, ix, iy, iz);
                    const double minus = TotalVotes(*votes, otherBank, ix, iy, mirror);
                    const double fraction = PlusShare(plus, minus);
                    if (iz == xyBin) xy.SetBinContent(ix, iy, fraction);
                    if (iy == iy0)   xd.SetBinContent(ix, id, fraction);
                    if (ix == ix0)   yd.SetBinContent(iy, id, fraction);
                    if (roiRadiusMM == 0. || std::hypot(x.GetBinCenter(ix), y.GetBinCenter(iy)) <= roiRadiusMM)
                    {
                        plusSum += plus;
                        minusSum += minus;
                    }
                }
            }
            const double fraction = PlusShare(plusSum, minusSum);
            if (fraction >= 0.) profile.SetPoint(profile.GetN(), z.GetBinCenter(iz), fraction);
        }
    }
    title += ";|z| [mm];+z share of votes";
    profile.SetTitle(title.c_str());
    double profileRange = colourHalfRange;
    for (int i = 0; i < profile.GetN(); ++i)
        profileRange = std::min(0.5, std::max(profileRange, 1.1 * std::abs(profile.GetPointY(i) - 0.5)));

    const std::string stem = path.substr(0, path.size() - 5) + (fullVolume ? "_mirror_volume" : "_mirror");
    TFile output((stem + ".root").c_str(), "RECREATE");
    if (output.IsZombie()) { std::cerr << "Cannot write " << stem << ".root\n"; return; }
    TNamed("VoteInput", path.c_str()).Write();
    if (fullVolume) TParameter<double>("WholeVolumePlusShare", wholeShare).Write();
    TCanvas canvas("cMirrorConeVotes", "Cone votes in mirrored voxels", 1350, 900);
    canvas.Divide(2, 2);
    canvas.cd(1);
    gPad->DrawFrame(0., 0.5 - profileRange, ez.back(), 0.5 + profileRange, title.c_str());
    TLine equal(0., 0.5, ez.back(), 0.5);
    equal.SetLineStyle(2);
    equal.DrawClone("SAME");
    profile.SetMarkerStyle(20);
    profile.SetMarkerSize(0.8);
    if (profile.GetN()) profile.Draw("LP SAME");
    else std::cerr << "No paired votes in the transverse profile region.\n";
    profile.Write();

    std::vector<int> previousPalette;
    for (int i = 0; i < gStyle->GetNumberOfColors(); ++i) previousPalette.push_back(gStyle->GetColorPalette(i));
    gStyle->SetPalette(kLightTemperature);
    const double low = 0.5 - colourHalfRange, high = 0.5 + colourHalfRange;
    int panel = 2;
    for (auto* map : {&xy, &xd, &yd})
    {
        map->SetMinimum(low);
        map->SetMaximum(high);
        map->SetContour(101);
        map->Write(); // Save true fractions, including values outside the display range.
        TH2D display(*map);
        display.SetDirectory(nullptr);
        for (int bin = 0; bin < display.GetNcells(); ++bin)
        {
            const double value = map->GetBinContent(bin);
            display.SetBinContent(bin, value < 0. ? 0. : std::clamp(value, low, high));
        }
        canvas.cd(panel++);
        gPad->SetRightMargin(0.18);
        display.DrawCopy("COLZ");
    }
    canvas.Update();
    canvas.SaveAs((stem + ".png").c_str());
    if (!previousPalette.empty()) gStyle->SetPalette(previousPalette.size(), previousPalette.data());
    std::cout << "Input " << path << "\nSaved " << stem << ".png and " << stem << ".root\n";
}
