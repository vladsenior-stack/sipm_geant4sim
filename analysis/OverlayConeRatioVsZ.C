#include <TAxis.h>
#include <TCanvas.h>
#include <TColor.h>
#include <TDirectory.h>
#include <TFile.h>
#include <TGraph.h>
#include <TH3.h>
#include <TLegend.h>
#include <TLine.h>
#include <TParameter.h>
#include <TString.h>
#include <TSystem.h>

#include <algorithm>
#include <array>
#include <iostream>
#include <limits>
#include <memory>
#include <string>
#include <utility>
#include <vector>

// From the directory containing Results/:
//   .L OverlayConeRatioVsZ.C+
//   OverlayConeRatioVsZ();
// Or supply the runs and labels directly:
//   OverlayConeRatioVsZ({"67", "68"}, {"First run", "Second run"});

namespace ConeRatioOverlay
{
// Edit these two vectors together. Each label belongs to the path at the same index.
// A path can be a run directory, a reconstruction directory, or the ratio ROOT file.
// A run number such as "67" expands to "Results/local_0067".
const std::vector<std::string> runPaths = {
    "Results/local_0002/",
    "Results/local_0010/",
    "Results/local_0006/",
    "Results/local_0009/"
};
const std::vector<std::string> legendLabels = {
    "No Hole",
    "5cm Hole @ z=0",
    "5cm Hole @ z=5",
    "5cm Hole @ z=-5"
};
const std::string outputStem = "OverlayConeRatioVsZ";  // Writes .png and .root.

std::string FindRatioFile(std::string path)
{
    if (path.empty()) return {};
    if (path.size() >= 5 && path.compare(path.size() - 5, 5, ".root") == 0) return path;
    if (path.find_first_not_of("0123456789") == std::string::npos)
    {
        if (path.size() < 4) path.insert(0, 4 - path.size(), '0');
        path = "Results/local_" + path;
    }
    if (path.back() != '/') path += '/';

    std::vector<std::string> matches;
    for (const char* suffix : {"ComptonConeRatio.root", "ComptonConeRatio/ComptonConeRatio.root",
             "ComptonConeReconstruction/ComptonConeRatio/ComptonConeRatio.root",
             "NoLightComptonConeReconstruction/ComptonConeRatio/ComptonConeRatio.root"})
    {
        const std::string candidate = path + suffix;
        if (!gSystem->AccessPathName(candidate.c_str())) matches.push_back(candidate);
    }
    if (matches.size() == 1) return matches.front();
    if (matches.empty())
        std::cerr << "No ComptonConeRatio.root found under " << path << '\n';
    else
    {
        std::cerr << "Several ratio files under " << path << ". Select a path explicitly:\n";
        for (const auto& match : matches) std::cerr << "  " << match << '\n';
    }
    return {};
}

std::unique_ptr<TGraph> ReadProfile(const std::string& path)
{
    TFile input(path.c_str(), "READ");
    if (input.IsZombie()) return {};
    // This is the raw depth graph saved by RatioComptonConeVoxels.C.
    std::unique_ptr<TGraph> graph(input.Get<TGraph>("gConeRatioVsZ"));
    if (graph) return graph;

    // Older files and runs written with a reference can omit the raw graph.
    // Reproduce it from the two vote volumes, summing each camera before division.
    auto* left = input.Get<TH3>("hConeVotesLeft3D");
    auto* right = input.Get<TH3>("hConeVotesRight3D");
    if (!left || !right)
    {
        std::cerr << "Missing gConeRatioVsZ or the pair of raw vote histograms in " << path << '\n';
        return {};
    }
    const auto& z = *left->GetZaxis();
    const auto& rightZ = *right->GetZaxis();
    bool sameDepthBins = z.GetNbins() == rightZ.GetNbins();
    for (int edge = 1; sameDepthBins && edge <= z.GetNbins() + 1; ++edge)
        sameDepthBins = z.GetBinLowEdge(edge) == rightZ.GetBinLowEdge(edge);
    if (!sameDepthBins)
    {
        std::cerr << "Different left and right depth bins in " << path << '\n';
        return {};
    }

    std::unique_ptr<TParameter<int>> threshold(input.Get<TParameter<int>>("MinimumRightVotes"));
    const int minRight = threshold ? std::max(1, threshold->GetVal()) : 1;
    graph = std::make_unique<TGraph>();
    for (int iz = 1; iz <= z.GetNbins(); ++iz)
    {
        const double r = right->Integral(1, right->GetNbinsX(), 1, right->GetNbinsY(), iz, iz);
        if (!(r >= minRight)) continue;
        const double l = left->Integral(1, left->GetNbinsX(), 1, left->GetNbinsY(), iz, iz);
        graph->SetPoint(graph->GetN(), z.GetBinCenter(iz), l / r);
    }
    if (graph->GetN()) graph->GetXaxis()->SetLimits(z.GetXmin(), z.GetXmax());
    return graph;
}
} // namespace ConeRatioOverlay

void OverlayConeRatioVsZ(const std::vector<std::string>& paths,
                         const std::vector<std::string>& labels,
                         const std::string& stem = ConeRatioOverlay::outputStem)
{
    if (paths.empty() || labels.size() != paths.size() || stem.empty())
    {
        std::cerr << "Supply at least one run, one legend label per run, and an output name.\n";
        return;
    }
    TDirectory::TContext restoreDirectory;
    const std::array<int, 7> colors = {kBlack, kBlue + 1, kRed + 1, kGreen + 2,
                                       kMagenta + 1, kOrange + 7, kCyan + 2};
    std::vector<std::unique_ptr<TGraph>> curves;
    double xMin = std::numeric_limits<double>::max(), xMax = -xMin, yMax = 1.;
    for (std::size_t i = 0; i < paths.size(); ++i)
    {
        const auto file = ConeRatioOverlay::FindRatioFile(paths[i]);
        auto graph = file.empty() ? nullptr : ConeRatioOverlay::ReadProfile(file);
        if (!graph || graph->GetN() == 0)
        {
            std::cerr << "Skipping " << labels[i] << " (input: " << paths[i] << "). No usable depth profile.\n";
            continue;
        }
        const auto color = colors[i % colors.size()];
        xMin = std::min(xMin, graph->GetXaxis()->GetXmin());
        xMax = std::max(xMax, graph->GetXaxis()->GetXmax());
        yMax = std::max(yMax, *std::max_element(graph->GetY(), graph->GetY() + graph->GetN()));
        graph->SetName(Form("gConeRatioVsZ_%zu", i + 1));
        graph->SetTitle(labels[i].c_str());
        graph->SetLineColor(color);
        graph->SetMarkerColor(color);
        graph->SetMarkerStyle(20 + i % 7);
        graph->SetMarkerSize(0.8);
        graph->SetLineStyle(1 + i % 4);
        graph->SetLineWidth(2);
        std::cout << labels[i] << " <- " << file << " (" << graph->GetN() << " depth bins)\n";
        curves.push_back(std::move(graph));
    }
    if (curves.empty()) return;

    const std::string directory = gSystem->DirName(stem.c_str());
    if (gSystem->AccessPathName(directory.c_str()) && gSystem->mkdir(directory.c_str(), true) != 0)
    {
        std::cerr << "Cannot create output directory " << directory << '\n';
        return;
    }
    TFile output((stem + ".root").c_str(), "RECREATE");
    if (output.IsZombie()) return;

    auto* canvas = new TCanvas("cOverlayConeRatioVsZ", "Cone vote ratios versus depth", 1000, 680);
    canvas->SetTicks(1, 1);
    canvas->DrawFrame(xMin, 0., xMax, 1.08 * yMax,
                      "Ratio of votes summed in each z slice;z [mm];Left / right");
    TLine unity(xMin, 1., xMax, 1.);
    unity.SetLineStyle(2);
    unity.SetLineColor(kGray + 1);
    unity.DrawClone();

    const int columns = curves.size() > 7 ? 2 : 1;
    const auto rows = (curves.size() + columns - 1) / columns;
    auto* legend = new TLegend(columns == 1 ? 0.57 : 0.40, 0.88 - std::min(0.62, 0.047 * rows),
                               0.89, 0.88);
    legend->SetNColumns(columns);
    legend->SetBorderSize(0);
    legend->SetFillStyle(0);
    for (auto& curve : curves)
    {
        curve->Write();
        legend->AddEntry(curve.get(), curve->GetTitle(), "lp");
        curve->SetBit(TObject::kCanDelete);
        curve->Draw("LP SAME");
        curve.release();  // The interactive pad now owns the graph.
    }
    legend->SetBit(TObject::kCanDelete);
    legend->Draw();
    canvas->Modified();
    canvas->Update();
    canvas->Write();
    canvas->SaveAs((stem + ".png").c_str());
    std::cout << "Plotted " << curves.size() << " / " << paths.size()
              << " runs. Saved " << stem << ".png and " << stem << ".root\n";
}

void OverlayConeRatioVsZ()
{
    OverlayConeRatioVsZ(ConeRatioOverlay::runPaths, ConeRatioOverlay::legendLabels);
}
