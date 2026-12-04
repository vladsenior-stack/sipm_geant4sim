#include <TCanvas.h>
#include <TChain.h>
#include <TColor.h>
#include <TF1.h>
#include <TGaxis.h>
#include <TGraphErrors.h>
#include <TLegend.h>
#include <TList.h>
#include <TMultiGraph.h>
#include <TString.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <set>
#include <string>
#include <tuple>
#include <vector>

// Usage:
//   .L CountHoleRatio.C
//   CountHoleRatio({"Results/local_0018/", "Results/local_0021/"});
//
// Calling CountHoleRatio() uses the example path below.

static std::vector<double> countHoleRatioRange(double start, double stop, double step)
{
    std::vector<double> result;
    for (double v = start; v < stop; v += step)
    {
        result.push_back(v);
    }
    return result;
}
/*
const std::vector<std::string>& inputPaths = {
        "Results/local_0015/",
        "Results/local_0016/",
        "Results/local_0017/",
        "Results/local_0018/",
        "Results/local_0019/",
    }
*/
void CountHoleRatio(
    const std::vector<std::string>& inputPaths = {
        "Results/local_0018/",
    })
{
    //const std::vector<std::string> labels = {"6h", "3h", "2h", "1h", "6m"};
    const std::vector<std::string> labels = {"1h", "6m"};
    if (inputPaths.empty())
    {
        std::cerr << "No input paths supplied.\n";
        return;
    }

    // Hole dimensions: retain the original hR * 10 conversion below.
    const double hX = 0.;
    const double hY = 0.;
    double hZ = -4.;
    const double hR = 3.77;

    std::vector<double> vecHZ = countHoleRatioRange(0., 110., 10.);

    TCanvas* canvas = new TCanvas(
        "cHoleRatio", "Hole ratio comparison", 1000, 700);
    canvas->SetRightMargin(0.15); // Space for the C2 axis.

    TMultiGraph* multiGraph = new TMultiGraph();
    //multiGraph->SetTitle("<Stroke Volume> in a <Brain Volume>;Hole Position [mm];#DeltaC_{2}/#DeltaC_{1}");
    multiGraph->SetTitle("<Stroke Volume> in a <Brain Volume>;Hole Position [mm];C_{1}");

    TLegend* legend = new TLegend(0.52, 0.70, 0.83, 0.89);
    legend->SetBorderSize(0);
    legend->SetFillStyle(0);

    const std::vector<int> colors = {
        kBlack, kRed + 1, kBlue + 1, kGreen + 2,
        kMagenta + 1, kOrange + 7, kCyan + 2
    };

    std::vector<TF1*> fitFunctions;
    std::vector<TGraphErrors*> graphsC2; // Drawn against the right axis.
    double rightMax = 0.;

    // New outer loop: process each path independently.
    for (std::size_t pathIndex = 0; pathIndex < inputPaths.size(); ++pathIndex)
    {
        std::string inputPath = inputPaths[pathIndex];

        if (inputPath.empty())
        {
            std::cerr << "Skipping an empty input path.\n";
            continue;
        }
        if (inputPath.back() != '/')
        {
            inputPath += '/';
        }

        TChain* chainScintillators = new TChain("Photons");

        for (int t = 0; t <= 5; ++t)
        {
            chainScintillators->Add(
                Form("%soutput0_t%d.root", inputPath.c_str(), t));
        }

        const Long64_t nScintillatorEntries =
            chainScintillators->GetEntries();

        std::cout << "\nPath: " << inputPath
                  << "\nEntries: " << nScintillatorEntries << std::endl;

        if (nScintillatorEntries <= 0)
        {
            std::cerr << "No Photons entries; skipping this path.\n";
            delete chainScintillators;
            continue;
        }

        int moduleID = 0, eventID = 0;
        double pX = 0., pY = 0., pZ = 0.;

        if (chainScintillators->SetBranchAddress("iModule", &moduleID) < 0 ||
            chainScintillators->SetBranchAddress("iEvent", &eventID) < 0 ||
            chainScintillators->SetBranchAddress("pX", &pX) < 0 ||
            chainScintillators->SetBranchAddress("pY", &pY) < 0 ||
            chainScintillators->SetBranchAddress("pZ", &pZ) < 0)
        {
            std::cerr << "Missing or incompatible branches; skipping this path.\n";
            delete chainScintillators;
            continue;
        }

        std::vector<double> xAxis{};
        std::vector<double> yAxis{};
        std::vector<double> yCounts{};
        std::vector<double> yErrors{};
        std::vector<double> yCounts2{};
        std::vector<double> yErrors2{};

        for (const auto& z : vecHZ)
        {
            hZ = z;
            Long64_t module1TotalCounts = 0;
            Long64_t module1NoHoleCounts = 0;
            Long64_t module2TotalCounts = 0;
            Long64_t module2NoHoleCounts = 0;

            // Count an event once per detector, independently of row order.
            // Each worker file is treated as a separate event namespace.
            std::set<std::tuple<int, int, int>> counted;

            for (Long64_t i = 0; i < nScintillatorEntries; ++i)
            {
                chainScintillators->GetEntry(i);

                if (counted.emplace(
                        chainScintillators->GetTreeNumber(),
                        eventID, moduleID).second)
                {
                    if (moduleID == 1)
                    {
                        module1TotalCounts++;

                        if (std::sqrt(
                                (pX - hX) * (pX - hX) +
                                (pY - hY) * (pY - hY) +
                                (pZ - hZ) * (pZ - hZ)) >= hR * 10)
                        {
                            module1NoHoleCounts++;
                        }
                    }
                    else if (moduleID == 2)
                    {
                        module2TotalCounts++;

                        if (std::sqrt(
                                (pX - hX) * (pX - hX) +
                                (pY - hY) * (pY - hY) +
                                (pZ - hZ) * (pZ - hZ)) >= hR * 10)
                        {
                            module2NoHoleCounts++;
                        }
                    }
                }
            }

            std::cout << "z = " << hZ << std::endl;
            std::cout
                << "T_C2 = " << module2TotalCounts
                << "; NH_C2 = " << module2NoHoleCounts
                << "; T_C1 = " << module1TotalCounts
                << "; NH_C1 = " << module1NoHoleCounts << std::endl;

            const double deltaC1 = module1TotalCounts - module1NoHoleCounts;
            const double deltaC2 = module2TotalCounts - module2NoHoleCounts;

            // Retain the selection from the original code.
            if (deltaC1 <= 0. || deltaC2 <= 0.)
            {
                std::cerr << "Skipping z = " << hZ
                          << ": nonpositive deltaC1 or deltaC2.\n";
                continue;
            }

            const double ratio = deltaC2 / deltaC1;
            const double ratioError =
                ratio * std::sqrt(1.0 / deltaC1 + 1.0 / deltaC2);
            std::cout << "Count Rate [DC2/DC1] = " << ratio
                      << " +/- " << ratioError << std::endl;

            xAxis.push_back(hZ);
            yAxis.push_back(ratio);
            yCounts.push_back(module1NoHoleCounts);
            yErrors.push_back(std::sqrt(module1NoHoleCounts));
            yCounts2.push_back(module2NoHoleCounts);
            yErrors2.push_back(std::sqrt(module2NoHoleCounts));
        }
        yAxis = yCounts;

        if (xAxis.empty())
        {
            std::cerr << "No valid count points; skipping this path.\n";
            delete chainScintillators;
            continue;
        }

        TGraphErrors* gr = new TGraphErrors(
            static_cast<int>(xAxis.size()),
            xAxis.data(), yAxis.data(), nullptr, yErrors.data());

        gr->SetName(Form("grHoleRatio_%zu", pathIndex));
        gr->SetTitle(inputPaths[pathIndex].c_str());

        const int color = colors[pathIndex % colors.size()];
        gr->SetMarkerStyle(20 + static_cast<int>(pathIndex % 5));
        gr->SetMarkerSize(1.4);
        gr->SetMarkerColor(color);
        gr->SetLineColor(color);
        gr->SetLineWidth(3);
        gr->SetLineStyle(1); // C1: solid.

        // Retain a separate exponential fit for each dataset.
        if (xAxis.size() >= 4)
        {
            TF1* f1 = new TF1(
                Form("f1HoleRatio_%zu", pathIndex),
                "[0]*exp([1]*x)+[2]",
                xAxis.front(), xAxis.back());

            f1->SetParameters(yAxis.front(), -0.01, 0.);
            f1->SetLineColor(color);
            f1->SetLineWidth(2);
            f1->SetLineStyle(2);

            // Fit without drawing yet; overlay all curves at the end.
            //gr->Fit(f1, "R0");
            fitFunctions.push_back(f1);
        }
        else
        {
            std::cerr << "Fewer than four valid points; skipping the fit.\n";
        }

        TGraphErrors* gr2 = new TGraphErrors(
            static_cast<int>(xAxis.size()),
            xAxis.data(), yCounts2.data(), nullptr, yErrors2.data());
        gr2->SetName(Form("grCountsC2_%zu", pathIndex));
        gr2->SetMarkerStyle(24 + static_cast<int>(pathIndex % 4));
        gr2->SetMarkerSize(1.4);
        gr2->SetMarkerColor(color);
        gr2->SetLineColor(color);
        gr2->SetLineWidth(3);
        gr2->SetLineStyle(2); // C2: dashed.
        graphsC2.push_back(gr2);

        for (std::size_t i = 0; i < yCounts2.size(); ++i)
        {
            rightMax = std::max(rightMax, yCounts2[i] + yErrors2[i]);
        }

        multiGraph->Add(gr, "LP");
        const std::string label = pathIndex < labels.size()
            ? labels[pathIndex] : inputPaths[pathIndex];
        legend->AddEntry(gr, (label + " C1 (left)").c_str(), "lep");
        legend->AddEntry(gr2, (label + " C2 (right)").c_str(), "lep");

        delete chainScintillators;
    }

    if (!multiGraph->GetListOfGraphs() ||
        multiGraph->GetListOfGraphs()->GetEntries() == 0)
    {
        std::cerr << "No curves to draw.\n";
        delete legend;
        delete multiGraph;
        delete canvas;
        return;
    }

    canvas->cd();
    multiGraph->Draw("A");
    canvas->Update(); // Establish the left-axis drawing coordinates.

    // Map C2 counts onto the pad, then label their original count scale
    // with a separate right axis. The same mapping applies to C2 errors.
    rightMax = rightMax > 0. ? 1.10 * rightMax : 1.;
    const double leftMin = canvas->GetUymin();
    const double leftMax = canvas->GetUymax();
    const double scale = (leftMax - leftMin) / rightMax;

    for (TGraphErrors* gr2 : graphsC2)
    {
        for (int i = 0; i < gr2->GetN(); ++i)
        {
            double x, y;
            gr2->GetPoint(i, x, y);
            const double error = gr2->GetErrorY(i);
            gr2->SetPoint(i, x, leftMin + scale * y);
            gr2->SetPointError(i, 0., scale * error);
        }
        gr2->Draw("LP SAME");
    }

    TGaxis* rightAxis = new TGaxis(
        canvas->GetUxmax(), leftMin,
        canvas->GetUxmax(), leftMax,
        0., rightMax, 510, "+L");
    rightAxis->SetTitle("C_{2}");
    rightAxis->SetLabelSize(0.035);
    rightAxis->SetTitleSize(0.04);
    rightAxis->SetTitleOffset(1.2);
    rightAxis->Draw();

    for (TF1* f1 : fitFunctions)
    {
        //f1->Draw("same");
    }

    legend->Draw();
    canvas->Modified();
    canvas->Update();
}

