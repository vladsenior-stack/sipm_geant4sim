#include <TAxis.h>
#include <TCanvas.h>
#include <TColor.h>
#include <TGraph.h>
#include <TLegend.h>
#include <TMultiGraph.h>
#include <TString.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <vector>

// ROOT usage:
//   .L PlotResolutionVsHoleSize.C
//   PlotResolutionVsHoleSize();
//
// Input row:
//   {hole diameter [cm], 6h, 5h, 4h, 3h, 2h, 1h}
// All resolution values are in mm. Use -1 for a failed fit or missing value.
// Add one row per hole diameter below, or supply your own table as an argument.

void PlotResolutionVsHoleSize(
    std::vector<std::array<double, 7>> data = {
        // diameter [cm], 6h,   5h,    4h,    3h,   2h,   1h
        {1.0,             9.16, 8.93, 11.89, 11.24, -1.0, 84.3},
        {1.5,             4.08, 4.37,  4.75,  5.72, -1.0, 9.74},
        {2.0,             2.7 , 2.71,  3.55,  3.78, -1.0, 5.99},
        {3.0,             2.7 , 1.51,  1.76,  1.95, 2.59, 3.34},
        {3.77,            1.01, 1.11,  1.22,  1.42, 1.72, 2.32},
    })
{
    const std::array<const char*, 6> timeLabels = {
        "6 h", "5 h", "4 h", "3 h", "2 h", "1 h"
    };
    const std::array<int, 6> colors = {
        kBlack, kRed + 1, kBlue + 1, kGreen + 2, kMagenta + 1, kOrange + 7
    };

    for (const auto& row : data)
    {
        if (!std::isfinite(row[0]) || row[0] <= 0.)
        {
            std::cerr << "Hole diameters must be finite and positive.\n";
            return;
        }
    }

    // Connect measurements in order of hole diameter, even if input is unsorted.
    std::sort(data.begin(), data.end(),
        [](const std::array<double, 7>& a, const std::array<double, 7>& b)
        {
            return a[0] < b[0];
        });

    TMultiGraph* multiGraph = new TMultiGraph();
    multiGraph->SetTitle(
        "Position Resolution for Different Hole Diameters;"
        "Hole diameter [cm];Position resolution #sigma_{z} [mm]");

    TLegend* legend = new TLegend(0.70, 0.63, 0.89, 0.89);
    legend->SetBorderSize(0);
    legend->SetFillStyle(0);
    legend->SetHeader("Acquisition time");

    int nCurves = 0;
    double maxResolution = 0.;
    double maxDiameter = 0.;

    for (std::size_t t = 0; t < timeLabels.size(); ++t)
    {
        TGraph* graph = new TGraph();
        graph->SetName(Form("grResolutionHoleSize_%zu", t));
        graph->SetTitle(timeLabels[t]);

        for (const auto& row : data)
        {
            const double diameter = row[0];
            const double resolution = row[t + 1];

            // Omit failed fits and other nonpositive or nonfinite values.
            if (!std::isfinite(resolution) || resolution <= 0.)
            {
                continue;
            }

            graph->SetPoint(graph->GetN(), diameter, resolution);
            maxResolution = std::max(maxResolution, resolution);
            maxDiameter = std::max(maxDiameter, diameter);
        }

        if (graph->GetN() == 0)
        {
            std::cout << "No valid values for " << timeLabels[t]
                      << "; skipping this curve.\n";
            delete graph;
            continue;
        }

        graph->SetMarkerStyle(20 + static_cast<int>(t));
        graph->SetMarkerSize(1.5);
        graph->SetMarkerColor(colors[t]);
        graph->SetLineColor(colors[t]);
        graph->SetLineWidth(2);

        multiGraph->Add(graph, "LP");
        legend->AddEntry(graph, timeLabels[t], "lp");
        ++nCurves;
    }

    if (nCurves == 0)
    {
        std::cerr << "No valid resolution values to plot.\n";
        delete legend;
        delete multiGraph;
        return;
    }

    TCanvas* canvas = new TCanvas(
        "cResolutionHoleSize", "Resolution versus hole size", 1000, 700);
    canvas->SetGrid();

    multiGraph->SetMinimum(0.);
    multiGraph->SetMaximum(1.1 * maxResolution);
    multiGraph->Draw("A");
    multiGraph->GetXaxis()->SetLimits(0., 1.1 * maxDiameter);
    legend->Draw();

    canvas->Modified();
    canvas->Update();

    // Optional export:
    //canvas->SaveAs("ResolutionVsHoleSize.pdf");
}
