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
//   .L PlotResolutionVsTime.C
//   PlotResolutionVsTime();
//
// Input row:
//   {hole diameter [cm], 6h, 5h, 4h, 3h, 2h, 1h}
// Uses the same input table as PlotResolutionVsHoleSize.C.
// All resolution values are in mm. Use -1 for a failed fit or missing value.

void PlotResolutionVsTime(
    std::vector<std::array<double, 7>> data = {
        // diameter [cm], 6h,   5h,    4h,    3h,   2h,   1h
        {1.0,             9.16, 8.93, 11.89, 11.24, -1.0, -1},
        {1.5,             4.08, 4.37,  4.75,  5.72, -1.0, 9.74},
        {2.0,             2.7 , 2.71,  3.55,  3.78, -1.0, 5.99},
        {3.0,             2.7 , 1.51,  1.76,  1.95, 2.59, 3.34},
        {3.77,            1.01, 1.11,  1.22,  1.42, 1.72, 2.32},
    })
{
    // These times correspond to the six resolution columns in each input row.
    const std::array<double, 6> timeHours = {6., 5., 4., 3., 2., 1.};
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

    std::sort(data.begin(), data.end(),
        [](const std::array<double, 7>& a, const std::array<double, 7>& b)
        {
            return a[0] < b[0];
        });

    TMultiGraph* multiGraph = new TMultiGraph();
    multiGraph->SetTitle(
        "Acquisition Time versus Position Resolution;"
        "Position resolution #sigma_{z} [mm];Acquisition time [h]");

    TLegend* legend = new TLegend(0.70, 0.63, 0.89, 0.89);
    legend->SetBorderSize(0);
    legend->SetFillStyle(0);
    legend->SetHeader("Hole diameter");

    int nCurves = 0;
    double maxResolution = 0.;

    // Each hole diameter gets a separate curve.
    for (std::size_t holeIndex = 0; holeIndex < data.size(); ++holeIndex)
    {
        const auto& row = data[holeIndex];
        const double diameter = row[0];

        TGraph* graph = new TGraph();
        graph->SetName(Form("grResolutionTime_%zu", holeIndex));
        graph->SetTitle(Form("%g cm", diameter));

        // Keep connected points ordered by acquisition time from 1 to 6 h.
        for (int t = static_cast<int>(timeHours.size()) - 1; t >= 0; --t)
        {
            const double resolution = row[t + 1];

            if (!std::isfinite(resolution) || resolution <= 0.)
            {
                continue;
            }

            graph->SetPoint(graph->GetN(), resolution, timeHours[t]);
            maxResolution = std::max(maxResolution, resolution);
        }

        if (graph->GetN() == 0)
        {
            std::cout << "No valid values for diameter " << diameter
                      << " cm; skipping this curve.\n";
            delete graph;
            continue;
        }

        const int color = colors[holeIndex % colors.size()];
        graph->SetMarkerStyle(20 + static_cast<int>(holeIndex % 5));
        graph->SetMarkerSize(1.5);
        graph->SetMarkerColor(color);
        graph->SetLineColor(color);
        graph->SetLineWidth(2);
        graph->SetLineStyle(1 + static_cast<int>(holeIndex / colors.size()));

        multiGraph->Add(graph, "LP");
        legend->AddEntry(graph, Form("%g cm", diameter), "lp");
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
        "cResolutionTime", "Acquisition time versus resolution", 1000, 700);
    canvas->SetGrid();

    multiGraph->SetMinimum(0.5);
    multiGraph->SetMaximum(6.5);
    multiGraph->Draw("A");
    multiGraph->GetXaxis()->SetLimits(0., 1.25 * maxResolution);
    multiGraph->GetYaxis()->SetNdivisions(506);
    legend->Draw();

    canvas->Modified();
    canvas->Update();

    // Optional export:
    //canvas->SaveAs("ResolutionVsTime.pdf");
}
