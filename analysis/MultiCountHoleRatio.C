#include <TCanvas.h>
#include <TChain.h>
#include <TColor.h>
#include <TF1.h>
#include <TFitResultPtr.h>
#include <TGraph.h>
#include <TGraphErrors.h>
#include <TLegend.h>
#include <TList.h>
#include <TMultiGraph.h>
#include <TString.h>

#include <cmath>
#include <iostream>
#include <set>
#include <string>
#include <tuple>
#include <vector>

// Usage:
//   .L MultiCountHoleRatio.C
//   MultiCountHoleRatio({"Results/local_0018/", "Results/local_0021/"});
//
// Calling MultiCountHoleRatio() uses the four example paths below.
// The last two scan positions are excluded from fits and resolution by default.
// Pass 0 as the second argument to include all scan positions:
//   MultiCountHoleRatio({"Results/local_0018/", "Results/local_0021/"}, 0);

static std::vector<double> multiCountHoleRatioRange(double start, double stop, double step)
{
    std::vector<double> result;
    for (double v = start; v < stop; v += step)
    {
        result.push_back(v);
    }
    return result;
}

void MultiCountHoleRatio(
    const std::vector<std::string>& inputPaths = {
        "Results/local_0015/",
        "Results/local_0016/",
        "Results/local_0017/",
        "Results/local_0018/",
    },
    std::size_t excludeLastPositions = 2)
{
    const std::vector<std::string> labels = {
        "6h", "3h", "2h", "1h",
    };
    if (inputPaths.empty())
    {
        std::cerr << "No input paths supplied.\n";
        return;
    }

    // Hole dimensions: retain the original hR * 10 conversion below.
    const double hX = 0.;
    const double hY = 0.;
    double hZ = -4.;
    const double hR = 3;

    std::vector<double> vecHZ = multiCountHoleRatioRange(0., 110., 10.);

    if (excludeLastPositions >= vecHZ.size())
    {
        std::cerr << "The exclusion removes every scan position.\n";
        return;
    }
    const double maxFitZ = vecHZ[vecHZ.size() - excludeLastPositions - 1];

    TCanvas* canvas = new TCanvas(
        "cHoleRatio", "Hole ratio comparison", 1000, 700);

    TMultiGraph* multiGraph = new TMultiGraph();
    multiGraph->SetTitle(
        "<Stroke Volume> in a <Brain Volume>;"
        "Hole Position [mm];#DeltaC_{2}/#DeltaC_{1}");

    TLegend* legend = new TLegend(0.52, 0.70, 0.89, 0.89);
    legend->SetBorderSize(0);
    legend->SetFillStyle(0);

    TCanvas* sigmaCanvas = new TCanvas(
        "cHoleSigma", "Position resolution comparison", 1000, 700);
    sigmaCanvas->SetGrid();

    TMultiGraph* sigmaMultiGraph = new TMultiGraph();
    sigmaMultiGraph->SetTitle(
        "Position Resolution;Hole Position [mm];#sigma_{z} [mm]");

    TLegend* sigmaLegend = new TLegend(0.52, 0.70, 0.89, 0.89);
    sigmaLegend->SetBorderSize(0);
    sigmaLegend->SetFillStyle(0);

    const std::vector<int> colors = {
        kBlack, kRed + 1, kBlue + 1, kGreen + 2,
        kMagenta + 1, kOrange + 7, kCyan + 2
    };

    std::vector<TF1*> fitFunctions;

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

        const std::string label = pathIndex < labels.size()
            ? labels[pathIndex] : inputPaths[pathIndex];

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
        std::vector<double> yErrors{};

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

            // The original symmetric Poisson approximation requires
            // positive counts. Zero-count points need another interval model.
            if (deltaC1 <= 0. || deltaC2 <= 0.)
            {
                std::cerr << "Skipping z = " << hZ
                          << ": nonpositive deltaC1 or deltaC2.\n";
                continue;
            }

            const double ratio = deltaC2 / deltaC1;

            // Retain the original independent-Poisson approximation.
            const double ratioError =
                ratio * std::sqrt(1.0 / deltaC1 + 1.0 / deltaC2);

            std::cout << "Count Rate [DC2/DC1] = " << ratio
                      << " +/- " << ratioError << std::endl;

            xAxis.push_back(hZ);
            yAxis.push_back(ratio);
            yErrors.push_back(ratioError);
        }

        if (xAxis.empty())
        {
            std::cerr << "No valid ratio points; skipping this path.\n";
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
        gr->SetLineStyle(1 + static_cast<int>(
            (pathIndex / colors.size()) % 4));

        std::size_t nFitPoints = 0;
        for (double z : xAxis)
        {
            if (z <= maxFitZ)
            {
                ++nFitPoints;
            }
        }

        // Retain a separate exponential fit for each dataset.
        if (nFitPoints >= 4)
        {
            TF1* f1 = new TF1(
                Form("f1HoleRatio_%zu", pathIndex),
                "[0]*exp([1]*x)+[2]",
                xAxis.front(), maxFitZ);

            f1->SetParameters(yAxis.front(), -0.01, 0.);
            f1->SetLineColor(color);
            f1->SetLineWidth(2);
            f1->SetLineStyle(2);

            // Fit in range without drawing or attaching a fit to the graph.
            const int fitStatus = gr->Fit(f1, "R0N");

            if (fitStatus == 0)
            {
                fitFunctions.push_back(f1);

                const double fitA = f1->GetParameter(0);
                const double fitB = f1->GetParameter(1);

                std::vector<double> sigmaXAxis;
                std::vector<double> sigmaZ;
                double sumSigmaSquared = 0.;
                bool validResolution = true;

                for (std::size_t i = 0; i < xAxis.size(); ++i)
                {
                    if (xAxis[i] > maxFitZ)
                    {
                        continue;
                    }

                    // sigma_z = sigma_R / |A B exp(B z)|
                    const double slope = std::abs(
                        fitA * fitB * std::exp(fitB * xAxis[i]));

                    if (slope == 0. || !std::isfinite(slope))
                    {
                        std::cerr << "Invalid fit slope for " << label
                                  << " at z = " << xAxis[i]
                                  << "; skipping this resolution curve.\n";
                        validResolution = false;
                        break;
                    }

                    const double sigma = yErrors[i] / slope;
                    if (!std::isfinite(sigma))
                    {
                        std::cerr << "Nonfinite position uncertainty for "
                                  << label
                                  << "; skipping this resolution curve.\n";
                        validResolution = false;
                        break;
                    }

                    sigmaXAxis.push_back(xAxis[i]);
                    sigmaZ.push_back(sigma);
                    sumSigmaSquared += sigma * sigma;
                }

                if (validResolution && !sigmaZ.empty())
                {
                    // Overall sigma = sqrt((1/N) * sum(sigma_z^2))
                    const double totalSigma = std::sqrt(
                        sumSigmaSquared / sigmaZ.size());

                    std::cout << "Dataset: " << label
                              << " (" << inputPath << ")"
                              << "\nOverall position sigma (RMS over "
                              << sigmaZ.size() << " positions, z <= "
                              << maxFitZ << " mm) = "
                              << totalSigma << " mm" << std::endl;

                    TGraph* grSigma = new TGraph(
                        static_cast<int>(sigmaZ.size()),
                        sigmaXAxis.data(), sigmaZ.data());

                    grSigma->SetName(Form("grHoleSigma_%zu", pathIndex));
                    grSigma->SetTitle(label.c_str());
                    grSigma->SetMarkerStyle(gr->GetMarkerStyle());
                    grSigma->SetMarkerSize(gr->GetMarkerSize());
                    grSigma->SetMarkerColor(color);
                    grSigma->SetLineColor(color);
                    grSigma->SetLineWidth(gr->GetLineWidth());
                    grSigma->SetLineStyle(gr->GetLineStyle());

                    sigmaMultiGraph->Add(grSigma, "LP");
                    sigmaLegend->AddEntry(grSigma, label.c_str(), "lp");
                }
            }
            else
            {
                std::cerr << "Fit failed for " << label
                          << " with status " << fitStatus
                          << "; skipping this resolution curve.\n";
                delete f1;
            }
        }
        else
        {
            std::cerr << "Fewer than four valid points in the calibration "
                      << "range; skipping the fit and resolution curve.\n";
        }

        multiGraph->Add(gr, "LP");
        legend->AddEntry(gr, label.c_str(), "lep");

        delete chainScintillators;
    }

    if (!multiGraph->GetListOfGraphs() ||
        multiGraph->GetListOfGraphs()->GetEntries() == 0)
    {
        std::cerr << "No curves to draw.\n";
        delete legend;
        delete multiGraph;
        delete canvas;
        delete sigmaLegend;
        delete sigmaMultiGraph;
        delete sigmaCanvas;
        return;
    }

    canvas->cd();
    multiGraph->Draw("A");

    for (TF1* f1 : fitFunctions)
    {
        //f1->Draw("same");
    }

    legend->Draw();
    canvas->Modified();
    canvas->Update();

    if (sigmaMultiGraph->GetListOfGraphs() &&
        sigmaMultiGraph->GetListOfGraphs()->GetEntries() > 0)
    {
        sigmaCanvas->cd();
        sigmaMultiGraph->Draw("A");
        sigmaLegend->Draw();
        sigmaCanvas->Modified();
        sigmaCanvas->Update();
    }
    else
    {
        std::cerr << "No valid position-resolution curves to draw.\n";
        delete sigmaLegend;
        delete sigmaMultiGraph;
        delete sigmaCanvas;
    }
}
