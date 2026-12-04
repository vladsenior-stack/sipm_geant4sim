#include <TCanvas.h>
#include <TChain.h>
#include <TColor.h>
#include <TFile.h>
#include <TF1.h>
#include <TFitResultPtr.h>
#include <TGraph.h>
#include <TGraphErrors.h>
#include <TLegend.h>
#include <TList.h>
#include <TMultiGraph.h>
#include <TString.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <map>
#include <set>
#include <string>
#include <tuple>
#include <vector>

// ROOT usage:
//   .L MultiCountHoleRatioSimulated.C+
//   std::vector<SimulatedHoleRun> runs = {
//       {1.0, 6.0,  0., "Results/hole_d1_t6_z0/",  "Results/reference_d1_t6_z0/"},
//       {1.0, 6.0, 10., "Results/hole_d1_t6_z10/", "Results/reference_d1_t6_z10/"},
//       // Add the other simulated positions, then other diameters/times.
//   };
//   MultiCountHoleRatioSimulated(runs);
//
// Each row supplies diameter [cm], hole-run time [h], position [mm],
// hole-run directory, no-hole-reference directory, optional reference time [h].
// A reference time of 0 means the same exposure as the hole run.
// Each row must contain independently generated hole/reference simulations.
// Use separate runs and random seeds for different calibration positions.
// Reusing an input directory within a curve is rejected because it correlates
// its points; the original diagonal-error fit is retained.
// Reuse across different curves is allowed, but those curves then share statistics.
//
// DeltaC = (hole time / reference time) * C_reference - C_hole.
// Var(DeltaC) = scale^2 * C_reference + C_hole, retaining the original
// independent-Poisson approximation for the detector counts.
// No pX/pY/pZ branches or coordinate-based hole selections are used.
// The last two supplied positions are excluded from fits/resolution by default.
// Pass excludeLastPositions = 0 to include every position.

struct SimulatedHoleRun
{
    double diameterCm;
    double acquisitionHours;
    double zMM;
    std::string holePath;
    std::string referencePath;
    double referenceHours = 0.;
};

void MultiCountHoleRatioSimulated(
    const std::vector<SimulatedHoleRun>& inputRuns,
    std::size_t excludeLastPositions = 2,
    int modulesPerSide = 16,
    int nThreads = 6)
{
    if (inputRuns.empty() || modulesPerSide <= 0 || nThreads <= 0)
    {
        std::cerr << "Supply runs, a positive modulesPerSide and a positive nThreads.\n";
        return;
    }

    // One calibration/resolution curve for each diameter and acquisition time.
    std::map<std::pair<double, double>, std::vector<SimulatedHoleRun>> scans;
    std::vector<std::pair<double, double>> scanOrder;
    for (SimulatedHoleRun run : inputRuns)
    {
        if (!std::isfinite(run.diameterCm) || run.diameterCm <= 0. ||
            !std::isfinite(run.acquisitionHours) || run.acquisitionHours <= 0. ||
            !std::isfinite(run.zMM) || !std::isfinite(run.referenceHours) ||
            run.referenceHours < 0. || run.holePath.empty() || run.referencePath.empty())
        {
            std::cerr << "Invalid diameter, exposure, position or run path.\n";
            return;
        }
        if (run.referenceHours == 0.) run.referenceHours = run.acquisitionHours;
        if (run.holePath.back() != '/') run.holePath += '/';
        if (run.referencePath.back() != '/') run.referencePath += '/';

        const auto key = std::make_pair(run.diameterCm, run.acquisitionHours);
        if (scans.find(key) == scans.end()) scanOrder.push_back(key);
        scans[key].push_back(run);
    }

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

    // Count the same observable as before: unique (worker file, event, module).
    auto CountRun = [&](const std::string& inputPath, Long64_t& count1,
                        Long64_t& count2) -> bool
    {
        count1 = count2 = 0;
        TChain chainScintillators("Photons");
        for (int t = 0; t < nThreads; ++t)
        {
            const std::string fileName = Form("%soutput0_t%d.root", inputPath.c_str(), t);
            TFile input(fileName.c_str(), "READ");
            if (input.IsZombie() || !input.Get("Photons") ||
                chainScintillators.Add(fileName.c_str()) != 1)
            {
                std::cerr << "Missing or unreadable Photons tree: " << fileName << '\n';
                return false;
            }
        }

        const Long64_t nScintillatorEntries = chainScintillators.GetEntries();
        std::cout << "Path: " << inputPath
                  << "; entries: " << nScintillatorEntries << std::endl;
        if (nScintillatorEntries < 0) return false;
        if (nScintillatorEntries == 0) return true;

        int moduleID = 0, eventID = 0;
        if (chainScintillators.SetBranchAddress("iModule", &moduleID) < 0 ||
            chainScintillators.SetBranchAddress("iEvent", &eventID) < 0)
        {
            std::cerr << "Missing or incompatible branches in " << inputPath << '\n';
            chainScintillators.ResetBranchAddresses();
            return false;
        }

        std::set<std::tuple<std::string, int, int>> counted;
        for (Long64_t i = 0; i < nScintillatorEntries; ++i)
        {
            if (chainScintillators.GetEntry(i) <= 0 || !chainScintillators.GetFile())
            {
                std::cerr << "Cannot read an entry in " << inputPath << '\n';
                chainScintillators.ResetBranchAddresses();
                return false;
            }
            // Preserve the original selection of the first two module banks.
            if (moduleID < 0 || moduleID / modulesPerSide > 1) continue;
            if (!counted.emplace(chainScintillators.GetFile()->GetName(),
                                 eventID, moduleID).second) continue;

            const int sideID = moduleID / modulesPerSide;
            if (sideID == 0) count1++;
            else if (sideID == 1) count2++;
        }
        chainScintillators.ResetBranchAddresses();
        return true;
    };

    for (std::size_t pathIndex = 0; pathIndex < scanOrder.size(); ++pathIndex)
    {
        const auto key = scanOrder[pathIndex];
        std::vector<SimulatedHoleRun> points = scans.at(key);
        const std::string label = Form("d = %g cm, %g h", key.first, key.second);
        std::sort(points.begin(), points.end(),
            [](const SimulatedHoleRun& a, const SimulatedHoleRun& b) { return a.zMM < b.zMM; });

        if (excludeLastPositions >= points.size())
        {
            std::cerr << "The exclusion removes every position for " << label << '\n';
            continue;
        }
        const double maxFitZ = points[points.size() - excludeLastPositions - 1].zMM;

        bool validInputs = true;
        std::set<std::string> usedPaths;
        for (std::size_t i = 0; i < points.size(); ++i)
        {
            if (i > 0 && points[i].zMM == points[i - 1].zMM)
            {
                std::cerr << "Duplicate scan position for " << label << '\n';
                validInputs = false;
                break;
            }
            if (!usedPaths.insert(points[i].holePath).second ||
                !usedPaths.insert(points[i].referencePath).second)
            {
                std::cerr << "A run is reused within " << label
                          << "; supply independent runs for each position.\n";
                validInputs = false;
                break;
            }
        }
        if (!validInputs) continue;

        std::vector<double> xAxis{};
        std::vector<double> yAxis{};
        std::vector<double> yErrors{};

        for (const SimulatedHoleRun& point : points)
        {
            Long64_t referenceCounts1 = 0, referenceCounts2 = 0;
            Long64_t holeCounts1 = 0, holeCounts2 = 0;
            if (!CountRun(point.referencePath, referenceCounts1, referenceCounts2) ||
                !CountRun(point.holePath, holeCounts1, holeCounts2))
            {
                std::cerr << "Skipping z = " << point.zMM << " for " << label << '\n';
                continue;
            }

            const double hZ = point.zMM;
            const double scale = point.acquisitionHours / point.referenceHours;
            const double deltaC1 = scale * referenceCounts1 - holeCounts1;
            const double deltaC2 = scale * referenceCounts2 - holeCounts2;
            const double varianceC1 = scale * scale * referenceCounts1 + holeCounts1;
            const double varianceC2 = scale * scale * referenceCounts2 + holeCounts2;

            std::cout << "z = " << hZ
                      << "; reference C1/C2 = " << referenceCounts1 << '/' << referenceCounts2
                      << "; hole C1/C2 = " << holeCounts1 << '/' << holeCounts2
                      << "; reference scale = " << scale << std::endl;

            if (deltaC1 <= 0. || deltaC2 <= 0.)
            {
                std::cerr << "Skipping z = " << hZ
                          << ": nonpositive deltaC1 or deltaC2.\n";
                continue;
            }

            const double ratio = deltaC2 / deltaC1;
            const double ratioError = ratio * std::sqrt(
                varianceC1 / (deltaC1 * deltaC1) +
                varianceC2 / (deltaC2 * deltaC2));

            std::cout << "Count Rate [DC2/DC1] = " << ratio
                      << " +/- " << ratioError << std::endl;

            xAxis.push_back(hZ);
            yAxis.push_back(ratio);
            yErrors.push_back(ratioError);
        }

        if (xAxis.empty())
        {
            std::cerr << "No valid ratio points for " << label << '\n';
            continue;
        }

        TGraphErrors* gr = new TGraphErrors(
            static_cast<int>(xAxis.size()),
            xAxis.data(), yAxis.data(), nullptr, yErrors.data());

        gr->SetName(Form("grHoleRatio_%zu", pathIndex));
        gr->SetTitle(label.c_str());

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