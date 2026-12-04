#include <TAxis.h>
#include <TCanvas.h>
#include <TChain.h>
#include <TColor.h>
#include <TFile.h>
#include <TF1.h>
#include <TFitResult.h>
#include <TFitResultPtr.h>
#include <TGraph.h>
#include <TGraphErrors.h>
#include <TLegend.h>
#include <TLatex.h>
#include <TList.h>
#include <TMultiGraph.h>
#include <TPad.h>
#include <TString.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <map>
#include <set>
#include <string>
#include <tuple>
#include <vector>

// ROOT usage:
//   .L MultiCountHoleRatioMC.C+
//   MultiCountHoleRatioMC();
// Edit the inputRuns table below to supply your run matrix.
// All positions are included by default. Pass 2 to exclude the last two
// positions from the fit and RMS summary when those positions are invalid.
//
// Each row supplies diameter [cm], hole-run time [h], position [mm],
// hole-run directory, no-hole-reference directory, optional reference time [h].
// A reference time of 0 means the same exposure as the hole run.
// Shared references are accepted, as in your supplied counting implementation.
//
// DeltaC = (hole time / reference time) * C_reference - C_hole.
// Var(DeltaC) = scale^2 * C_reference + C_hole, retaining your Poisson approximation.
// No coordinate-based hole cuts are applied.
//
// Upper panel: missing-count ratio versus hole position.
// Lower panel: sigma_z(z) = sigma_R(z) / |A B exp(B z)| at every valid position.
// Positions outside the calibration range use an extrapolated fitted slope.
// excludeLastPositions still controls the fit range and the RMS summary.
// Counting, normalization and diagonal errors are retained. Shared-reference
// correlations and fitted-parameter uncertainty are not included in sigma_z.
// The exponential fit tries data-derived seeds on both curvature branches.

struct HoleRun
{
    double diameterCm;
    double acquisitionHours;
    double zMM;
    std::string holePath;
    std::string referencePath;
    double referenceHours = 0.;
};

void MultiCountHoleRatioMC(
    std::size_t excludeLastPositions = 0,
    int modulesPerSide = 16,
    int nThreads = 6)
{
    // hole size, hours, hole offset [mm], path_hole, path_reference
    const std::vector<HoleRun>& inputRuns = {
        {3.77, 6,  0, "Results/local_0016", "Results/local_0023"},
        {3.77, 6, 10, "Results/local_0017", "Results/local_0023"},
        {3.77, 6, 20, "Results/local_0018", "Results/local_0023"},
        {3.77, 6, 30, "Results/local_0019", "Results/local_0023"},
        {3.77, 6, 40, "Results/local_0020", "Results/local_0023"},
        {3.77, 6, 50, "Results/local_0021", "Results/local_0023"},
        {3.77, 6, 60, "Results/local_0022", "Results/local_0023"},


    };
    // One calibration/resolution curve for each diameter and acquisition time.
    std::map<std::pair<double, double>, std::vector<HoleRun>> scans;
    std::vector<std::pair<double, double>> scanOrder;
    for (HoleRun run : inputRuns)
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
        "cHoleRatio", "Hole ratio and position resolution", 1100, 1000);

    TPad* ratioPad = new TPad("padHoleRatio", "Hole count ratio", 0., 0.42, 1., 1.);
    ratioPad->SetLeftMargin(0.13);
    ratioPad->SetRightMargin(0.04);
    ratioPad->SetTopMargin(0.08);
    ratioPad->SetBottomMargin(0.02);

    TPad* sigmaPad = new TPad("padHoleSigma", "Position resolution", 0., 0., 1., 0.42);
    sigmaPad->SetLeftMargin(0.13);
    sigmaPad->SetRightMargin(0.04);
    sigmaPad->SetTopMargin(0.04);
    sigmaPad->SetBottomMargin(0.22);
    sigmaPad->SetGrid();

    canvas->cd();
    ratioPad->Draw();
    canvas->cd();
    sigmaPad->Draw();

    TMultiGraph* multiGraph = new TMultiGraph();
    multiGraph->SetTitle(
        "<Stroke Volume> in a <Brain Volume>;"
        "Hole Position [mm];#DeltaC_{2}/#DeltaC_{1}");

    TLegend* legend = new TLegend(0.52, 0.70, 0.89, 0.89);
    legend->SetBorderSize(0);
    legend->SetFillStyle(0);

    TMultiGraph* sigmaMultiGraph = new TMultiGraph();
    sigmaMultiGraph->SetTitle(
        ";Hole Position [mm];Position resolution #sigma_{z} [mm]");

    TLegend* sigmaLegend = new TLegend(0.52, 0.70, 0.89, 0.89);
    sigmaLegend->SetBorderSize(0);
    sigmaLegend->SetFillStyle(0);

    const std::vector<int> colors = {
        kBlack, kRed + 1, kBlue + 1, kGreen + 2,
        kMagenta + 1, kOrange + 7, kCyan + 2
    };

    std::vector<TF1*> fitFunctions;
    double maxPositionSigma = 0.;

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
        std::vector<HoleRun> points = scans.at(key);
        const std::string label = Form("d = %g cm, %g h", key.first, key.second);
        std::sort(points.begin(), points.end(),
            [](const HoleRun& a, const HoleRun& b) { return a.zMM < b.zMM; });

        if (excludeLastPositions >= points.size())
        {
            std::cerr << "The exclusion removes every position for " << label << '\n';
            continue;
        }
        const double maxFitZ = points[points.size() - excludeLastPositions - 1].zMM;

        bool validInputs = true;
        std::set<std::string> usedPaths;
        if (!validInputs) continue;

        std::vector<double> xAxis{};
        std::vector<double> yAxis{};
        std::vector<double> yErrors{};

        for (const HoleRun& point : points)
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

            f1->SetLineColor(color);
            f1->SetLineWidth(2);
            f1->SetLineStyle(2);

            // A free offset can produce either curvature sign. Seed both
            // branches instead of always starting at A > 0 and B < 0.
            const double zFirst = xAxis.front();
            const double zLast = xAxis[nFitPoints - 1];
            const double zSpan = zLast - zFirst;
            const auto fitYEnd = yAxis.begin() + nFitPoints;
            const double minY = *std::min_element(yAxis.begin(), fitYEnd);
            const double maxY = *std::max_element(yAxis.begin(), fitYEnd);
            const double ySpan = std::max(maxY - minY, 1.e-6);
            const double offsetSeeds[] = {0., minY - ySpan, maxY + ySpan};

            TFitResultPtr fitResult(-1);
            int fitStatus = -1;
            double bestChi2 = std::numeric_limits<double>::infinity();

            std::cout << "\nFit range for " << label << ": "
                      << zFirst << " to " << zLast << " mm ("
                      << nFitPoints << " points)\n";

            for (double c0 : offsetSeeds)
            {
                if (zSpan <= 0.) break;
                const double first = yAxis.front() - c0;
                const double last = yAxis[nFitPoints - 1] - c0;
                if (first == 0. || last / first <= 0.) continue;

                double b0 = std::log(last / first) / zSpan;
                if (b0 == 0.) b0 = -1. / zSpan;
                const double a0 = first * std::exp(-b0 * zFirst);
                if (!std::isfinite(a0) || !std::isfinite(b0)) continue;
                f1->SetParameters(a0, b0, c0);
                for (int p = 0; p < 3; ++p) f1->SetParError(p, 0.);

                // S retains diagnostics; N leaves graph ownership unchanged.
                TFitResultPtr attempt = gr->Fit(f1, "RS0NQ");
                fitStatus = attempt;
                std::cout << "  Seed C = " << c0
                          << ": status = " << fitStatus;
                if (attempt.Get())
                {
                    std::cout << ", covariance status = "
                              << attempt->CovMatrixStatus();
                }
                std::cout << '\n';

                const bool finiteParameters =
                    std::isfinite(f1->GetParameter(0)) &&
                    std::isfinite(f1->GetParameter(1)) &&
                    std::isfinite(f1->GetParameter(2));
                if (fitStatus == 0 && attempt.Get() && attempt->IsValid() &&
                    finiteParameters && std::isfinite(attempt->Chi2()) &&
                    attempt->Chi2() < bestChi2)
                {
                    bestChi2 = attempt->Chi2();
                    fitResult = attempt;
                }
            }

            if (fitResult.Get())
            {
                // Later seed attempts may have changed f1. Restore the best fit.
                f1->SetParameters(fitResult->Parameter(0),
                    fitResult->Parameter(1), fitResult->Parameter(2));
                for (int p = 0; p < 3; ++p) f1->SetParError(p, fitResult->ParError(p));
                f1->SetChisquare(fitResult->Chi2());
                f1->SetNDF(fitResult->Ndf());
                fitFunctions.push_back(f1);

                const double fitA = f1->GetParameter(0);
                const double fitB = f1->GetParameter(1);

                std::cout << "Selected fit: A = " << fitA << " +/- "
                          << fitResult->ParError(0)
                          << "; B = " << fitB << " +/- " << fitResult->ParError(1)
                          << "; C = " << f1->GetParameter(2) << " +/- "
                          << fitResult->ParError(2)
                          << "; chi2/NDF = " << fitResult->Chi2() << '/'
                          << fitResult->Ndf()
                          << "; covariance status = "
                          << fitResult->CovMatrixStatus() << '\n';
                if (fitResult->CovMatrixStatus() != 3 ||
                    std::abs(fitB) <= fitResult->ParError(1))
                {
                    std::cerr << "Weakly constrained exponential curvature for "
                              << label << ". The resolution below uses the "
                              << "fitted slope without calibration uncertainty.\n";
                }

                std::vector<double> sigmaXAxis;
                std::vector<double> sigmaZ;
                double sumSigmaSquared = 0.;
                std::size_t nSigmaFitPositions = 0;
                bool validResolution = true;

                for (std::size_t i = 0; i < xAxis.size(); ++i)
                {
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
                    if (xAxis[i] <= maxFitZ)
                    {
                        sumSigmaSquared += sigma * sigma;
                        ++nSigmaFitPositions;
                    }
                }

                if (validResolution && !sigmaZ.empty() && nSigmaFitPositions > 0)
                {
                    // Overall sigma = sqrt((1/N) * sum(sigma_z^2))
                    const double totalSigma = std::sqrt(
                        sumSigmaSquared / nSigmaFitPositions);

                    std::cout << "Dataset: " << label
                              << "\nOverall position sigma (RMS over "
                              << nSigmaFitPositions << " positions, z <= "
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

                    maxPositionSigma = std::max(maxPositionSigma,
                        *std::max_element(sigmaZ.begin(), sigmaZ.end()));
                    sigmaMultiGraph->Add(grSigma, "LP");
                    sigmaLegend->AddEntry(grSigma, label.c_str(), "lp");
                }
            }
            else
            {
                std::cerr << "No converged exponential fit for " << label
                          << "; last attempt status = " << fitStatus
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
        delete sigmaLegend;
        delete sigmaMultiGraph;
        delete canvas;
        return;
    }

    // Give both panels the same hole-position range.
    double plotMinZ = inputRuns.front().zMM;
    double plotMaxZ = plotMinZ;
    for (const HoleRun& run : inputRuns)
    {
        plotMinZ = std::min(plotMinZ, run.zMM);
        plotMaxZ = std::max(plotMaxZ, run.zMM);
    }
    const double zMargin = plotMaxZ > plotMinZ ? 0.04 * (plotMaxZ - plotMinZ) : 1.;
    plotMinZ -= zMargin;
    plotMaxZ += zMargin;

    ratioPad->cd();
    multiGraph->Draw("A");
    multiGraph->GetXaxis()->SetLimits(plotMinZ, plotMaxZ);
    multiGraph->GetXaxis()->SetTitle("");
    multiGraph->GetXaxis()->SetLabelSize(0.);
    multiGraph->GetYaxis()->SetTitleFont(43);
    multiGraph->GetYaxis()->SetTitleSize(20);
    multiGraph->GetYaxis()->SetTitleOffset(1.55);
    multiGraph->GetYaxis()->SetLabelFont(43);
    multiGraph->GetYaxis()->SetLabelSize(18);

    for (TF1* f1 : fitFunctions)
    {
        f1->Draw("same");
    }

    legend->SetTextFont(43);
    legend->SetTextSize(16);
    legend->Draw();

    sigmaPad->cd();
    if (sigmaMultiGraph->GetListOfGraphs() &&
        sigmaMultiGraph->GetListOfGraphs()->GetEntries() > 0)
    {
        sigmaMultiGraph->SetMinimum(0.);
        sigmaMultiGraph->SetMaximum(1.25 * maxPositionSigma);
        sigmaMultiGraph->Draw("A");
        sigmaMultiGraph->GetXaxis()->SetLimits(plotMinZ, plotMaxZ);
        sigmaMultiGraph->GetXaxis()->SetTitleFont(43);
        sigmaMultiGraph->GetXaxis()->SetTitleSize(20);
        sigmaMultiGraph->GetXaxis()->SetTitleOffset(3.2);
        sigmaMultiGraph->GetXaxis()->SetLabelFont(43);
        sigmaMultiGraph->GetXaxis()->SetLabelSize(18);
        sigmaMultiGraph->GetYaxis()->SetTitleFont(43);
        sigmaMultiGraph->GetYaxis()->SetTitleSize(20);
        sigmaMultiGraph->GetYaxis()->SetTitleOffset(1.55);
        sigmaMultiGraph->GetYaxis()->SetLabelFont(43);
        sigmaMultiGraph->GetYaxis()->SetLabelSize(18);
        sigmaMultiGraph->GetYaxis()->SetNdivisions(505);
        sigmaLegend->SetTextFont(43);
        sigmaLegend->SetTextSize(16);
        sigmaLegend->Draw();
    }
    else
    {
        std::cerr << "No valid position-resolution curves to draw.\n";
        delete sigmaLegend;
        delete sigmaMultiGraph;
        sigmaPad->DrawFrame(plotMinZ, 0., plotMaxZ, 1.,
            ";Hole Position [mm];Position resolution #sigma_{z} [mm]");
        TLatex* note = new TLatex(0.16, 0.50, "Position resolution unavailable: no valid fit");
        note->SetNDC();
        note->SetTextFont(43);
        note->SetTextSize(18);
        note->Draw();
    }

    canvas->cd();
    canvas->Modified();
    canvas->Update();

    // Optional export of both panels:
    //canvas->SaveAs("HoleRatioAndPositionResolution.pdf");
}
