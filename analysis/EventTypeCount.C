#include <TAxis.h>
#include <TCanvas.h>
#include <TChain.h>
#include <TColor.h>
#include <TDirectory.h>
#include <TFile.h>
#include <TGraph.h>
#include <TH1D.h>
#include <TString.h>
#include <TSystem.h>
#include <TTree.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <map>
#include <set>
#include <string>
#include <tuple>
#include <vector>

// .L EventTypeCount.C+
// EventTypeCount({"Results/local_0008/", "Results/local_0009/", "Results/local_0010/"},
//                {1., 2., 3.}); // Replace with the actual acquisition times [h].
// Pair inputPaths[i] with acquisitionTimes[i].
// Five canvases show absolute gamma-track counts versus acquisition time.
// Per-run energy histograms and TrackSummary trees are saved in run_i/.
// To use another time unit, set the last argument, for example "min".

void EventTypeCount(
    const std::vector<std::string>& inputPaths,
    const std::vector<double>& acquisitionTimes,
    int nThreads = 6,
    double energyToKeV = 1000.,
    const std::string& outputName = "GammaInteractionAnalysis.root",
    const std::string& timeUnit = "h")
{
    if (inputPaths.empty() || inputPaths.size() != acquisitionTimes.size())
    {
        std::cerr << "Supply one acquisition time per input path.\n";
        return;
    }
    if (nThreads <= 0 || !std::isfinite(energyToKeV) || energyToKeV <= 0.)
    {
        std::cerr << "nThreads and energyToKeV must be positive.\n";
        return;
    }
    for (double time : acquisitionTimes)
    {
        if (!std::isfinite(time) || time < 0.)
        {
            std::cerr << "Acquisition times must be finite and nonnegative.\n";
            return;
        }
    }

    TFile output(outputName.c_str(), "RECREATE");
    if (output.IsZombie())
    {
        std::cerr << "Cannot create " << outputName << '\n';
        return;
    }

    std::vector<double> plottedTimes;
    std::vector<double> counts[5];
    const int colors[] = {kBlack, kBlue + 1, kRed + 1, kGreen + 2, kMagenta + 1};

    for (std::size_t pathIndex = 0; pathIndex < inputPaths.size(); ++pathIndex)
    {
        std::string inputPath = inputPaths[pathIndex];
        if (inputPath.empty())
        {
            std::cerr << "Skipping empty input path at index " << pathIndex << '\n';
            continue;
        }
        if (inputPath.back() != '/') inputPath += '/';

        std::cout << "\nPath: " << inputPath
                  << "\nAcquisition time: " << acquisitionTimes[pathIndex]
                  << ' ' << timeUnit << '\n';

        TChain comptons("Comptons");
        TChain photoelectric("PHeffect");
        int nFiles = 0;

        for (int t = 0; t < nThreads; ++t)
        {
            const std::string fileName = Form("%soutput0_t%d.root", inputPath.c_str(), t);
            if (gSystem->AccessPathName(fileName.c_str()))
            {
                std::cerr << "Skipping missing file: " << fileName << '\n';
                continue;
            }

            TFile input(fileName.c_str(), "READ");
            if (input.IsZombie() || !input.Get("Comptons") || !input.Get("PHeffect"))
            {
                std::cerr << "Cannot read both interaction trees in " << fileName << '\n';
                return;
            }
            comptons.Add(fileName.c_str());
            photoelectric.Add(fileName.c_str());
            nFiles++;
        }

        if (nFiles == 0)
        {
            std::cerr << "No input files; skipping run.\n";
            continue;
        }

        struct TrackData
        {
            Long64_t nCompton = 0, nPhoto = 0;
            double energy = 0.;
            std::set<int> comptonModules, photoModules;
        };

        // Each key identifies one gamma: (thread file, event ID, track ID).
        std::map<std::tuple<std::string, int, int>, TrackData> tracks;
        TChain* chains[] = {&comptons, &photoelectric};

        for (int tree = 0; tree < 2; ++tree)
        {
            TChain* chain = chains[tree];
            const Long64_t entries = chain->GetEntries();
            std::cout << chain->GetName() << " entries: " << entries << '\n';
            if (entries == 0) continue;

            int eventID = 0, trackID = 0, moduleID = 0;
            double preEnergy = 0., postEnergy = 0.;

            if (chain->SetBranchAddress("iEvent", &eventID) < 0 ||
                chain->SetBranchAddress("iTrack", &trackID) < 0 ||
                chain->SetBranchAddress("iModule", &moduleID) < 0 ||
                chain->SetBranchAddress("PreEnergy", &preEnergy) < 0 ||
                chain->SetBranchAddress("PostEnergy", &postEnergy) < 0)
            {
                std::cerr << "Missing or incompatible branches in " << chain->GetName() << '\n';
                chain->ResetBranchAddresses();
                return;
            }

            for (Long64_t i = 0; i < entries; ++i)
            {
                if (chain->GetEntry(i) <= 0 || !chain->GetFile())
                {
                    std::cerr << "Cannot read entry " << i << " in " << chain->GetName() << '\n';
                    chain->ResetBranchAddresses();
                    return;
                }

                auto key = std::make_tuple(
                    std::string(chain->GetFile()->GetName()), eventID, trackID);
                auto& track = tracks[key];

                if (tree == 0)
                {
                    track.nCompton++;
                    track.comptonModules.insert(moduleID);
                    track.energy += preEnergy - postEnergy;
                }
                else
                {
                    track.nPhoto++;
                    track.photoModules.insert(moduleID);
                    track.energy += preEnergy;
                }
            }
            chain->ResetBranchAddresses();
        }

        double minEnergy = 0., maxEnergy = 0.;
        for (const auto& item : tracks)
        {
            minEnergy = std::min(minEnergy, energyToKeV * item.second.energy);
            maxEnergy = std::max(maxEnergy, energyToKeV * item.second.energy);
        }
        const double energyMin = 1.05 * minEnergy;
        const double energyMax = maxEnergy > 0. ? 1.05 * maxEnergy : 1.;

        TDirectory* runDirectory = output.mkdir(Form("run_%zu", pathIndex));
        if (!runDirectory)
        {
            std::cerr << "Cannot create output directory for run " << pathIndex << '\n';
            return;
        }
        runDirectory->cd();

        const char* names[] = {
            "hRecoAll", "hRecoComptonOnly", "hRecoPhotoOnly", "hRecoBoth", "hRecoCrossModule"
        };
        TH1D* histograms[5];

        for (int h = 0; h < 5; ++h)
        {
            histograms[h] = new TH1D(names[h],
                "Reconstructed Gamma Energy;E_{rec} [keV];Gamma tracks / bin",
                400, energyMin, energyMax);
            histograms[h]->SetDirectory(nullptr);
            histograms[h]->SetStats(false);
            histograms[h]->SetLineWidth(2);
            histograms[h]->SetLineColor(colors[h]);
        }
        histograms[4]->SetLineStyle(2);

        std::string sourceFile;
        int eventID = 0, trackID = 0;
        Long64_t nCompton = 0, nPhoto = 0;
        bool differentModules = false;
        double energyKeV = 0.;

        TTree* summary = new TTree("TrackSummary", "One row per gamma track");
        summary->Branch("sourceFile", &sourceFile);
        summary->Branch("eventID", &eventID, "eventID/I");
        summary->Branch("trackID", &trackID, "trackID/I");
        summary->Branch("nCompton", &nCompton, "nCompton/L");
        summary->Branch("nPhoto", &nPhoto, "nPhoto/L");
        summary->Branch("crossModule", &differentModules, "crossModule/O");
        summary->Branch("ERecoKeV", &energyKeV, "ERecoKeV/D");

        Long64_t onlyCompton = 0, onlyPhoto = 0, both = 0, crossModule = 0;

        for (const auto& item : tracks)
        {
            const auto& track = item.second;
            std::tie(sourceFile, eventID, trackID) = item.first;
            nCompton = track.nCompton;
            nPhoto = track.nPhoto;
            energyKeV = energyToKeV * track.energy;
            differentModules = false;

            for (int c : track.comptonModules)
            {
                for (int p : track.photoModules)
                {
                    if (c != p) differentModules = true;
                }
            }

            histograms[0]->Fill(energyKeV);
            if (nCompton > 0 && nPhoto == 0)
            {
                onlyCompton++;
                histograms[1]->Fill(energyKeV);
            }
            else if (nCompton == 0 && nPhoto > 0)
            {
                onlyPhoto++;
                histograms[2]->Fill(energyKeV);
            }
            else
            {
                both++;
                histograms[3]->Fill(energyKeV);
            }
            if (differentModules)
            {
                crossModule++;
                histograms[4]->Fill(energyKeV);
            }
            summary->Fill();
        }

        std::cout << "\nOnly Compton: " << onlyCompton
                  << "\nOnly photoelectric: " << onlyPhoto
                  << "\nCompton and photoelectric: " << both
                  << "\nBoth in different modules: " << crossModule << " (subset of both)"
                  << "\nTotal gamma tracks: " << tracks.size() << '\n';

        plottedTimes.push_back(acquisitionTimes[pathIndex]);
        const Long64_t runCounts[] = {
            static_cast<Long64_t>(tracks.size()), onlyCompton, onlyPhoto, both, crossModule
        };
        for (int h = 0; h < 5; ++h) counts[h].push_back(static_cast<double>(runCounts[h]));

        runDirectory->cd();
        summary->Write();
        delete summary;
        for (TH1D* histogram : histograms)
        {
            histogram->Write();
            delete histogram;
        }
    }

    if (plottedTimes.empty())
    {
        std::cerr << "No valid runs to plot.\n";
        return;
    }

    const char* graphNames[] = {
        "grAllTracksVsTime", "grOnlyComptonVsTime", "grOnlyPhotoVsTime",
        "grComptonPhotoVsTime", "grDifferentModulesVsTime"
    };
    const char* canvasNames[] = {
        "cAllTracksVsTime", "cOnlyComptonVsTime", "cOnlyPhotoVsTime",
        "cComptonPhotoVsTime", "cDifferentModulesVsTime"
    };
    const char* titles[] = {
        "All gamma tracks", "Only Compton", "Only photoelectric",
        "Compton + photoelectric", "Both in different modules (subset of both)"
    };
    const double maxTime = *std::max_element(plottedTimes.begin(), plottedTimes.end());

    output.cd();
    for (int h = 0; h < 5; ++h)
    {
        TCanvas* canvas = new TCanvas(canvasNames[h], titles[h], 1000, 700);
        canvas->SetGrid();

        TGraph* graph = new TGraph(static_cast<int>(plottedTimes.size()),
            plottedTimes.data(), counts[h].data());
        graph->SetName(graphNames[h]);
        graph->SetTitle(Form("%s;Acquisition time [%s];Number of gamma tracks", titles[h], timeUnit.c_str()));
        graph->SetMarkerStyle(20);
        graph->SetMarkerSize(1.4);
        graph->SetMarkerColor(colors[h]);
        graph->SetLineColor(colors[h]);
        graph->SetLineWidth(2);
        graph->Sort();
        graph->SetMinimum(0.);
        const double maxCount = *std::max_element(counts[h].begin(), counts[h].end());
        graph->SetMaximum(maxCount > 0. ? 1.1 * maxCount : 1.);
        graph->Draw("APL");
        graph->GetXaxis()->SetLimits(0., maxTime > 0. ? 1.05 * maxTime : 1.);

        canvas->Modified();
        canvas->Update();
        graph->Write();
        canvas->Write();
    }

    output.Close();
    std::cout << "Saved: " << outputName << '\n';
}
