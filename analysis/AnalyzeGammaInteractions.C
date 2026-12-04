// ROOT usage:
//   .L AnalyzeGammaInteractions.C+
//   AnalyzeGammaInteractions("Results/local_0002/");
//
// Reads output0_t0.root ... output0_t5.root by default.
// Current trees use iEvent (event) and iTrack (track). The eventIDBranch
// argument applies to older files whose iEvent stores a track ID.
// Both trees require iModule, PreEnergy and PostEnergy. Track identity is
// (source ROOT file, Geant4 event ID, gamma track ID). Legacy files require a
// separate event-ID branch because track IDs restart in every event.
//
// Categories count gamma TRACKS, not Geant4 events or individual interactions.
// "Only Compton" means present in Comptons and absent from PHeffect.
// Cross-module means at least one Compton module differs from a photo module.
// Multiple Compton interactions on the same gamma track are all accumulated.
// Secondary gamma tracks are classified separately from their ancestors.
//
// E_rec = sum_Compton(PreEnergy - PostEnergy) + sum_photo(PreEnergy).
// This is summed energy transferred from the gamma at the logged interactions.
// It is NOT necessarily actual detector energy deposition: electrons, X-rays,
// escape and other secondary transport can move energy to other places/tracks.
// True calorimetric energy requires separately recording total energy deposit.
// The default factor 1000 converts stored MeV to plotted/output keV.
//
// Output GammaInteractionAnalysis.root contains:
//   TrackSummary: one row per gamma track, including ERecoKeV and module lists
//   hRecoAll, hRecoComptonOnly, hRecoPhotoOnly, hRecoBoth, hRecoCrossModule
//   cGammaTrackEnergy: overlaid energy spectra
//
// Function arguments:
//   inputPath, nThreads, eventIDBranch, energyToKeV, outputName, printPerTrack
// Example with a different real event-ID column and per-track console output:
//   AnalyzeGammaInteractions("Results/local_0002/", 6, "iEventID", 1000.,
//                            "GammaInteractionAnalysis.root", true);

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <map>
#include <memory>
#include <set>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

namespace KranosGammaAnalysis
{
    struct TrackKey
    {
        std::string sourceFile;
        int eventID;
        int trackID;

        bool operator<(const TrackKey& other) const
        {
            return std::tie(sourceFile, eventID, trackID) <
                   std::tie(other.sourceFile, other.eventID, other.trackID);
        }
    };

    enum class Interaction { Compton, Photoelectric };
    enum class Category
    {
        ComptonOnly = 0,
        PhotoOnly = 1,
        BothSameModule = 2,
        BothDifferentModules = 3
    };

    struct TrackData
    {
        std::uint64_t nCompton = 0;
        std::uint64_t nPhoto = 0;
        double comptonEnergy = 0.;
        double photoEnergy = 0.;
        std::set<int> comptonModules;
        std::set<int> photoModules;

        double ReconstructedEnergy() const
        {
            return comptonEnergy + photoEnergy;
        }
    };

    using Tracks = std::map<TrackKey, TrackData>;

    void AddInteraction(Tracks& tracks, const TrackKey& key, Interaction type,
                        int module, double preEnergy, double postEnergy)
    {
        if (key.sourceFile.empty() || key.eventID < 0 || key.trackID <= 0)
        {
            throw std::runtime_error(
                "Invalid track identity: eventID must be nonnegative and "
                "iEvent must contain a positive track ID.");
        }
        if (!std::isfinite(preEnergy) || !std::isfinite(postEnergy) ||
            preEnergy < 0. || postEnergy < 0.)
        {
            throw std::runtime_error("Invalid pre/post photon energy.");
        }

        TrackData& track = tracks[key];
        if (type == Interaction::Compton)
        {
            ++track.nCompton;
            track.comptonEnergy += preEnergy - postEnergy;
            track.comptonModules.insert(module);
        }
        else
        {
            // A normal gamma track terminates at photoelectric absorption.
            // More than one absorption suggests duplicate rows or an ID clash.
            if (track.nPhoto != 0)
            {
                throw std::runtime_error(
                    "Multiple photoelectric rows for " + key.sourceFile +
                    ", eventID=" + std::to_string(key.eventID) +
                    ", trackID=" + std::to_string(key.trackID) +
                    ". Check event-ID recording, duplicate input/rows, and "
                    "whether this is an unbiased gamma-track history.");
            }
            ++track.nPhoto;
            track.photoEnergy += preEnergy;
            track.photoModules.insert(module);
        }
    }

    bool IsCrossModule(const TrackData& track)
    {
        for (int c : track.comptonModules)
        {
            for (int p : track.photoModules)
            {
                if (c != p)
                {
                    return true;
                }
            }
        }
        return false;
    }

    Category Classify(const TrackData& track)
    {
        if (track.nCompton && track.nPhoto)
        {
            return IsCrossModule(track)
                ? Category::BothDifferentModules : Category::BothSameModule;
        }
        if (track.nCompton)
        {
            return Category::ComptonOnly;
        }
        if (track.nPhoto)
        {
            return Category::PhotoOnly;
        }
        throw std::runtime_error("Cannot classify a track without interactions.");
    }

    struct Counts
    {
        std::uint64_t comptonOnly = 0;
        std::uint64_t photoOnly = 0;
        std::uint64_t both = 0;
        std::uint64_t bothDifferentModules = 0;
    };

    Counts CountCategories(const Tracks& tracks)
    {
        Counts counts;
        for (const auto& item : tracks)
        {
            switch (Classify(item.second))
            {
                case Category::ComptonOnly: ++counts.comptonOnly; break;
                case Category::PhotoOnly: ++counts.photoOnly; break;
                case Category::BothSameModule: ++counts.both; break;
                case Category::BothDifferentModules:
                    ++counts.both;
                    ++counts.bothDifferentModules;
                    break;
            }
        }
        return counts;
    }
}

// This guard allows the aggregation code to be tested without ROOT installed.
#ifndef KRANOS_GAMMA_CORE_ONLY

#include <TCanvas.h>
#include <TChain.h>
#include <TColor.h>
#include <TFile.h>
#include <TH1D.h>
#include <TLegend.h>
#include <TString.h>
#include <TSystem.h>
#include <TTree.h>

namespace KranosGammaAnalysis
{
    void CheckSchema(TTree& tree, const std::string& eventIDBranch,
                     const std::string& fileName)
    {
        const bool currentSchema = tree.GetBranch("iTrack") != nullptr;
        if (!currentSchema && eventIDBranch == "iEvent")
            throw std::runtime_error(fileName + ": the legacy schema needs a separate event ID.");
        const std::vector<std::string> required = {
            "iEvent", "iModule", "PreEnergy", "PostEnergy",
            currentSchema ? "iTrack" : eventIDBranch
        };
        for (const auto& name : required)
        {
            if (!tree.GetBranch(name.c_str()))
            {
                std::string message = fileName + ", tree " + tree.GetName() +
                    ": missing branch '" + name + "'.";
                if (!currentSchema && name == eventIDBranch)
                {
                    message += " iEvent already stores trackID; add a separate "
                        "real Geant4 event ID to BOTH ntuples and regenerate "
                        "the data. File + trackID alone merges unrelated tracks.";
                }
                throw std::runtime_error(message);
            }
        }
    }

    void ReadInteractions(TChain& chain, Interaction type,
                          const std::string& eventIDBranch, Tracks& tracks)
    {
        const Long64_t nEntries = chain.GetEntries();
        if (nEntries < 0)
        {
            throw std::runtime_error("Cannot read the entry count for " + std::string(chain.GetName()));
        }
        if (nEntries == 0)
        {
            return;
        }
        if (chain.LoadTree(0) < 0)
        {
            throw std::runtime_error("Cannot load tree " + std::string(chain.GetName()));
        }

        Int_t trackID = 0, eventID = 0, moduleID = 0;
        Double_t preEnergy = 0., postEnergy = 0.;

        const bool currentSchema = chain.GetBranch("iTrack") != nullptr;
        const std::string trackBranch = currentSchema ? "iTrack" : "iEvent";
        const std::string eventBranch = currentSchema ? "iEvent" : eventIDBranch;
        chain.SetBranchStatus("*", 0);
        for (const std::string& name : std::vector<std::string>{
                 trackBranch, "iModule", "PreEnergy", "PostEnergy", eventBranch})
        {
            chain.SetBranchStatus(name.c_str(), 1);
        }

        if (chain.SetBranchAddress(trackBranch.c_str(), &trackID) < 0 ||
            chain.SetBranchAddress(eventBranch.c_str(), &eventID) < 0 ||
            chain.SetBranchAddress("iModule", &moduleID) < 0 ||
            chain.SetBranchAddress("PreEnergy", &preEnergy) < 0 ||
            chain.SetBranchAddress("PostEnergy", &postEnergy) < 0)
        {
            throw std::runtime_error(
                "Incompatible branch types in " + std::string(chain.GetName()) +
                ". IDs must be Int_t and energies Double_t.");
        }

        for (Long64_t i = 0; i < nEntries; ++i)
        {
            if (chain.GetEntry(i) <= 0 || !chain.GetFile())
            {
                throw std::runtime_error("Failed to read an interaction row.");
            }

            // Use the actual file name, rather than assuming matching chain
            // tree numbers when one ntuple has empty trees in some files.
            const TrackKey key = {
                chain.GetFile()->GetName(), eventID, trackID
            };
            AddInteraction(tracks, key, type, moduleID, preEnergy, postEnergy);
        }
        chain.ResetBranchAddresses();
    }
}

void AnalyzeGammaInteractions(
    const std::string& inputPath = "Results/local_0002/",
    int nThreads = 6,
    const std::string& eventIDBranch = "eventID",
    double energyToKeV = 1000.,
    const std::string& outputName = "GammaInteractionAnalysis.root",
    bool printPerTrack = false)
{
    using namespace KranosGammaAnalysis;

    try
    {
        if (nThreads <= 0 || !std::isfinite(energyToKeV) || energyToKeV <= 0.)
        {
            throw std::runtime_error("nThreads and energyToKeV must be positive.");
        }
        if (eventIDBranch.empty())
            throw std::runtime_error("The legacy eventID branch name cannot be empty.");

        std::string path = inputPath;
        if (!path.empty() && path.back() != '/') path += '/';

        TChain comptons("Comptons");
        TChain photoelectric("PHeffect");
        int nFiles = 0;
        bool currentSchema = false;

        for (int t = 0; t < nThreads; ++t)
        {
            const std::string fileName = Form("%soutput0_t%d.root", path.c_str(), t);
            if (gSystem->AccessPathName(fileName.c_str()))
            {
                std::cerr << "Skipping missing file: " << fileName << '\n';
                continue;
            }

            std::unique_ptr<TFile> input(TFile::Open(fileName.c_str(), "READ"));
            if (!input || input->IsZombie())
            {
                throw std::runtime_error("Cannot open " + fileName);
            }

            TTree* c = dynamic_cast<TTree*>(input->Get("Comptons"));
            TTree* p = dynamic_cast<TTree*>(input->Get("PHeffect"));
            if (!c || !p)
            {
                throw std::runtime_error(
                    fileName + ": both Comptons and PHeffect trees are required "
                    "(an empty tree is fine).");
            }
            const bool comptonHasTrack = c->GetBranch("iTrack") != nullptr;
            const bool photoHasTrack = p->GetBranch("iTrack") != nullptr;
            if (comptonHasTrack != photoHasTrack || (nFiles > 0 && comptonHasTrack != currentSchema))
                throw std::runtime_error(fileName + ": all files must use the same event/track schema.");
            currentSchema = comptonHasTrack;
            CheckSchema(*c, eventIDBranch, fileName);
            CheckSchema(*p, eventIDBranch, fileName);
            if (comptons.Add(fileName.c_str()) != 1 ||
                photoelectric.Add(fileName.c_str()) != 1)
            {
                throw std::runtime_error("Cannot chain " + fileName);
            }
            ++nFiles;
        }

        if (nFiles == 0)
        {
            throw std::runtime_error("No input files were loaded.");
        }

        std::cout << "Loaded thread files: " << nFiles
                  << "\nCompton interaction rows: " << comptons.GetEntries()
                  << "\nPhotoelectric interaction rows: " << photoelectric.GetEntries()
                  << std::endl;

        Tracks tracks;
        ReadInteractions(comptons, Interaction::Compton, eventIDBranch, tracks);
        ReadInteractions(photoelectric, Interaction::Photoelectric, eventIDBranch, tracks);
        if (tracks.empty())
        {
            throw std::runtime_error("No gamma tracks with recorded interactions.");
        }

        const Counts counts = CountCategories(tracks);
        std::cout << "\nGamma-track classification\n"
                  << "Only Compton: " << counts.comptonOnly << '\n'
                  << "Only photoelectric: " << counts.photoOnly << '\n'
                  << "Compton and photoelectric: " << counts.both << '\n'
                  << "Compton and photoelectric in different modules: "
                  << counts.bothDifferentModules << " (subset of both)\n"
                  << "Distinct gamma tracks with recorded C/P: " << tracks.size()
                  << std::endl;

        double minEnergy = 0., maxEnergy = 0.;
        for (const auto& item : tracks)
        {
            const double energy = energyToKeV * item.second.ReconstructedEnergy();
            minEnergy = std::min(minEnergy, energy);
            maxEnergy = std::max(maxEnergy, energy);
        }
        const double energyMin = minEnergy < 0. ? 1.05 * minEnergy : 0.;
        const double energyMax = maxEnergy > 0. ? 1.05 * maxEnergy : 1.;

        TFile output(outputName.c_str(), "RECREATE");
        if (output.IsZombie())
        {
            throw std::runtime_error("Cannot create " + outputName);
        }

        auto makeHistogram = [&](const char* name, const char* title, int color)
        {
            TH1D* h = new TH1D(name, title, 400, energyMin, energyMax);
            h->SetDirectory(nullptr);
            h->SetStats(false);
            h->SetLineWidth(2);
            h->SetLineColor(color);
            return h;
        };

        TH1D* hAll = makeHistogram("hRecoAll",
            "Summed Gamma Energy Transfer per Track;E_{rec} [keV];Gamma tracks / bin", kBlack);
        TH1D* hCompton = makeHistogram("hRecoComptonOnly", "Only Compton", kBlue + 1);
        TH1D* hPhoto = makeHistogram("hRecoPhotoOnly", "Only photoelectric", kRed + 1);
        TH1D* hBoth = makeHistogram("hRecoBoth", "Compton and photoelectric", kGreen + 2);
        TH1D* hCross = makeHistogram("hRecoCrossModule", "Both, different modules", kMagenta + 1);
        hCross->SetLineStyle(2);

        TTree* summary = new TTree("TrackSummary", "One row per unique gamma track");
        std::string sourceFile;
        Int_t eventID = 0, trackID = 0, category = 0;
        Long64_t nCompton = 0, nPhoto = 0;
        Bool_t crossModule = false;
        Double_t eComptonKeV = 0., ePhotoKeV = 0., eRecoKeV = 0.;
        std::vector<int> comptonModules, photoModules;

        summary->Branch("sourceFile", &sourceFile);
        summary->Branch("eventID", &eventID, "eventID/I");
        summary->Branch("trackID", &trackID, "trackID/I");
        summary->Branch("category", &category, "category/I");
        summary->Branch("nCompton", &nCompton, "nCompton/L");
        summary->Branch("nPhoto", &nPhoto, "nPhoto/L");
        summary->Branch("crossModule", &crossModule, "crossModule/O");
        summary->Branch("EComptonKeV", &eComptonKeV, "EComptonKeV/D");
        summary->Branch("EPhotoKeV", &ePhotoKeV, "EPhotoKeV/D");
        summary->Branch("ERecoKeV", &eRecoKeV, "ERecoKeV/D");
        summary->Branch("comptonModules", &comptonModules);
        summary->Branch("photoModules", &photoModules);

        for (const auto& item : tracks)
        {
            const TrackData& track = item.second;
            sourceFile = item.first.sourceFile;
            eventID = item.first.eventID;
            trackID = item.first.trackID;
            const Category group = Classify(track);
            category = static_cast<Int_t>(group);
            nCompton = static_cast<Long64_t>(track.nCompton);
            nPhoto = static_cast<Long64_t>(track.nPhoto);
            crossModule = IsCrossModule(track);
            eComptonKeV = energyToKeV * track.comptonEnergy;
            ePhotoKeV = energyToKeV * track.photoEnergy;
            eRecoKeV = eComptonKeV + ePhotoKeV;
            comptonModules.assign(track.comptonModules.begin(), track.comptonModules.end());
            photoModules.assign(track.photoModules.begin(), track.photoModules.end());
            summary->Fill();

            hAll->Fill(eRecoKeV);
            if (group == Category::ComptonOnly) hCompton->Fill(eRecoKeV);
            else if (group == Category::PhotoOnly) hPhoto->Fill(eRecoKeV);
            else hBoth->Fill(eRecoKeV);
            if (crossModule) hCross->Fill(eRecoKeV);

            if (printPerTrack)
            {
                std::cout << sourceFile << " event=" << eventID
                          << " track=" << trackID
                          << " nCompton=" << nCompton << " nPhoto=" << nPhoto
                          << " crossModule=" << crossModule
                          << " Erec=" << eRecoKeV << " keV\n";
            }
        }

        std::cout << "Category codes: 0=Compton only, 1=photo only, "
                  << "2=both/same module, 3=both/different modules.\n";

        TCanvas* canvas = new TCanvas(
            "cGammaTrackEnergy", "Gamma-track energy reconstruction", 1100, 750);
        canvas->SetGrid();
        hAll->SetMaximum(1.25 * hAll->GetMaximum());
        hAll->Draw("HIST");
        hCompton->Draw("HIST SAME");
        hPhoto->Draw("HIST SAME");
        hBoth->Draw("HIST SAME");
        hCross->Draw("HIST SAME");

        TLegend* legend = new TLegend(0.54, 0.65, 0.89, 0.89);
        legend->SetBorderSize(0);
        legend->SetFillStyle(0);
        legend->AddEntry(hAll, "All gamma tracks", "l");
        legend->AddEntry(hCompton, "Only Compton", "l");
        legend->AddEntry(hPhoto, "Only photoelectric", "l");
        legend->AddEntry(hBoth, "Compton + photoelectric", "l");
        legend->AddEntry(hCross, "Both, different modules (subset)", "l");
        legend->Draw();
        canvas->Modified();
        canvas->Update();

        output.cd();
        summary->Write();
        for (TH1D* h : std::vector<TH1D*>{hAll, hCompton, hPhoto, hBoth, hCross})
        {
            h->Write();
        }
        canvas->Write();
        output.Close();
        std::cout << "Saved track summary and spectra to " << outputName
                  << "\nEnergy unit: keV; native-energy conversion factor = "
                  << energyToKeV << std::endl;
    }
    catch (const std::exception& error)
    {
        std::cerr << "AnalyzeGammaInteractions aborted: " << error.what() << std::endl;
    }
}

#endif
