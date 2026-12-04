#include <TFile.h>
#include <TString.h>
#include <TSystem.h>
#include <TTree.h>

#include <iostream>
#include <set>
#include <string>
#include <utility>

// ROOT usage:
//   .L CountComptonCameraEvents.C+
//   CountComptonCameraEvents("Results/local_0008/", 6, 4);
// Arguments: input directory, number of thread files, kranosMultiplicity (N).
//
// With M = N*N, scintillator module copy numbers are:
//   Side 1 (+Z): absorber [0, M),     scatterer [2*M, 3*M).
//   Side 2 (-Z): absorber [M, 2*M),   scatterer [3*M, 4*M).
//
// Selection: at least one Compton interaction in a scatterer and at least
// one photoelectric interaction in an absorber on the SAME side, with the
// SAME (input file, iEvent, iTrack). Any scatterer/absorber grid pairing is
// allowed within that side; there is no energy cut or exact-multiplicity cut.
// Each event counts ONCE per side, even if several gamma tracks qualify.
// An event satisfying both sides contributes once to each side's count.
// Both Comptons and PHeffect are needed with the supplied ntuple schema.

namespace CountComptonCameraDetail
{
    struct FileSelection
    {
        using GammaKey = std::pair<int, int>; // (iEvent, iTrack)

        explicit FileSelection(long long modulesPerLayer)
            : modulesPerLayer(modulesPerLayer) {}

        long long modulesPerLayer;
        std::set<GammaKey> scattererGammas[2];
        std::set<int> selectedEvents[2];

        void RecordCompton(int eventID, int trackID, int moduleID)
        {
            if (moduleID < 0) return;
            const long long layer = moduleID / modulesPerLayer;
            if (layer == 2 || layer == 3)
                scattererGammas[layer - 2].insert({eventID, trackID});
        }

        // Call only after all Compton rows for this file have been recorded.
        void RecordPhotoelectric(int eventID, int trackID, int moduleID)
        {
            if (moduleID < 0) return;
            const long long layer = moduleID / modulesPerLayer;
            if ((layer == 0 || layer == 1) &&
                scattererGammas[layer].count({eventID, trackID}) > 0)
            {
                selectedEvents[layer].insert(eventID);
            }
        }
    };
}

void CountComptonCameraEvents(
    std::string inputPath = "Results/local_0008/",
    int nThreads = 6,
    int kranosMultiplicity = 4)
{
    if (nThreads <= 0 || kranosMultiplicity <= 0)
    {
        std::cerr << "nThreads and kranosMultiplicity must be positive.\n";
        return;
    }
    if (!inputPath.empty() && inputPath.back() != '/') inputPath += '/';

    const long long M = 1LL * kranosMultiplicity * kranosMultiplicity;
    Long64_t sideCounts[2] = {0, 0};
    int filesRead = 0;

    for (int t = 0; t < nThreads; ++t)
    {
        const std::string fileName = Form("%soutput0_t%d.root", inputPath.c_str(), t);
        if (gSystem->AccessPathName(fileName.c_str()))
        {
            std::cerr << "Skipping missing file: " << fileName << '\n';
            continue;
        }

        TFile input(fileName.c_str(), "READ");
        if (input.IsZombie())
        {
            std::cerr << "Cannot open " << fileName << "; counts aborted.\n";
            return;
        }

        TTree* comptons = nullptr;
        TTree* photoelectric = nullptr;
        input.GetObject("Comptons", comptons);
        input.GetObject("PHeffect", photoelectric);
        if (!comptons || !photoelectric)
        {
            std::cerr << "Both Comptons and PHeffect trees are required in "
                      << fileName << "; counts aborted.\n";
            return;
        }

        // Reset for each file: IDs from different thread files never match.
        CountComptonCameraDetail::FileSelection selection(M);

        auto readInteractions = [&](TTree& tree, bool isCompton) -> bool
        {
            int eventID = 0, trackID = 0, moduleID = 0;
            const char* branches[] = {"iEvent", "iTrack", "iModule"};
            for (const char* branch : branches)
            {
                if (!tree.GetBranch(branch))
                {
                    std::cerr << "Missing branch " << branch << " in "
                              << fileName << ':' << tree.GetName() << '\n';
                    return false;
                }
            }

            tree.SetBranchStatus("*", false);
            for (const char* branch : branches) tree.SetBranchStatus(branch, true);
            if (tree.SetBranchAddress("iEvent", &eventID) < 0 ||
                tree.SetBranchAddress("iTrack", &trackID) < 0 ||
                tree.SetBranchAddress("iModule", &moduleID) < 0)
            {
                std::cerr << "Incompatible ID branches in " << fileName
                          << ':' << tree.GetName() << '\n';
                tree.ResetBranchAddresses();
                return false;
            }

            const Long64_t entries = tree.GetEntries();
            for (Long64_t i = 0; i < entries; ++i)
            {
                if (tree.GetEntry(i) <= 0)
                {
                    std::cerr << "Cannot read entry " << i << " in "
                              << fileName << ':' << tree.GetName() << '\n';
                    tree.ResetBranchAddresses();
                    return false;
                }
                if (isCompton)
                    selection.RecordCompton(eventID, trackID, moduleID);
                else
                    selection.RecordPhotoelectric(eventID, trackID, moduleID);
            }
            tree.ResetBranchAddresses();
            return true;
        };

        if (!readInteractions(*comptons, true) ||
            !readInteractions(*photoelectric, false))
        {
            std::cerr << "Counts aborted.\n";
            return;
        }

        for (int side = 0; side < 2; ++side)
            sideCounts[side] += static_cast<Long64_t>(selection.selectedEvents[side].size());
        ++filesRead;
    }

    if (filesRead == 0)
    {
        std::cerr << "No input files were read.\n";
        return;
    }

    std::cout << "\nFiles read: " << filesRead << '/' << nThreads
              << "\nSelection: scatterer Compton + absorber photoelectric"
              << " on the same side and gamma track."
              << "\nUnique events on side 1 (+Z): " << sideCounts[0]
              << "\nUnique events on side 2 (-Z): " << sideCounts[1]
              << '\n';
}
