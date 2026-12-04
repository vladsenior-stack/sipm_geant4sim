#include <TAxis.h>
#include <TCanvas.h>
#include <TColor.h>
#include <TDirectory.h>
#include <TFile.h>
#include <TGraph.h>
#include <TH1D.h>
#include <TLegend.h>
#include <TMultiGraph.h>
#include <TString.h>
#include <TSystem.h>
#include <TTree.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <map>
#include <memory>
#include <set>
#include <string>
#include <utility>
#include <vector>

// Run from the directory containing Results/.
//   .L MultiGeometryFullEnergyEventTypeCount.C+
//   MultiGeometryFullEnergyEventTypeCount();
// For a 1.480 MeV beam:
//   FullEnergyEventCountOptions options;
//   options.gammaEnergyKeV = 1480.;
//   MultiGeometryFullEnergyEventTypeCount(options);
// Each row of runMatrix is one geometry. Columns follow acquisitionTimes.

enum class FullEnergyCrossModuleMode { AnyCrystalPair, ScattererAbsorber };

struct FullEnergyEventCountOptions
{
    double gammaEnergyKeV = 1460.822; // K-40 gamma line
    double energyHalfWidthKeV = 1.;
    int kranosMultiplicity = 4;
    // Optional mode per row. By default, runs 42-53 use ScattererAbsorber.
    std::vector<FullEnergyCrossModuleMode> crossModuleByGeometry;
};

namespace
{
enum MetricIndex { AllEvents, OnlyCompton, OnlyPhoto, Both, CrossModule, MetricCount };

struct Metric
{
    const char* name;
    const char* title;
    const char* histogramName;
    int histogramColor;
};

const std::array<Metric, MetricCount> metrics = {{
    {"AllTracks",        "All full-energy events",                "hRecoAll",         kBlack},
    {"OnlyCompton",      "Only Compton",                           "hRecoComptonOnly", kBlue + 1},
    {"OnlyPhoto",        "Only photoelectric",                     "hRecoPhotoOnly",   kRed + 1},
    {"ComptonPhoto",     "Compton + photoelectric",                 "hRecoBoth",        kGreen + 2},
    {"DifferentModules", "Both in different modules (subset of both)", "hRecoCrossModule", kMagenta + 1}
}};

struct TrackData
{
    std::set<int> comptonModules, photoModules;
};

struct EventData
{
    Long64_t nCompton = 0, nPhoto = 0;
    double energy = 0.;
    std::map<int, TrackData> tracks;
};

using Events = std::map<std::pair<std::string, int>, EventData>;
using Counts = std::array<Long64_t, MetricCount>;

struct GeometrySeries
{
    std::string label;
    std::vector<double> times;
    std::array<std::vector<double>, MetricCount> counts;
};

bool ReadInteractions(TTree& tree, const std::string& fileName, bool isCompton, Events& events)
{
    const Long64_t entries = tree.GetEntries();
    if (entries == 0) return true;

    int eventID = 0, trackID = 0, moduleID = 0;
    double preEnergy = 0., postEnergy = 0.;
    if (tree.SetBranchAddress("iEvent", &eventID) < 0 ||
        tree.SetBranchAddress("iTrack", &trackID) < 0 ||
        tree.SetBranchAddress("iModule", &moduleID) < 0 ||
        tree.SetBranchAddress("PreEnergy", &preEnergy) < 0 ||
        tree.SetBranchAddress("PostEnergy", &postEnergy) < 0)
    {
        std::cerr << fileName << ": missing or incompatible branches in " << tree.GetName() << '\n';
        tree.ResetBranchAddresses();
        return false;
    }

    for (Long64_t i = 0; i < entries; ++i)
    {
        if (tree.GetEntry(i) <= 0)
        {
            std::cerr << fileName << ": cannot read entry " << i << " in " << tree.GetName() << '\n';
            tree.ResetBranchAddresses();
            return false;
        }

        // Event IDs can repeat in different thread files. Keep track IDs for pairing hits.
        auto& event = events[{fileName, eventID}];
        auto& track = event.tracks[trackID];
        // These ntuples record gamma energy loss at each interaction.
        event.energy += preEnergy - postEnergy;
        if (isCompton)
        {
            ++event.nCompton;
            track.comptonModules.insert(moduleID);
        }
        else
        {
            ++event.nPhoto;
            track.photoModules.insert(moduleID);
        }
    }
    tree.ResetBranchAddresses();
    return true;
}

int ReadRun(const std::string& runPath, int nThreads, Events& events)
{
    int nFiles = 0;
    for (int thread = 0; thread < nThreads; ++thread)
    {
        const std::string fileName = Form("%soutput0_t%d.root", runPath.c_str(), thread);
        if (gSystem->AccessPathName(fileName.c_str()))
        {
            std::cerr << "Skipping missing file: " << fileName << '\n';
            continue;
        }

        TFile input(fileName.c_str(), "READ");
        TTree* comptons = nullptr;
        TTree* photoelectric = nullptr;
        if (!input.IsZombie())
        {
            input.GetObject("Comptons", comptons);
            input.GetObject("PHeffect", photoelectric);
        }
        if (!comptons || !photoelectric)
        {
            std::cerr << "Cannot read both interaction trees in " << fileName << '\n';
            return -1;
        }
        if (!ReadInteractions(*comptons, fileName, true, events) ||
            !ReadInteractions(*photoelectric, fileName, false, events))
        {
            return -1;
        }
        ++nFiles;
    }
    return nFiles;
}

bool HasCrossModulePair(const EventData& event, FullEnergyCrossModuleMode mode,
                        long long modulesPerLayer)
{
    for (const auto& item : event.tracks)
    {
        const auto& track = item.second;
        if (track.comptonModules.empty() || track.photoModules.empty()) continue;

        if (mode == FullEnergyCrossModuleMode::AnyCrystalPair)
        {
            if (track.comptonModules.size() > 1 || track.photoModules.size() > 1 ||
                *track.comptonModules.begin() != *track.photoModules.begin()) return true;
            continue;
        }

        // Copy-number blocks are absorber +z, absorber -z, scatterer +z, scatterer -z.
        std::array<bool, 2> scatteredOnSide{};
        for (int module : track.comptonModules)
        {
            if (module < 0) continue;
            const auto layer = module / modulesPerLayer;
            if (layer == 2 || layer == 3) scatteredOnSide[layer - 2] = true;
        }
        for (int module : track.photoModules)
        {
            if (module < 0) continue;
            const auto layer = module / modulesPerLayer;
            if (layer < 2 && scatteredOnSide[layer]) return true;
        }
    }
    return false;
}

Counts WriteRun(TDirectory& directory, const Events& events, double energyToKeV,
                const FullEnergyEventCountOptions& options, FullEnergyCrossModuleMode mode)
{
    TDirectory::TContext context(&directory);
    const double energyMin = options.gammaEnergyKeV - options.energyHalfWidthKeV;
    const double energyMax = options.gammaEnergyKeV + options.energyHalfWidthKeV;
    const auto modulesPerLayer = 1LL * options.kranosMultiplicity * options.kranosMultiplicity;
    std::array<std::unique_ptr<TH1D>, MetricCount> histograms;
    for (std::size_t metric = 0; metric < metrics.size(); ++metric)
    {
        histograms[metric].reset(new TH1D(metrics[metric].histogramName,
            "Reconstructed Gamma Energy;E_{rec} [keV];Full-energy events / bin",
            400, 0., 1.05 * energyMax));
        histograms[metric]->SetDirectory(nullptr);
        histograms[metric]->SetStats(false);
        histograms[metric]->SetLineWidth(2);
        histograms[metric]->SetLineColor(metrics[metric].histogramColor);
    }
    histograms[CrossModule]->SetLineStyle(2);

    std::string sourceFile;
    int eventID = 0, trackID = 0;
    Long64_t nCompton = 0, nPhoto = 0;
    bool crossModule = false;
    double energyKeV = 0.;
    TTree summary("TrackSummary", "One row per full-energy event");
    summary.Branch("sourceFile", &sourceFile);
    summary.Branch("eventID", &eventID, "eventID/I");
    summary.Branch("trackID", &trackID, "trackID/I");
    summary.Branch("nCompton", &nCompton, "nCompton/L");
    summary.Branch("nPhoto", &nPhoto, "nPhoto/L");
    summary.Branch("crossModule", &crossModule, "crossModule/O");
    summary.Branch("ERecoKeV", &energyKeV, "ERecoKeV/D");

    Counts counts{};
    for (const auto& item : events)
    {
        const auto& event = item.second;
        energyKeV = energyToKeV * event.energy;
        if (!std::isfinite(energyKeV) || energyKeV < energyMin || energyKeV > energyMax) continue;

        sourceFile = item.first.first;
        eventID = item.first.second;
        // Keep the trackID branch. A multi-track event has no single track ID.
        trackID = event.tracks.size() == 1 ? event.tracks.begin()->first : -1;
        nCompton = event.nCompton;
        nPhoto = event.nPhoto;
        crossModule = HasCrossModulePair(event, mode, modulesPerLayer);
        const auto category = nPhoto == 0 ? OnlyCompton : (nCompton == 0 ? OnlyPhoto : Both);

        ++counts[AllEvents];
        ++counts[category];
        histograms[AllEvents]->Fill(energyKeV);
        histograms[category]->Fill(energyKeV);
        if (crossModule)
        {
            ++counts[CrossModule];
            histograms[CrossModule]->Fill(energyKeV);
        }
        summary.Fill();
    }

    summary.Write("", TObject::kOverwrite);
    for (const auto& histogram : histograms) histogram->Write("", TObject::kOverwrite);
    return counts;
}

void PlotCounts(TFile& output, const std::vector<GeometrySeries>& series,
                double maxTime, const std::string& timeUnit)
{
    const int colors[] = {kBlack, kBlue + 1, kRed + 1, kGreen + 2};
    const int markers[] = {20, 21, 22, 23};
    const int lineStyles[] = {1, 2, 7, 9};
    output.cd();

    for (std::size_t metric = 0; metric < metrics.size(); ++metric)
    {
        const auto& definition = metrics[metric];
        auto* canvas = new TCanvas(Form("c%sVsTimeByGeometry", definition.name), definition.title, 1000, 700);
        canvas->SetGrid();
        auto* overlay = new TMultiGraph(Form("mg%sVsTimeByGeometry", definition.name),
            Form("%s;Acquisition time [%s];Number of full-energy events", definition.title, timeUnit.c_str()));
        auto* legend = new TLegend(0.14, 0.69, 0.34, 0.88);
        legend->SetBorderSize(0);

        double maxCount = 0.;
        for (std::size_t geometry = 0; geometry < series.size(); ++geometry)
        {
            const auto& curve = series[geometry];
            if (curve.times.empty()) continue;
            const auto& counts = curve.counts[metric];
            maxCount = std::max(maxCount, *std::max_element(counts.begin(), counts.end()));

            auto* graph = new TGraph(static_cast<int>(curve.times.size()), curve.times.data(), counts.data());
            graph->SetName(Form("gr%sVsTime_geom_%zu", definition.name, geometry + 1));
            graph->SetTitle(Form("%s - %s;Acquisition time [%s];Number of full-energy events",
                definition.title, curve.label.c_str(), timeUnit.c_str()));
            const std::size_t style = geometry % (sizeof(colors) / sizeof(colors[0]));
            graph->SetMarkerStyle(markers[style]);
            graph->SetMarkerSize(1.3);
            graph->SetMarkerColor(colors[style]);
            graph->SetLineColor(colors[style]);
            graph->SetLineStyle(lineStyles[style]);
            graph->SetLineWidth(2);
            graph->Sort();
            overlay->Add(graph, "LP");
            legend->AddEntry(graph, curve.label.c_str(), "lp");
            graph->Write();
        }

        overlay->SetMinimum(0.);
        overlay->SetMaximum(maxCount > 0. ? 1.1 * maxCount : 1.);
        overlay->SetBit(TObject::kCanDelete);
        legend->SetBit(TObject::kCanDelete);
        overlay->Draw("A");
        canvas->Update();
        overlay->GetXaxis()->SetLimits(0., maxTime > 0. ? 1.05 * maxTime : 1.);
        legend->Draw();
        canvas->Modified();
        canvas->Update();
        overlay->Write();
        canvas->Write();
    }
}
}

void MultiGeometryFullEnergyEventTypeCount(
    const FullEnergyEventCountOptions& options = {},
    // {36, 37, 38, 39, 40, 41},  // Geom2
    const std::vector<std::vector<int>>& runMatrix = {
        {30, 31, 32, 33, 34, 35},  // Geom1
        {42, 43, 44, 45, 46, 47},  // Geom3
        {48, 49, 50, 51, 52, 53}   // Geom4
    },
    const std::vector<double>& acquisitionTimes = {6., 5., 4., 3., 2., 1.},
    const std::vector<std::string>& geometryLabels = {"MultiKRANOS Vaccum Brain", "Compton Cam no Scatter Vaccum Brain", "Compton Cam Vacuum Brain"},
    int nThreads = 6,
    double energyToKeV = 1000.,
    const std::string& outputName = "MultiGeometryFullEnergyGammaInteractionAnalysis.root",
    const std::string& timeUnit = "h",
    const std::string& resultsDirectory = "Results")
{
    if (runMatrix.empty() || acquisitionTimes.empty() || nThreads < 1)
    {
        std::cerr << "Supply a run matrix, acquisition times and at least one thread file per run.\n";
        return;
    }
    if (!geometryLabels.empty() && geometryLabels.size() != runMatrix.size())
    {
        std::cerr << "Supply one geometry label per run-matrix row.\n";
        return;
    }
    if (!options.crossModuleByGeometry.empty() && options.crossModuleByGeometry.size() != runMatrix.size())
    {
        std::cerr << "Supply one cross-module mode per run-matrix row.\n";
        return;
    }
    const double energyMin = options.gammaEnergyKeV - options.energyHalfWidthKeV;
    const double energyMax = options.gammaEnergyKeV + options.energyHalfWidthKeV;
    if (!std::isfinite(energyMin) || !std::isfinite(1.05 * energyMax) ||
        options.gammaEnergyKeV <= 0. || options.energyHalfWidthKeV < 0. ||
        !std::isfinite(energyToKeV) || energyToKeV <= 0. || options.kranosMultiplicity < 1)
    {
        std::cerr << "Supply a valid energy window, energy conversion and positive KRANOS multiplicity.\n";
        return;
    }
    for (const auto& row : runMatrix)
    {
        if (row.size() != acquisitionTimes.size())
        {
            std::cerr << "Each run-matrix row must have one run per acquisition time.\n";
            return;
        }
    }
    for (double time : acquisitionTimes)
    {
        if (!std::isfinite(time) || time < 0.)
        {
            std::cerr << "Acquisition times must be finite and non-negative.\n";
            return;
        }
    }

    TFile output(outputName.c_str(), "RECREATE");
    if (output.IsZombie())
    {
        std::cerr << "Cannot create " << outputName << '\n';
        return;
    }
    std::string resultsPath = resultsDirectory;
    if (!resultsPath.empty() && resultsPath.back() != '/') resultsPath += '/';
    std::cout << "Full-energy window [" << energyMin << ", " << energyMax << "] keV\n";

    std::vector<GeometrySeries> series(runMatrix.size());
    std::size_t nPlottedRuns = 0;
    double maxTime = 0.;
    for (std::size_t geometry = 0; geometry < runMatrix.size(); ++geometry)
    {
        auto& curve = series[geometry];
        const std::string defaultLabel = "Geom" + std::to_string(geometry + 1);
        curve.label = geometryLabels.empty() ? defaultLabel : geometryLabels[geometry];
        TDirectory* geometryDirectory = output.mkdir(
            Form("geom_%zu", geometry + 1), curve.label.c_str());
        if (!geometryDirectory)
        {
            std::cerr << "Cannot create output directory for " << curve.label << '\n';
            return;
        }

        for (std::size_t column = 0; column < acquisitionTimes.size(); ++column)
        {
            const int runNumber = runMatrix[geometry][column];
            const double time = acquisitionTimes[column];
            const std::string runPath = Form("%slocal_%04d/", resultsPath.c_str(), runNumber);
            std::cout << '\n' << curve.label << " | " << runPath << " | " << time << ' ' << timeUnit << '\n';

            Events events;
            const int nFiles = ReadRun(runPath, nThreads, events);
            if (nFiles <= 0)
            {
                std::cerr << "Skipping run " << runNumber << " with no usable set of interaction trees.\n";
                continue;
            }
            if (nFiles < nThreads)
            {
                std::cerr << "Run " << runNumber << " counts use " << nFiles << '/' << nThreads
                          << " thread files.\n";
            }

            const std::string directoryName = Form("run_%04d", runNumber);
            TDirectory* runDirectory = geometryDirectory->GetDirectory(directoryName.c_str());
            if (!runDirectory) runDirectory = geometryDirectory->mkdir(directoryName.c_str());
            if (!runDirectory)
            {
                std::cerr << "Cannot create output directory for run " << runNumber << '\n';
                return;
            }
            auto mode = runNumber >= 42 && runNumber <= 53
                ? FullEnergyCrossModuleMode::ScattererAbsorber : FullEnergyCrossModuleMode::AnyCrystalPair;
            if (!options.crossModuleByGeometry.empty()) mode = options.crossModuleByGeometry[geometry];

            const Counts runCounts = WriteRun(*runDirectory, events, energyToKeV, options, mode);
            std::cout << "Gamma interaction events: " << events.size()
                      << "\nOutside full-energy window: "
                      << events.size() - static_cast<std::size_t>(runCounts[AllEvents])
                      << "\nCross-module selection: "
                      << (mode == FullEnergyCrossModuleMode::ScattererAbsorber
                          ? "same-bank scatterer Compton and absorber photoelectric"
                          : "Compton and photoelectric in different crystals") << '\n';
            curve.times.push_back(time);
            for (std::size_t metric = 0; metric < metrics.size(); ++metric)
            {
                curve.counts[metric].push_back(static_cast<double>(runCounts[metric]));
                std::cout << metrics[metric].title << ": " << runCounts[metric] << '\n';
            }
            maxTime = std::max(maxTime, time);
            ++nPlottedRuns;
        }
    }

    if (nPlottedRuns == 0)
    {
        std::cerr << "No valid runs to plot.\n";
        return;
    }
    PlotCounts(output, series, maxTime, timeUnit);
    output.Close();
    std::cout << "Saved: " << outputName << '\n';
}
