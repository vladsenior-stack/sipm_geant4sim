#include "PhMattRunAction.hh"

#include <algorithm>
#include <stdexcept>

PhMattRunAction::PhMattRunAction(SimFlags* flags) : fFlags(flags)
{
    auto* analysis = G4AnalysisManager::Instance();
    analysis->SetDefaultFileType("root");
    // Keep the per-worker ntuples used by the recovered analysis macros.
    analysis->SetNtupleMerging(false);

    analysis->CreateH1("EnDeposited", "Energy deposited;MeV", 100, 0., 2.);
    analysis->CreateH1("EnFraction", "Deposited energy fraction", 100, 0., 1.2);
    analysis->CreateH1("DetectedWavelength", "Scintillator to SiPM;Wavelength [nm]", 200, 200., 1000.);
    analysis->CreateH1("OtherBoundaryWavelength", "Other boundaries;Wavelength [nm]", 200, 200., 1000.);
    analysis->CreateH1("EmittedWavelength", "Emitted optical photons;Wavelength [nm]", 200, 200., 1000.);
    analysis->CreateH2("DetectedScintillators", "Scintillation arrivals;x [mm];y [mm]",
                       100, -60., 60., 100, -60., 60.);
    const double pixelPitchMM = fFlags->pixelSize * um / mm;
    const double pixelExtent = pixelPitchMM > 0.
        ? std::max(1., fFlags->scintillatorLateralSize * cm / mm / pixelPitchMM) : 1000.;
    analysis->CreateH2("RealisticDetectedScintillators", "SiPM pixel hits;Pixel x;Pixel y",
                       100, 0., pixelExtent, 100, 0., pixelExtent);
    analysis->CreateH2("ChannelHits", "Hits per channel;Channel x;Channel y",
                       8, 0., 8., 8, 0., 8.);

    const auto& beam = fFlags->beamGeometry;
    const bool fixed = beam == "pencil" || beam == "4Pi" || beam == "2Pi" || beam == "sipmMatch";
    const double x = (fixed ? fFlags->beamXOffset : fFlags->sourceXOffset) * cm / mm;
    const double y = (fixed ? fFlags->beamYOffset : fFlags->sourceYOffset) * cm / mm;
    const double z = (fixed ? fFlags->beamZOffset : fFlags->sourceZOffset) * cm / mm;
    const double extent = std::max(1., fFlags->sourceRadius * cm / mm);
    analysis->CreateH3("ParticleGunDistribution", "Primary vertices;x [mm];y [mm];z [mm]",
                       80, x - extent, x + extent, 80, y - extent, y + extent,
                       80, z - extent, z + extent);

    // Book on master and workers so Geant4 can merge the worker histograms.
    const double projectionExtent = (beam == "tworectangle" || beam == "2DGridwHole")
        ? std::max(1., 1.5 * fFlags->sourceRadius * cm / mm) : extent;
    constexpr G4int projectionBins = 80;
    analysis->CreateH2("ParticleGunXY", "Primary positions XY;x [mm];y [mm]",
                       projectionBins, x - projectionExtent, x + projectionExtent,
                       projectionBins, y - projectionExtent, y + projectionExtent);
    analysis->CreateH2("ParticleGunYZ", "Primary positions YZ;y [mm];z [mm]",
                       projectionBins, y - projectionExtent, y + projectionExtent,
                       projectionBins, z - extent, z + extent);
    analysis->CreateH2("ParticleGunXZ", "Primary positions XZ;x [mm];z [mm]",
                       projectionBins, x - projectionExtent, x + projectionExtent,
                       projectionBins, z - extent, z + extent);

    const auto bookHitPosition = [&]
    {
        analysis->CreateNtupleIColumn("iEvent");
        analysis->CreateNtupleIColumn("iModule");
        analysis->CreateNtupleDColumn("fX");
        analysis->CreateNtupleDColumn("fY");
        analysis->CreateNtupleDColumn("fZ");
        analysis->CreateNtupleIColumn("fGlobalTime");
    };

    analysis->CreateNtuple("Photons", "Energy deposition steps and source positions");
    bookHitPosition();
    analysis->CreateNtupleDColumn("fEnergy");
    analysis->CreateNtupleDColumn("pX");
    analysis->CreateNtupleDColumn("pY");
    analysis->CreateNtupleDColumn("pZ");
    analysis->CreateNtupleIColumn("iTrack");
    analysis->FinishNtuple(0);

    analysis->CreateNtuple("Scintillators", "Optical arrivals at each SiPM");
    bookHitPosition();
    analysis->CreateNtupleDColumn("fWlen");
    analysis->CreateNtupleIColumn("iTrack");
    analysis->FinishNtuple(1);

    const auto bookGamma = [&](const char* name, bool includeAngle, bool validateCompton)
    {
        const G4int id = analysis->CreateNtuple(name, name);
        analysis->CreateNtupleIColumn("iEvent");
        analysis->CreateNtupleIColumn("iTrack");
        analysis->CreateNtupleIColumn("iModule");
        analysis->CreateNtupleDColumn("fX");
        analysis->CreateNtupleDColumn("fY");
        analysis->CreateNtupleDColumn("fZ");
        analysis->CreateNtupleDColumn("PreEnergy");
        analysis->CreateNtupleDColumn("PostEnergy");
        if (includeAngle) analysis->CreateNtupleDColumn("Angle");
        if (validateCompton) analysis->CreateNtupleDColumn("FormulaValidation");
        analysis->FinishNtuple(id);
    };

    bookGamma("Comptons", true, true);
    bookGamma("PHeffect", false, false);
    bookGamma("Rayl", true, false);

    const auto bookShaper = [&]
    {
        analysis->CreateNtupleIColumn("iEvent");
        analysis->CreateNtupleIColumn("iHit");
        analysis->CreateNtupleIColumn("cx");
        analysis->CreateNtupleIColumn("cy");
        analysis->CreateNtupleIColumn("samplingTime");
        analysis->CreateNtupleDColumn("shaperOut");
        analysis->CreateNtupleDColumn("hitTime");
    };

    analysis->CreateNtuple("FastShaperForm", "FastShaperForm");
    bookShaper();
    analysis->CreateNtupleDColumn("triggerSample");
    analysis->FinishNtuple(5);

    analysis->CreateNtuple("SlowShaperForm", "SlowShaperForm");
    bookShaper();
    analysis->CreateNtupleIColumn("triggered");
    analysis->FinishNtuple(6);

    bookGamma("Conv", false, false);
}

PhMattRunAction::~PhMattRunAction() = default;

void PhMattRunAction::BeginOfRunAction(const G4Run* run)
{
    // Geant4 calls the master run action before starting the worker runs.
    if (IsMaster())
    {
        fFlags->runDirectory = CreateNextRunDirectory(*fFlags);
        DumpConfigToFile(fFlags->configFile, fFlags->runDirectory + "/flags.cfg");
    }

    const auto output = fFlags->runDirectory + "/output" + std::to_string(run->GetRunID()) + ".root";
    if (!G4AnalysisManager::Instance()->OpenFile(output))
        throw std::runtime_error("Cannot open simulation output: " + output);
}

void PhMattRunAction::EndOfRunAction(const G4Run*)
{
    auto* analysis = G4AnalysisManager::Instance();
    const bool written = analysis->Write();
    const bool closed = analysis->CloseFile();
    if (!written || !closed)
        G4cerr << "Could not finish writing ROOT output in " << fFlags->runDirectory << G4endl;
}
