#include "PhMattSteppingAction.hh"

#include "G4DecayProcessType.hh"
#include "G4Event.hh"
#include "G4OpticalPhoton.hh"
#include "G4RunManager.hh"
#include "G4Step.hh"
#include "G4VPhysicalVolume.hh"
#include "G4VProcess.hh"

#include <cmath>

PhMattSteppingAction::PhMattSteppingAction(SimFlags* flags) : fFlag(flags)
{}

PhMattSteppingAction::~PhMattSteppingAction() = default;

void PhMattSteppingAction::UserSteppingAction(const G4Step* step)
{
    auto* track = step->GetTrack();
    if (track->GetDefinition() == G4OpticalPhoton::Definition())
    {
        if (track->GetCurrentStepNumber() > 1000)
            track->SetTrackStatus(fStopAndKill);
        return;
    }
    if (track->GetDefinition() != G4Gamma::GammaDefinition())
        return;

    const auto* pre = step->GetPreStepPoint();
    const auto* post = step->GetPostStepPoint();
    const auto* volume = pre->GetPhysicalVolume();
    const auto* process = post->GetProcessDefinedStep();
    if (!volume || !process) return;

    const auto& volumeName = volume->GetName();
    if (volumeName != "physDetector" && volumeName != "physDetectorX1" &&
        volumeName != "physDetectorX2" && volumeName != "physDetector1X16" &&
        volumeName != "physDetector2X16")
        return;

    const auto* creator = track->GetCreatorProcess();
    const bool k40Line = std::abs(track->GetVertexKineticEnergy() - 1460.822 * keV) < keV;
    const bool decayGamma = k40Line && creator && creator->GetProcessSubType() == DECAY_Radioactive;
    const auto& beam = fFlag->beamGeometry;
    const bool directedGamma = k40Line && track->GetParentID() == 0 &&
        (beam == "twopointdirected" || beam == "spheredirected");
    const bool pencilGamma = beam == "pencil" && track->GetParentID() == 0;
    const bool fullThreeAxis = fFlag->preDefinedGeometryFlag == "FullThreeAxisKRANOSMULTICOMPCAM";
    const bool threeAxisPrimary = fullThreeAxis && track->GetParentID() == 0;

    if (!decayGamma && !directedGamma && !pencilGamma && !threeAxisPrimary &&
        fFlag->preDefinedGeometryFlag != "PHYSCHECK")
        return;

    const auto& processName = process->GetProcessName();
    G4int ntuple = -1;
    if (processName == "compt") ntuple = 2;
    else if (processName == "phot") ntuple = 3;
    else if (processName == "Rayl") ntuple = 4;
    else if (processName == "conv") ntuple = 7;
    if (ntuple < 0) return;

    const G4int eventID = G4RunManager::GetRunManager()->GetCurrentEvent()->GetEventID();
    const G4int moduleID = volumeName == "physDetectorX1" ? 1 :
                           volumeName == "physDetectorX2" ? 2 : volume->GetCopyNo();
    // The recovered ROOT macros use the pre-step position for gamma coordinates.
    const auto& position = post->GetPosition(); // was pre before
    const G4double preEnergy = pre->GetKineticEnergy();
    const G4double postEnergy = post->GetKineticEnergy();

    auto* analysis = G4AnalysisManager::Instance();
    analysis->FillNtupleIColumn(ntuple, 0, eventID);
    analysis->FillNtupleIColumn(ntuple, 1, track->GetTrackID());
    analysis->FillNtupleIColumn(ntuple, 2, moduleID);
    analysis->FillNtupleDColumn(ntuple, 3, position.x() / mm);
    analysis->FillNtupleDColumn(ntuple, 4, position.y() / mm);
    analysis->FillNtupleDColumn(ntuple, 5, position.z() / mm);
    analysis->FillNtupleDColumn(ntuple, 6, preEnergy / MeV);
    analysis->FillNtupleDColumn(ntuple, 7, postEnergy / MeV);

    if (ntuple == 2 || ntuple == 4)
    {
        const G4double angle = pre->GetMomentum().angle(post->GetMomentum());
        analysis->FillNtupleDColumn(ntuple, 8, angle / deg);
        if (ntuple == 2)
        {
            const G4double expected = preEnergy / (1. + preEnergy / (511. * keV) * (1. - std::cos(angle)));
            analysis->FillNtupleDColumn(ntuple, 9, expected / MeV);
        }
    }
    analysis->AddNtupleRow(ntuple);
}
