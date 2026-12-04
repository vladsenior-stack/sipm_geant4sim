#include "PhMattTrackingAction.hh"

PhMattTrackingAction::PhMattTrackingAction(SimFlags* flags) : fFlag(flags)
{

}

PhMattTrackingAction::~PhMattTrackingAction()
{

}

void PhMattTrackingAction::PreUserTrackingAction(const G4Track* track)
{
    bool trackingLogic;
    if(fFlag->preDefinedGeometryFlag == "KRANOS") 
    {
        // Kill neutrinos to reduce computation load When using radioactive sources
        trackingLogic = track->GetDefinition() == G4AntiNeutrinoE::Definition() || track->GetDefinition() == G4NeutrinoE::Definition();
    }
    else if (fFlag->preDefinedGeometryFlag == "PHYSCHECK")
    {
        trackingLogic = track->GetDefinition() == G4OpticalPhoton::Definition();
    }
    else
    {
        trackingLogic = false;
    }
        // If the track is a neutrino or anti-neutrino, stop tracking it
        // This is a temporary solution to reduce computation load
    if (trackingLogic)
       // TODO: Add this capability to the fFlags.
       //TODO: If detector construction == PHYSICHECK -> IMPLEMENT Killing of optical photon tracking
       //  || track->GetDefinition() == G4OpticalPhoton::Definition()
    {
        // Stop and kill the anti-neutrino track (do not track it). Const cast to be able to use non const method
        const_cast<G4Track*>(track)->SetTrackStatus(fStopAndKill);
    }
}

void PhMattTrackingAction::PostUserTrackingAction(const G4Track* track)
{

}