#ifndef PHMATTEVENTACTION_HH
#define PHMATTEVENTACTION_HH


#include "G4UserEventAction.hh"
#include "globals.hh"
#include "G4AutoLock.hh"
#include "G4Event.hh"
#include "G4PrimaryVertex.hh"
#include "G4AnalysisManager.hh"
#include "G4Run.hh"
#include "G4RunManager.hh"
#include "G4ThreeVector.hh"
#include <chrono>
// Config file
#include "PhMattConfig.hh"

class PhMattEventAction : public G4UserEventAction
{
public:
    PhMattEventAction(SimFlags* flags);
    ~PhMattEventAction();

    virtual void BeginOfEventAction(const G4Event*);
    virtual void EndOfEventAction(const G4Event*);
    void SetPrimaryPos(const G4ThreeVector& position) { primaryPosition = position; }
    const G4ThreeVector& GetPrimaryVector() const { return primaryPosition; }
private:
    SimFlags* fFlags;
    G4ThreeVector primaryPosition;
};






#endif
