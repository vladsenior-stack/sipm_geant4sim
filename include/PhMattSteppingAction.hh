#ifndef PHMATTSTEPPINGACTION_HH
#define PHMATTSTEPPINGACTION_HH

#include "G4UserSteppingAction.hh"
#include "globals.hh"
#include "G4AnalysisManager.hh"
#include "G4Gamma.hh"
#include "PhMattConfig.hh"

class PhMattSteppingAction : public G4UserSteppingAction
{
public:
    PhMattSteppingAction(SimFlags* flags);
    ~PhMattSteppingAction() override;

    void UserSteppingAction(const G4Step*) override;

private:
    SimFlags* fFlag;

};

#endif
