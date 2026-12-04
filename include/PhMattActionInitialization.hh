#ifndef PHMATTACTIONINITIALIATION_HH
#define PHMATTACTIONINITIALIATION_HH

#include "G4VUserActionInitialization.hh"
#include "PhMattPrimaryGenerator.hh"
#include "PhMattRunAction.hh"
#include "PhMattSteppingAction.hh"
#include "PhMattEventAction.hh"
#include "PhMattTrackingAction.hh"
#include "PhMattConfig.hh"

class PhMattActionInitialization: public G4VUserActionInitialization
{
public:
    explicit PhMattActionInitialization(SimFlags* flags);
    ~PhMattActionInitialization();
    //Master thread if multithreading
    virtual void BuildForMaster() const;
    //Single thread
    virtual void Build() const;
private:
    SimFlags* fFlags;
};
#endif
