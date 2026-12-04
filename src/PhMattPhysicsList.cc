#include "PhMattPhysicsList.hh"

// Constructor call
PhMattPhysicsList::PhMattPhysicsList(SimFlags* flags) : fFlag(flags)
// Body of the contructor - contains all the physics for the simulation
{
    // Instantiation of GEANT4 methods to be put in the memory heap. Empty constructors -> ()
    // EM Phyics
    // Average precision Low Computation
    //RegisterPhysics(new G4EmStandardPhysics());
    // High precision, High Computation
    if(fFlag->EMPhysics) 
    {
        RegisterPhysics(new G4EmStandardPhysics_option4());
    }
    if(fFlag->decayPhysics)
    {
        //Radioactive Decay
        RegisterPhysics(new G4RadioactiveDecayPhysics());
        // Decay Physics 
        RegisterPhysics(new G4DecayPhysics());
    }
    // Scintillation
    if(fFlag->opticalPhysics)
    {
        RegisterPhysics(new G4OpticalPhysics());
    }


}
// Destructor
PhMattPhysicsList::~PhMattPhysicsList()
{
    
}

void PhMattPhysicsList::SetCuts()
{
    SetCutsWithDefault();
    if(fFlag->setGEANT4Cuts)
    {
        double cutValue = fFlag->GEANT4CutValue;
        // Set the cut value for gamma particles
        SetCutValue(cutValue * CLHEP::mm, "gamma");
        SetCutValue(cutValue * CLHEP::mm, "e-");
        SetCutValue(cutValue * CLHEP::mm, "e+");
    }
}
