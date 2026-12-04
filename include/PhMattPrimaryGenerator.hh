#ifndef PHMATTPRIMARYGENERATOR_HH
#define PHMATTPRIMARYGENERATOR_HH

#include "G4VUserPrimaryGeneratorAction.hh"
// Define particle types
#include "G4ParticleDefinition.hh"
// Particle Gun shoots particles
#include "G4ParticleGun.hh"

#include "G4ParticleTable.hh"
#include "G4SystemOfUnits.hh"
#include "G4IonTable.hh"
#include "G4RadioactiveDecay.hh"

#include "G4AnalysisManager.hh"
#include "PhMattConfig.hh"

#include <array>

class PhMattEventAction;

class PhMattPrimaryGenerator : public G4VUserPrimaryGeneratorAction
{
public:
    PhMattPrimaryGenerator(SimFlags* flags, PhMattEventAction* eventAction);
    ~PhMattPrimaryGenerator();

    virtual void GeneratePrimaries(G4Event *);
    
private:
    SimFlags* fFlags;
    PhMattEventAction* fEventAction;
    G4ParticleGun *fParticleGun = nullptr;
    std::array<G4int, 3> positionHistogramIds;
    void RecordPrimaryPosition() const;
    G4ThreeVector GetRandomPointInSphere(G4double sourceRadius, G4double sourceXOffset, G4double sourceYOffset, G4double sourceZOffset, G4double holeRadius, G4double holeXOffset, G4double holeYOffset, G4double holeZOffset);
    G4double SampleBetaEnergy();
    G4ThreeVector GetRandomPointOnCircle(G4double radius, G4ThreeVector center);
    G4ThreeVector GetRandomPointOnRectangle(G4double height, G4double thickness, G4ThreeVector center);
    G4ThreeVector GetRandomPointTwoSquares(G4double width, G4double height, G4ThreeVector center);
    G4ThreeVector GetRandomPoint3x3WithHole(G4double width, G4double height, G4ThreeVector center);
    G4ThreeVector GetRandomPointWithHole(G4double width, G4double height,
                                        G4double holeWidth, G4double holeHeight, G4ThreeVector center);
    G4ThreeVector GetRandomPointWithHole3D(G4double width, G4double height, G4double depth,
                                          G4double holeWidth, G4double holeHeight, G4double holeDepth,
                                          G4ThreeVector center);
    
};
#endif
