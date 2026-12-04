#ifndef PHMATTDETECTORCONSTRUCTION_HH
#define PHMATTDETECTORCONSTRUCTION_HH
// Main class
#include "G4VUserDetectorConstruction.hh"
//Solid Volume e.g. Box
#include "G4Box.hh"
#include "G4Sphere.hh"
#include "G4Tubs.hh"
#include "G4SubtractionSolid.hh"
#include "G4UnionSolid.hh"
// Logical Volume
#include "G4LogicalVolume.hh"
// Physical Volume
#include "G4VPhysicalVolume.hh"
// Placement in world
#include "G4PVPlacement.hh"
// Material definition
#include "G4Material.hh"

#include "G4NistManager.hh"

#include "G4SystemOfUnits.hh"

#include "G4UnitsTable.hh"
// Visualization attribute
#include "G4VisAttributes.hh"
// Color just for visualization
#include "G4Color.hh"
// Sensitive Detector Manager
#include "G4SDManager.hh"
// Config file
#include "PhMattConfig.hh"
#include "PhMattMaterialPropertyConfig.hh"
#include "PhMattSensitiveDetector.hh"
// Optical surface coupling imports
#include "G4OpticalSurface.hh"
#include "G4LogicalBorderSurface.hh"
#include "G4LogicalSkinSurface.hh"
#include "G4Transform3D.hh"

class PhMattDetectorConstruction : public G4VUserDetectorConstruction
{
public:
    PhMattDetectorConstruction(SimFlags* flags, MaterialConfig* fMatConfig);
    // virtual because overwrite allready defined in G4VUserDetectorConstruction
    virtual ~PhMattDetectorConstruction();
    virtual G4VPhysicalVolume *Construct();

    struct VolumeInfo
    {
        G4ThreeVector position;
        G4ThreeVector dimensions;
        std::string shape;
        std::string name;
    };
    std::vector<VolumeInfo> ReturnPhysicalVolumePositionsAndSizes(
        G4VPhysicalVolume* volume, const G4Transform3D& parentTransform = G4Transform3D());

private:
    SimFlags* fFlag;
    MaterialConfig* fMatConfig;
    G4LogicalVolume *logicDetector = nullptr;
    G4LogicalVolume *logicGlass = nullptr;
    G4LogicalVolume *logicPMT = nullptr;
    G4LogicalVolume *logicVirtual = nullptr;
    G4LogicalVolume *logicDetectorX1 = nullptr;
    G4LogicalVolume *logicDetectorX2 = nullptr;
    G4LogicalVolume *logicPMTX = nullptr;
    // Method constructs any sensitive detector or additional field
    virtual void ConstructSDandField();
};

#endif
