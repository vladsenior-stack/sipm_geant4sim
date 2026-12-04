//TODO: Always add a source volume made of vacuum for any source for visualization purposes
#include "PhMattDetectorConstruction.hh"
#include "G4PhysicalConstants.hh"
#include "G4Element.hh"
#include "G4Isotope.hh"
#include "G4MaterialPropertiesTable.hh"

#include <cmath>
#include <limits>
// Constructor
PhMattDetectorConstruction::PhMattDetectorConstruction(SimFlags* flags, MaterialConfig* matConfig) : fFlag(flags), fMatConfig(matConfig) 
{

}

// Destructor
PhMattDetectorConstruction::~PhMattDetectorConstruction()
{
    
}

G4VPhysicalVolume *PhMattDetectorConstruction::Construct()
{

    const MaterialConfig& crystal = fFlag->scintillatorMaterial;
    const MaterialConfig& aluminium = fFlag->aluminiumMaterial;
    // Define simulation properties
    G4String crystalMat = crystal.name;
    G4String outsideMat = fFlag->outsideMaterial;
    // Values overwritten later
    G4double detectorRadius = fFlag->scintillatorLateralSize *cm;
    G4double detectorHeight = fFlag->scintillatorDepthSize *cm;
    G4double detectorXOffset = fFlag->detectorXOffset *cm;
    G4double detectorYOffset = fFlag->detectorYOffset *cm;
    G4double detectorZOffset = fFlag->detectorZOffset *cm;

    // The GitLab material tables supply the recovered optical geometry's
    // fallback properties. The later wavelength-dependent tables are unavailable.
    constexpr G4int sipmSpectrumSize = 2;
    G4double sipmLightEnergy[] = {1.5 * eV, 6.2 * eV};
    G4double sipmEfficiency[] = {fFlag->sipmPDE, fFlag->sipmPDE};
    G4double sipmReflectivity[] = {0., 0.};

    constexpr G4int worldSpectrumSize = 2;
    G4double worldLightEnergy[] = {1.5 * eV, 6.2 * eV};
    G4double worldRefractiveIndex[] = {1., 1.};

    constexpr G4int scintSpectrumSize = 2;
    G4double scintLightEnergy[] = {crystal.lightEnergy[0], crystal.lightEnergy[1]};
    G4double scintEmission[] = {crystal.yield[0], crystal.yield[1]};
    G4double scintRefractiveIndex[] = {crystal.RIndex[0], crystal.RIndex[1]};
    const G4double resolutionScale = crystal.resolutionScale;

    constexpr G4int aluminiumSpectrumSize = 2;
    G4double aluminumLightEnergy[] = {aluminium.lightEnergy[0], aluminium.lightEnergy[1]};
    G4double aluminiumReflectivity[] = {aluminium.reflectivity[0], aluminium.reflectivity[1]};
    G4double aluminiumEfficiency[] = {aluminium.efficiency[0], aluminium.efficiency[1]};

    // Volume overlap check needed to ensure correct physics simulation
    G4bool checkOverlaps = true;
    const auto& preset = fFlag->preDefinedGeometryFlag;
    const auto multiplicity = fFlag->kranosMultiplicity;
    if ((preset == "KRANOSMULTI" || preset == "KRANOSMULTICOMPCAM") &&
        (multiplicity <= 0 || 1LL * multiplicity * multiplicity >
            std::numeric_limits<G4int>::max() / 4))
    {
        G4Exception("PhMattDetectorConstruction::Construct", "InvalidMultiplicity",
                    FatalException, "kranosMultiplicity must give valid module copy numbers.");
    }
    if (preset == "KRANOSMULTICOMPCAM" &&
        (!(fFlag->scattererDepthSize > 0.) || !std::isfinite(fFlag->scattererDepthSize)))
    {
        G4Exception("PhMattDetectorConstruction::Construct", "InvalidScattererDepth",
                    FatalException, "scattererDepthSize must be positive and finite.");
    }
    // Instantiate NIST material manager
    G4NistManager *nist = G4NistManager::Instance();
    // Define world material. CHANGED FROM AIR TO VACUUM
    G4Material *worldMat = nist->FindOrBuildMaterial(outsideMat); // G4_AIR
    // Define world volume, m - meter thanks to G4SystemOfUnits import

    // Define materials for a gamma detector:
    G4Material *leadMat = nist->FindOrBuildMaterial("G4_Pb");
    G4Material *detMat;
    if(crystalMat == "G4_CERIUM_BROMIDE")
    {
        G4Element* elCe = nist->FindOrBuildElement("Ce");
        G4Element* elBr = nist->FindOrBuildElement("Br");

        detMat = new G4Material("CeriumBromide", 5.1 * g/cm3, 2);

        detMat->AddElement(elCe, 1);
        detMat->AddElement(elBr, 3);
    }
    else if(crystalMat == "G4_LANTHANUM_YTTRIUM_OXIDE")
    {
        G4cout << "LYSO crystal material is not defined in NIST, creating custom material." << G4endl;
        G4Element* elLu = nist->FindOrBuildElement("Lu");
        G4cout << "Found element Lu: " << elLu->GetName() << G4endl;
        G4Element* elY  = nist->FindOrBuildElement("Y");
        G4cout << "Found element Y: " << elY->GetName() << G4endl;
        G4Element* elSi = nist->FindOrBuildElement("Si");
        G4cout << "Found element Si: " << elSi->GetName() << G4endl;
        G4Element* elO  = nist->FindOrBuildElement("O");
        G4cout << "Found element O: " << elO->GetName() << G4endl;
        G4Element* elCe = nist->FindOrBuildElement("Ce");
        G4cout << "Found element Ce: " << elCe->GetName() << G4endl;

        detMat = new G4Material("LYSO", 7.25 * g/cm3, 5);
        G4cout << "Created LYSO material with density: " << detMat->GetDensity() / g/cm3 << " g/cm^3" << G4endl;

        detMat->AddElement(elLu, 73.856 * perCent);
        detMat->AddElement(elY,  1.975 * perCent);
        detMat->AddElement(elSi, 6.240 * perCent);
        detMat->AddElement(elO,  17.773 * perCent);
        detMat->AddElement(elCe, 0.156 * perCent);
    }
    else
    {
        detMat = nist->FindOrBuildMaterial(crystalMat);
    }
    
    std::cout << '\n' << "Using material: " << crystalMat << '\n';
    G4Material *pmtMat = nist->FindOrBuildMaterial("G4_Si");
    G4Material *alMat = nist->FindOrBuildMaterial(aluminium.name);
    G4Material *glassMat = new G4Material("Glass", 2.23*g/cm3, 2);
    G4Element* elSi = new G4Element("Silicon", "Si", 14., 28.0855*g/mole);
    G4Element* elO  = new G4Element("Oxygen",  "O",  8., 16.00*g/mole);
    glassMat->AddElement(elSi,1);
    glassMat->AddElement(elO,2);


    // Define Scintillation and general optical properties

    G4double scintillationYield = crystal.scintillationYield;
    G4double scintillationTimeConstant = crystal.scintillationTimeConstant;
    //G4double resolutionScale = crystal.resolutionScale; // Deprecated implementation
    


    G4double excitationRatioEnergies[] = {1. *eV, 10 *eV};  // single energy
    G4double excitationRatioValues[] = {1.,1.};       // ratio = 1.0
    //double scintillationYield1 = crystal.scintillationYield1;
    //G4double absLength[] = {100 *m, 100 *m, 100 *m};
    G4double reflIndexPMT[] = {3.4, 3.4};
    //G4double pmtLightEnergy[] = {1.55*eV, 3.1*eV};

    G4MaterialPropertiesTable *scintMPT = new G4MaterialPropertiesTable();
    
    scintMPT->AddProperty("SCINTILLATIONCOMPONENT1", scintLightEnergy, scintEmission, scintSpectrumSize, true);
    scintMPT->AddConstProperty("SCINTILLATIONYIELD", scintillationYield); 
    scintMPT->AddConstProperty("SCINTILLATIONYIELD1", 1.0);
    scintMPT->AddConstProperty("RESOLUTIONSCALE", resolutionScale); // Smearing of scintillation photon generation
    // TODO: The resolution scale basically controlls the energy resolution of a crystal. It should not be passed as a number, but rather as an energy depedant array
    scintMPT->AddConstProperty("SCINTILLATIONTIMECONSTANT1", scintillationTimeConstant);
    scintMPT->AddProperty("RINDEX", scintLightEnergy, scintRefractiveIndex, scintSpectrumSize);
    // Add absoption to mitigate the photon propagation in infinite loops. This part fails when considering larger crystal thicknesses. 
    // I have removed this. Total reflection is protected against by killing photons that bounce in more than 1000 steps already
    //scintMPT->AddProperty("ABSLENGTH", scintLightEnergy, absLength, 3);
    


    detMat->SetMaterialPropertiesTable(scintMPT);
    // Define reflective covering optical properties
    G4OpticalSurface *aluminumSurface = new G4OpticalSurface("aluminumSurface");
    aluminumSurface->SetType(aluminium.surfaceType);
    aluminumSurface->SetFinish(aluminium.surfaceFinish);
    aluminumSurface->SetModel(aluminium.surfaceModel);
    G4MaterialPropertiesTable *aluminumMPT = new G4MaterialPropertiesTable();
    aluminumMPT->AddProperty("REFLECTIVITY", aluminumLightEnergy, aluminiumReflectivity, aluminiumSpectrumSize);
    aluminumMPT->AddProperty("EFFICIENCY", aluminumLightEnergy, aluminiumEfficiency, aluminiumSpectrumSize);
    aluminumSurface->SetMaterialPropertiesTable(aluminumMPT);

    // Define optical properties for glass
    G4double glassLightEnergy[] = {1.5 *eV, 3.5 *eV};
    G4double reflIndexGlass[] = {1.5, 1.5};
    G4MaterialPropertiesTable *glassMPT = new G4MaterialPropertiesTable();
    glassMPT->AddProperty("RINDEX", glassLightEnergy, reflIndexGlass, 2);
    glassMat->SetMaterialPropertiesTable(glassMPT);
    // Define optical properties also for PMT
    // I commented this part because the photons never reach the silicon anyway.
    /*
    G4MaterialPropertiesTable *pmtMPT = new G4MaterialPropertiesTable();
    pmtMPT->AddProperty("RINDEX", sipmLightEnergy, sipmRefractiveIndex, 2);
    pmtMat->SetMaterialPropertiesTable(pmtMPT);
    */

    // Define optical properties for World
    
    G4MaterialPropertiesTable *worldMPT = new G4MaterialPropertiesTable();
    worldMPT->AddProperty("RINDEX", worldLightEnergy, worldRefractiveIndex, worldSpectrumSize);
    worldMat->SetMaterialPropertiesTable(worldMPT);
    

    //Define material for the radioactive source F-18 incapsulation (this is needed to ensure the confinement for the primary decay - electron shell interaction)
    G4Isotope *F18 = new G4Isotope("F18", 9, 18, 18.000938*g/mole);
    G4Element *elF18 = new G4Element("Fluorine-18", "f18", 1);
    elF18->AddIsotope(F18, 100.0 *perCent);
    G4Material *matF18 = new G4Material("F18Source", 1.51 * g/cm3, 1);
    matF18->AddElement(elF18, 100.0 *perCent);

    // Define K-40 radioactive source incapsulation
    G4Isotope *K40 = new G4Isotope("K40", 19, 40, 39.9639982 *g/mole);
    G4Element *elK40  = new G4Element("Kalium-40", "k40", 1);
    elK40->AddIsotope(K40, 100.0*perCent);
    G4Material *matK40 = new G4Material("K40Source", 0.862 *g/cm3, 1);
    matK40->AddElement(elK40, 100.0*perCent);

    // Define Cs-137 radioactive source incapsulation
    G4Isotope *Cs137 = new G4Isotope("Cs137", 55, 137, 136.907 *g/mole);
    G4Element *elCs137 = new G4Element("Caesium-137", "cs137", 1);
    elCs137->AddIsotope(Cs137, 100.0 * perCent);
    G4Material *matCs137 = new G4Material("Cs137Source", 1.738 *g/cm3, 1);
    matCs137->AddElement(elCs137, 100.0* perCent);

    // Define the world
    G4double xWorld = 2. *m;
    G4double yWorld = 2. *m;
    G4double zWorld = 2. *m;
    // Solid volume definition. 0.5* because G4Box takes the halflength as input

    G4Box *solidWorld = new G4Box("solidWorld", 0.5 * xWorld, 0.5 * yWorld, 0.5 * zWorld);
    // Logical world definition. Takes over solid volume and applies the worldMat material
    G4LogicalVolume *logicalWorld = new G4LogicalVolume(solidWorld, worldMat, "logicalWorld");
    // Physical Volume
    G4VPhysicalVolume *physWorld = new G4PVPlacement(0, G4ThreeVector(0.,0.,0.), logicalWorld, "physWorld", 0, false, 0, checkOverlaps);
    
    G4double innerRadius = detectorRadius; //5.0 *cm;
    G4double outerRadius = detectorRadius + 0.5 *cm;//5.5 *cm;
    G4double shellHalfHeight = detectorHeight; // 1 cm is the cap thickness
    G4double capThickness = fFlag->alluminiumThickness * cm;
    G4ThreeVector capOffset(0., 0., - 0.5 *shellHalfHeight - 0.5 * capThickness);

    if(fFlag->preDefinedGeometryFlag == "DEBUG") 
    {
        
    }    

    // Define the Caesium source
    /*
    G4double sourceRadius = 5 *cm;
    G4Sphere *solidSource = new G4Sphere("solidSource", 0., 0.5 * sourceRadius, 0., 360. *deg, 0., 180. *deg);
    G4LogicalVolume *logicSource = new G4LogicalVolume(solidSource, matCs137, "logicSource");
    G4VPhysicalVolume *physSource = new G4PVPlacement(0, G4ThreeVector(0., 0., 1.5 *cm), logicSource, "physSource", logicalWorld, false, 0, checkOverlaps); // was -11 before
    // Make it visible
    G4VisAttributes *sourceVisAtt = new G4VisAttributes(G4Color(0.0, 1.0, 0.0, 0.5));
    sourceVisAtt->SetForceSolid(true);
    logicSource->SetVisAttributes(sourceVisAtt);    
    */

    // Define the absorber
    /*
    G4double leadThickness = 0.1 *nm; // 2mm originally. Changed it to small to allow low gammas to penetrate
    G4double leadSize = 10. *cm;
    G4Box *solidLead = new G4Box("solidLead", 0.5 * leadSize, 0.5 * leadSize, 0.5 * leadThickness);
    G4LogicalVolume *logicLead = new G4LogicalVolume(solidLead, leadMat, "logicLead");
    G4VPhysicalVolume *physLead = new G4PVPlacement(0, G4ThreeVector(0. ,0. ,2.0 * cm), logicLead, "physLead", logicalWorld, false, 0, checkOverlaps);
    // Visualization of lead customization G4Color (RGBalpha)
    G4VisAttributes *leadVisAtt = new G4VisAttributes(G4Color(1.0, 0.0, 0.0, 0.5));
    leadVisAtt->SetForceSolid(true);
    logicLead->SetVisAttributes(leadVisAtt);
    */

    /////////////////////////////////////////////////////
    //////////Normal Definition of geometry//////////////
    /////////////////////////////////////////////////////
    else if(fFlag->preDefinedGeometryFlag == "KRANOS") 
    {
        G4VSolid* solidDetector = nullptr;
        // Usual cylindrical definition of the detector. Switching to G4Box for checks
        if(fFlag->scintillatorGeometry == "cylinder")
        {
            solidDetector = new G4Tubs("solidDetector", 0., 0.5 * detectorRadius, 0.5 * detectorHeight, 0.*deg, 360.*deg);
        }
        else if(fFlag->scintillatorGeometry == "parallelepiped")
        {
            solidDetector = new G4Box("solidDetector", 0.5 * detectorRadius, 0.5 * detectorRadius, 0.5 * detectorHeight);
        }
        else
        {
            G4Exception("PhMattDetectorConstruction::Construct", "InvalidGeometry", FatalException, "Unknown crystal geometry type");
        }
        

        logicDetector = new G4LogicalVolume(solidDetector, detMat, "logicDetector");
        
        G4VPhysicalVolume *physDetector = new G4PVPlacement(0, G4ThreeVector(detectorXOffset, detectorYOffset, detectorZOffset), logicDetector, "physDetector", logicalWorld, false, 0, checkOverlaps);

        G4VisAttributes *detVisAtt = new G4VisAttributes(G4Color(1.0, 1.0, 0.0, 0.9));
        detVisAtt->SetForceSolid(true);
        logicDetector->SetVisAttributes(detVisAtt);

        // Cilindrical definition of reflective internal aluminium surface
        if(fFlag->aluminiumReflective)
        {


            G4Tubs *outerCylinder = new G4Tubs("outerCylinder", 0., 0.5 * outerRadius, 0.5 * shellHalfHeight, 0.*deg, 360.*deg);
            G4Tubs *innerCylinder = new G4Tubs("innerCylinder", 0., 0.5 * innerRadius, shellHalfHeight, 0.*deg, 360.*deg);
            G4SubtractionSolid* hollowShell = new G4SubtractionSolid("hollowShell", outerCylinder, innerCylinder);
            G4Tubs* shellCap = new G4Tubs("shellCap", 0., 0.5 * outerRadius, 0.5 * capThickness, 0.*deg, 360.*deg);
            G4UnionSolid* shellWithCap = new G4UnionSolid("shellWithCap", hollowShell, shellCap, nullptr, capOffset);

            G4LogicalVolume *logicShell = new G4LogicalVolume(shellWithCap, alMat, "shellWithCap");

            // Add the optical properties of aluminum implemented above
            G4LogicalSkinSurface * logicalReflectiveSurface = new G4LogicalSkinSurface("logicalReflectiveSurface", logicShell, aluminumSurface);
            G4VPhysicalVolume* physShell = new G4PVPlacement(0, G4ThreeVector(detectorXOffset, detectorYOffset, detectorZOffset), logicShell, "physShell", logicalWorld, false, 0, checkOverlaps);
            
            G4VisAttributes *shellVisAtt = new G4VisAttributes(G4Color(0.2, 0.2, 0.2, 0.3));
            shellVisAtt->SetForceSolid(true);
            logicShell->SetVisAttributes(shellVisAtt);
        }
        // Else define optical bondary between crystal and world
        else
        {
            G4OpticalSurface* scintToWorldSurface = new G4OpticalSurface("CrystalToVacuumSurface");
            scintToWorldSurface->SetType(dielectric_dielectric);
            scintToWorldSurface->SetFinish(polished);
            scintToWorldSurface->SetModel(unified);
            new G4LogicalBorderSurface("CrystalToVacuum", physDetector, physWorld, scintToWorldSurface);
        }

        // Glass cover over the Scintilator as part of encapsulation
        // Disabled for now
        /*
        G4double glassRadius = 5 *cm;
        G4double glassHeight = 10 *mm;
        G4Tubs *solidGlass = new G4Tubs("soliDGlass", 0., 0.5 * glassRadius, 0.5 * glassHeight, 0.*deg, 360.*deg);  
        logicGlass = new G4LogicalVolume(solidGlass, glassMat, "logicGlass");
        G4VPhysicalVolume *physGlass = new G4PVPlacement(0, G4ThreeVector(0., 0., 16*cm), logicGlass, "physGlass", logicalWorld, false, 0, checkOverlaps);
        G4VisAttributes *glassVisAtt = new G4VisAttributes(G4Color(1.0, 1.0, 1.0, 0.5));
        glassVisAtt->SetForceSolid(true);
        logicGlass->SetVisAttributes(glassVisAtt);
        // Define the Scintilator - Glass cover optical coupling
        G4OpticalSurface *scintilatorToGlassSurface = new G4OpticalSurface("scintilatorToGlassSurface");
        scintilatorToGlassSurface->SetType(dielectric_dielectric);
        scintilatorToGlassSurface->SetModel(unified);
        scintilatorToGlassSurface->SetFinish(polished);
        G4LogicalBorderSurface *logicScintilatorToGlassSurface = new G4LogicalBorderSurface("logicScintilatorToGlassSurface", physDetector, physGlass, scintilatorToGlassSurface);
        */
        // Define the SiPM
        G4double pmtSize = detectorRadius;
        G4double pmtThickness = 0.5 *cm; // This values is irrelevant so just let hardcoded in sim code
        G4double pmtZ = detectorZOffset + 0.5 * detectorHeight + 0.5 *pmtThickness;
        G4Box *solidPMT = new G4Box("solidPMT", 0.5 * pmtSize, 0.5 * pmtSize, 0.5 * pmtThickness);
        logicPMT = new G4LogicalVolume(solidPMT, pmtMat, "logicPMT");
        // This was with the glass cover
        //G4VPhysicalVolume *physPMT = new G4PVPlacement(0, G4ThreeVector(0., 0., 16.75 *cm), logicPMT, "physPMT", logicalWorld, false, 0, checkOverlaps);
        G4VPhysicalVolume *physPMT = new G4PVPlacement(0, G4ThreeVector(detectorXOffset, detectorYOffset, pmtZ), logicPMT, "physPMT", logicalWorld, false, 0, checkOverlaps);
        G4VisAttributes *pmtVisAtt = new G4VisAttributes(G4Color(0, 0, 1, 0.5));
        pmtVisAtt->SetForceSolid(true);
        logicPMT->SetVisAttributes(pmtVisAtt);



        // Define the Scintillator - SiPM optical coupling  Updated to glass cover - SiPM 
        G4OpticalSurface *opticSurface = new G4OpticalSurface("opticSurface");
        opticSurface->SetType(dielectric_metal);
        opticSurface->SetFinish(polished);
        opticSurface->SetModel(unified);
        G4MaterialPropertiesTable *opticSurfaceMPT = new G4MaterialPropertiesTable();
        opticSurfaceMPT->AddProperty("REFLECTIVITY", sipmLightEnergy, sipmReflectivity, sipmSpectrumSize);
        // If this is defined, then the photons get absorbed at the interface with a 100% eff. If one wants to simulate further the track into the silicon
        // This lines needs commented.
        opticSurfaceMPT->AddProperty("EFFICIENCY", sipmLightEnergy, sipmEfficiency, sipmSpectrumSize);
        opticSurface->SetMaterialPropertiesTable(opticSurfaceMPT);
        //G4LogicalBorderSurface *logicOpticSurface = new G4LogicalBorderSurface("logicOpticSurface", physGlass, physPMT, opticSurface);
        G4LogicalBorderSurface *logicOpticSurface = new G4LogicalBorderSurface("logicOpticSurface", physDetector, physPMT, opticSurface);
    }


    else if(fFlag->preDefinedGeometryFlag == "KRANOSX2") 
    {
        G4VSolid* solidDetectorX = new G4Tubs("solidDetectorX", 0., 0.5 * detectorRadius, 0.5 * detectorHeight, 0.*deg, 360.*deg);
        logicDetectorX1 = new G4LogicalVolume(solidDetectorX, detMat, "logicDetectorX1");
        logicDetectorX2 = new G4LogicalVolume(solidDetectorX, detMat, "logicDetectorX2");
        G4VPhysicalVolume *physDetectorX1 = new G4PVPlacement(0, G4ThreeVector(detectorXOffset, detectorYOffset, detectorZOffset), logicDetectorX1, "physDetectorX1", logicalWorld, false, 0, checkOverlaps);
        G4VisAttributes *detVisAtt = new G4VisAttributes(G4Color(1.0, 1.0, 0.0, 0.9));
        detVisAtt->SetForceSolid(true);
        logicDetectorX1->SetVisAttributes(detVisAtt);
        
        G4OpticalSurface* scintToWorldSurfaceX1 = new G4OpticalSurface("CrystalToVacuumSurfaceX1");
        scintToWorldSurfaceX1->SetType(dielectric_dielectric);
        scintToWorldSurfaceX1->SetFinish(polished);
        scintToWorldSurfaceX1->SetModel(unified);
        new G4LogicalBorderSurface("CrystalToVacuumX1", physDetectorX1, physWorld, scintToWorldSurfaceX1);
        // Define the SiPM
        G4double pmtSize = detectorRadius;
        G4double pmtThickness = 0.5 *cm; // This values is irrelevant so just let hardcoded in sim code
        G4double pmtZ = detectorZOffset + 0.5 * detectorHeight + 0.5 *pmtThickness;
        G4Box *solidPMTX = new G4Box("solidPMT", 0.5 * pmtSize, 0.5 * pmtSize, 0.5 * pmtThickness);
        logicPMTX = new G4LogicalVolume(solidPMTX, pmtMat, "logicPMTX");
        // This was with the glass cover
        //G4VPhysicalVolume *physPMT = new G4PVPlacement(0, G4ThreeVector(0., 0., 16.75 *cm), logicPMT, "physPMT", logicalWorld, false, 0, checkOverlaps);
        G4VPhysicalVolume *physPMTX1 = new G4PVPlacement(0, G4ThreeVector(detectorXOffset, detectorYOffset, pmtZ), logicPMTX, "physPMTX1", logicalWorld, false, 0, checkOverlaps);
        G4VisAttributes *pmtVisAtt = new G4VisAttributes(G4Color(0, 0, 1, 0.5));
        pmtVisAtt->SetForceSolid(true);
        logicPMTX->SetVisAttributes(pmtVisAtt);

        // Define the Scintillator - SiPM optical coupling  Updated to glass cover - SiPM 
        G4OpticalSurface *opticSurfaceX1 = new G4OpticalSurface("opticSurfaceX1");
        opticSurfaceX1->SetType(dielectric_metal);
        opticSurfaceX1->SetFinish(polished);
        opticSurfaceX1->SetModel(unified);
        G4MaterialPropertiesTable *opticSurfaceMPTX1 = new G4MaterialPropertiesTable();
        opticSurfaceMPTX1->AddProperty("REFLECTIVITY", sipmLightEnergy, sipmReflectivity, sipmSpectrumSize);
        // If this is defined, then the photons get absorbed at the interface with a 100% eff. If one wants to simulate further the track into the silicon
        // This lines needs commented.
        opticSurfaceMPTX1->AddProperty("EFFICIENCY", sipmLightEnergy, sipmEfficiency, sipmSpectrumSize);
        opticSurfaceX1->SetMaterialPropertiesTable(opticSurfaceMPTX1);
        G4LogicalBorderSurface *logicOpticSurfaceX1 = new G4LogicalBorderSurface("logicOpticSurfaceX1", physDetectorX1, physPMTX1, opticSurfaceX1);

        G4Tubs *outerCylinderX1 = new G4Tubs("outerCylinderX1", 0., 0.5 * outerRadius, 0.5 * shellHalfHeight, 0.*deg, 360.*deg);
        G4Tubs *innerCylinderX1 = new G4Tubs("innerCylinderX1", 0., 0.5 * innerRadius, shellHalfHeight, 0.*deg, 360.*deg);
        G4SubtractionSolid* hollowShellX1 = new G4SubtractionSolid("hollowShellX1", outerCylinderX1, innerCylinderX1);
        G4Tubs* shellCapX1 = new G4Tubs("shellCapX1", 0., 0.5 * outerRadius, 0.5 * capThickness, 0.*deg, 360.*deg);
        G4UnionSolid* shellWithCapX1 = new G4UnionSolid("shellWithCapX1", hollowShellX1, shellCapX1, nullptr, capOffset);

        G4LogicalVolume *logicShellX1 = new G4LogicalVolume(shellWithCapX1, alMat, "shellWithCapX1");

        // Add the optical properties of aluminum implemented above
        G4LogicalSkinSurface * logicalReflectiveSurfaceX1 = new G4LogicalSkinSurface("logicalReflectiveSurfaceX1", logicShellX1, aluminumSurface);
        G4VPhysicalVolume* physShellX1 = new G4PVPlacement(0, G4ThreeVector(detectorXOffset, detectorYOffset, detectorZOffset), logicShellX1, "physShellX1", logicalWorld, false, 0, checkOverlaps);
        
        G4VisAttributes *shellVisAttX1 = new G4VisAttributes(G4Color(0.2, 0.2, 0.2, 0.3));
        shellVisAttX1->SetForceSolid(true);
        logicShellX1->SetVisAttributes(shellVisAttX1);


        G4VPhysicalVolume *physDetectorX2 = new G4PVPlacement(0, G4ThreeVector(detectorXOffset, detectorYOffset, - detectorZOffset ), logicDetectorX2, "physDetectorX2", logicalWorld, false, 1, checkOverlaps);
        G4VisAttributes *detVisAtt2 = new G4VisAttributes(G4Color(1.0, 1.0, 0.0, 0.9));
        detVisAtt2->SetForceSolid(true);
        logicDetectorX2->SetVisAttributes(detVisAtt2);
        
        G4OpticalSurface* scintToWorldSurfaceX2 = new G4OpticalSurface("CrystalToVacuumSurfaceX2");
        scintToWorldSurfaceX2->SetType(dielectric_dielectric);
        scintToWorldSurfaceX2->SetFinish(polished);
        scintToWorldSurfaceX2->SetModel(unified);
        new G4LogicalBorderSurface("CrystalToVacuumX2", physDetectorX2, physWorld, scintToWorldSurfaceX2);
        // Define the SiPM
        G4VPhysicalVolume *physPMTX2 = new G4PVPlacement(0, G4ThreeVector(detectorXOffset, detectorYOffset, pmtZ - detectorZOffset*2  - detectorHeight - pmtThickness), logicPMTX, "physPMTX2", logicalWorld, false, 1, checkOverlaps);
        G4VisAttributes *pmtVisAtt2 = new G4VisAttributes(G4Color(0, 0, 1, 0.5));
        pmtVisAtt2->SetForceSolid(true);
        logicPMTX->SetVisAttributes(pmtVisAtt2);

        // Define the Scintillator - SiPM optical coupling  Updated to glass cover - SiPM 
        G4OpticalSurface *opticSurfaceX2 = new G4OpticalSurface("opticSurfaceX2");
        opticSurfaceX2->SetType(dielectric_metal);
        opticSurfaceX2->SetFinish(polished);
        opticSurfaceX2->SetModel(unified);
        G4MaterialPropertiesTable *opticSurfaceMPTX2 = new G4MaterialPropertiesTable();
        opticSurfaceMPTX2->AddProperty("REFLECTIVITY", sipmLightEnergy, sipmReflectivity, sipmSpectrumSize);
        // If this is defined, then the photons get absorbed at the interface with a 100% eff. If one wants to simulate further the track into the silicon
        // This lines needs commented.
        opticSurfaceMPTX2->AddProperty("EFFICIENCY", sipmLightEnergy, sipmEfficiency, sipmSpectrumSize);
        opticSurfaceX2->SetMaterialPropertiesTable(opticSurfaceMPTX2);
        G4LogicalBorderSurface *logicOpticSurfaceX2 = new G4LogicalBorderSurface("logicOpticSurfaceX2", physDetectorX2, physPMTX2, opticSurfaceX2);

        G4Tubs *outerCylinderX2 = new G4Tubs("outerCylinderX2", 0., 0.5 * outerRadius, 0.5 * shellHalfHeight, 0.*deg, 360.*deg);
        G4Tubs *innerCylinderX2 = new G4Tubs("innerCylinderX2", 0., 0.5 * innerRadius, shellHalfHeight, 0.*deg, 360.*deg);
        G4SubtractionSolid* hollowShellX2 = new G4SubtractionSolid("hollowShellX2", outerCylinderX2, innerCylinderX2);
        G4Tubs* shellCapX2 = new G4Tubs("shellCapX2", 0., 0.5 * outerRadius, 0.5 * capThickness, 0.*deg, 360.*deg);
        G4UnionSolid* shellWithCapX2 = new G4UnionSolid("shellWithCapX2", hollowShellX2, shellCapX2, nullptr, capOffset);

        G4LogicalVolume *logicShellX2 = new G4LogicalVolume(shellWithCapX2, alMat, "shellWithCapX2");

        G4RotationMatrix *rotation = new G4RotationMatrix();
        // WARNING: Hardcoded values. This part of the simulation is not part of the core MALTA simulation
        // Repurpose as desired on own cost.
        rotation->rotateX(180 * deg);
        

        // Add the optical properties of aluminum implemented above
        G4LogicalSkinSurface * logicalReflectiveSurfaceX2 = new G4LogicalSkinSurface("logicalReflectiveSurfaceX1", logicShellX2, aluminumSurface);
        G4VPhysicalVolume* physShellX2 = new G4PVPlacement(rotation, G4ThreeVector(detectorXOffset, detectorYOffset, - detectorZOffset), logicShellX2, "physShellX2", logicalWorld, false, 0, checkOverlaps);
        
        G4VisAttributes *shellVisAttX2 = new G4VisAttributes(G4Color(0.2, 0.2, 0.2, 0.3));
        shellVisAttX2->SetForceSolid(true);
        logicShellX2->SetVisAttributes(shellVisAttX2);

        // Define Fluorine/ Kalium source
        
        G4double sourceRadius = 1 *cm;
        G4Sphere *solidSource = new G4Sphere("solidSource", 0., sourceRadius, 0., 360. *deg, 0., 180. *deg);
        G4LogicalVolume *logicSource = new G4LogicalVolume(solidSource, matK40, "logicSource");
        //G4VPhysicalVolume *physSource = new G4PVPlacement(0, G4ThreeVector(0., 0., fFlag->beamZOffset *cm), logicSource, "physSource", logicalWorld, false, 0, checkOverlaps);
        // Make it visible
        //G4VisAttributes *sourceVisAtt = new G4VisAttributes(G4Color(1.0, 0.0, 1.0, 0.5));
        //sourceVisAtt->SetForceSolid(true);
        //logicSource->SetVisAttributes(sourceVisAtt);
        
    }

    else if(fFlag->preDefinedGeometryFlag == "KRANOSMULTI")
    //Simplified KRANOS geometry, where only the Scintillator counts are considered. To be expanded to full optical transport later (DONE).
    {
        G4VSolid* solidDetector = nullptr;
        // Usual cylindrical definition of the detector. Switching to G4Box for checks
        if(fFlag->scintillatorGeometry == "cylinder")
        {
            solidDetector = new G4Tubs("solidDetector", 0., 0.5 * detectorRadius, 0.5 * detectorHeight, 0.*deg, 360.*deg);
        }
        else if(fFlag->scintillatorGeometry == "parallelepiped")
        {
            solidDetector = new G4Box("solidDetector", 0.5 * detectorRadius, 0.5 * detectorRadius, 0.5 * detectorHeight);
        }
        else
        {
            G4Exception("PhMattDetectorConstruction::Construct", "InvalidGeometry", FatalException, "Unknown crystal geometry type");
        }
        

        logicDetectorX1   = new G4LogicalVolume(solidDetector, detMat, "logicDetectorX1");
        logicDetectorX2   = new G4LogicalVolume(solidDetector, detMat, "logicDetectorX2");

        G4VisAttributes *detVisAtt = new G4VisAttributes(G4Color(1.0, 1.0, 0.0, 0.5));
        detVisAtt->SetForceSolid(true);
        logicDetectorX1->SetVisAttributes(detVisAtt);
        logicDetectorX2->SetVisAttributes(detVisAtt);

        G4OpticalSurface* scintToWorldSurfaceX1 = new G4OpticalSurface("CrystalToVacuumSurfaceX1");
        scintToWorldSurfaceX1->SetType(dielectric_dielectric);
        scintToWorldSurfaceX1->SetFinish(polished);
        scintToWorldSurfaceX1->SetModel(unified);
        G4OpticalSurface* scintToWorldSurfaceX2 = new G4OpticalSurface("CrystalToVacuumSurfaceX2");
        scintToWorldSurfaceX2->SetType(dielectric_dielectric);
        scintToWorldSurfaceX2->SetFinish(polished);
        scintToWorldSurfaceX2->SetModel(unified);

        // Define the SiPM
        G4double pmtSize = detectorRadius;
        G4double pmtThickness = 0.5 *cm; // This values is irrelevant so just let hardcoded in sim code
        G4double pmtZ = detectorZOffset + 0.5 * detectorHeight + 0.5 *pmtThickness;
        G4Box *solidPMTX = new G4Box("solidPMT", 0.5 * pmtSize, 0.5 * pmtSize, 0.5 * pmtThickness);
        logicPMTX = new G4LogicalVolume(solidPMTX, pmtMat, "logicPMTX");
        G4VisAttributes *pmtVisAtt = new G4VisAttributes(G4Color(0, 0, 1, 0.5));
        pmtVisAtt->SetForceSolid(true);
        logicPMTX->SetVisAttributes(pmtVisAtt);

        // Define the Scintillator - SiPM optical coupling  Updated to glass cover - SiPM 
        G4OpticalSurface *opticSurfaceX1 = new G4OpticalSurface("opticSurfaceX1");
        opticSurfaceX1->SetType(dielectric_metal);
        opticSurfaceX1->SetFinish(polished);
        opticSurfaceX1->SetModel(unified);
        G4MaterialPropertiesTable *opticSurfaceMPTX1 = new G4MaterialPropertiesTable();
        opticSurfaceMPTX1->AddProperty("REFLECTIVITY", sipmLightEnergy, sipmReflectivity, sipmSpectrumSize);
        // If this is defined, then the photons get absorbed at the interface with a 100% eff. If one wants to simulate further the track into the silicon
        // This lines needs commented.
        opticSurfaceMPTX1->AddProperty("EFFICIENCY", sipmLightEnergy, sipmEfficiency, sipmSpectrumSize);
        opticSurfaceX1->SetMaterialPropertiesTable(opticSurfaceMPTX1);

        // Define the Scintillator - SiPM optical coupling  Updated to glass cover - SiPM 
        G4OpticalSurface *opticSurfaceX2 = new G4OpticalSurface("opticSurfaceX2");
        opticSurfaceX2->SetType(dielectric_metal);
        opticSurfaceX2->SetFinish(polished);
        opticSurfaceX2->SetModel(unified);
        G4MaterialPropertiesTable *opticSurfaceMPTX2 = new G4MaterialPropertiesTable();
        opticSurfaceMPTX2->AddProperty("REFLECTIVITY", sipmLightEnergy, sipmReflectivity, sipmSpectrumSize);
        // If this is defined, then the photons get absorbed at the interface with a 100% eff. If one wants to simulate further the track into the silicon
        // This lines needs commented.
        opticSurfaceMPTX2->AddProperty("EFFICIENCY", sipmLightEnergy, sipmEfficiency, sipmSpectrumSize);
        opticSurfaceX2->SetMaterialPropertiesTable(opticSurfaceMPTX2);

        const int N = fFlag->kranosMultiplicity;
        int moduleNum{};
        for(int ix=0; ix<N; ix++)
        {
            for(int iy=0; iy<N; iy++)
            {
                // Looks weird because we center around 0.
                G4double x = (ix - (N-1)/2.0) * detectorRadius + detectorXOffset;
                G4double y = (iy - (N-1)/2.0) * detectorRadius + detectorYOffset;
                G4double z = detectorZOffset;

                G4VPhysicalVolume *physDetectorX1 = new G4PVPlacement(0, G4ThreeVector(x, y, z), logicDetectorX1, "physDetector1X16", logicalWorld, false, moduleNum, checkOverlaps);
                G4VPhysicalVolume *physDetectorX2 = new G4PVPlacement(0, G4ThreeVector(x, y, -z ), logicDetectorX2, "physDetector2X16", logicalWorld, false, N*N + moduleNum, checkOverlaps);
                new G4LogicalBorderSurface("CrystalToVacuumX1", physDetectorX1, physWorld, scintToWorldSurfaceX1);
                new G4LogicalBorderSurface("CrystalToVacuumX2", physDetectorX2, physWorld, scintToWorldSurfaceX2);

                // Define the SiPM
                G4VPhysicalVolume *physPMTX1 = new G4PVPlacement(0, G4ThreeVector(x, y, pmtZ), logicPMTX, "physPMTX1", logicalWorld, false, moduleNum, checkOverlaps);
                G4VPhysicalVolume *physPMTX2 = new G4PVPlacement(0, G4ThreeVector(x, y, pmtZ - detectorZOffset*2  - detectorHeight - pmtThickness), logicPMTX, "physPMTX2", logicalWorld, false, N*N + moduleNum, checkOverlaps);

                // Define the Scintillator - SiPM optical coupling  Updated to glass cover - SiPM 
                G4LogicalBorderSurface *logicOpticSurfaceX1 = new G4LogicalBorderSurface("logicOpticSurfaceX1", physDetectorX1, physPMTX1, opticSurfaceX1);
                G4LogicalBorderSurface *logicOpticSurfaceX2 = new G4LogicalBorderSurface("logicOpticSurfaceX2", physDetectorX2, physPMTX2, opticSurfaceX2);
                //new G4LogicalBorderSurface("CrystalToVacuumX1", physDetectorX16, physWorld, scintToWorldSurface);
                moduleNum++;
            }
        }
    }
    else if(fFlag->preDefinedGeometryFlag == "KRANOSMULTICOMPCAM")
    {
        G4VSolid* solidDetector = nullptr;
        G4VSolid* solidScatterer = nullptr;
        const G4double scattererHeight = fFlag->scattererDepthSize * cm;
        G4double pmtThickness = 0.5 *cm;
        const G4double wrapThickness = fFlag->aluminiumReflective ? capThickness : 0.;
        if (fFlag->aluminiumReflective &&
            (!(wrapThickness > 0.) || !std::isfinite(wrapThickness)))
        {
            G4Exception("PhMattDetectorConstruction::Construct", "InvalidAluminiumThickness",
                        FatalException, "alluminiumThickness must be positive and finite when wrapping is enabled.");
        }
        const G4double modulePitch = detectorRadius + 2. * wrapThickness;
        // Clear gap between the scatterer SiPM and the absorber assembly.
        G4double comptonCameraRelDist = fFlag->comptonCameraRelDist *cm;
        G4double cameraShift = scattererHeight + pmtThickness + wrapThickness + comptonCameraRelDist;
        // Usual cylindrical definition of the detector. Switching to G4Box for checks
        if(fFlag->scintillatorGeometry == "cylinder")
        {
            solidDetector = new G4Tubs("solidDetector", 0., 0.5 * detectorRadius, 0.5 * detectorHeight, 0.*deg, 360.*deg);
            solidScatterer = new G4Tubs("solidScatterer", 0., 0.5 * detectorRadius, 0.5 * scattererHeight, 0.*deg, 360.*deg);
        }
        else if(fFlag->scintillatorGeometry == "parallelepiped")
        {
            solidDetector = new G4Box("solidDetector", 0.5 * detectorRadius, 0.5 * detectorRadius, 0.5 * detectorHeight);
            solidScatterer = new G4Box("solidScatterer", 0.5 * detectorRadius, 0.5 * detectorRadius, 0.5 * scattererHeight);
        }
        else
        {
            G4Exception("PhMattDetectorConstruction::Construct", "InvalidGeometry", FatalException, "Unknown crystal geometry type");
        }
        

        logicDetectorX1   = new G4LogicalVolume(solidDetector, detMat, "logicDetectorX1");
        logicDetectorX2   = new G4LogicalVolume(solidDetector, detMat, "logicDetectorX2");
        G4LogicalVolume *logicScattererX1 = new G4LogicalVolume(solidScatterer, detMat, "logicScattererX1");
        G4LogicalVolume *logicScattererX2 = new G4LogicalVolume(solidScatterer, detMat, "logicScattererX2");

        G4VisAttributes *detVisAtt = new G4VisAttributes(G4Color(1.0, 1.0, 0.0, 0.5));
        detVisAtt->SetForceSolid(true);
        logicDetectorX1->SetVisAttributes(detVisAtt);
        logicDetectorX2->SetVisAttributes(detVisAtt);
        logicScattererX1->SetVisAttributes(detVisAtt);
        logicScattererX2->SetVisAttributes(detVisAtt);

        G4LogicalVolume* logicAbsorberWrap = nullptr;
        G4LogicalVolume* logicScattererWrap = nullptr;
        G4RotationMatrix flipWrap;
        if (fFlag->aluminiumReflective)
        {
            auto* wrapVisAtt = new G4VisAttributes(G4Color(0.5, 0.5, 0.5, 0.25));
            wrapVisAtt->SetForceSolid(true);
            const auto makeWrap = [&](const G4String& name, G4double crystalHeight)
            {
                const G4double halfWidth = 0.5 * detectorRadius;
                const G4double outerHalfWidth = halfWidth + wrapThickness;
                const G4double shellHalfLength = 0.5 * (crystalHeight + wrapThickness);
                G4VSolid* outer = nullptr;
                G4VSolid* cavity = nullptr;
                if (fFlag->scintillatorGeometry == "cylinder")
                {
                    outer = new G4Tubs(name + "Outer", 0., outerHalfWidth,
                                       shellHalfLength, 0., 360. * deg);
                    cavity = new G4Tubs(name + "Cavity", 0., halfWidth,
                                        shellHalfLength, 0., 360. * deg);
                }
                else
                {
                    outer = new G4Box(name + "Outer", outerHalfWidth, outerHalfWidth,
                                      shellHalfLength);
                    cavity = new G4Box(name + "Cavity", halfWidth, halfWidth, shellHalfLength);
                }

                // Cut through the readout end, leaving one foil thickness on the source face.
                auto* solid = new G4SubtractionSolid(name + "Solid", outer, cavity, nullptr,
                                                     G4ThreeVector(0., 0., wrapThickness));
                auto* logical = new G4LogicalVolume(solid, alMat, name);
                new G4LogicalSkinSurface(name + "Surface", logical, aluminumSurface);
                logical->SetVisAttributes(wrapVisAtt);
                return logical;
            };
            logicAbsorberWrap = makeWrap("logicAbsorberAluminiumWrap", detectorHeight);
            logicScattererWrap = makeWrap("logicScattererAluminiumWrap", scattererHeight);
            flipWrap.rotateX(180. * deg);
        }

        const auto placeWrap = [&](G4LogicalVolume* logical, const G4String& name,
                                   const G4VPhysicalVolume* crystal, G4bool negativeSide)
        {
            // Shift inward by half the cap thickness so the readout end is flush.
            const G4double centreShift = negativeSide ? 0.5 * wrapThickness : -0.5 * wrapThickness;
            const auto centre = crystal->GetObjectTranslation() + G4ThreeVector(0., 0., centreShift);
            const G4RotationMatrix rotation = negativeSide ? flipWrap : G4RotationMatrix();
            new G4PVPlacement(G4Transform3D(rotation, centre), logical, name, logicalWorld,
                              false, crystal->GetCopyNo(), checkOverlaps);
        };
        
        G4OpticalSurface* scintToWorldSurfaceX1 = new G4OpticalSurface("CrystalToVacuumSurfaceX1");
        scintToWorldSurfaceX1->SetType(dielectric_dielectric);
        scintToWorldSurfaceX1->SetFinish(polished);
        scintToWorldSurfaceX1->SetModel(unified);
        G4OpticalSurface* scintToWorldSurfaceX2 = new G4OpticalSurface("CrystalToVacuumSurfaceX2");
        scintToWorldSurfaceX2->SetType(dielectric_dielectric);
        scintToWorldSurfaceX2->SetFinish(polished);
        scintToWorldSurfaceX2->SetModel(unified);

        // Define the SiPM
        G4double pmtSize = detectorRadius;
        // The scatterer SiPM thickness is already included in cameraShift.
        if (!(comptonCameraRelDist >= 0.) || !std::isfinite(comptonCameraRelDist))
        {
            G4Exception("PhMattDetectorConstruction::Construct", "InvalidComptonCameraDistance", FatalException, "comptonCameraRelDist must be non-negative (gap between scatterer SiPM and absorber scintillator)");
        }
        G4double pmtZ = detectorZOffset + 0.5 * detectorHeight + 0.5 *pmtThickness + cameraShift;
        // Keep the scatterer front face at the previous detector front face.
        G4double scattererZ = detectorZOffset - 0.5 * detectorHeight + 0.5 * scattererHeight;
        G4double scattererPMTZ = scattererZ + 0.5 * scattererHeight + 0.5 *pmtThickness;
        G4Box *solidPMTX = new G4Box("solidPMT", 0.5 * pmtSize, 0.5 * pmtSize, 0.5 * pmtThickness);
        logicPMTX = new G4LogicalVolume(solidPMTX, pmtMat, "logicPMTX");
        G4VisAttributes *pmtVisAtt = new G4VisAttributes(G4Color(0, 0, 1, 0.5));
        pmtVisAtt->SetForceSolid(true);
        logicPMTX->SetVisAttributes(pmtVisAtt);

        // Define the Scintillator - SiPM optical coupling  Updated to glass cover - SiPM 
        G4OpticalSurface *opticSurfaceX1 = new G4OpticalSurface("opticSurfaceX1");
        opticSurfaceX1->SetType(dielectric_metal);
        opticSurfaceX1->SetFinish(polished);
        opticSurfaceX1->SetModel(unified);
        G4MaterialPropertiesTable *opticSurfaceMPTX1 = new G4MaterialPropertiesTable();
        opticSurfaceMPTX1->AddProperty("REFLECTIVITY", sipmLightEnergy, sipmReflectivity, sipmSpectrumSize);
        // If this is defined, then the photons get absorbed at the interface with a 100% eff. If one wants to simulate further the track into the silicon
        // This lines needs commented.
        opticSurfaceMPTX1->AddProperty("EFFICIENCY", sipmLightEnergy, sipmEfficiency, sipmSpectrumSize);
        opticSurfaceX1->SetMaterialPropertiesTable(opticSurfaceMPTX1);

        // Define the Scintillator - SiPM optical coupling  Updated to glass cover - SiPM 
        G4OpticalSurface *opticSurfaceX2 = new G4OpticalSurface("opticSurfaceX2");
        opticSurfaceX2->SetType(dielectric_metal);
        opticSurfaceX2->SetFinish(polished);
        opticSurfaceX2->SetModel(unified);
        G4MaterialPropertiesTable *opticSurfaceMPTX2 = new G4MaterialPropertiesTable();
        opticSurfaceMPTX2->AddProperty("REFLECTIVITY", sipmLightEnergy, sipmReflectivity, sipmSpectrumSize);
        // If this is defined, then the photons get absorbed at the interface with a 100% eff. If one wants to simulate further the track into the silicon
        // This lines needs commented.
        opticSurfaceMPTX2->AddProperty("EFFICIENCY", sipmLightEnergy, sipmEfficiency, sipmSpectrumSize);
        opticSurfaceX2->SetMaterialPropertiesTable(opticSurfaceMPTX2);

        const int N = fFlag->kranosMultiplicity;
        int moduleNum{};
        for(int ix=0; ix<N; ix++)
        {
            for(int iy=0; iy<N; iy++)
            {
                // Looks weird because we center around 0.
                G4double x = (ix - (N-1)/2.0) * modulePitch + detectorXOffset;
                G4double y = (iy - (N-1)/2.0) * modulePitch + detectorYOffset;
                G4double z = detectorZOffset + cameraShift;

                G4VPhysicalVolume *physDetectorX1 = new G4PVPlacement(0, G4ThreeVector(x, y, z), logicDetectorX1, "physDetector1X16", logicalWorld, false, moduleNum, checkOverlaps);
                G4VPhysicalVolume *physDetectorX2 = new G4PVPlacement(0, G4ThreeVector(x, y, -z ), logicDetectorX2, "physDetector2X16", logicalWorld, false, N*N + moduleNum, checkOverlaps);
                new G4LogicalBorderSurface("CrystalToVacuumX1", physDetectorX1, physWorld, scintToWorldSurfaceX1);
                new G4LogicalBorderSurface("CrystalToVacuumX2", physDetectorX2, physWorld, scintToWorldSurfaceX2);

                // Define the SiPM
                G4VPhysicalVolume *physPMTX1 = new G4PVPlacement(0, G4ThreeVector(x, y, pmtZ), logicPMTX, "physPMTX1", logicalWorld, false, moduleNum, checkOverlaps);
                G4VPhysicalVolume *physPMTX2 = new G4PVPlacement(0, G4ThreeVector(x, y, -pmtZ), logicPMTX, "physPMTX2", logicalWorld, false, N*N + moduleNum, checkOverlaps);

                // Define the Scintillator - SiPM optical coupling  Updated to glass cover - SiPM 
                G4LogicalBorderSurface *logicOpticSurfaceX1 = new G4LogicalBorderSurface("logicOpticSurfaceX1", physDetectorX1, physPMTX1, opticSurfaceX1);
                G4LogicalBorderSurface *logicOpticSurfaceX2 = new G4LogicalBorderSurface("logicOpticSurfaceX2", physDetectorX2, physPMTX2, opticSurfaceX2);
                // Add the scatterer layer with the same topology and optical properties.
                // Keep physical names compatible with existing hit/boundary checks; copy numbers identify the layer.
                /**/
                G4VPhysicalVolume *physScattererX1 = new G4PVPlacement(0, G4ThreeVector(x, y, scattererZ), logicScattererX1, "physDetector1X16", logicalWorld, false, 2*N*N + moduleNum, checkOverlaps);
                G4VPhysicalVolume *physScattererX2 = new G4PVPlacement(0, G4ThreeVector(x, y, -scattererZ), logicScattererX2, "physDetector2X16", logicalWorld, false, 3*N*N + moduleNum, checkOverlaps);
                new G4LogicalBorderSurface("ScattererToVacuumX1", physScattererX1, physWorld, scintToWorldSurfaceX1);
                new G4LogicalBorderSurface("ScattererToVacuumX2", physScattererX2, physWorld, scintToWorldSurfaceX2);

                G4VPhysicalVolume *physScattererPMTX1 = new G4PVPlacement(0, G4ThreeVector(x, y, scattererPMTZ), logicPMTX, "physPMTX1", logicalWorld, false, 2*N*N + moduleNum, checkOverlaps);
                G4VPhysicalVolume *physScattererPMTX2 = new G4PVPlacement(0, G4ThreeVector(x, y, -scattererPMTZ), logicPMTX, "physPMTX2", logicalWorld, false, 3*N*N + moduleNum, checkOverlaps);
                new G4LogicalBorderSurface("logicScattererOpticSurfaceX1", physScattererX1, physScattererPMTX1, opticSurfaceX1);
                new G4LogicalBorderSurface("logicScattererOpticSurfaceX2", physScattererX2, physScattererPMTX2, opticSurfaceX2);

                if (fFlag->aluminiumReflective)
                {
                    placeWrap(logicAbsorberWrap, "physAbsorberAluminiumWrapX1", physDetectorX1, false);
                    placeWrap(logicAbsorberWrap, "physAbsorberAluminiumWrapX2", physDetectorX2, true);
                    placeWrap(logicScattererWrap, "physScattererAluminiumWrapX1", physScattererX1, false);
                    placeWrap(logicScattererWrap, "physScattererAluminiumWrapX2", physScattererX2, true);
                }
                
                //new G4LogicalBorderSurface("CrystalToVacuumX1", physDetectorX16, physWorld, scintToWorldSurface);
                moduleNum++;
            }
        }
    }
    else if (fFlag->preDefinedGeometryFlag == "FullThreeAxisKRANOSMULTICOMPCAM")
    {
        constexpr char where[] = "PhMattDetectorConstruction::Construct";
        constexpr G4int pairs = 3;
        const G4double neckRadius = 5.5 * cm;
        const G4int n = fFlag->kranosMultiplicity;
        const G4double width = detectorRadius;  // Full crystal width or diameter
        const G4double absorberHeight = detectorHeight;
        const G4double scattererHeight = fFlag->scattererDepthSize * cm;
        const G4double pmtThickness = 0.5 * cm;
        const G4double foil = fFlag->aluminiumReflective ? fFlag->alluminiumThickness * cm : 0.;
        const G4double gap = fFlag->comptonCameraRelDist * cm;
        const G4double distance = detectorZOffset;
        const G4ThreeVector origin(detectorXOffset, detectorYOffset, 0.);

        if (n < 1 || 1LL*n*n > std::numeric_limits<G4int>::max() / (4*pairs) ||
            !(width > 0. && absorberHeight > 0. && scattererHeight > 0. && gap >= 0.) ||
            (fFlag->aluminiumReflective && !(foil > 0.)) || !std::isfinite(origin.mag2()))
        {
            G4Exception(where, "InvalidDimensions", FatalException,
                        "Check tile count, crystal dimensions, foil, gap and offsets.");
            return nullptr;
        }

        const bool cylinder = fFlag->scintillatorGeometry == "cylinder";
        if (!cylinder && fFlag->scintillatorGeometry != "parallelepiped")
        {
            G4Exception(where, "InvalidGeometry", FatalException, "Unknown scintillatorGeometry.");
            return nullptr;
        }

        const G4double pitch = width + 2.*foil;
        const G4double front = distance - 0.5*absorberHeight - foil;
        const G4double scattererZ = front + foil + 0.5*scattererHeight;
        const G4double scattererPMTZ = scattererZ + 0.5*(scattererHeight + pmtThickness);
        const G4double absorberZ = distance + scattererHeight + pmtThickness + foil + gap;
        const G4double absorberPMTZ = absorberZ + 0.5*(absorberHeight + pmtThickness);
        const G4double back = absorberPMTZ + 0.5*pmtThickness;
        const G4double halfWidth = 0.5*n*pitch;

        if (!(front > 0. && back > front && std::isfinite(back) && std::isfinite(halfWidth)))
        {
            G4Exception(where, "InvalidEnvelope", FatalException,
                        "Check detectorZOffset and head dimensions.");
            return nullptr;
        }

        // Local x and y span the detector plane. Local z is the positive head's axis.
        const auto pairRotation = [](G4int pair) {
            const G4double phi = pair * 120.*deg;
            const G4ThreeVector radial(std::cos(phi), std::sin(phi), 0.);
            const G4ThreeVector u(-radial.y(), radial.x(), 0.);
            const G4ThreeVector w = std::sqrt(2./3.)*radial
                                + G4ThreeVector(0., 0., 1./std::sqrt(3.));
            return G4RotationMatrix(u, w.cross(u), w);
        };

        // Find the closest point of any head envelope to the world z axis.
        G4double closest = std::numeric_limits<G4double>::infinity();
        for (G4int pair = 0; pair < pairs; ++pair)
        {
            const auto frame = pairRotation(pair);
            for (G4int sign : {-1, 1})
            {
                const auto w = sign*frame.colZ();
                const auto radial = G4ThreeVector(w.x(), w.y(), 0.).unit();
                const G4double offset = origin.dot(radial);
                const G4double edge = halfWidth*std::abs(w.z());
                const G4double lo = offset + front*w.perp() - edge;
                const G4double hi = offset + back*w.perp() + edge;
                const G4double dr = std::max({0., lo, -hi});
                const G4double du = std::max(0., std::abs(origin.dot(frame.colX())) - halfWidth);
                closest = std::min(closest, std::hypot(dr, du));
            }
        }

        const G4double clearance = closest - neckRadius;
        if (!(clearance > 0.))
        {
            G4ExceptionDescription message;
            message << "Radial clearance to neck = " << clearance/mm
                    << " mm. Check detectorZOffset and array width.";
            G4Exception(where, "NeckClearance", FatalException, message);
            return nullptr;
        }
        G4cout << "FullThreeAxisKRANOSMULTICOMPCAM: six heads, neck diameter "
            << 2.*neckRadius/mm << " mm, radial clearance " << clearance/mm << " mm." << G4endl;

        const auto prism = [cylinder](const G4String& name, G4double halfXY,
                                    G4double halfZ) -> G4VSolid* {
            if (cylinder) return new G4Tubs(name, 0., halfXY, halfZ, 0., CLHEP::twopi);
            return new G4Box(name, halfXY, halfXY, halfZ);
        };
        const auto appearance = [](const G4Colour& colour) {
            auto* style = new G4VisAttributes(colour);
            style->SetForceSolid(true);
            return style;
        };

        auto* crystalStyle = appearance(G4Colour(1., 1., 0., 0.5));
        auto* absorberSolid = prism("solidDetector", 0.5*width, 0.5*absorberHeight);
        auto* scattererSolid = prism("solidScatterer", 0.5*width, 0.5*scattererHeight);
        std::array<G4LogicalVolume*, 2> absorber{}, scatterer{};

        for (G4int side = 0; side < 2; ++side)
        {
            const G4String suffix = side == 0 ? "X1" : "X2";
            absorber[side] = new G4LogicalVolume(absorberSolid, detMat, "logicDetector" + suffix);
            scatterer[side] = new G4LogicalVolume(scattererSolid, detMat, "logicScatterer" + suffix);
            absorber[side]->SetVisAttributes(crystalStyle);
            scatterer[side]->SetVisAttributes(crystalStyle);
        }

        auto* sipmSolid = new G4Box("solidPMT", 0.5*width, 0.5*width, 0.5*pmtThickness);
        auto* sipm = new G4LogicalVolume(sipmSolid, pmtMat, "logicPMTX");
        sipm->SetVisAttributes(appearance(G4Colour(0., 0., 1., 0.5)));

        G4LogicalVolume* absorberWrap = nullptr;
        G4LogicalVolume* scattererWrap = nullptr;
        G4RotationMatrix flipWrap;
        if (fFlag->aluminiumReflective)
        {
            auto* wrapStyle = appearance(G4Colour(0.5, 0.5, 0.5, 0.25));
            const auto wrap = [&](const G4String& name, G4double height) {
                const G4double halfZ = 0.5*(height + foil);
                auto* outer = prism(name + "Outer", 0.5*width + foil, halfZ);
                auto* cavity = prism(name + "Cavity", 0.5*width, halfZ);
                auto* shell = new G4SubtractionSolid(name + "Solid", outer, cavity,
                                                    nullptr, G4ThreeVector(0., 0., foil));
                auto* logical = new G4LogicalVolume(shell, alMat, name);
                new G4LogicalSkinSurface(name + "Surface", logical, aluminumSurface);
                logical->SetVisAttributes(wrapStyle);
                return logical;
            };
            absorberWrap = wrap("logicAbsorberAluminiumWrap", absorberHeight);
            scattererWrap = wrap("logicScattererAluminiumWrap", scattererHeight);
            flipWrap.rotateX(180.*deg);
        }

        const G4int tiles = n*n;
        for (G4int side = 0; side < 2; ++side)
        {
            const G4bool plus = side == 0;
            const G4int sign = plus ? 1 : -1;
            const G4String suffix = plus ? "X1" : "X2";
            const G4String crystalName = plus ? "physDetector1X16" : "physDetector2X16";

            auto* toWorld = new G4OpticalSurface("CrystalToVacuumSurface" + suffix);
            toWorld->SetType(dielectric_dielectric);
            toWorld->SetFinish(polished);
            toWorld->SetModel(unified);

            auto* toSiPM = new G4OpticalSurface("opticSurface" + suffix);
            toSiPM->SetType(dielectric_metal);
            toSiPM->SetFinish(polished);
            toSiPM->SetModel(unified);
            auto* mpt = new G4MaterialPropertiesTable;
            mpt->AddProperty("REFLECTIVITY", sipmLightEnergy, sipmReflectivity, sipmSpectrumSize);
            mpt->AddProperty("EFFICIENCY", sipmLightEnergy, sipmEfficiency, sipmSpectrumSize);
            toSiPM->SetMaterialPropertiesTable(mpt);

            for (G4int pair = 0; pair < pairs; ++pair)
            {
                const auto frame = pairRotation(pair);
                const auto outward = sign * frame.colZ();
                const auto wrapRotation = plus ? frame : frame * flipWrap;
                const G4int base = (4*pair + side)*tiles;

                const auto placeLayer = [&](const G4ThreeVector& tileCentre, G4int copy,
                                            G4LogicalVolume* crystal, G4LogicalVolume* wrap,
                                            G4double z, G4double pmtZ, const G4String& worldBorder,
                                            const G4String& sipmBorder, const G4String& foilName) {
                    const auto centre = tileCentre + z*outward;
                    auto* crystalPV = new G4PVPlacement(G4Transform3D(frame, centre),
                        crystal, crystalName, logicalWorld, false, copy, checkOverlaps);
                    auto* sipmPV = new G4PVPlacement(G4Transform3D(frame, tileCentre + pmtZ*outward),
                        sipm, "physPMT" + suffix, logicalWorld, false, copy, checkOverlaps);
                    new G4LogicalBorderSurface(worldBorder + suffix, crystalPV, physWorld, toWorld);
                    new G4LogicalBorderSurface(sipmBorder + suffix, crystalPV, sipmPV, toSiPM);
                    if (wrap)
                        new G4PVPlacement(G4Transform3D(wrapRotation, centre - 0.5*foil*outward),
                            wrap, foilName + suffix, logicalWorld, false, copy, checkOverlaps);
                };

                for (G4int ix = 0; ix < n; ++ix)
                {
                    for (G4int iy = 0; iy < n; ++iy)
                    {
                        const G4double u = (ix - 0.5*(n - 1))*pitch;
                        const G4double v = (iy - 0.5*(n - 1))*pitch;
                        const auto centre = origin + frame*G4ThreeVector(u, v, 0.);
                        const G4int copy = base + ix*n + iy;

                        placeLayer(centre, copy, absorber[side], absorberWrap, absorberZ, absorberPMTZ,
                                "CrystalToVacuum", "logicOpticSurface", "physAbsorberAluminiumWrap");
                        placeLayer(centre, copy + 2*tiles, scatterer[side], scattererWrap,
                                scattererZ, scattererPMTZ, "ScattererToVacuum",
                                "logicScattererOpticSurface", "physScattererAluminiumWrap");
                    }
                }
            }
        }

        logicDetectorX1 = absorber[0];
        logicDetectorX2 = absorber[1];
        logicPMTX = sipm;
    }
    else if(fFlag->preDefinedGeometryFlag == "LED")
    {
        G4double pmtSize = detectorRadius;
        G4double pmtThickness = 0.5 *cm; // This values is irrelevant so just let hardcoded in sim code
        G4double pmtZ = detectorZOffset + 0.5 *pmtThickness;

        // Define a vacuum thin layer on top of the SiPM to define the optical boundary not with the world volume
        G4double virtualVolumeThickness = 2 *cm;
        G4Box *solidVirtual = new G4Box("solidVirtual", 0.5 * pmtSize, 0.5 * pmtSize, 0.5 * virtualVolumeThickness);
        logicVirtual = new G4LogicalVolume(solidVirtual, worldMat, "logicVirtual");
        G4VPhysicalVolume *physVirtual = new G4PVPlacement(0, G4ThreeVector(detectorXOffset, detectorYOffset, pmtZ - (0.5 * pmtThickness) - (0.5 * virtualVolumeThickness) ),
                                                           logicVirtual, "physVirtual", logicalWorld, false, true);

        G4VisAttributes *virtualVisAtt = new G4VisAttributes(G4Color(0, 1, 1, 0.5));
        virtualVisAtt->SetForceSolid(true);
        logicVirtual->SetVisAttributes(virtualVisAtt);

        // Define the SiPM
        G4Box *solidPMT = new G4Box("solidPMT", 0.5 * pmtSize, 0.5 * pmtSize, 0.5 * pmtThickness);
        logicPMT = new G4LogicalVolume(solidPMT, pmtMat, "logicPMT");
        // This was with the glass cover
        //G4VPhysicalVolume *physPMT = new G4PVPlacement(0, G4ThreeVector(0., 0., 16.75 *cm), logicPMT, "physPMT", logicalWorld, false, 0, checkOverlaps);
        G4VPhysicalVolume *physPMT = new G4PVPlacement(0, G4ThreeVector(detectorXOffset, detectorYOffset, pmtZ), logicPMT, "physPMT", logicalWorld, false, 0, checkOverlaps);
        G4VisAttributes *pmtVisAtt = new G4VisAttributes(G4Color(0, 0, 1, 0.5));
        pmtVisAtt->SetForceSolid(true);
        logicPMT->SetVisAttributes(pmtVisAtt);


        // Define the world volume - virtual optical coupling to ensure no absorption
        G4OpticalSurface *vacuumSurface = new G4OpticalSurface("vacuumSurface");
        vacuumSurface->SetType(dielectric_dielectric);
        vacuumSurface->SetFinish(polished);
        vacuumSurface->SetModel(unified);

        G4MaterialPropertiesTable* mptVacuum = new G4MaterialPropertiesTable();
        // Set REFLECTIVITY = 0 and EFFICIENCY = 0 to allow full transmission
        G4double energies[] = {0.0 * eV, 10.0 * eV};
        G4double zeros[] = {0., 0.};
        G4double transmittance[] = {1., 1.};
        mptVacuum->AddProperty("REFLECTIVITY", energies, zeros, 2);
        mptVacuum->AddProperty("EFFICIENCY", energies, zeros, 2);
        mptVacuum->AddProperty("TRANSMITTANCE", energies, transmittance, 2);
        vacuumSurface->SetMaterialPropertiesTable(mptVacuum);
        mptVacuum->DumpTable();
        new G4LogicalBorderSurface("worldVirtualSurface", physWorld, physVirtual, vacuumSurface);
        //new G4LogicalSkinSurface("worldVirtualSurface", logicVirtual, vacuumSurface);

        // Define the Virtual volume - SiPM optical coupling  
        G4OpticalSurface *opticSurface = new G4OpticalSurface("opticSurface");
        opticSurface->SetType(dielectric_metal);
        // If the finish is set to polished the optical surface is ignored for some unodly reason
        opticSurface->SetFinish(ground);
        opticSurface->SetModel(unified);
        G4MaterialPropertiesTable *opticSurfaceMPT = new G4MaterialPropertiesTable();
        //G4double reflectivity[] = {0., 0.}; // allow transmission
        opticSurfaceMPT->AddProperty("REFLECTIVITY", sipmLightEnergy, sipmReflectivity, sipmSpectrumSize);
        // If this is defined, then the photons get absorbed at the interface with a 100% eff. If one wants to simulate further the track into the silicon
        // This lines needs commented.
        opticSurfaceMPT->AddProperty("EFFICIENCY", sipmLightEnergy, sipmEfficiency, sipmSpectrumSize);
        opticSurface->SetMaterialPropertiesTable(opticSurfaceMPT);
        G4LogicalBorderSurface *logicOpticSurface = new G4LogicalBorderSurface("logicOpticSurface", physVirtual, physPMT, opticSurface);
    }
    


    ///////////////////////////////////////////////////////
    //////////"Infinitely" large crystal///////////////////
    ///////////////////////////////////////////////////////
    else if(fFlag->preDefinedGeometryFlag == "PHYSCHECK") 
    {

        G4Tubs *solidDetector = new G4Tubs("soliDDetector", 0., 0.5 * detectorRadius, 0.5 * detectorHeight, 0.*deg, 360.*deg);

        logicDetector = new G4LogicalVolume(solidDetector, detMat, "logicDetector");
        G4VPhysicalVolume *physDetector = new G4PVPlacement(0, G4ThreeVector(detectorXOffset, detectorYOffset, detectorZOffset), logicDetector, "physDetector", logicalWorld, false, 0, checkOverlaps);

        G4VisAttributes *detVisAtt = new G4VisAttributes(G4Color(1.0, 1.0, 0.0, 0.9));
        detVisAtt->SetForceSolid(true);
        logicDetector->SetVisAttributes(detVisAtt);

        
    }
    if (fFlag->sourceGeometryFlag == "K")
    {
        const G4double sourceRadius = fFlag->sourceRadius *cm;
        const G4double sourceXOffset = fFlag->sourceXOffset *cm;
        const G4double sourceYOffset = fFlag->sourceYOffset *cm;
        const G4double sourceZOffset = fFlag->sourceZOffset *cm;

        // Define Fluorine/ Kalium source
        G4Sphere *solidSource = new G4Sphere("solidSource", 0., sourceRadius, 0., 360. *deg, 0., 180. *deg);
        G4LogicalVolume *logicSource = new G4LogicalVolume(solidSource, matK40, "logicSource");
        G4VPhysicalVolume *physSource = new G4PVPlacement(0, G4ThreeVector(sourceXOffset, sourceYOffset, sourceZOffset), logicSource, "physSource", logicalWorld, false, 0, checkOverlaps);
        // Make it visible
        G4VisAttributes *sourceVisAtt = new G4VisAttributes(G4Color(1.0, 0.0, 1.0, 0.5));
        sourceVisAtt->SetForceSolid(true);
        logicSource->SetVisAttributes(sourceVisAtt);
    }

    return physWorld;
}

void PhMattDetectorConstruction::ConstructSDandField()
{
    
    
    //PhMattSensitiveDetector *sensGlass = new PhMattSensitiveDetector("SensitiveGlass");
    //PhMattSensitiveDetector *sensPMT = new PhMattSensitiveDetector("SensitivePMT");
    // Ensure that methods initialize at end of event
    //G4SDManager::GetSDMpointer()->AddNewDetector(sensDet);
    //G4SDManager::GetSDMpointer()->AddNewDetector(sensGlass);
    //G4SDManager::GetSDMpointer()->AddNewDetector(sensPMT);
    
    //logicGlass->SetSensitiveDetector(sensGlass);
    //logicPMT->SetSensitiveDetector(sensPMT);
    const auto& geometry = fFlag->preDefinedGeometryFlag;
    const bool useComptonSD = geometry == "KRANOSMULTICOMPCAM" || geometry == "FullThreeAxisKRANOSMULTICOMPCAM";

    if (geometry != "DEBUG" && geometry != "LED" &&
    geometry != "KRANOSX2" && geometry != "KRANOSMULTI" && !useComptonSD)
    {
        PhMattSensitiveDetector *sensDet = new PhMattSensitiveDetector("SensitiveDetector", fFlag);
        G4SDManager::GetSDMpointer()->AddNewDetector(sensDet);
        logicDetector->SetSensitiveDetector(sensDet);
    }

    if(fFlag->preDefinedGeometryFlag == "KRANOS" || fFlag->preDefinedGeometryFlag == "LED") 
    {
        //PhMattSensitiveDetector *sensGlass = new PhMattSensitiveDetector("SensitiveGlass");
        PhMattSensitiveDetector *sensPMT = new PhMattSensitiveDetector("SensitivePMT", fFlag);
        //G4SDManager::GetSDMpointer()->AddNewDetector(sensGlass);
        G4SDManager::GetSDMpointer()->AddNewDetector(sensPMT);    
        //logicGlass->SetSensitiveDetector(sensGlass);
        logicPMT->SetSensitiveDetector(sensPMT);
    }

    if(fFlag->preDefinedGeometryFlag == "KRANOSX2")
    {
        PhMattSensitiveDetector *sensPMTX1 = new PhMattSensitiveDetector("SensitivePMTX1", fFlag);
        G4SDManager::GetSDMpointer()->AddNewDetector(sensPMTX1);
        logicPMTX->SetSensitiveDetector(sensPMTX1);
        PhMattSensitiveDetector *sensDetX1 = new PhMattSensitiveDetector("SensitiveDetectorX1", fFlag);
        G4SDManager::GetSDMpointer()->AddNewDetector(sensDetX1);
        logicDetectorX1->SetSensitiveDetector(sensDetX1);   

        PhMattSensitiveDetector *sensDetX2 = new PhMattSensitiveDetector("SensitiveDetectorX2", fFlag);
        G4SDManager::GetSDMpointer()->AddNewDetector(sensDetX2);
        logicDetectorX2->SetSensitiveDetector(sensDetX2);        
    }

    if(fFlag->preDefinedGeometryFlag == "KRANOSMULTI")
    {
        PhMattSensitiveDetector *sensPMTX1 = new PhMattSensitiveDetector("SensitivePMTX1", fFlag);
        G4SDManager::GetSDMpointer()->AddNewDetector(sensPMTX1);
        logicPMTX->SetSensitiveDetector(sensPMTX1);

        auto sensDet1 = new PhMattSensitiveDetector("SensitiveDetector1X16", fFlag);
        G4SDManager::GetSDMpointer()->AddNewDetector(sensDet1);
        logicDetectorX1->SetSensitiveDetector(sensDet1);

        auto sensDet2 = new PhMattSensitiveDetector("SensitiveDetector2X16", fFlag);
        G4SDManager::GetSDMpointer()->AddNewDetector(sensDet2);
        logicDetectorX2->SetSensitiveDetector(sensDet2);
    }
    if(useComptonSD)
    {
        // All absorber and scatterer SiPMs share this logical volume.
        auto sensPMTX1 = new PhMattSensitiveDetector("SensitivePMTX1", fFlag);
        G4SDManager::GetSDMpointer()->AddNewDetector(sensPMTX1);
        logicPMTX->SetSensitiveDetector(sensPMTX1);

        // Positive-z absorber and scatterer.
        auto sensDet1 = new PhMattSensitiveDetector("SensitiveDetector1X16", fFlag);
        G4SDManager::GetSDMpointer()->AddNewDetector(sensDet1);
        logicDetectorX1->SetSensitiveDetector(sensDet1);
        SetSensitiveDetector("logicScattererX1", sensDet1);

        // Negative-z absorber and scatterer.
        auto sensDet2 = new PhMattSensitiveDetector("SensitiveDetector2X16", fFlag);
        G4SDManager::GetSDMpointer()->AddNewDetector(sensDet2);
        logicDetectorX2->SetSensitiveDetector(sensDet2);
        SetSensitiveDetector("logicScattererX2", sensDet2);
    }

    if(fFlag->preDefinedGeometryFlag == "LED")
    {
        PhMattSensitiveDetector *sensVirtual = new PhMattSensitiveDetector("SensitiveVirtual", fFlag);
        G4SDManager::GetSDMpointer()->AddNewDetector(sensVirtual);
        logicVirtual->SetSensitiveDetector(sensVirtual);
    }
}



std::vector<PhMattDetectorConstruction::VolumeInfo> PhMattDetectorConstruction::ReturnPhysicalVolumePositionsAndSizes(G4VPhysicalVolume* physVol, const G4Transform3D& parentTransform) 
// This method serves primarily as a tool to check the defined volumes placement and dimensions. Intended uses: check against primary, manual overlap check
{  
    // Get this volume’s full transform to world
    G4Transform3D globalTransform = parentTransform * G4Transform3D(physVol->GetObjectRotationValue(), physVol->GetObjectTranslation());
    // Extract translation component (global position) relative to the world origin
    G4ThreeVector globalPosition = globalTransform.getTranslation();
    // Invoke the solid volume for dimension information
    G4VSolid* solid = physVol->GetLogicalVolume()->GetSolid();
    // populate the return struct
    std::string volumeName = physVol->GetName();
    std::string shapeName;
    std::vector<VolumeInfo> returnInfo;
    G4ThreeVector volumeDimensions(0, 0, 0);

    if (auto* box = dynamic_cast<G4Box*>(solid)) {
        
        G4double dX = box->GetXHalfLength() * 2;
        G4double dY = box->GetYHalfLength() * 2;
        G4double dZ = box->GetZHalfLength() * 2;
       shapeName = "G4Box";
       volumeDimensions.setX(dX);
       volumeDimensions.setY(dY);
       volumeDimensions.setZ(dZ);
    } else if (auto* cyl = dynamic_cast<G4Tubs*>(solid)) {
        G4double iR = cyl->GetInnerRadius();
        G4double oR = cyl->GetOuterRadius();
        G4double dH = cyl->GetZHalfLength() *2;
       shapeName = "G4Tubs";
       volumeDimensions.setX(oR);
       volumeDimensions.setY(oR);
       volumeDimensions.setZ(dH);
    } else if (auto* sphere = dynamic_cast<G4Sphere*>(solid)) {
        
        G4double iR = sphere->GetInnerRadius();
        G4double oR = sphere->GetOuterRadius();
       shapeName = "G4Sphere";
       volumeDimensions.setX(oR);
       volumeDimensions.setY(oR);
       volumeDimensions.setZ(oR);
    } else if (solid) {
        shapeName = solid->GetEntityType() + " (dimensions not handled)";
    } else {
        shapeName = "  Shape: unknown (null solid)";
    }
    returnInfo.push_back({globalPosition, volumeDimensions, shapeName, volumeName});
    auto* logical = physVol->GetLogicalVolume();
    for (int i = 0; i < logical->GetNoDaughters(); ++i) 
    {
        G4VPhysicalVolume* daughter = logical->GetDaughter(i);
        auto daughterResults = ReturnPhysicalVolumePositionsAndSizes(daughter, globalTransform);
        returnInfo.insert(returnInfo.end(), daughterResults.begin(), daughterResults.end());
    }

    return returnInfo;


}
