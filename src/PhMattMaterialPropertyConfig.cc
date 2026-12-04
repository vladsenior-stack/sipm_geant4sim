#include "PhMattMaterialPropertyConfig.hh"
// Constant structs for different crystals. Easy swap between materials
//    std::string name;
//    std::array<G4double, 2> lightEnergy;
//    std::array<double, 2> yield;
//    G4double scintillationYield;
//    double resolutionScale;
//    G4double scintillationTimeConstant;
//    double scintillationYield1;
//    std::array<double, 2> RIndex;
//    std::array<G4double, 2> absLength;
//   std::array<double, 2> efficiency;
//    std::array<double, 2> reflectivity;
//    G4SurfaceType surfaceType;
//    G4OpticalSurfaceFinish surfaceFinish;
//    G4OpticalSurfaceModel surfaceModel;

const MaterialConfig NaI = 
{
    "G4_SODIUM_IODIDE",
    {2.25 *eV, 3.81 *eV},
    {1.0, 1.0},
    55000./MeV, // 55000 
    1.0,
    230.*ns,
    1.0,
    {1.85, 1.85},
    {50 *cm, 50 *cm},
    {0, 0}, // N.A.
    {0, 0}, // N.A.
    dielectric_dielectric, // N.A.
    polished, // N.A.
    unified // N.A.
};

const MaterialConfig CeBr = 
{
    "G4_CERIUM_BROMIDE",
    {2.6 *eV, 3.81 *eV},
    {1.0, 1.0},
    60000./MeV, // 50000
    1.0,
    19.*ns,
    1.0,
    {2.09, 2.09},
    {50 *cm, 50 *cm},
    {0, 0}, // N.A.
    {0, 0}, // N.A.
    dielectric_dielectric, // N.A.
    polished, // N.A.
    unified // N.A.
};

const MaterialConfig LYSO = 
{
    "G4_LANTHANUM_YTTRIUM_OXIDE",
    {1.9 *eV, 3.54 *eV},
    {1.0, 1.0},
    33200./MeV,//33200./MeV,
    1.0,
    36.*ns,
    1.0,
    {1.81, 1.81},
    {50 *cm, 50 *cm},
    {0, 0}, // N.A.
    {0, 0}, // N.A.
    dielectric_dielectric, // N.A.
    polished, // N.A.
    unified // N.A.
};

const MaterialConfig CustomMaterial =
{
    "G4_LANTHANUM_YTTRIUM_OXIDE", // By default use LYSO
    {1.9 *eV, 3.54 *eV},
    {1.0, 1.0},
    1./MeV,//33200./MeV,
    1.0,
    36.*ns,
    1.0,
    {1.81, 1.81},
    {50 *cm, 50 *cm},
    {0, 0}, // N.A.
    {0, 0}, // N.A.
    dielectric_dielectric, // N.A.
    polished, // N.A.
    unified // N.A.
};

const MaterialConfig Al =
{
    "G4_Al",
    {1.5 * eV, 3.5 * eV},
    {0, 0}, // N.A.
    0.0, // N.A.
    0.0, // N.A.
    0.0, // N.A.
    0.0, // N.A.
    {0.,0.}, // N.A.
    {0.,0.}, // N.A.
    {0.,0.}, // Efficiency
    {0.92, 0.92}, // Reflectivity
    dielectric_metal, // Surface Type
    polished, // Finish
    unified // Model
};


const IonConfig K40 = 
{
    19, // Z
    40, // A
    0. , // charge
    0. , // energy
    20 // half-life
};

const IonConfig Cs137 =
{
    55, // Z
    137, // A
    0. , // charge
    0. , // energy
    20 // half-life
};