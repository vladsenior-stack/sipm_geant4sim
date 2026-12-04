#ifndef MATPROPCONFIG_HH
#define MATPROPCONFIG_HH

#pragma once
#include <string>
#include <array>
#include "G4UnitsTable.hh"
#include "G4SystemOfUnits.hh"
#include "G4OpticalSurface.hh"

struct MaterialConfig {
    std::string name;
    std::array<G4double, 2> lightEnergy;
    std::array<double, 2> yield;
    G4double scintillationYield;
    double resolutionScale;
    G4double scintillationTimeConstant;
    double scintillationYield1;
    std::array<double, 2> RIndex;
    std::array<G4double, 2> absLength;
    std::array<double, 2> efficiency;
    std::array<double, 2> reflectivity;
    G4SurfaceType surfaceType;
    G4OpticalSurfaceFinish surfaceFinish;
    G4OpticalSurfaceModel surfaceModel;

};

struct IonConfig {
    G4int Z;
    G4int A;
    G4double charge;
    G4double energy;
    G4double halfLife;
};

extern const MaterialConfig NaI;
extern const MaterialConfig CeBr;
extern const MaterialConfig LYSO;
extern const MaterialConfig CustomMaterial; // Custom material for testing
extern const MaterialConfig Al;
extern const IonConfig K40;
extern const IonConfig Cs137;

#endif