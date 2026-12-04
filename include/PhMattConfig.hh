#ifndef CONFIG_HH
#define CONFIG_HH

#include <string>
#include <array>
#include <vector>
#include <filesystem>
#include <sstream>
#include <iomanip>
#include <fstream>
#include <algorithm>
#include <thread>
#include <chrono>
#include <iostream>
#include "G4UnitsTable.hh"
#include "G4SystemOfUnits.hh"
#include "PhMattMaterialPropertyConfig.hh"


struct SimFlags
{
    bool isBatch = false; // This is not read from the config file, but set in the main function
    std::string preDefinedGeometryFlag = "DEBUG";
    std::string sourceGeometryFlag = "None";
    int kranosMultiplicity = 4;
    double detectorXOffset = 0.;
    double detectorYOffset = 0.;
    double detectorZOffset = 0.;
    std::string scintillatorGeometry = "cylinder";
    double scintillatorLateralSize = 0.;
    double scintillatorDepthSize = 0.;
    double scattererDepthSize = 0.6;
    double comptonCameraRelDist = 1.;
    double delayTime = 0.;
    double shapingTimeSlow = 0.;
    double shapingTimeFast = 0.;
    int shapingOrder = 0;
    int triggerThreshold = 0.;
    double internalGain = 0.;
    double internalGainSigma = 0.;
    double externalCapacitance = 0.;
    double electronicNoise = 0.;
    std::string triggerLogic = "OR64";
    MaterialConfig scintillatorMaterial;
    double sipmPDE = 0.;
    double pixelSize = 0.;
    int maxHitsPerPixel = 0;
    double deadTime = 0.;
    double xTalkProbability = 0.;
    double darkCountRate = 0.;
    MaterialConfig aluminiumMaterial = Al;
    std::string outsideMaterial = "G4_Galactic";
    std::string beamGeometry = "";
    double beamXOffset = 0.;
    double beamYOffset = 0.;
    double beamZOffset = 0.;
    double sourceRadius =  0.;
    double sourceXOffset = 0.;
    double sourceYOffset = 0.;
    double sourceZOffset = 0.;
    double holeRadius = 0.;
    double holeXOffset = 0.;
    double holeYOffset = 0.;
    double holeZOffset = 0.;
    double particleCount = 1.;
    int numEvents = 0;
    std::string particleType = "";
    std::string particleEnergy = "";
    std::string particleMode = "singleParticle";
    double particleMomentumX = 0.;
    double particleMomentumY = 0.;
    double particleMomentumZ = 0.;
    bool shaperInfo = false;
    bool aluminiumReflective = true;
    double alluminiumThickness = 0.01;
    bool EMPhysics = true;
    bool decayPhysics = true;
    bool opticalPhysics = true;
    bool setGEANT4Cuts = false;
    double GEANT4CutValue = 0.01;
    std::string outputPathLocal = "Results";
    std::string outputPathNAF = "Results";
    std::string macroFileLocal = "run.mac";
    std::string macroFileNAF = "run.mac";
    int numThreadsLocal = 1;
    int numThreadsNAF =1;
    std::string runMode = "";
    std::string configFile;
    std::string runDirectory;
    //TODO: When I print thses flags to a file add also the right material/ ion configs
};

void DumpConfigToFile(const std::string& source, const std::string& destination);
void LoadSimFlagsFromFile(const std::string& filename, SimFlags& flags);
MaterialConfig MaterialConfigFromString(const std::string& str);
IonConfig IonConfigFromString(const std::string& str);
std::string CreateNextRunDirectory(const SimFlags& flags);
int GetRequestCpusFromSubmitFile(const std::string& submitFilePath);

#endif
