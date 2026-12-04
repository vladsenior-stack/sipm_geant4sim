#ifndef PHMATTSENSITIVEDETECTOR_HH
#define PHMATTSENSITIVEDETECTOR_HH

#include "G4VSensitiveDetector.hh"
#include "G4RunManager.hh"
#include "G4AnalysisManager.hh"
#include "G4SystemOfUnits.hh"
#include "G4UnitsTable.hh"
#include "G4OpticalPhoton.hh"
#include "G4Step.hh"
#include "PhMattEventAction.hh"
#include "G4Poisson.hh"
// Thread Safety
#include <map>
#include <mutex>
#include "CLHEP/Random/RandFlat.h"
#include "G4Gamma.hh"
#include "PhMattConfig.hh"
#include "PhMattReadout.hh"
class PhMattSensitiveDetector: public G4VSensitiveDetector
{
public:
    // G4String = Detector Name
    PhMattSensitiveDetector(G4String, SimFlags* flags);
    ~PhMattSensitiveDetector();
    //Getter
    const std::map<std::pair<int, int>, int>& GetChannelHitMap() const { return channelHitMap; }


private:
    // Struct that combines both amplitude and timing information for each channel 
    struct ChannelData 
    {
        std::vector<G4double> times;
        std::vector<G4double> amplitudes;
    };
    SimFlags* fFlags;
    G4double fTotalEnergyDeposited;
    G4double fTotalPrimaryEnergyDeposited = 0;
    G4double sipmX = 0.;
    G4double sipmY = 0.;
    G4double pixelSize = 0.;
    G4int maxHitsPerPixel = 0;
    G4double deadTime = 0.;
    G4double xTalkProbability = 0.;
    G4int numPixelsX = 0;
    G4int numPixelsY =0;
    std::map<std::pair<int, int>, G4double> pixelLastHitTime;
    std::map<std::pair<int, int>, int> pixelHitCount;
    std::map<std::pair<int, int>, int> fPixelHitMap;
    std::map<std::pair<int, int>, int> channelHitMap;
    //std::map<std::pair<int, int>, std::vector<G4double>> channelTimeMap;
    //std::map<std::pair<int, int>, std::vector<G4double>> channelAmplitudeMap;
    std::map<std::pair<int, int>, ChannelData> fChannelDataMap;
    std::ofstream hitDataFile;
    std::string hitDataRunDirectory;
    void OpenHitDataFile();

    // G4HCofThisEvent - generate hit collections for analysis and reconstruction within gent4 or add electronic noise?
    virtual void Initialize(G4HCofThisEvent *) override;
    virtual void EndOfEvent(G4HCofThisEvent *) override;
    // Main function that handles whatever happens during the time when the particle is inside this detector. also gives acces to the volumes
    virtual G4bool ProcessHits(G4Step *, G4TouchableHistory *);
    G4bool ProcessPixelHit( double fglobalTime, const G4ThreeVector& localPos);

};



#endif