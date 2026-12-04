#include "PhMattSensitiveDetector.hh"

#include "G4PrimaryParticle.hh"
#include "G4Threading.hh"
#include "G4TouchableHistory.hh"
#include "G4VPhysicalVolume.hh"
#include "G4VProcess.hh"
#include "Randomize.hh"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <numeric>

namespace
{
constexpr G4int channelNum = 64;
}

PhMattSensitiveDetector::PhMattSensitiveDetector(G4String name, SimFlags* flags)
    : G4VSensitiveDetector(name), fFlags(flags)
{
    sipmX = fFlags->scintillatorLateralSize *cm;
    sipmY = fFlags->scintillatorLateralSize *cm;
    // SiPM characeristics implementation
    pixelSize = fFlags->pixelSize *um;
    maxHitsPerPixel = fFlags->maxHitsPerPixel;
    deadTime = fFlags->deadTime *ns;
    xTalkProbability = fFlags->xTalkProbability;
    // Implement the desired number of channels
    //const G4int channelNum = 64;

    // Number of pixels
    if (pixelSize > 0.)
    {
        numPixelsX = static_cast<G4int>(sipmX / pixelSize);
        numPixelsY = static_cast<G4int>(sipmY / pixelSize);
    }

}

PhMattSensitiveDetector::~PhMattSensitiveDetector() = default;

void PhMattSensitiveDetector::OpenHitDataFile()
{
    if (hitDataRunDirectory == fFlags->runDirectory) return;
    if (hitDataFile.is_open()) hitDataFile.close();
    hitDataFile.clear();
    hitDataRunDirectory = fFlags->runDirectory;
    const auto path = std::filesystem::path(hitDataRunDirectory) /
        ("Run999_list.csv_hitData" + std::to_string(G4Threading::G4GetThreadId()) +
         "_" + GetName());
    hitDataFile.open(path);
    if (!hitDataFile)
        throw std::runtime_error("Cannot write SiPM hit data: " + path.string());
    hitDataFile << "TStamp_us,Trg_Id,Board_Id,Num_Hits,ChannelMask,Ch_Id,DataType,"
                   "PHA_LG,PHA_HG,EnergyTruth,PeakSample,TriggerTime\n";
}

void PhMattSensitiveDetector::Initialize(G4HCofThisEvent *)
{
    fTotalEnergyDeposited = 0.;
    fTotalPrimaryEnergyDeposited = 0;
}

void PhMattSensitiveDetector::EndOfEvent(G4HCofThisEvent *)
{
    G4AnalysisManager *analysisManager = G4AnalysisManager::Instance();
    // Fill the total energy deposited histogram (H1)
    analysisManager->FillH1(0, fTotalEnergyDeposited);
    // Fill the energy ration histogram (H1)
    
    const auto* event = G4RunManager::GetRunManager()->GetCurrentEvent();
    const auto* vertex = event->GetPrimaryVertex();
    const auto* primary = vertex ? vertex->GetPrimary() : nullptr;
    if (primary && primary->GetKineticEnergy() > 0.)
        analysisManager->FillH1(1, fTotalPrimaryEnergyDeposited / primary->GetKineticEnergy());

    for (const auto& hit : fPixelHitMap) 
    {
        int ix = hit.first.first;
        int iy = hit.first.second;
        int hitCount = hit.second;
        //G4cout << "Hit position " << ix << ";" <<iy << G4endl;
        // Fill the hit count histogram (H2)
        analysisManager->FillH2(1, ix, iy, hitCount); // Index of the Hit Map histogram
    }
    
    const G4int eventID = event->GetEventID();
    //G4cout<< "I have arrived at this point!";
    //int eventID = 0;
    // TODO: Current vector definition sufficient for simple trigger logics. Does not work with AND2_OR32 or OR32_AND2 as I think I need to match
    // simulated channels to the real readout channel positions int the xy plane
    std::vector<double> triggerTimeChannels;
    double stepSize = 1; //* ns;  // sampling step (1 ns here)
    // First handle trigger separately
    for (const auto& cTime : fChannelDataMap)
    {
        int cx = cTime.first.first;
        int cy = cTime.first.second;
        std::vector<G4double> timeChannel = cTime.second.times;
        std::vector<G4double> amplitudeChannel = cTime.second.amplitudes;
        double peakThreshold = 0.;
        double lastTime = *std::max_element(timeChannel.begin(), timeChannel.end());
        // TODO: Smarter implementation needed.
        // This accounts for the fact that the LED pulse has no time profile (instantaneous) One needs larger sampling time
        if (fFlags->preDefinedGeometryFlag == "LED") lastTime=5; 
        double channelTriggerTime = 0.;

        for (double sampleTime = 0.; sampleTime <= lastTime; sampleTime+=stepSize)
        {
            double triggerSample = 0.;
            for (int hitTrigIndex = 0; hitTrigIndex <= timeChannel.size(); hitTrigIndex++)
            {
                //G4cout << "I am in the trigger loop!" << G4endl;
                double timeValue = timeChannel[hitTrigIndex];
                double amplitudeValue = amplitudeChannel[hitTrigIndex];
                double fastShaperValue = amplitudeValue *PhMattReadout::ShapingResponseCRRC(sampleTime - timeValue, fFlags->shapingTimeFast *ns, fFlags->shapingOrder);
                triggerSample += fastShaperValue;

                if(fFlags->shaperInfo)    
                {
                    analysisManager->FillNtupleIColumn(5, 0, eventID);
                    analysisManager->FillNtupleIColumn(5, 1, hitTrigIndex);
                    analysisManager->FillNtupleIColumn(5, 2, cx);
                    analysisManager->FillNtupleIColumn(5, 3, cy);
                    analysisManager->FillNtupleIColumn(5, 4, sampleTime);
                    analysisManager->FillNtupleDColumn(5, 5, fastShaperValue);  
                    analysisManager->FillNtupleDColumn(5, 6, timeValue);
                    analysisManager->FillNtupleDColumn(5, 7, triggerSample);
                    analysisManager->AddNtupleRow(5);
                }
            }
            //G4cout << "Trigger Sample: " << triggerSample << G4endl;
            if (triggerSample > peakThreshold)
            {
                peakThreshold = triggerSample;
            }
            // Compute average amplitude / photoelctron
            double meanAmplitude = 0.0;
            if (!amplitudeChannel.empty()) 
            {
                meanAmplitude = std::accumulate(amplitudeChannel.begin(), amplitudeChannel.end(), 0.0)
                                / amplitudeChannel.size();
            }
            //G4cout << "Mean Amplitude: " <<fFlags->triggerThreshold * meanAmplitude << G4endl;
            //G4cout << "Trigger sample: " << triggerSample <<G4endl;

            if (peakThreshold >= fFlags->triggerThreshold * meanAmplitude)
            {
                //G4cout << peakThreshold << "||" << fFlags->triggerThreshold * meanAmplitude << G4endl;
                channelTriggerTime = sampleTime;
                triggerTimeChannels.push_back(channelTriggerTime);
                break;
            }
        }
    }
    //TODO: Is Femto C implemented correctly in flags?
    double triggerTime = 0.;
    int nTriggeredChannels = triggerTimeChannels.size();
    bool triggered = false;
    if(fFlags->triggerLogic == "OR64" && nTriggeredChannels)
    {
        triggerTime = *std::min_element(triggerTimeChannels.begin(), triggerTimeChannels.end());
        triggered = true;

    }
    else if (fFlags->triggerLogic.rfind("MAJ", 0) == 0 && nTriggeredChannels)
    {
        const int multiplicity = std::stoi(fFlags->triggerLogic.substr(3));
        if (multiplicity > 0 && nTriggeredChannels >= multiplicity)
        {
            auto threshold = triggerTimeChannels.begin() + multiplicity - 1;
            std::nth_element(triggerTimeChannels.begin(), threshold, triggerTimeChannels.end());
            triggerTime = *threshold;
            triggered = true;
        }
    }
    else if (fFlags->triggerLogic == "AND" && nTriggeredChannels == channelNum)
    {
        triggerTime = *std::max_element(triggerTimeChannels.begin(), triggerTimeChannels.end());
        triggered = true;
    }

    // Waveform sampling i.e. front-end processing simulation. number of hits per channel will probably be deprecated by this implementation, which shold simulate
    // the peak sampling of the electronics
    
    for (const auto& cTime : fChannelDataMap)
    {
        int cx = cTime.first.first;
        int cy = cTime.first.second;
        std::vector<G4double> timeChannel = cTime.second.times;
        std::vector<G4double> amplitudeChannel = cTime.second.amplitudes;
        // Further we dont approach the discussion in terms of waveforms but rather a set delay time (aka sampling time). This is the time where the peak gets sample
        // once and the amplitude is digitized. As a consequence, it is enough to get the ShapedResponse value relative to the sampling time of the recorded time

        // Trigger time is defined as the earliest timing in the timeChannel map. This approach matches well the HW behavior for an OR64 trigger.
        // TODO: Revisit me once different triggering schemes will be implemented
        //G4double triggerTime = *std::min_element(timeChannel.begin(), timeChannel.end());
        double peakSample = 0.;

        /////////////////////////////////////////////////////////////        SLow Shaper       /////////////////////////////////////////////////////////////
        // Sampling time relative to the triggerTime
        G4double samplingTime = triggerTime + fFlags->delayTime *ns;
        //std::map<int, std::array<G4double, 1> > debugMap;
        //double debugVal = 0;
        //int index = 0;
        for(double sampleTime = triggerTime; sampleTime <=samplingTime; sampleTime+=stepSize)
        {
            double shapedSignal = 0.;
            for (int hitIndex = 0; hitIndex < timeChannel.size(); hitIndex++)
            {
                //G4cout << "I am in the Shaper loop!" << G4endl;
                double timeValue = timeChannel[hitIndex];
                double amplitudeValue = amplitudeChannel[hitIndex];
                double shapingValue = PhMattReadout::ShapingResponseCRRC(sampleTime - timeValue, fFlags->shapingTimeSlow *ns, fFlags->shapingOrder);
                double shaperValue = amplitudeValue * shapingValue;
                shapedSignal += shaperValue;
                //debugMap[index] = {shapingValue};
                /*
                if(shapedSignal > 10000)
                {
                    G4cout << G4endl << timeChannel.size() << "||" << hitIndex  << G4endl;
                    G4cout << G4endl  << " hitIndex: " << hitIndex << " timeValue: " << timeChannel.at(hitIndex) << " amplitudeValue: " << amplitudeChannel.at(hitIndex) << " shapingValue: " 
                            << shapingValue << " shaperValue: " << shaperValue << " shapedSignal: " << shapedSignal << G4endl;
                    std::exit(EXIT_FAILURE);
                }
                */


                //debugVal +=amplitudeValue;
                //index++;
                if(fFlags->shaperInfo)
                {
                    analysisManager->FillNtupleIColumn(6, 0, eventID);
                    analysisManager->FillNtupleIColumn(6, 1, hitIndex);
                    analysisManager->FillNtupleIColumn(6, 2, cx);
                    analysisManager->FillNtupleIColumn(6, 3, cy);
                    analysisManager->FillNtupleIColumn(6, 4, sampleTime);
                    analysisManager->FillNtupleDColumn(6, 5, shaperValue);  
                    analysisManager->FillNtupleDColumn(6, 6, timeValue);
                    analysisManager->FillNtupleIColumn(6, 7, triggered ? 1 : 0);
                    analysisManager->AddNtupleRow(6);
                }
            }
            if (shapedSignal > peakSample && triggered)
            {
                peakSample = shapedSignal;
            }
        }
        // Add electronic noise
        peakSample += G4RandGauss::shoot(0., fFlags->electronicNoise);
        /*
        if (peakSample > 10000) 
        {
            G4cout << G4endl <<  "triggered: " << triggered << " peakSample: " << peakSample << " debugVal: " << debugVal << G4endl;
            G4cout << "timeChannel.size(): " << timeChannel.size() << "amplChannel.size()" << amplitudeChannel.size() << G4endl;
            
            auto maxIt = std::max_element(timeChannel.begin(), timeChannel.end());
            if (maxIt != timeChannel.end()) {
                G4cout << "timeChannel " << *maxIt << G4endl;
            }
            
            
            for (auto &cmap : debugMap)
            {
                std::cout << "Key: " << cmap.first << "\n";
                for (auto val : cmap.second) 
                {
                    std::cout << "amplitudeValue: " << val<< G4endl;
                }
            }
            
            
            std::exit(EXIT_FAILURE);
        }
        */
        //WARNING debugging
        //peakSample = timeChannel.size();
        
        // Time to save it!
        int hitChannelCount = timeChannel.size();
        analysisManager->FillH2(2, cx, cy, hitChannelCount);
        // Moved this here to fix memory corruption
        // Write to data file
        OpenHitDataFile();
        const int channelNumber = cy * 8 + cx;
        hitDataFile << eventID << "," << eventID << "," << 0 << "," << 64 << "," 
                    << 0xffffffffffffffff << "," << channelNumber << "," << 0x3 << "," 
                    << hitChannelCount << "," << hitChannelCount << "," 
                    << fTotalPrimaryEnergyDeposited << "," << peakSample << "," << triggerTime << "\n";
        hitDataFile.flush();
        //eventID++;
    }
    


    channelHitMap.clear();
    fChannelDataMap.clear();
    fPixelHitMap.clear();
    pixelHitCount.clear();
    pixelLastHitTime.clear();
    

}



G4bool PhMattSensitiveDetector::ProcessPixelHit(double fglobalTime, const G4ThreeVector& localPos)
{
    if (pixelSize <= 0. || sipmX <= 0. || sipmY <= 0.) return false;
    const double x = localPos.x() + sipmX / 2.;
    const double y = localPos.y() + sipmY / 2.;
    if (x < 0. || x >= sipmX || y < 0. || y >= sipmY) return false;

    const int ix = static_cast<int>(x / pixelSize);
    const int iy = static_cast<int>(y / pixelSize);
    if (ix >= numPixelsX || iy >= numPixelsY) return false;
    const double channelSizeX = sipmX / std::sqrt(channelNum);
    const double channelSizeY = sipmY / std::sqrt(channelNum);

    std::pair<int, int> pixel = {ix, iy};

    // Dead Time implementation
    auto lastHit = pixelLastHitTime.find(pixel);
    if(lastHit != pixelLastHitTime.end()) // If the hit is found check for dead time
    {
        if(fglobalTime - lastHit->second <deadTime) return false;
    }

    // Saturation implementation
    if(++pixelHitCount[pixel] > maxHitsPerPixel) return false;

    // WARNING: Here we implement manual stochastic PDE. Should be disabled if the Detection flag is taken into account

    double randGen = CLHEP::RandFlat::shoot(0., 1.);
    bool pdeCheck = randGen > fFlags->sipmPDE;
    if (pdeCheck) return (false); // If the photon is not detected, return false
    // If the hit passed the logic implementations, accept it
    pixelLastHitTime[pixel] = fglobalTime;
    fPixelHitMap[pixel]++;

    
    // Map hits to channel indices.
    int cx = static_cast<int>((localPos.x() + sipmX / 2) / channelSizeX);
    int cy = static_cast<int>((localPos.y() + sipmY / 2) / channelSizeY);
    
    // Boundary check. Currently reject hits and implement no diffusion/ X-talk. Previous logic still counts these.
    if (cx < 0 || cx >= static_cast<int>(std::sqrt(channelNum)) || cy < 0 || cy >= static_cast<int>(std::sqrt(channelNum))) return false;
    /*
    if (channelHitMap.empty())
    {
        channelHitMap.resize(static_cast<int>(std::sqrt(channelNum)), std::vector<int>(static_cast<int>(std::sqrt(channelNum)), 0));
    }
    */
    G4double amplitude = PhMattReadout::Gain(fFlags->internalGain, fFlags->internalGainSigma, fFlags->externalCapacitance);
    //G4cout << "amplitude: " << amplitude << G4endl;
    std::pair<int, int> channel = {cx, cy};
    channelHitMap[channel]++;
    fChannelDataMap[channel].times.push_back(fglobalTime);
    fChannelDataMap[channel].amplitudes.push_back(amplitude);
    //G4cout << "fglobalTime: "<< fglobalTime << "amplitude: " << amplitude <<G4endl;

    return true;
}


G4bool PhMattSensitiveDetector::ProcessHits(G4Step* step, G4TouchableHistory*)
{
    const auto* track = step->GetTrack();
    const auto* pre = step->GetPreStepPoint();
    const auto* post = step->GetPostStepPoint();
    const auto* preVolume = pre->GetPhysicalVolume();
    if (!preVolume) return false;

    auto* runManager = G4RunManager::GetRunManager();
    const G4int eventID = runManager->GetCurrentEvent()->GetEventID();
    const auto& position = post->GetPosition();
    const auto& preName = preVolume->GetName();
    const G4double time = post->GetGlobalTime();
    const G4double deposited = step->GetTotalEnergyDeposit();
    fTotalEnergyDeposited += deposited;
    auto* analysis = G4AnalysisManager::Instance();
    const auto& preset = fFlags->preDefinedGeometryFlag;

    if (track->GetDefinition() != G4OpticalPhoton::Definition())
    {
        const auto* eventAction = static_cast<const PhMattEventAction*>(runManager->GetUserEventAction());
        const auto& primary = eventAction->GetPrimaryVector();
        const G4int moduleID = preName == "physDetectorX1" ? 1 :
                               preName == "physDetectorX2" ? 2 : preVolume->GetCopyNo();
        fTotalPrimaryEnergyDeposited += deposited;
        const bool saveStepEnergy  = preset == "PHYSCHECK" ||
                            preset == "KRANOSMULTICOMPCAM" ||
                            preset == "FullThreeAxisKRANOSMULTICOMPCAM";
        const G4double savedEnergy = saveStepEnergy ? deposited : fTotalPrimaryEnergyDeposited;

        analysis->FillNtupleIColumn(0, 0, eventID);
        analysis->FillNtupleIColumn(0, 1, moduleID);
        analysis->FillNtupleDColumn(0, 2, position.x() / mm);
        analysis->FillNtupleDColumn(0, 3, position.y() / mm);
        analysis->FillNtupleDColumn(0, 4, position.z() / mm);
        analysis->FillNtupleIColumn(0, 5, static_cast<G4int>(std::min(
            time / ns, static_cast<G4double>(std::numeric_limits<G4int>::max()))));
        analysis->FillNtupleDColumn(0, 6, savedEnergy / MeV);
        analysis->FillNtupleDColumn(0, 7, primary.x() / mm);
        analysis->FillNtupleDColumn(0, 8, primary.y() / mm);
        analysis->FillNtupleDColumn(0, 9, primary.z() / mm);
        analysis->FillNtupleIColumn(0, 10, track->GetTrackID());
        analysis->AddNtupleRow(0);
        return true;
    }

    const G4double energy = pre->GetKineticEnergy();
    if (!fFlags->opticalPhysics || energy <= 0.) return false;
    const G4double wavelength = 1239.841984 / (energy / eV);
    if (track->GetCurrentStepNumber() == 1 && preset != "LED")
        analysis->FillH1(4, wavelength);

    const auto* postVolume = post->GetPhysicalVolume();
    if (post->GetStepStatus() != fGeomBoundary || !postVolume) return false;

    const auto& postName = postVolume->GetName();
    const bool led = preset == "LED" && preName == "physVirtual" && postName == "physPMT";
    const auto* creator = track->GetCreatorProcess();
    const bool scintillation = creator && creator->GetProcessName() == "Scintillation";
    const bool single = preName == "physDetector" && postName == "physPMT";
    const bool pair = (preName == "physDetectorX1" && postName == "physPMTX1") ||
                      (preName == "physDetectorX2" && postName == "physPMTX2");
    const bool array = ((preName == "physDetector1X16" && postName == "physPMTX1") ||
                        (preName == "physDetector2X16" && postName == "physPMTX2")) &&
                       preVolume->GetCopyNo() == postVolume->GetCopyNo();
    if (!led && !(scintillation && (single || pair || array)))
    {
        analysis->FillH1(3, wavelength);
        return false;
    }

    // Preserve the saved analysis convention of recording boundary arrivals.
    // The electronic response applies the configured PDE in ProcessPixelHit.
    analysis->FillH2(0, position.x() / mm, position.y() / mm);
    analysis->FillH1(2, wavelength);
    analysis->FillNtupleIColumn(1, 0, eventID);
    analysis->FillNtupleIColumn(1, 1, preVolume->GetCopyNo());
    analysis->FillNtupleDColumn(1, 2, position.x() / mm);
    analysis->FillNtupleDColumn(1, 3, position.y() / mm);
    analysis->FillNtupleDColumn(1, 4, position.z() / mm);
    analysis->FillNtupleIColumn(1, 5, static_cast<G4int>(std::min(
        time / ns, static_cast<G4double>(std::numeric_limits<G4int>::max()))));
    analysis->FillNtupleDColumn(1, 6, wavelength);
    analysis->FillNtupleIColumn(1, 7, track->GetTrackID());
    analysis->AddNtupleRow(1);

    const auto& touchable = pre->GetTouchableHandle();
    const auto localPosition = touchable->GetHistory()->GetTopTransform().TransformPoint(position);
    ProcessPixelHit(time, localPosition);

    const G4double darkWindow = 40. * ns;
    if (fFlags->darkCountRate > 0.)
    {
        const auto darkHits = G4Poisson(fFlags->darkCountRate * hertz * darkWindow *
                                        numPixelsX * numPixelsY);
        for (G4int i = 0; i < darkHits; ++i)
        {
            const G4ThreeVector point((G4UniformRand() - 0.5) * sipmX,
                                      (G4UniformRand() - 0.5) * sipmY, 0.);
            ProcessPixelHit(G4UniformRand() * darkWindow, point);
        }
    }
    return true;
}
