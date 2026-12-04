#ifndef READOUT_HH
#define READOUT_HH
#include <math.h>
#include "Randomize.hh"
#include "G4UnitsTable.hh"
#include "G4SystemOfUnits.hh"
class PhMattReadout
{
public:
    PhMattReadout();
    ~PhMattReadout();
    static double ShapingResponseCRRC(double hitTime, double shapingTime, int order);
    static double Gain(double internalGain, double internalGainSigma, double externalCapacitance);

};

#endif