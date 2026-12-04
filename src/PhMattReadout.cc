#include "PhMattReadout.hh"


PhMattReadout::PhMattReadout()
{

}

PhMattReadout::~PhMattReadout()
{

}

double PhMattReadout::ShapingResponseCRRC(double hitTime, double shapingTime, int order)
// h(t) = t^(n)/tau^n(n)! * e^(-t/tau)
// Source: https://indico.cern.ch/event/1064521/contributions/4629610/attachments/2355792/4088937/slides_overview%20of%20front%20end%20electronics_2022_V2.pdf
{
    if (hitTime < 0) return 0.0;

    double factor = 1.0 / (std::tgamma(order+1) * pow(shapingTime, order)); // Gamma(n) = (n-1)! for integer n
    // Normalize to the maximum
    double maxh = exp(-order) /std::tgamma(order);
    return (factor * pow(hitTime, order) * exp(-hitTime / shapingTime))/maxh;
}
double PhMattReadout::Gain(double internalGain, double internalGainSigma, double externalCapacitance)
// Simulation of the internal gain mechanism, assuming avalanche conditions in an SiPM pixel. The output of this function is the charge in Coulomb
{
    G4double charge = G4RandGauss::shoot(internalGain, internalGainSigma * internalGain) * (eplus/ coulomb); 

    //G4cout << "Charge: " << charge << "Voltage: " << charge / externalCapacitance << G4endl;
    return charge / externalCapacitance;
}