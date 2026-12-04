#include "PhMattPrimaryGenerator.hh"
#include "KranosDirectedGamma.hh"
#include "PhMattEventAction.hh"

#include "CLHEP/Random/RandPoisson.h"

#include <cmath>
#include <limits>
#include <stdexcept>

PhMattPrimaryGenerator::PhMattPrimaryGenerator(SimFlags* flags, PhMattEventAction* eventAction)
    : fFlags(flags), fEventAction(eventAction)
{
    const auto* analysis = G4AnalysisManager::Instance();
    positionHistogramIds = {
        analysis->GetH2Id("ParticleGunXY"),
        analysis->GetH2Id("ParticleGunYZ"),
        analysis->GetH2Id("ParticleGunXZ")
    };

    const G4double count = fFlags->particleCount;
    const bool single = fFlags->particleMode == "singleParticle";
    const bool pulse = fFlags->particleMode == "pulseMode";
    if ((!single && !pulse) || !std::isfinite(count) || count < 0. ||
        count > std::numeric_limits<G4int>::max() ||
        (single && (count < 1. || std::floor(count) != count)))
    {
        G4Exception("PhMattPrimaryGenerator", "InvalidParticleMode", FatalException,
                    "Use a positive integer particleCount in singleParticle mode or a nonnegative mean in pulseMode.");
        return;
    }
    fParticleGun = new G4ParticleGun(single ? static_cast<G4int>(count) : 1);

    // Particle Direction (momentum)
    G4double px = fFlags->particleMomentumX;
    G4double py = fFlags->particleMomentumY;
    G4double pz = fFlags->particleMomentumZ;
    G4ThreeVector mom(px,py,pz);
    fParticleGun->SetParticleMomentumDirection(mom);
    if(fFlags->particleType == "opticalphoton")
    // This gets repeated for the 4Pi beam geometry
    {
        G4ThreeVector polarization = mom.orthogonal().unit();
        fParticleGun->SetParticlePolarization(polarization);
    }

    if (fFlags->beamGeometry == "pencil" || fFlags->beamGeometry == "4Pi" || fFlags->beamGeometry == "2Pi" || fFlags->beamGeometry == "sipmMatch" )
    {
        G4double x = fFlags->beamXOffset *cm;
        G4double y = fFlags->beamYOffset *cm;
        G4double z = fFlags->beamZOffset *cm; // shifted away slightly. DEFAULT: -1. *cm
        G4ThreeVector pos(x,y,z);
        fParticleGun->SetParticlePosition(pos);
    }

    const auto& energySetting = fFlags->particleEnergy;
    if (!energySetting.empty() && energySetting != "Beta")
    {
        try
        {
            std::size_t used = 0;
            const G4double energy = std::stod(energySetting, &used);
            if (used != energySetting.size() || !std::isfinite(energy) || energy < 0.)
                throw std::invalid_argument("particleEnergy");
            fParticleGun->SetParticleEnergy(energy * keV);
        }
        catch (const std::exception&)
        {
            G4Exception("PhMattPrimaryGenerator", "InvalidEnergy", FatalException,
                        "Use a numeric particleEnergy in keV or Beta. The named LED spectra are unavailable.");
        }
    }
}
PhMattPrimaryGenerator::~PhMattPrimaryGenerator()
{
    delete fParticleGun;
}
// Spherical source modeling

G4ThreeVector PhMattPrimaryGenerator::GetRandomPointInSphere(G4double sourceRadius, G4double sourceXOffset, G4double sourceYOffset, G4double sourceZOffset, G4double holeRadius, G4double holeXOffset, G4double holeYOffset, G4double holeZOffset)
{
    const G4ThreeVector center(sourceXOffset, sourceYOffset, sourceZOffset);
    const G4ThreeVector holeCenter(holeXOffset, holeYOffset, holeZOffset);
    if (!std::isfinite(center.mag2()) || !std::isfinite(holeCenter.mag2()) ||
        !std::isfinite(sourceRadius) || !std::isfinite(holeRadius) ||
        !(sourceRadius > 0.) || holeRadius < 0. || holeRadius >= sourceRadius ||
        (holeRadius > 0. && (holeCenter - center).mag() + holeRadius > sourceRadius))
    {
        G4Exception("PhMattPrimaryGenerator::GetRandomPointInSphere", "InvalidGeometry",
                    FatalException, "The source must have positive radius and contain the full spherical hole.");
        return {};
    }
    const int maxTries = 10000;  // Safety cap
    int tries = 0;
    while(tries < maxTries)
    {
        ++tries;
        G4double r = sourceRadius * std::cbrt(G4UniformRand());  // volume-weighted cube root
        G4double theta = std::acos(1 - 2 * G4UniformRand());
        G4double phi = 2 * CLHEP::pi * G4UniformRand();
    
        G4double x = r * std::sin(theta) * std::cos(phi);
        G4double y = r * std::sin(theta) * std::sin(phi);
        G4double z = r * std::cos(theta);
    
        // Center Off-set
        const G4ThreeVector point = center + G4ThreeVector(x, y, z);
        if ((point - holeCenter).mag2() >= holeRadius * holeRadius) {
            return point;
        }
        
    }
    
    std::string debugMessage = 
        "######################################################\n"
        "Failed to generate a valid point after maxTries iterations.\n"
        "######################################################\n";
    G4Exception("PhMattPrimaryGenerator::GetRandomPointInSphere", "SamplingFailure", FatalException,
                debugMessage.c_str());
    return G4ThreeVector();

}

G4double PhMattPrimaryGenerator::SampleBetaEnergy() 
// Fermi energy distribution for the generation of continuous distributed electrons (e.g. beta emission)
{
    const G4double m_e = 0.511 * MeV;
    // Total endpoint energy
    const G4double E0 = m_e + 1.31 * MeV;  

    while (true) {
        // Uniform between m_e and E0
        G4double E = m_e + G4UniformRand() * (1.31 * MeV);  
        G4double p = std::sqrt(E * E - m_e * m_e);
        G4double spectrum = p * E * std::pow(E0 - E, 2);

        if (G4UniformRand() < spectrum) {
            // Return kinetic energy
            return E - m_e;
        }
    }
}

G4ThreeVector PhMattPrimaryGenerator::GetRandomPointOnCircle(G4double radius, G4ThreeVector center)
{
    while (true)
    {
        G4double r = std::sqrt(G4UniformRand()) * radius;

        // Uniform angle
        G4double phi = 2 * CLHEP::pi * G4UniformRand();
        // Coordinates in XY plane
        G4double x = r * std::cos(phi);
        G4double y = r * std::sin(phi);
        G4double z = 0.0;

        return center + G4ThreeVector(x, y, z);
    }
}

G4ThreeVector PhMattPrimaryGenerator::GetRandomPointOnRectangle(G4double height, G4double thickness, G4ThreeVector center)
{
    G4double halfHeight = height / 2.0;
    G4double halfThickness = thickness / 2.0;

    G4double x = center.x() + (2.0 * G4UniformRand() - 1.0) * halfThickness;
    G4double y = center.y() + (2.0 * G4UniformRand() - 1.0) * halfHeight;
    G4double z = center.z();

    return G4ThreeVector(x, y, z);
}
G4ThreeVector PhMattPrimaryGenerator::GetRandomPointTwoSquares(
    G4double side,       // side length of each square
    G4double gap,        // width of empty gap
    G4ThreeVector center // center of the whole 3-region structure
)
{
    bool chooseLeft = (G4UniformRand() < 0.5);   // 50% probability

    G4double rx_local;

    if (chooseLeft) {
        // ------------------------------
        // Left square centered at:
        // center.x() - gap/2 - rightWidth/2
        // ------------------------------
        G4double leftCenterShift = - (gap/2.0 + side/2.0);
        rx_local = (G4UniformRand() - 0.5) * side + leftCenterShift;
    }
    else {
        // ------------------------------
        // Right square centered at:
        // center.x() + gap/2 + leftWidth/2
        // ------------------------------
        G4double rightCenterShift = + (gap/2.0 + side/2.0);
        rx_local = (G4UniformRand() - 0.5) * side + rightCenterShift;
    }

    // --------------------------
    // 2. Uniform Y in full height
    // --------------------------
    G4double ry_local = (G4UniformRand() - 0.5) * side;

    return G4ThreeVector(center.x() + rx_local, center.y() + ry_local, center.z());
}
// AI GEN
G4ThreeVector PhMattPrimaryGenerator::GetRandomPoint3x3WithHole(
    G4double side,
    G4double gap,
    G4ThreeVector center
)
{
    // 1. Offsets of each square center relative to middle
    G4double offset = side;

    // 8 outer squares (x,y)
    std::vector<std::pair<int,int>> squares = {
        {0,0}, {1,0}, {2,0},
        {0,1},        {2,1},
        {0,2}, {1,2}, {2,2}
    };

    // 2. Pick random square
    long idx = CLHEP::RandFlat::shootInt(0L, static_cast<long>(squares.size()));
    int ix = squares[idx].first;
    int iy = squares[idx].second;

    // 3. Convert grid index to local coordinates
    G4double x_center_local = (ix - 1) * offset; // -offset, 0, +offset
    G4double y_center_local = (iy - 1) * offset;

    // 4. Pick uniform point inside the square
    G4double rx_local = (G4UniformRand() - 0.5) * side + x_center_local;
    G4double ry_local = (G4UniformRand() - 0.5) * side + y_center_local;

    return G4ThreeVector(center.x() + rx_local, center.y() + ry_local, center.z());
}

G4ThreeVector PhMattPrimaryGenerator::GetRandomPointWithHole(
    G4double width,        // total width of the rectangle
    G4double height,       // total height of the rectangle
    G4double holeWidth,    // width of central hole
    G4double holeHeight,   // height of central hole
    G4ThreeVector center   // center of the rectangle
)
{
    G4double x, y;

    do {
        x = (G4UniformRand() - 0.5) * width;   // uniform [-width/2, width/2]
        y = (G4UniformRand() - 0.5) * height;  // uniform [-height/2, height/2]

        // Check if point is inside the central hole
    } while (std::abs(x) < holeWidth/2.0 && std::abs(y) < holeHeight/2.0);

    return G4ThreeVector(center.x() + x,
                         center.y() + y,
                         center.z());
}

G4ThreeVector PhMattPrimaryGenerator::GetRandomPointWithHole3D(
    G4double width,        // total width of the box (X)
    G4double height,       // total height of the box (Y)
    G4double depth,        // total depth of the box (Z)
    G4double holeWidth,    // width of central hole (X)
    G4double holeHeight,   // height of central hole (Y)
    G4double holeDepth,    // depth of central hole (Z)
    G4ThreeVector center   // center of the box
)
{
    G4double x, y, z;

    do {
        x = (G4UniformRand() - 0.5) * width;    // [-width/2, width/2]
        y = (G4UniformRand() - 0.5) * height;   // [-height/2, height/2]
        z = (G4UniformRand() - 0.5) * depth;    // [-depth/2, depth/2]

        // Reject if point is inside the central cuboid hole
    } while (std::abs(x) < holeWidth/2.0 &&
             std::abs(y) < holeHeight/2.0 &&
             std::abs(z) < holeDepth/2.0);

    return G4ThreeVector(center.x() + x,
                         center.y() + y,
                         center.z() + z);
}

void PhMattPrimaryGenerator::RecordPrimaryPosition() const
{
    const auto position = fParticleGun->GetParticlePosition() / mm;
    auto* analysis = G4AnalysisManager::Instance();
    for (G4int particle = 0; particle < fParticleGun->GetNumberOfParticles(); ++particle)
    {
        analysis->FillH2(positionHistogramIds[0], position.x(), position.y());
        analysis->FillH2(positionHistogramIds[1], position.y(), position.z());
        analysis->FillH2(positionHistogramIds[2], position.x(), position.z());
    }
}

void PhMattPrimaryGenerator::GeneratePrimaries(G4Event *oneEvent)
{
    const auto& beam = fFlags->beamGeometry;
    if (beam == "twopointdirected")
    {
        const G4ThreeVector centre(fFlags->sourceXOffset * cm,
                                   fFlags->sourceYOffset * cm,
                                   fFlags->sourceZOffset * cm);
        const auto verticesBefore = oneEvent->GetNumberOfPrimaryVertex();
        KranosDirectedGamma::GenerateTwoPointGamma(
            *fParticleGun, *oneEvent, centre, fFlags->sourceRadius * cm);
        if (oneEvent->GetNumberOfPrimaryVertex() > verticesBefore)
        {
            fEventAction->SetPrimaryPos(fParticleGun->GetParticlePosition());
            RecordPrimaryPosition();
        }
        return;
    }

    G4int numParticlesInEvent = 1;
    if (fFlags->particleMode == "pulseMode")
    {
        const G4double count = fFlags->particleCount;
        numParticlesInEvent = std::floor(count) == count
            ? static_cast<G4int>(count) : static_cast<G4int>(CLHEP::RandPoisson::shoot(count));
    }

    // Allow for pulsed mode
    for (int i = 0; i < numParticlesInEvent; i++)
    {
        const auto& particleType = fFlags->particleType;
        if (particleType == "K40" || particleType == "Cs137")
        {
            const auto ionConfig = IonConfigFromString(particleType);
            auto* ion = G4IonTable::GetIonTable()->GetIon(ionConfig.Z, ionConfig.A,
                                                         ionConfig.energy * keV);
            if (!ion)
            {
                G4Exception("PhMattPrimaryGenerator", "InvalidIon", FatalException,
                            "Failed to create the requested ion.");
                return;
            }
            ion->SetPDGLifeTime(ionConfig.halfLife * ns);
            ion->SetPDGStable(false);
            fParticleGun->SetParticleDefinition(ion);
            fParticleGun->SetParticleCharge(ionConfig.charge * eplus);
            fParticleGun->SetParticleEnergy(0.);
        }
        else
        {
            auto* particle = G4ParticleTable::GetParticleTable()->FindParticle(particleType);
            if (!particle)
            {
                G4Exception("PhMattPrimaryGenerator", "InvalidParticle", FatalException,
                            ("Unknown particle type: " + particleType).c_str());
                return;
            }
            fParticleGun->SetParticleDefinition(particle);
        }
        G4double sourceRadius =  fFlags->sourceRadius *cm; // Radius of the spherical source
        G4double sourceXOffset =  fFlags->sourceXOffset *cm; // Center offset in X
        G4double sourceYOffset =  fFlags->sourceYOffset *cm; // Center offset in Y
        G4double sourceZOffset =  fFlags->sourceZOffset *cm; // Center offset
        G4double holeRadius =  fFlags->holeRadius *cm; // Radius of the hole
        G4double holeXOffset =  fFlags->holeXOffset *cm; // Hole offset in X
        G4double holeYOffset =  fFlags->holeYOffset *cm; // Hole offset in Y
        G4double holeZOffset =  fFlags->holeZOffset *cm; // Hole offset in Z
        G4ThreeVector pos = fParticleGun->GetParticlePosition();

        if (beam == "sphere" || beam == "spheredirected")
        {
            pos = GetRandomPointInSphere(sourceRadius, sourceXOffset, sourceYOffset,
                                         sourceZOffset, holeRadius, holeXOffset,
                                         holeYOffset, holeZOffset);
            if (beam == "spheredirected")
            {
                G4ThreeVector direction;
                if (!KranosDirectedGamma::SampleDirectionFromPosition(pos, direction))
                    return;
                fParticleGun->SetParticleMomentumDirection(direction);
            }
            fParticleGun->SetParticlePosition(pos);
        }
        if(fFlags->beamGeometry == "circle")
        {
            pos = GetRandomPointOnCircle(0.5 *sourceRadius, G4ThreeVector(sourceXOffset, sourceYOffset, sourceZOffset));
            fParticleGun->SetParticlePosition(pos);
        }
        if(fFlags->beamGeometry == "rectangle")
        {
            pos = GetRandomPointOnRectangle(sourceRadius, sourceRadius, G4ThreeVector(sourceXOffset, sourceYOffset, sourceZOffset));
            fParticleGun->SetParticlePosition(pos);
        }        
        if(fFlags->beamGeometry == "tworectangle")
        {
            pos = GetRandomPointTwoSquares(sourceRadius, sourceRadius, G4ThreeVector(sourceXOffset, sourceYOffset, sourceZOffset));
            fParticleGun->SetParticlePosition(pos);
        }
        if(fFlags->beamGeometry == "twopoint")
        {
            // Use sourceRadius as the full separation along X.
            const G4double halfSeparation = 0.5 * sourceRadius;
            const G4double xShift = (G4UniformRand() < 0.5) ? -halfSeparation : halfSeparation;

            pos = G4ThreeVector(sourceXOffset + xShift, sourceYOffset, sourceZOffset);
            fParticleGun->SetParticlePosition(pos);
        }

        if(fFlags->beamGeometry == "2DGridwHole")
        {
            pos = GetRandomPoint3x3WithHole(sourceRadius, sourceRadius, G4ThreeVector(sourceXOffset, sourceYOffset, sourceZOffset));
            fParticleGun->SetParticlePosition(pos);
        }

        if (fFlags->beamGeometry == "rectanglewHole")
        {
            pos = GetRandomPointWithHole(sourceRadius, sourceRadius, holeRadius, holeRadius, G4ThreeVector(sourceXOffset, sourceYOffset, sourceZOffset));
            fParticleGun->SetParticlePosition(pos);        
        }

        if (fFlags->beamGeometry == "paralellipipedwHole")
        {
            pos = GetRandomPointWithHole3D(sourceRadius, sourceRadius, sourceRadius, holeRadius, holeRadius, holeRadius, G4ThreeVector(sourceXOffset, sourceYOffset, sourceZOffset));
            fParticleGun->SetParticlePosition(pos);
        }


        if (fFlags->particleEnergy == "Beta")
            fParticleGun->SetParticleEnergy(SampleBetaEnergy());

        if (particleType == "opticalphoton" && fParticleGun->GetParticleEnergy() > 0.)
            G4AnalysisManager::Instance()->FillH1(
                4, 1239.841984 / (fParticleGun->GetParticleEnergy() / eV));

        if(fFlags->beamGeometry == "4Pi")
        // Overwrite the momentum direction for 4 Pi distribution
        {
            G4double theta = std::acos(1.0 - 2.0 * G4UniformRand()); // [0, pi]
            G4double phi = 2.0 * CLHEP::pi * G4UniformRand();        // [0, 2pi]
            G4double px = std::sin(theta) * std::cos(phi);
            G4double py = std::sin(theta) * std::sin(phi);
            G4double pz = std::cos(theta);
            G4ThreeVector mom(px, py, pz);
            fParticleGun->SetParticleMomentumDirection(mom);
            if(fFlags->particleType == "opticalphoton")
            {
                G4ThreeVector polarization = mom.orthogonal().unit();
                fParticleGun->SetParticlePolarization(polarization);
            }
        }
        if(fFlags->beamGeometry == "2Pi")
        // Overwrite the momentum direction for 4 Pi distribution
        {
            G4double theta = std::acos(G4UniformRand()); // [0, pi/2]
            G4double phi = 2.0 * CLHEP::pi * G4UniformRand();        // [0, 2pi]
            G4double px = std::sin(theta) * std::cos(phi);
            G4double py = std::sin(theta) * std::sin(phi);
            G4double pz = std::cos(theta);
            G4ThreeVector mom(px, py, pz);
            fParticleGun->SetParticleMomentumDirection(mom);
            if(fFlags->particleType == "opticalphoton")
            {
                G4ThreeVector polarization = mom.orthogonal().unit();
                fParticleGun->SetParticlePolarization(polarization);
            }
        }
        if(fFlags->beamGeometry == "sipmMatch")
        // This implementation creates a non biased matching of hits emitted in such a way that only reach an arbitrary shape
        {
            while(true)
            {
                G4double theta = std::acos(G4UniformRand()); // [0, pi/2]
                G4double phi = 2.0 * CLHEP::pi * G4UniformRand();        // [0, 2pi]
                G4double px = std::sin(theta) * std::cos(phi);
                G4double py = std::sin(theta) * std::sin(phi);
                G4double pz = std::cos(theta);
                G4ThreeVector mom(px, py, pz);

                double interpolation = (fFlags->detectorZOffset - fFlags->beamZOffset) / pz;
                G4ThreeVector hit = G4ThreeVector(fFlags->beamXOffset,fFlags->beamYOffset,fFlags->beamZOffset) + interpolation * mom;
                if ( hit.x()>= - 0.5 * fFlags->scintillatorLateralSize && hit.x()<= 0.5 * fFlags->scintillatorLateralSize 
                  && hit.y()>= - 0.5 * fFlags->scintillatorLateralSize && hit.y()<= 0.5 * fFlags->scintillatorLateralSize) 
                {
                    // accepted
                    fParticleGun->SetParticleMomentumDirection(mom);           
                    if(fFlags->particleType == "opticalphoton")
                    {
                        G4ThreeVector polarization = mom.orthogonal().unit();
                        fParticleGun->SetParticlePolarization(polarization);
                    }
                    break;
                }
            }
        }



        // Keep the first emitted position for Photons and generate one vertex
        // per iteration. spheredirected reaches this same path.
        if (i == 0) fEventAction->SetPrimaryPos(pos);
        const auto verticesBefore = oneEvent->GetNumberOfPrimaryVertex();
        fParticleGun->GeneratePrimaryVertex(oneEvent);
        if (oneEvent->GetNumberOfPrimaryVertex() > verticesBefore)
            RecordPrimaryPosition();
    }
}
