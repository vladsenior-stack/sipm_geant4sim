#ifndef KRANOS_DIRECTED_GAMMA_HH
#define KRANOS_DIRECTED_GAMMA_HH

#include "G4Event.hh"
#include "G4Exception.hh"
#include "G4Gamma.hh"
#include "G4LogicalVolume.hh"
#include "G4Navigator.hh"
#include "G4ParticleGun.hh"
#include "G4PhysicalConstants.hh"
#include "G4RotationMatrix.hh"
#include "G4SystemOfUnits.hh"
#include "G4ThreeVector.hh"
#include "G4TransportationManager.hh"
#include "G4VPhysicalVolume.hh"
#include "G4VSolid.hh"
#include "Randomize.hh"
#include "geomdefs.hh"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <vector>

namespace KranosDirectedGamma
{
namespace Detail
{
struct Tile
{
    const G4VSolid* solid;
    G4ThreeVector origin;
    G4RotationMatrix worldToLocal;
};

struct Bank
{
    std::vector<Tile> scatterer;
    std::vector<Tile> absorber;
};

using Banks = std::array<Bank, 2>;
using Sources = std::array<G4ThreeVector, 2>;
constexpr G4int maxTrials = 100000;

inline Banks ReadBanks(const G4LogicalVolume& world)
{
    // KRANOSMULTICOMPCAM places all four layers directly in the world.
    const char* scattererNames[] = {"logicScattererX1", "logicScattererX2"};
    const char* absorberNames[] = {"logicDetectorX1", "logicDetectorX2"};
    Banks banks;
    for (std::size_t i = 0; i < static_cast<std::size_t>(world.GetNoDaughters()); ++i)
    {
        const auto* volume = world.GetDaughter(i);
        const auto* logical = volume->GetLogicalVolume();
        const auto& name = logical->GetName();
        for (std::size_t side = 0; side < banks.size(); ++side)
        {
            std::vector<Tile>* layer = nullptr;
            if (name == scattererNames[side]) layer = &banks[side].scatterer;
            else if (name == absorberNames[side]) layer = &banks[side].absorber;
            if (layer)
            {
                layer->push_back({logical->GetSolid(), volume->GetObjectTranslation(),
                                  volume->GetObjectRotationValue().inverse()});
                break;
            }
        }
    }
    return banks;
}

inline bool ReadCameraBanks(const char* caller, Banks& banks)
{
    const auto* navigator = G4TransportationManager::GetTransportationManager()->GetNavigatorForTracking();
    const auto* world = navigator ? navigator->GetWorldVolume() : nullptr;
    if (!world)
    {
        G4Exception(caller, "MissingWorld", FatalException,
                    "The world volume must be initialized before generating directed gammas.");
        return false;
    }
    banks = ReadBanks(*world->GetLogicalVolume());
    for (const auto& bank : banks)
    {
        if (bank.scatterer.empty() || bank.absorber.empty())
        {
            G4Exception(caller, "MissingCameraLayers", FatalException,
                        "Expected logicScattererX1/X2 and logicDetectorX1/X2 in the world volume.");
            return false;
        }
    }
    return true;
}

template <std::size_t SourceCount>
inline G4double CommonCosineLimit(const Banks& banks,
                                 const std::array<G4ThreeVector, SourceCount>& sources)
{
    // Any accepted ray must enter an absorber. Enclose both absorber banks in
    // equal solid-angle caps that cover their bounding boxes from each source.
    G4double cosineLimit = 1.;
    for (std::size_t side = 0; side < banks.size(); ++side)
    {
        const G4double sign = side == 0 ? 1. : -1.;
        for (const auto& tile : banks[side].absorber)
        {
            G4ThreeVector low, high;
            tile.solid->BoundingLimits(low, high);
            const auto localToWorld = tile.worldToLocal.inverse();
            for (G4int corner = 0; corner < 8; ++corner)
            {
                const G4ThreeVector localCorner(corner & 1 ? high.x() : low.x(),
                                                corner & 2 ? high.y() : low.y(),
                                                corner & 4 ? high.z() : low.z());
                const auto worldCorner = tile.origin + localToWorld * localCorner;
                for (const auto& source : sources)
                {
                    const auto offset = worldCorner - source;
                    const G4double forward = sign * offset.z();
                    // Use the full sphere if a bank does not fit in its hemisphere.
                    if (!(forward > 0.) || !std::isfinite(offset.mag2())) return 0.;
                    cosineLimit = std::min(cosineLimit, forward / offset.mag());
                }
            }
        }
    }
    return cosineLimit < 1. ? std::nextafter(cosineLimit, 0.) : 0.;
}

inline G4double FirstEntry(const std::vector<Tile>& tiles, const G4ThreeVector& source,
                           const G4ThreeVector& direction)
{
    G4double first = kInfinity;
    for (const auto& tile : tiles)
    {
        const auto localSource = tile.worldToLocal * (source - tile.origin);
        const auto localDirection = tile.worldToLocal * direction;
        const G4double entry = tile.solid->Inside(localSource) == kInside
            ? 0. : tile.solid->DistanceToIn(localSource, localDirection);
        if (!(entry >= 0. && entry < first)) continue;

        // Require a path through the solid, including for grazing proposals.
        const G4double path = tile.solid->DistanceToOut(localSource + entry * localDirection,
                                                       localDirection);
        if (path > 0. && path < kInfinity) first = entry;
    }
    return first;
}

inline bool CrossesBank(const Bank& bank, const G4ThreeVector& source,
                        const G4ThreeVector& direction)
{
    const G4double scattererEntry = FirstEntry(bank.scatterer, source, direction);
    if (scattererEntry == kInfinity) return false;
    const G4double absorberEntry = FirstEntry(bank.absorber, source, direction);
    return absorberEntry < kInfinity && scattererEntry < absorberEntry;
}

inline bool TryDirection(const Banks& banks, const G4ThreeVector& source,
                         G4double cosineLimit, G4ThreeVector& direction)
{
    const std::size_t side = G4UniformRand() < 0.5 ? 0 : 1;
    const G4double sign = side == 0 ? 1. : -1.;
    const G4double mu = cosineLimit + (1. - cosineLimit) * G4UniformRand();
    const G4double phi = CLHEP::twopi * G4UniformRand();
    const G4double transverse = std::sqrt(std::max(0., 1. - mu * mu));
    direction = G4ThreeVector(transverse * std::cos(phi), transverse * std::sin(phi), sign * mu);

    return CrossesBank(banks[side], source, direction) ||
           (cosineLimit == 0. && CrossesBank(banks[1 - side], source, direction));
}

inline void EmitGamma(G4ParticleGun& gun, G4Event& event,
                      const G4ThreeVector& source, const G4ThreeVector& direction)
{
    gun.SetNumberOfParticles(1);
    gun.SetParticleDefinition(G4Gamma::GammaDefinition());
    gun.SetParticleEnergy(1460.822 * keV);
    gun.SetParticlePosition(source);
    gun.SetParticleMomentumDirection(direction);
    gun.SetParticleTime(0.);
    gun.GeneratePrimaryVertex(&event);
}
} // namespace Detail

// Supply the midpoint and full source separation in Geant4 length units.
inline void GenerateTwoPointGamma(G4ParticleGun& gun, G4Event& event,
                                  const G4ThreeVector& centre, G4double separation)
{
    if (!(separation >= 0.) || !std::isfinite(separation) || !std::isfinite(centre.mag2()))
    {
        G4Exception("KranosDirectedGamma::GenerateTwoPointGamma", "InvalidSources", FatalException,
                    "The two-point source needs a finite centre and non-negative separation.");
        return;
    }
    const G4ThreeVector shift(0.5 * separation, 0., 0.);
    const Detail::Sources sources = {centre - shift, centre + shift};

    Detail::Banks banks;
    if (!Detail::ReadCameraBanks("KranosDirectedGamma::GenerateTwoPointGamma", banks)) return;

    const G4double cosineLimit = Detail::CommonCosineLimit(banks, sources);
    for (G4int trial = 0; trial < Detail::maxTrials; ++trial)
    {
        // Redraw the source too, so equal emitter activity is preserved before acceptance.
        const auto& source = sources[G4UniformRand() < 0.5 ? 0 : 1];
        G4ThreeVector direction;
        if (Detail::TryDirection(banks, source, cosineLimit, direction))
        {
            Detail::EmitGamma(gun, event, source, direction);
            return;
        }
    }

    G4Exception("KranosDirectedGamma::GenerateTwoPointGamma", "NoCoincidentRay", FatalException,
                "No straight ray crossed a scatterer followed by an absorber on one bank after 100000 proposals. Check the source positions and detector alignment.");
}

// Sample a direction from a point in world coordinates and Geant4 length units.
inline bool SampleDirectionFromPosition(const G4ThreeVector& source,
                                        G4ThreeVector& direction)
{
    constexpr char caller[] = "KranosDirectedGamma::SampleDirectionFromPosition";
    if (!std::isfinite(source.mag2()))
    {
        G4Exception(caller, "InvalidSource", FatalException, "Source position must be finite.");
        return false;
    }

    Detail::Banks banks;
    if (!Detail::ReadCameraBanks(caller, banks)) return false;

    const std::array<G4ThreeVector, 1> sources = {source};
    const G4double cosineLimit = Detail::CommonCosineLimit(banks, sources);
    G4ThreeVector candidate;
    for (G4int trial = 0; trial < Detail::maxTrials; ++trial)
    {
        // Keep the position fixed so directional acceptance does not bias the sphere sampling.
        if (Detail::TryDirection(banks, source, cosineLimit, candidate))
        {
            direction = candidate;
            return true;
        }
    }

    G4ExceptionDescription message;
    message << "No ray entered a scatterer followed by an absorber after "
            << Detail::maxTrials << " proposals from source " << source / cm
            << " cm. Check the source and detector alignment.";
    G4Exception(caller, "NoCoincidentRay", FatalException, message);
    return false;
}

inline void GenerateFromPosition(G4ParticleGun& gun, G4Event& event,
                                 const G4ThreeVector& source)
{
    G4ThreeVector direction;
    if (SampleDirectionFromPosition(source, direction))
    {
        Detail::EmitGamma(gun, event, source, direction);
    }
}
} // namespace KranosDirectedGamma

#endif
