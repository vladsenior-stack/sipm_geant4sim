#include <TAxis.h>
#include <TBranch.h>
#include <TCanvas.h>
#include <TColor.h>
#include <TFile.h>
#include <TH1D.h>
#include <TH2.h>
#include <TH3.h>
#include <TLatex.h>
#include <TLeaf.h>
#include <TPad.h>
#include <TPolyLine3D.h>
#include <TString.h>
#include <TSystem.h>
#include <TTree.h>
#include <TVector3.h>
#include <TView.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <initializer_list>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <string>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>

// ROOT usage from analysis
//   .L NoLightReconstructComptonCones.C+
//   NoLightReconstructComptonCones("Results/local_0055/");
// Outputs are saved in the run directory under the named output subfolder.
//
// Set snapshotEvery to save a coarser snapshot sequence.
//   NoLightComptonConeOptions options;
//   options.snapshotEvery = 10;
//   NoLightReconstructComptonCones("Results/local_0055/", "NoLightComptonConeReconstruction", options);
// Set options.selectionOnly = true to diagnose interaction cuts alone.
// Axial runs use the two layer centres below. For FullThreeAxisKRANOSMULTICOMPCAM
// set options.threeAxisPairMask = 7 (A+B+C), 3 (A+B), 5 (A+C) or 6 (B+C).
// Use separate output subfolders when comparing masks on the same run.

struct NoLightComptonConeOptions
{
    int nThreads = 6;
    int kranosMultiplicity = 4;     // N modules along each axis in each layer
    // Positive-z crystal midplanes in global mm. The other bank uses their negatives.
    // Defaults for detectorZOffset = 120.4 mm, scatterer/absorber thickness 6/25 mm,
    // SiPM thickness 5 mm, camera gap 10 mm and aluminium wrap 0.1 mm.
    // Scatterer center = detectorZOffset - (absorber thickness - scatterer thickness)/2.
    // Absorber center = detectorZOffset + scatterer thickness + SiPM thickness + wrap + gap.
    double scattererCenterZMM = 110.9;
    double absorberCenterZMM = 141.5;
    double energyToKeV = 1000.;     // PreEnergy/PostEnergy are in MeV
    double brainRadiusMM = 107.7;
    TVector3 brainCenterMM{0., 0., 0.};
    int voxelsPerAxis = 65;
    double coneHalfWidthDeg = 5.;  // Angular tolerance on either side of the cone
    int snapshotEvery = 1;         // Also save the first and last accepted cones
    // A negative value leaves the two-hit cut off and uses 1 keV for three-hit events.
    double energyGapToleranceKeV = -1.;
    bool selectionOnly = false;
    int debugExamplesPerReason = 2;  // Per worker. Set to zero to print only the counts.
    unsigned threeAxisPairMask = 7;  // 0 = original axial geometry. Bits A/B/C = 1/2/4.
};

namespace NoLightComptonConeDetail
{
constexpr double pi = 3.14;
constexpr double radToDeg = 180. / pi;
constexpr double electronMassKeV = 511.;
const std::array<const char*, 4> positionTitles = {
    "Scatterer x", "Scatterer y", "Absorber x", "Absorber y"
};
const std::array<const char*, 4> layerNames = {
    "absorber +z", "absorber -z", "scatterer +z", "scatterer -z"
};

struct GammaHit
{
    Long64_t track = 0;
    Long64_t module = 0;
    double preEnergy = 0.;
    double postEnergy = 0.;
    double xMM = 0., yMM = 0., zMM = 0.;
};

struct EventHits
{
    Long64_t nCompton = 0, nPhoto = 0;
    GammaHit compton, secondCompton, photo;
};

enum class PairResult
{
    Accepted,
    NoPhoto,
    NoCompton,
    MultiplePhoto,
    TooManyComptons,
    InvalidPhotoModule,
    PhotoInScatterer,
    InvalidComptonModule,
    NoScattererCompton,
    ScattererOnOppositeSide,
    WrongAbsorberComptonLayer,
    TrackMismatch,
    ExcludedPair,
    Count
};

constexpr std::array<const char*, static_cast<std::size_t>(PairResult::Count)> pairLabels = {
    "Passed pair selection",
    "Compton only (no photoelectric hit)",
    "Photoelectric only (no Compton hit)",
    "Multiple photoelectric hits",
    "More than two Compton hits",
    "Photoelectric module outside the layer mapping",
    "Photoelectric hit in a scatterer",
    "Compton module outside the layer mapping",
    "All Compton hits in absorber layers",
    "Scatterer Compton in a different head from the photoelectric hit",
    "Second Compton outside the matching absorber layer",
    "Hits have different track IDs",
    "Pair excluded from this reconstruction"
};

struct PairSelection
{
    PairResult result;
    const GammaHit* scatterer = nullptr;
    const GammaHit* absorberCompton = nullptr;
};

struct SelectionCounts
{
    std::map<std::pair<Long64_t, Long64_t>, Long64_t> multiplicities;
    std::array<Long64_t, pairLabels.size()> pairs{};
    Long64_t badEnergy = 0;
    std::array<Long64_t, 2> energyPassed{};

    void Add(const SelectionCounts& other)
    {
        for (const auto& entry : other.multiplicities) multiplicities[entry.first] += entry.second;
        for (std::size_t i = 0; i < pairs.size(); ++i) pairs[i] += other.pairs[i];
        badEnergy += other.badEnergy;
        for (std::size_t i = 0; i < energyPassed.size(); ++i) energyPassed[i] += other.energyPassed[i];
    }
};

struct Cone
{
    Long64_t event = 0, track = 0;
    int worker = 0, side = 0;       // 1..2 axial, or 1..6 ordered A+, A-, B+, B-, C+, C-.
    int scattererModule = 0, absorberModule = 0;
    int photoelectricModule = 0, nCompton = 0;
    double scattererEnergyKeV = 0., absorberEnergyKeV = 0., energyGapKeV = 0.;
    double theta = 0., tiltXDeg = 0., tiltYDeg = 0.;
    TVector3 scatterer, absorber, axis;
};

std::vector<TLeaf*> EnableLeaves(TTree& tree, const std::vector<const char*>& names)
{
    tree.SetBranchStatus("*", false);
    std::vector<TLeaf*> leaves;
    for (const char* name : names)
    {
        auto* leaf = tree.GetLeaf(name);
        if (!leaf || leaf->GetLeafCount() || leaf->GetLenStatic() != 1)
        {
            std::cerr << tree.GetName() << " needs a scalar leaf named " << name << '\n';
            return {};
        }
        tree.SetBranchStatus(leaf->GetBranch()->GetName(), true);
        leaves.push_back(leaf);
    }
    return leaves;
}

bool ReadInteractions(TTree& tree, bool isCompton, int coordinates,
                      std::unordered_map<Long64_t, EventHits>& events)
{
    std::vector<const char*> names = {"iEvent", "iTrack", "iModule", "PreEnergy", "PostEnergy"};
    if (coordinates >= 2) names.insert(names.end(), {"fX", "fY"});
    if (coordinates == 3) names.push_back("fZ");
    const auto leaves = EnableLeaves(tree, names);
    if (leaves.empty()) return false;

    const Long64_t entries = tree.GetEntries();
    for (Long64_t row = 0; row < entries; ++row)
    {
        if (tree.GetEntry(row) <= 0)
        {
            std::cerr << "Cannot read " << tree.GetName() << " entry " << row << '\n';
            return false;
        }
        auto& event = events[leaves[0]->GetValueLong64()];
        const GammaHit hit{leaves[1]->GetValueLong64(), leaves[2]->GetValueLong64(),
                           leaves[3]->GetValue(), leaves[4]->GetValue(),
                           coordinates >= 2 ? leaves[5]->GetValue() : 0.,
                           coordinates >= 2 ? leaves[6]->GetValue() : 0.,
                           coordinates == 3 ? leaves[7]->GetValue() : 0.};
        if (isCompton)
        {
            if (++event.nCompton == 1) event.compton = hit;
            else if (event.nCompton == 2) event.secondCompton = hit;
        }
        else
        {
            if (++event.nPhoto == 1) event.photo = hit;
        }
    }
    return true;
}

int Layer(Long64_t module, int modulesPerLayer, unsigned pairMask)
{
    // Layer order follows the placement copy numbers.
    // Absorber +z, absorber -z, scatterer +z, scatterer -z.
    const int blocks = pairMask ? 12 : 4;
    if (module < 0 || module >= static_cast<Long64_t>(blocks) * modulesPerLayer) return -1;
    return static_cast<int>(module / modulesPerLayer);
}

std::string LayerLabel(int layer, unsigned pairMask)
{
    if (layer < 0) return "unmapped";
    if (!pairMask) return layerNames[layer];
    const char pair = static_cast<char>('A' + layer / 4);
    return std::string(1, pair) + (layer % 2 ? "- " : "+ ")
           + (layer % 4 < 2 ? "absorber" : "scatterer");
}

PairSelection SelectPair(const EventHits& hits, int modulesPerLayer, unsigned pairMask)
{
    if (hits.nPhoto == 0) return {PairResult::NoPhoto};
    if (hits.nCompton == 0) return {PairResult::NoCompton};
    if (hits.nPhoto != 1) return {PairResult::MultiplePhoto};
    if (hits.nCompton != 1 && hits.nCompton != 2) return {PairResult::TooManyComptons};

    const int photoLayer = Layer(hits.photo.module, modulesPerLayer, pairMask);
    if (photoLayer < 0) return {PairResult::InvalidPhotoModule};
    if (photoLayer % 4 >= 2) return {PairResult::PhotoInScatterer};

    // Identify the scatterer hit by layer, independent of tree row order.
    const GammaHit* scatterer = &hits.compton;
    const GammaHit* absorberCompton = hits.nCompton == 2 ? &hits.secondCompton : nullptr;
    int scattererLayer = Layer(scatterer->module, modulesPerLayer, pairMask);
    int secondLayer = absorberCompton ? Layer(absorberCompton->module, modulesPerLayer, pairMask) : -1;
    if (scattererLayer < 0 || (absorberCompton && secondLayer < 0))
        return {PairResult::InvalidComptonModule};
    if (absorberCompton && scattererLayer != photoLayer + 2)
    {
        std::swap(scatterer, absorberCompton);
        std::swap(scattererLayer, secondLayer);
    }
    if (scattererLayer != photoLayer + 2)
    {
        return {scattererLayer % 4 >= 2 || secondLayer % 4 >= 2
            ? PairResult::ScattererOnOppositeSide : PairResult::NoScattererCompton};
    }
    if (absorberCompton && secondLayer != photoLayer)
        return {PairResult::WrongAbsorberComptonLayer};
    if (scatterer->track != hits.photo.track ||
        (absorberCompton && absorberCompton->track != hits.photo.track))
        return {PairResult::TrackMismatch};

    if (pairMask && !(pairMask & (1u << (photoLayer / 4))))
        return {PairResult::ExcludedPair};
    return {PairResult::Accepted, scatterer, absorberCompton};
}

void PrintSelectionCounts(const SelectionCounts& counts)
{
    const auto events = std::accumulate(counts.pairs.begin(), counts.pairs.end(), Long64_t{0});
    const auto passed = counts.pairs[static_cast<std::size_t>(PairResult::Accepted)];
    const auto comptonOnly = counts.pairs[static_cast<std::size_t>(PairResult::NoPhoto)];
    const auto photoOnly = counts.pairs[static_cast<std::size_t>(PairResult::NoCompton)];
    const auto both = events - comptonOnly - photoOnly;
    std::cout << "  Gamma interaction events: " << events
              << "\n  Compton only: " << comptonOnly << ", photoelectric only: " << photoOnly
              << ", both: " << both
              << "\n  Passed pair selection: " << passed
              << "\n  Failed pair selection: " << events - passed
              << "\n  Both recorded, failed pair selection: " << both - passed
              << "\n  Failed energy/angle selection: " << counts.badEnergy
              << "\n  Energy-passing candidates: " << counts.energyPassed[0] << " two-hit, "
              << counts.energyPassed[1] << " three-hit\n";

    std::cout << "  Multiplicity counts (nCompton, nPhoto)\n";
    for (const auto& entry : counts.multiplicities)
    {
        std::cout << "    (" << entry.first.first << ", " << entry.first.second
                  << ")  " << entry.second << " events\n";
    }
    std::cout << "  Pair failures by first failing check\n";
    for (std::size_t i = 1; i < counts.pairs.size(); ++i)
    {
        if (counts.pairs[i] > 0) std::cout << "    " << counts.pairs[i] << "  " << pairLabels[i] << '\n';
    }
}

void PrintInteractionExample(Long64_t event, const EventHits& hits, const char* reason,
                             int modulesPerLayer, double energyToKeV, unsigned pairMask)
{
    std::cout << "  Example iEvent=" << event << "  " << reason
              << "  nCompton=" << hits.nCompton << "  nPhoto=" << hits.nPhoto << '\n';
    const auto printHit = [&](const char* name, const GammaHit& hit)
    {
        const int layer = Layer(hit.module, modulesPerLayer, pairMask);
        std::cout << "    " << name << " iTrack=" << hit.track << " iModule=" << hit.module
                  << " (" << LayerLabel(layer, pairMask) << ")"
                  << "  pre=" << energyToKeV * hit.preEnergy
                  << " keV  post=" << energyToKeV * hit.postEnergy << " keV\n";
    };
    if (hits.nCompton > 0) printHit("Compton row 1", hits.compton);
    if (hits.nCompton > 1) printHit("Compton row 2", hits.secondCompton);
    if (hits.nPhoto > 0) printHit("Photoelectric row 1", hits.photo);
}

bool SetEnergiesAndAngle(Cone& cone, const GammaHit& scatterer, const GammaHit& photo,
                         const GammaHit* absorberCompton, const NoLightComptonConeOptions& opt)
{
    const auto& firstAbsorberHit = absorberCompton ? *absorberCompton : photo;
    const double photoEnergy = opt.energyToKeV * (photo.preEnergy - photo.postEnergy);
    cone.scattererEnergyKeV = opt.energyToKeV * (scatterer.preEnergy - scatterer.postEnergy);
    cone.absorberEnergyKeV = photoEnergy;
    cone.energyGapKeV = opt.energyToKeV * (scatterer.postEnergy - firstAbsorberHit.preEnergy);

    double absorberGapKeV = 0.;
    if (absorberCompton)
    {
        const double transfer = opt.energyToKeV *
            (absorberCompton->preEnergy - absorberCompton->postEnergy);
        if (!(transfer > 0.) || scatterer.preEnergy <= absorberCompton->preEnergy ||
            absorberCompton->preEnergy <= photo.preEnergy) return false;
        cone.absorberEnergyKeV += transfer;
        absorberGapKeV = opt.energyToKeV * (absorberCompton->postEnergy - photo.preEnergy);
    }
    const double total = cone.scattererEnergyKeV + cone.absorberEnergyKeV;

    if (!(cone.scattererEnergyKeV > 0.) || !(photoEnergy > 0.) || !std::isfinite(total) ||
        !std::isfinite(cone.energyGapKeV) || !std::isfinite(absorberGapKeV)) return false;
    const double gapTolerance = absorberCompton && opt.energyGapToleranceKeV < 0.
        ? 1. : opt.energyGapToleranceKeV;
    if (gapTolerance >= 0. && (std::abs(cone.energyGapKeV) > gapTolerance ||
                              std::abs(absorberGapKeV) > gapTolerance)) return false;

    const double cosine = 1. - electronMassKeV * (1. / cone.absorberEnergyKeV - 1. / total);
    if (!std::isfinite(cosine) || cosine < -1. - 1.e-10 || cosine > 1. + 1.e-10) return false;
    cone.theta = std::acos(std::clamp(cosine, -1., 1.));
    return true;
}

bool BuildCone(Cone& cone, const GammaHit& scatterer, const GammaHit& absorber,
               const NoLightComptonConeOptions& opt)
{
    if (!std::isfinite(scatterer.xMM) || !std::isfinite(scatterer.yMM) ||
        !std::isfinite(absorber.xMM) || !std::isfinite(absorber.yMM)) return false;

    const double sideSign = cone.side % 2 ? 1. : -1.;
    const double zs = opt.threeAxisPairMask ? scatterer.zMM : sideSign * opt.scattererCenterZMM;
    const double za = opt.threeAxisPairMask ? absorber.zMM : sideSign * opt.absorberCenterZMM;
    if (!std::isfinite(zs) || !std::isfinite(za)) return false;
    cone.scatterer.SetXYZ(scatterer.xMM, scatterer.yMM, zs);
    cone.absorber.SetXYZ(absorber.xMM, absorber.yMM, za);

    // The cone axis points back from the absorber toward the source.
    const TVector3 displacement = cone.scatterer - cone.absorber;
    const double lengthSquared = displacement.Mag2();
    if (!(lengthSquared > 0.) || !std::isfinite(lengthSquared)) return false;
    cone.axis = displacement.Unit();
    // Diagnostic tilts use axes in the head plane. The cone itself stays in world coordinates.
    TVector3 u(1., 0., 0.), v(0., 1., 0.), w(0., 0., 1.);
    if (opt.threeAxisPairMask)
    {
        const int pair = (cone.side - 1) / 2;
        const double phi = 2. * std::acos(-1.) * pair / 3.;
        u.SetXYZ(-std::sin(phi), std::cos(phi), 0.);
        w.SetXYZ(std::sqrt(2./3.) * std::cos(phi), std::sqrt(2./3.) * std::sin(phi), 1./std::sqrt(3.));
        v = w.Cross(u);
    }
    const double inward = -sideSign * cone.axis.Dot(w);
    cone.tiltXDeg = radToDeg * std::atan2(cone.axis.Dot(u), inward);
    cone.tiltYDeg = radToDeg * std::atan2(cone.axis.Dot(v), inward);
    return true;
}

bool ReadWorker(const std::string& fileName, int worker, const NoLightComptonConeOptions& opt,
                std::vector<Cone>& cones, SelectionCounts& selection)
{
    TFile input(fileName.c_str(), "READ");
    TTree* comptons = nullptr;
    TTree* photoelectric = nullptr;
    if (!input.IsZombie())
    {
        input.GetObject("Comptons", comptons);
        input.GetObject("PHeffect", photoelectric);
    }
    if (!comptons || !photoelectric)
    {
        std::cerr << "Need Comptons and PHeffect in " << fileName << '\n';
        return false;
    }

    std::unordered_map<Long64_t, EventHits> events;
    const int coordinates = opt.selectionOnly ? 0 : (opt.threeAxisPairMask ? 3 : 2);
    if (!ReadInteractions(*comptons, true, coordinates, events) ||
        !ReadInteractions(*photoelectric, false, coordinates, events)) return false;

    const int m = opt.kranosMultiplicity * opt.kranosMultiplicity;
    const std::size_t initialSize = cones.size();
    Long64_t badPosition = 0;
    std::array<Long64_t, 2> reconstructed{};
    std::vector<std::pair<std::size_t, Long64_t>> pairExamples;
    std::vector<Long64_t> energyExamples;
    for (const auto& item : events)
    {
        const auto& hits = item.second;
        ++selection.multiplicities[{hits.nCompton, hits.nPhoto}];
        const auto pair = SelectPair(hits, m, opt.threeAxisPairMask);
        const auto result = static_cast<std::size_t>(pair.result);
        ++selection.pairs[result];
        if (pair.result != PairResult::Accepted)
        {
            if (selection.pairs[result] <= opt.debugExamplesPerReason)
                pairExamples.emplace_back(result, item.first);
            continue;
        }

        Cone cone;
        cone.worker = worker;
        cone.event = item.first;
        cone.track = pair.scatterer->track;
        const int layer = Layer(hits.photo.module, m, opt.threeAxisPairMask);
        cone.side = 2 * (layer / 4) + layer % 2 + 1;
        cone.scattererModule = static_cast<int>(pair.scatterer->module);
        // For three-hit events use the absorber Compton position for the axis.
        const auto& firstAbsorber = pair.absorberCompton ? *pair.absorberCompton : hits.photo;
        cone.absorberModule = static_cast<int>(firstAbsorber.module);
        cone.photoelectricModule = static_cast<int>(hits.photo.module);
        cone.nCompton = static_cast<int>(hits.nCompton);
        if (!SetEnergiesAndAngle(cone, *pair.scatterer, hits.photo, pair.absorberCompton, opt))
        {
            if (++selection.badEnergy <= opt.debugExamplesPerReason) energyExamples.push_back(item.first);
            continue;
        }
        ++selection.energyPassed[cone.nCompton - 1];
        if (opt.selectionOnly) continue;
        if (!BuildCone(cone, *pair.scatterer, firstAbsorber, opt))
        {
            ++badPosition;
            continue;
        }
        ++reconstructed[cone.nCompton - 1];
        cones.push_back(std::move(cone));
    }

    std::cout << fileName << '\n';
    PrintSelectionCounts(selection);
    std::sort(pairExamples.begin(), pairExamples.end());
    for (const auto& example : pairExamples)
        PrintInteractionExample(example.second, events.at(example.second), pairLabels[example.first],
                                m, opt.energyToKeV, opt.threeAxisPairMask);
    for (const auto event : energyExamples)
        PrintInteractionExample(event, events.at(event), "Energy/angle rejection", m, opt.energyToKeV, opt.threeAxisPairMask);

    if (opt.selectionOnly) return true;
    std::cout << "  Invalid interaction positions: " << badPosition
              << "\n  Reconstructed cones: " << cones.size() - initialSize
              << " (" << reconstructed[0] << " two-hit, "
              << reconstructed[1] << " three-hit)\n";
    return true;
}

struct Voxel
{
    int ix, iy, iz;
    TVector3 point;
    int overlap = 0;
};

std::vector<Voxel> MakeBrainVoxels(const NoLightComptonConeOptions& opt)
{
    std::vector<Voxel> voxels;
    const int n = opt.voxelsPerAxis;
    const double radius = opt.brainRadiusMM;
    const double step = 2. * radius / n;
    for (int ix = 1; ix <= n; ++ix)
    {
        for (int iy = 1; iy <= n; ++iy)
        {
            for (int iz = 1; iz <= n; ++iz)
            {
                const TVector3 offset(-radius + (ix - 0.5) * step,
                                      -radius + (iy - 0.5) * step,
                                      -radius + (iz - 0.5) * step);
                if (offset.Mag2() <= radius * radius)
                {
                    voxels.push_back({ix, iy, iz, opt.brainCenterMM + offset, 0});
                }
            }
        }
    }
    return voxels;
}

struct OverlapStats
{
    int maxOverlap = 0;
    Long64_t commonVoxels = 0;
};

OverlapStats AddCone(std::vector<Voxel>& voxels, const Cone& cone, int nCones, double halfWidthDeg)
{
    const double halfWidth = halfWidthDeg / radToDeg;
    const double minCos = std::cos(std::min(pi, cone.theta + halfWidth));
    const double maxCos = std::cos(std::max(0., cone.theta - halfWidth));

    OverlapStats stats;
    for (auto& voxel : voxels)
    {
        const TVector3 offset = voxel.point - cone.scatterer;
        const double length = offset.Mag();
        if (length > 0.)
        {
            const double cosine = cone.axis.Dot(offset) / length;
            if (cosine >= minCos && cosine <= maxCos) ++voxel.overlap;
        }
        stats.maxOverlap = std::max(stats.maxOverlap, voxel.overlap);
        if (voxel.overlap == nCones) ++stats.commonVoxels;
    }
    return stats;
}

void DrawLine3D(const std::vector<TVector3>& points, Color_t color, Style_t style = 1)
{
    auto* line = new TPolyLine3D(static_cast<int>(points.size()));
    for (std::size_t i = 0; i < points.size(); ++i)
    {
        line->SetPoint(static_cast<int>(i), points[i].X(), points[i].Y(), points[i].Z());
    }
    line->SetLineColor(color);
    line->SetLineStyle(style);
    line->SetBit(TObject::kCanDelete);
    line->Draw();
}

void DrawLatestCone(const Cone& cone, const NoLightComptonConeOptions& opt)
{
    const TVector3 center = opt.brainCenterMM;
    const double radius = opt.brainRadiusMM;
    const double extent = 1.08 * std::max({radius, (cone.scatterer - center).Mag(),
                                          (cone.absorber - center).Mag()});
    auto* view = TView::CreateView(1);
    if (!view) return;
    view->SetRange(center.X() - extent, center.Y() - extent, center.Z() - extent,
                   center.X() + extent, center.Y() + extent, center.Z() + extent);
    gPad->SetTheta(22.);
    gPad->SetPhi(37.);

    // Three great circles give the outline of the spherical reconstruction region.
    std::array<std::vector<TVector3>, 3> rings;
    const int samples = 96;
    for (int i = 0; i <= samples; ++i)
    {
        const double phi = 2. * pi * i / samples;
        const double x = radius * std::cos(phi);
        const double y = radius * std::sin(phi);
        rings[0].push_back(center + TVector3(x, y, 0.));
        rings[1].push_back(center + TVector3(x, 0., y));
        rings[2].push_back(center + TVector3(0., x, y));
    }
    for (const auto& ring : rings) DrawLine3D(ring, kGray + 1);
    DrawLine3D({cone.absorber, cone.scatterer}, kAzure + 2);

    // Trace rays on the nominal cone surface and clip each ray to the brain.
    const TVector3 u = cone.axis.Orthogonal().Unit();
    const TVector3 v = cone.axis.Cross(u);
    const TVector3 origin = cone.scatterer - center;
    for (int i = 0; i < samples; ++i)
    {
        const double phi = 2. * pi * i / samples;
        const TVector3 direction = std::cos(cone.theta) * cone.axis +
            std::sin(cone.theta) * (std::cos(phi) * u + std::sin(phi) * v);
        const double b = origin.Dot(direction);
        const double discriminant = b * b - origin.Mag2() + radius * radius;
        if (discriminant < 0.) continue;
        const double root = std::sqrt(discriminant);
        const double near = std::max(0., -b - root);
        const double far = -b + root;
        if (far <= near) continue;
        const TVector3 entry = cone.scatterer + near * direction;
        const TVector3 exit = cone.scatterer + far * direction;
        DrawLine3D({entry, exit}, kOrange + 7);
        if (i % 12 == 0 && near > 0.) DrawLine3D({cone.scatterer, entry}, kOrange + 7, 2);
    }
}

void DrawProgress(TCanvas& canvas, const Cone& cone, const std::vector<Voxel>& voxels,
                  int nCones, const OverlapStats& stats, const NoLightComptonConeOptions& opt)
{
    canvas.Clear();
    canvas.Divide(2, 2);
    canvas.cd(1);
    DrawLatestCone(cone, opt);

    TLatex label;
    label.SetTextSize(0.045);
    label.DrawLatexNDC(0.08, 0.93, "Latest cone inside brain");
    label.SetTextSize(0.035);
    label.DrawLatexNDC(0.08, 0.86, Form("Event %lld, worker %d, #theta = %.1f#circ",
        static_cast<long long>(cone.event), cone.worker, cone.theta * radToDeg));
    label.DrawLatexNDC(0.08, 0.11, Form("Maximum overlap %d / %d cones", stats.maxOverlap, nCones));
    label.DrawLatexNDC(0.08, 0.055, Form("Common intersection %lld voxels (#pm%.1f#circ band)",
        static_cast<long long>(stats.commonVoxels), opt.coneHalfWidthDeg));

    const int n = opt.voxelsPerAxis;
    const double r = opt.brainRadiusMM;
    const double x = opt.brainCenterMM.X(), y = opt.brainCenterMM.Y(), z = opt.brainCenterMM.Z();
    TH2I xy("hMaxOverlapXY", "XY projection;x [mm];y [mm];Compatible cones",
            n, x - r, x + r, n, y - r, y + r);
    TH2I xz("hMaxOverlapXZ", "XZ projection;x [mm];z [mm];Compatible cones",
            n, x - r, x + r, n, z - r, z + r);
    TH2I yz("hMaxOverlapYZ", "YZ projection;y [mm];z [mm];Compatible cones",
            n, y - r, y + r, n, z - r, z + r);
    std::array<TH2I*, 3> projections = {&xy, &xz, &yz};
    for (auto* histogram : projections)
    {
        histogram->SetDirectory(nullptr);
        histogram->SetStats(false);
        histogram->SetMinimum(0.);
    }

    // Take the maximum along the omitted coordinate, after accumulating in 3D.
    for (const auto& voxel : voxels)
    {
        if (voxel.overlap == 0) continue;
        const std::array<int, 3> bins = {xy.GetBin(voxel.ix, voxel.iy),
            xz.GetBin(voxel.ix, voxel.iz), yz.GetBin(voxel.iy, voxel.iz)};
        for (std::size_t i = 0; i < projections.size(); ++i)
        {
            auto& h = *projections[i];
            if (voxel.overlap > h.GetBinContent(bins[i])) h.SetBinContent(bins[i], voxel.overlap);
        }
    }

    for (std::size_t i = 0; i < projections.size(); ++i)
    {
        canvas.cd(static_cast<int>(i) + 2);
        gPad->SetRightMargin(0.16);
        auto& histogram = *projections[i];
        histogram.SetMaximum(std::max(1.0, histogram.GetMaximum()));
        histogram.DrawCopy("COLZ");
        if (stats.commonVoxels > 0)
        {
            const double level = nCones - 0.5;
            histogram.SetContour(1, &level);
            histogram.SetLineColor(kMagenta + 3);
            histogram.SetLineWidth(2);
            histogram.DrawCopy("CONT3 SAME", "_commonContour");
        }
    }
    canvas.Modified();
    canvas.Update();
}

void WriteOverlap(TFile& output, const std::vector<Voxel>& voxels, int nCones,
                  const NoLightComptonConeOptions& opt)
{
    const int n = opt.voxelsPerAxis;
    const double r = opt.brainRadiusMM;
    const double x = opt.brainCenterMM.X(), y = opt.brainCenterMM.Y(), z = opt.brainCenterMM.Z();
    TH3I overlap("hConeOverlap3D", "Number of compatible cones;x [mm];y [mm];z [mm]",
                 n, x - r, x + r, n, y - r, y + r, n, z - r, z + r);
    TH3I intersection("hCommonIntersection3D", "Voxels compatible with every cone;x [mm];y [mm];z [mm]",
                      n, x - r, x + r, n, y - r, y + r, n, z - r, z + r);
    overlap.SetDirectory(nullptr);
    intersection.SetDirectory(nullptr);
    for (const auto& voxel : voxels)
    {
        if (voxel.overlap > 0) overlap.SetBinContent(voxel.ix, voxel.iy, voxel.iz, voxel.overlap);
        if (voxel.overlap == nCones) intersection.SetBinContent(voxel.ix, voxel.iy, voxel.iz, 1);
    }
    output.cd();
    overlap.Write();
    intersection.Write();
}

void WriteDiagnostics(TFile& output, const std::string& outputPath,
                      const std::vector<Cone>& cones, bool tilted)
{
    TH1D theta("hComptonTheta", "Compton opening angle;#theta [deg];Cones", 90, 0., 180.001);
    TH1D tiltX("hAxisTiltX", "Source-facing cone axis;X tilt [deg];Cones", 90, -90., 90.);
    TH1D tiltY("hAxisTiltY", "Source-facing cone axis;Y tilt [deg];Cones", 90, -90., 90.);
    if (tilted)
    {
        tiltX.GetXaxis()->SetTitle("Head-local u tilt [deg]");
        tiltY.GetXaxis()->SetTitle("Head-local v tilt [deg]");
    }
    const std::array<TH1D*, 3> angles = {&tiltX, &tiltY, &theta};
    for (auto* h : angles)
    {
        h->SetDirectory(nullptr);
        h->SetStats(false);
        h->SetLineColor(kAzure + 2);
        h->SetLineWidth(2);
    }
    for (const auto& cone : cones)
    {
        theta.Fill(cone.theta * radToDeg);
        tiltX.Fill(cone.tiltXDeg);
        tiltY.Fill(cone.tiltYDeg);
    }
    TCanvas angleCanvas("cComptonAngles", "Reconstructed angles", 1500, 470);
    angleCanvas.Divide(3, 1);
    output.cd();
    for (std::size_t i = 0; i < angles.size(); ++i)
    {
        angleCanvas.cd(static_cast<int>(i) + 1);
        gPad->SetGrid();
        angles[i]->DrawCopy("HIST");
        angles[i]->Write();
    }
    angleCanvas.SaveAs((outputPath + "angles.png").c_str());
    angleCanvas.Write();

    TCanvas positionCanvas("cReconstructedPositions", "Interaction positions", 1200, 900);
    positionCanvas.Divide(2, 2);
    for (std::size_t axis = 0; axis < positionTitles.size(); ++axis)
    {
        const auto position = [axis](const Cone& cone)
        {
            const auto& hit = axis < 2 ? cone.scatterer : cone.absorber;
            return axis % 2 == 0 ? hit.X() : hit.Y();
        };
        double low = std::numeric_limits<double>::infinity();
        double high = -low;
        for (const auto& cone : cones)
        {
            low = std::min(low, position(cone));
            high = std::max(high, position(cone));
        }
        const double pad = std::max(1., 0.04 * (high - low));
        const std::string title = std::string(positionTitles[axis]) + ";Position [mm];Cones";
        TH1D histogram(Form("hPositionInteraction_%zu", axis), title.c_str(), 60, low - pad, high + pad);
        histogram.SetDirectory(nullptr);
        histogram.SetStats(false);
        histogram.SetLineColor(kAzure + 2);
        histogram.SetLineWidth(2);
        for (const auto& cone : cones) histogram.Fill(position(cone));

        positionCanvas.cd(static_cast<int>(axis) + 1);
        gPad->SetGrid();
        histogram.SetMinimum(0.);
        histogram.SetMaximum(1.22 * histogram.GetMaximum());
        histogram.DrawCopy("HIST");
        histogram.Write();
    }
    positionCanvas.SaveAs((outputPath + "positions.png").c_str());
    positionCanvas.Write();
}

bool EnsureDirectory(const std::string& directory)
{
    return !gSystem->AccessPathName(directory.c_str()) ||
           gSystem->mkdir(directory.c_str(), true) == 0;
}

bool WriteReconstruction(const std::string& outputPath, const std::vector<Cone>& cones,
                         const NoLightComptonConeOptions& opt)
{
    const std::string rootPath = outputPath + "ComptonConeReconstruction.root";
    TFile output(rootPath.c_str(), "RECREATE");
    if (output.IsZombie())
    {
        std::cerr << "Cannot create " << rootPath << '\n';
        return false;
    }

    Long64_t event = 0, track = 0, nLightS = 0, nLightA = 0, commonVoxels = 0;
    int worker = 0, side = 0, scattererModule = 0, absorberModule = 0, nCones = 0, maxOverlap = 0;
    int photoelectricModule = 0, nCompton = 0;
    double scatterer[3] = {}, absorber[3] = {}, axis[3] = {};
    double eS = 0., eA = 0., energyGap = 0., thetaDeg = 0., tiltX = 0., tiltY = 0.;
    double commonVolume = 0.;
    // Preserve the output tree schema. Optical quantities are unavailable in this macro.
    bool gaussianXY[4] = {};
    int lightFitStatus[4] = {-999, -999, -999, -999};
    int lightFitCovStatus[4] = {-1, -1, -1, -1};
    std::array<double, 4> unavailableLightValues;
    unavailableLightValues.fill(std::numeric_limits<double>::quiet_NaN());

    TTree tree("ReconstructedCones", "One cone per selected event");
    tree.SetDirectory(nullptr);
    tree.Branch("iEvent", &event, "iEvent/L");
    tree.Branch("iTrack", &track, "iTrack/L");
    tree.Branch("worker", &worker, "worker/I");
    tree.Branch("side", &side, "side/I");
    tree.Branch("scattererModule", &scattererModule, "scattererModule/I");
    tree.Branch("absorberModule", &absorberModule, "absorberModule/I");
    tree.Branch("photoelectricModule", &photoelectricModule, "photoelectricModule/I");
    tree.Branch("nCompton", &nCompton, "nCompton/I");
    tree.Branch("nScattererLight", &nLightS, "nScattererLight/L");
    tree.Branch("nAbsorberLight", &nLightA, "nAbsorberLight/L");
    tree.Branch("scattererXYZMM", scatterer, "scattererXYZMM[3]/D");
    tree.Branch("absorberXYZMM", absorber, "absorberXYZMM[3]/D");
    tree.Branch("sourceFacingAxis", axis, "sourceFacingAxis[3]/D");
    tree.Branch("gaussianXY", gaussianXY, "gaussianXY[4]/O"); // Sx, Sy, Ax, Ay
    // Profile arrays follow the same axis order as gaussianXY. Status -999 denotes no fit attempt.
    tree.Branch("lightFitStatus", lightFitStatus, "lightFitStatus[4]/I");
    tree.Branch("lightFitCovStatus", lightFitCovStatus, "lightFitCovStatus[4]/I");
    tree.Branch("lightBinnedMeanMM", unavailableLightValues.data(), "lightBinnedMeanMM[4]/D");
    tree.Branch("lightFitMeanMM", unavailableLightValues.data(), "lightFitMeanMM[4]/D");
    tree.Branch("lightFitSigmaMM", unavailableLightValues.data(), "lightFitSigmaMM[4]/D");
    tree.Branch("lightFitEdgeDistanceMM", unavailableLightValues.data(), "lightFitEdgeDistanceMM[4]/D");
    tree.Branch("lightFitChi2PerNdf", unavailableLightValues.data(), "lightFitChi2PerNdf[4]/D");
    tree.Branch("scattererEnergyKeV", &eS, "scattererEnergyKeV/D");
    tree.Branch("absorberEnergyKeV", &eA, "absorberEnergyKeV/D");
    tree.Branch("energyGapKeV", &energyGap, "energyGapKeV/D");
    tree.Branch("thetaDeg", &thetaDeg, "thetaDeg/D");
    tree.Branch("axisTiltXDeg", &tiltX, "axisTiltXDeg/D");
    tree.Branch("axisTiltYDeg", &tiltY, "axisTiltYDeg/D");

    TTree progress("ConeProgress", "Accumulated cone overlap after each event");
    progress.SetDirectory(nullptr);
    progress.Branch("nCones", &nCones, "nCones/I");
    progress.Branch("iEvent", &event, "iEvent/L");
    progress.Branch("worker", &worker, "worker/I");
    progress.Branch("maxOverlap", &maxOverlap, "maxOverlap/I");
    progress.Branch("commonVoxels", &commonVoxels, "commonVoxels/L");
    progress.Branch("commonVolumeMM3", &commonVolume, "commonVolumeMM3/D");

    auto voxels = MakeBrainVoxels(opt);
    const double voxelSide = 2. * opt.brainRadiusMM / opt.voxelsPerAxis;
    const double voxelVolume = voxelSide * voxelSide * voxelSide;
    TCanvas coneCanvas("cConeProgress", "Cone reconstruction in the brain", 1450, 1100);
    for (const auto& cone : cones)
    {
        event = cone.event;
        track = cone.track;
        worker = cone.worker;
        side = cone.side;
        scattererModule = cone.scattererModule;
        absorberModule = cone.absorberModule;
        photoelectricModule = cone.photoelectricModule;
        nCompton = cone.nCompton;
        cone.scatterer.GetXYZ(scatterer);
        cone.absorber.GetXYZ(absorber);
        cone.axis.GetXYZ(axis);
        eS = cone.scattererEnergyKeV;
        eA = cone.absorberEnergyKeV;
        energyGap = cone.energyGapKeV;
        thetaDeg = cone.theta * radToDeg;
        tiltX = cone.tiltXDeg;
        tiltY = cone.tiltYDeg;
        tree.Fill();

        ++nCones;
        const auto stats = AddCone(voxels, cone, nCones, opt.coneHalfWidthDeg);
        maxOverlap = stats.maxOverlap;
        commonVoxels = stats.commonVoxels;
        commonVolume = commonVoxels * voxelVolume;
        progress.Fill();

        //if (nCones == 1 || nCones % opt.snapshotEvery == 0 ||
        //    static_cast<std::size_t>(nCones) == cones.size())
        if (nCones == cones.size())
        {
            DrawProgress(coneCanvas, cone, voxels, nCones, stats, opt);
            const std::string name = Form("cone_%06d_event_%09lld_t%d.png",
                nCones, static_cast<long long>(event), worker);
            coneCanvas.SaveAs((outputPath + "cone_snapshots/" + name).c_str());
        }
    }

    output.cd();
    tree.Write();
    progress.Write();
    coneCanvas.Write();
    WriteOverlap(output, voxels, nCones, opt);
    WriteDiagnostics(output, outputPath, cones, opt.threeAxisPairMask != 0);
    output.Close();
    std::cout << "Saved " << nCones << " cones in " << rootPath << '\n';
    return true;
}
} // namespace NoLightComptonConeDetail

void NoLightReconstructComptonCones_ThreeAxis(const std::string& inputPath = "Results/local_0052/",
                                    const std::string& outputDir = "NoLightComptonConeReconstruction",
                                    const NoLightComptonConeOptions& opt = NoLightComptonConeOptions{})
{
    using namespace NoLightComptonConeDetail;

    if (inputPath.empty() || outputDir.empty() || opt.threeAxisPairMask > 7 ||
        opt.nThreads < 1 || opt.kranosMultiplicity < 1 ||
        1LL * opt.kranosMultiplicity * opt.kranosMultiplicity >
            std::numeric_limits<int>::max() / (opt.threeAxisPairMask ? 12 : 4) ||
        opt.voxelsPerAxis < 2 || opt.snapshotEvery < 1 ||
        !(opt.brainRadiusMM > 0.) || !std::isfinite(opt.brainRadiusMM) ||
        !(opt.energyToKeV > 0.) || !std::isfinite(opt.energyToKeV) ||
        !std::isfinite(opt.brainCenterMM.Mag2()) || !std::isfinite(opt.energyGapToleranceKeV) ||
        !(opt.coneHalfWidthDeg > 0. && opt.coneHalfWidthDeg < 180.))
    {
        std::cerr << "Invalid input path, output path, or reconstruction settings.\n";
        return;
    }

    if (!opt.selectionOnly && !opt.threeAxisPairMask &&
        (!(opt.scattererCenterZMM > 0.) || !(opt.absorberCenterZMM > opt.scattererCenterZMM) ||
         !std::isfinite(opt.absorberCenterZMM)))
    {
        std::cerr << "Set the positive-z crystal centers in mm, with the absorber farther out.\n";
        return;
    }

    const std::string input = inputPath.back() == '/' ? inputPath : inputPath + '/';
    const std::string output = input + outputDir + (outputDir.back() == '/' ? "" : "/");
    std::cout << "Reading run directory " << input << '\n';
    if (opt.threeAxisPairMask)
        std::cout << "Tilted heads, world interaction fX/fY/fZ, pair mask " << opt.threeAxisPairMask << '\n';
    else if (!opt.selectionOnly)
    {
        std::cout << "Using logged fX/fY at scatterer z = +/-" << opt.scattererCenterZMM
                  << " mm and absorber z = +/-" << opt.absorberCenterZMM << " mm\n";
    }
    const int modulesPerLayer = opt.kranosMultiplicity * opt.kranosMultiplicity;
    std::cout << "Module mapping with kranosMultiplicity=" << opt.kranosMultiplicity << '\n';
    const int blocks = opt.threeAxisPairMask ? 12 : 4;
    for (int layer = 0; layer < blocks; ++layer)
    {
        const auto firstModule = layer * modulesPerLayer;
        std::cout << "  " << LayerLabel(layer, opt.threeAxisPairMask) << " modules " << firstModule
                  << '-' << firstModule + modulesPerLayer - 1 << '\n';
    }
    SelectionCounts totalSelection;
    std::vector<Cone> cones;
    int usableFiles = 0;
    for (int worker = 0; worker < opt.nThreads; ++worker)
    {
        const std::string file = Form("%soutput0_t%d.root", input.c_str(), worker);
        if (gSystem->AccessPathName(file.c_str()))
        {
            std::cerr << "Skipping missing file " << file << '\n';
            continue;
        }
        SelectionCounts workerSelection;
        if (ReadWorker(file, worker, opt, cones, workerSelection))
        {
            ++usableFiles;
            totalSelection.Add(workerSelection);
        }
        else std::cerr << "Skipping unreadable worker file " << file << '\n';
    }

    if (usableFiles == 0)
    {
        const std::string serialFile = input + "output0.root";
        SelectionCounts serialSelection;
        if (!gSystem->AccessPathName(serialFile.c_str()) &&
            ReadWorker(serialFile, 0, opt, cones, serialSelection))
        {
            ++usableFiles;
            totalSelection.Add(serialSelection);
        }
    }

    std::cout << "Read " << usableFiles << " simulation files.\n";
    if (usableFiles > 0)
    {
        std::cout << "Run-wide selection summary\n";
        PrintSelectionCounts(totalSelection);
    }
    if (opt.selectionOnly) return;
    if (cones.empty())
    {
        std::cerr << "No valid cones. Check the pair, energy and interaction position counts above.\n";
        return;
    }
    std::sort(cones.begin(), cones.end(), [](const Cone& left, const Cone& right)
    {
        return std::tie(left.event, left.worker) < std::tie(right.event, right.worker);
    });

    if (!EnsureDirectory(output + "cone_snapshots"))
    {
        std::cerr << "Cannot create output directories under " << output << '\n';
        return;
    }
    WriteReconstruction(output, cones, opt);
}
