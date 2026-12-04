#include <TAxis.h>
#include <TBranch.h>
#include <TCanvas.h>
#include <TColor.h>
#include <TDirectory.h>
#include <TF1.h>
#include <TFile.h>
#include <TFitResult.h>
#include <TFitResultPtr.h>
#include <TH1D.h>
#include <TH2.h>
#include <TH3.h>
#include <TLatex.h>
#include <TLeaf.h>
#include <TLegend.h>
#include <TLine.h>
#include <TList.h>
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
#include <memory>
#include <numeric>
#include <string>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>

// ROOT usage from analysis
//   .L ReconstructComptonCones.C+
//   ReconstructComptonCones("Results/local_0055/");
// Outputs are saved in the run directory under the named output subfolder.
//
// Set snapshotEvery to save a coarser snapshot sequence.
//   ComptonConeOptions options;
//   options.snapshotEvery = 10;
//   ReconstructComptonCones("Results/local_0055/", "ComptonConeReconstruction", options);
// Set options.selectionOnly = true to diagnose interaction cuts without reading optical hits.

struct ComptonConeOptions
{
    int nThreads = 6;
    int kranosMultiplicity = 4;     // N modules along each axis in each layer
    double scattererThicknessMM = 6.;
    double absorberThicknessMM = 25.;
    double energyToKeV = 1000.;     // PreEnergy/PostEnergy are in MeV
    double lightBinWidthMM = 1.;    // fX, fY, fZ are global positions in mm
    int minimumFitPhotons = 12;
    double brainRadiusMM = 107.7;
    TVector3 brainCenterMM{0., 0., 0.};
    int voxelsPerAxis = 65;
    double coneHalfWidthDeg = 5.;  // Angular tolerance on either side of the cone
    int snapshotEvery = 1;         // Also save the first and last accepted cones
    // A negative value leaves the two-hit cut off and uses 1 keV for three-hit events.
    double energyGapToleranceKeV = -1.;
    bool selectionOnly = false;
    int debugExamplesPerReason = 2;  // Per worker. Set to zero to print only the counts.
};

namespace ComptonConeDetail
{
constexpr double pi = 3.14;
constexpr double radToDeg = 180. / pi;
constexpr double electronMassKeV = 511.;
const std::array<const char*, 4> profileNames = {
    "hScattererLightX", "hScattererLightY", "hAbsorberLightX", "hAbsorberLightY"
};
const std::array<const char*, 4> positionTitles = {
    "Scatterer x", "Scatterer y", "Absorber x", "Absorber y"
};
const std::array<const char*, 4> layerNames = {
    "absorber +z", "absorber -z", "scatterer +z", "scatterer -z"
};
constexpr int fitNotAttempted = -999;

struct GammaHit
{
    Long64_t track = 0;
    Long64_t module = 0;
    double preEnergy = 0.;
    double postEnergy = 0.;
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
    "Scatterer Compton on the opposite side from the photoelectric hit",
    "Second Compton outside the matching absorber layer",
    "Hits have different track IDs"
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

struct LightProfile
{
    Long64_t n = 0;
    double sumZ = 0.;
    std::map<int, Long64_t> xBins, yBins;

    void Add(double x, double y, double z, double binWidth)
    {
        ++xBins[static_cast<int>(std::floor(x / binWidth))];
        ++yBins[static_cast<int>(std::floor(y / binWidth))];
        ++n;
        sumZ += z;
    }
};

struct LightEstimate
{
    std::unique_ptr<TH1D> histogram;
    double position = 0.;
    bool gaussian = false;
    int fitStatus = fitNotAttempted;
    int fitCovStatus = -1;
    double binnedMeanMM = 0.;
    double fitMeanMM = std::numeric_limits<double>::quiet_NaN();
    double fitSigmaMM = std::numeric_limits<double>::quiet_NaN();
    double fitEdgeDistanceMM = std::numeric_limits<double>::quiet_NaN();
    double fitChi2PerNdf = std::numeric_limits<double>::quiet_NaN();
};

struct Cone
{
    Long64_t event = 0, track = 0;
    int worker = 0, side = 0;       // side 1 is +z, side 2 is -z
    int scattererModule = 0, absorberModule = 0;
    int photoelectricModule = 0, nCompton = 0;
    Long64_t nScattererLight = 0, nAbsorberLight = 0;
    double scattererEnergyKeV = 0., absorberEnergyKeV = 0., energyGapKeV = 0.;
    double theta = 0., tiltXDeg = 0., tiltYDeg = 0.;
    TVector3 scatterer, absorber, axis;
    std::array<LightEstimate, 4> light;
};

struct Candidate
{
    Cone cone;
    LightProfile scattererLight, absorberLight;
    std::map<Long64_t, Long64_t> lightRowsByModule;
};

struct WorkerCounts
{
    Long64_t missingLight = 0, badDepth = 0;
    Long64_t missingScattererOnly = 0, missingAbsorberOnly = 0, missingBoth = 0;
    std::array<Long64_t, 2> reconstructed{};
};

std::vector<TLeaf*> EnableLeaves(TTree& tree, std::initializer_list<const char*> names)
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

bool ReadInteractions(TTree& tree, bool isCompton,
                      std::unordered_map<Long64_t, EventHits>& events)
{
    const auto leaves = EnableLeaves(tree, {"iEvent", "iTrack", "iModule", "PreEnergy", "PostEnergy"});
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
                           leaves[3]->GetValue(), leaves[4]->GetValue()};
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

int Layer(Long64_t module, int modulesPerLayer)
{
    // Layer order follows the placement copy numbers.
    // Absorber +z, absorber -z, scatterer +z, scatterer -z.
    if (module < 0 || module >= 4LL * modulesPerLayer) return -1;
    return static_cast<int>(module / modulesPerLayer);
}

PairSelection SelectPair(const EventHits& hits, int modulesPerLayer)
{
    if (hits.nPhoto == 0) return {PairResult::NoPhoto};
    if (hits.nCompton == 0) return {PairResult::NoCompton};
    if (hits.nPhoto != 1) return {PairResult::MultiplePhoto};
    if (hits.nCompton != 1 && hits.nCompton != 2) return {PairResult::TooManyComptons};

    const int photoLayer = Layer(hits.photo.module, modulesPerLayer);
    if (photoLayer < 0) return {PairResult::InvalidPhotoModule};
    if (photoLayer >= 2) return {PairResult::PhotoInScatterer};

    // Identify the scatterer hit by layer, independent of tree row order.
    const GammaHit* scatterer = &hits.compton;
    const GammaHit* absorberCompton = hits.nCompton == 2 ? &hits.secondCompton : nullptr;
    int scattererLayer = Layer(scatterer->module, modulesPerLayer);
    int secondLayer = absorberCompton ? Layer(absorberCompton->module, modulesPerLayer) : -1;
    if (scattererLayer < 0 || (absorberCompton && secondLayer < 0))
        return {PairResult::InvalidComptonModule};
    if (absorberCompton && scattererLayer != photoLayer + 2)
    {
        std::swap(scatterer, absorberCompton);
        std::swap(scattererLayer, secondLayer);
    }
    if (scattererLayer != photoLayer + 2)
    {
        return {scattererLayer >= 2 || secondLayer >= 2
            ? PairResult::ScattererOnOppositeSide : PairResult::NoScattererCompton};
    }
    if (absorberCompton && secondLayer != photoLayer)
        return {PairResult::WrongAbsorberComptonLayer};
    if (scatterer->track != hits.photo.track ||
        (absorberCompton && absorberCompton->track != hits.photo.track))
        return {PairResult::TrackMismatch};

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
                             int modulesPerLayer, double energyToKeV)
{
    std::cout << "  Example iEvent=" << event << "  " << reason
              << "  nCompton=" << hits.nCompton << "  nPhoto=" << hits.nPhoto << '\n';
    const auto printHit = [&](const char* name, const GammaHit& hit)
    {
        const int layer = Layer(hit.module, modulesPerLayer);
        std::cout << "    " << name << " iTrack=" << hit.track << " iModule=" << hit.module
                  << " (" << (layer < 0 ? "unmapped" : layerNames[layer]) << ")"
                  << "  pre=" << energyToKeV * hit.preEnergy
                  << " keV  post=" << energyToKeV * hit.postEnergy << " keV\n";
    };
    if (hits.nCompton > 0) printHit("Compton row 1", hits.compton);
    if (hits.nCompton > 1) printHit("Compton row 2", hits.secondCompton);
    if (hits.nPhoto > 0) printHit("Photoelectric row 1", hits.photo);
}

bool SetEnergiesAndAngle(Cone& cone, const GammaHit& scatterer, const GammaHit& photo,
                         const GammaHit* absorberCompton, const ComptonConeOptions& opt)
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

bool ReadLight(TTree& tree, const ComptonConeOptions& opt,
               std::unordered_map<Long64_t, Candidate>& candidates)
{
    const auto leaves = EnableLeaves(tree, {"iEvent", "iModule", "fX", "fY", "fZ"});
    if (leaves.empty()) return false;
    if (candidates.empty()) return true;

    const Long64_t entries = tree.GetEntries();
    for (Long64_t row = 0; row < entries; ++row)
    {
        if (tree.GetEntry(row) <= 0)
        {
            std::cerr << "Cannot read " << tree.GetName() << " entry " << row << '\n';
            return false;
        }
        const auto found = candidates.find(leaves[0]->GetValueLong64());
        if (found == candidates.end()) continue;

        auto& candidate = found->second;
        const Long64_t module = leaves[1]->GetValueLong64();
        ++candidate.lightRowsByModule[module];
        LightProfile* light = nullptr;
        if (module == candidate.cone.scattererModule) light = &candidate.scattererLight;
        if (module == candidate.cone.absorberModule) light = &candidate.absorberLight;
        if (!light) continue;

        const double x = leaves[2]->GetValue();
        const double y = leaves[3]->GetValue();
        const double z = leaves[4]->GetValue();
        if (std::isfinite(x) && std::isfinite(y) && std::isfinite(z))
        {
            light->Add(x, y, z, opt.lightBinWidthMM);
        }
    }
    return true;
}

LightEstimate FitLight(const std::map<int, Long64_t>& bins, Long64_t nPhotons,
                       std::size_t axis, const ComptonConeOptions& opt)
{
    const int first = bins.begin()->first;
    const int last = bins.rbegin()->first;
    const double low = first * opt.lightBinWidthMM;
    const double high = (last + 1) * opt.lightBinWidthMM;
    const char* coordinate = axis % 2 == 0 ? "x" : "y";

    LightEstimate estimate;
    estimate.histogram.reset(new TH1D(profileNames[axis],
        Form("%s light profile;%s [mm];Detected optical photons", positionTitles[axis], coordinate),
        last - first + 1, low, high));
    auto& histogram = *estimate.histogram;
    histogram.SetDirectory(nullptr);
    histogram.SetStats(false);
    histogram.SetLineColor(kAzure + 2);
    histogram.SetLineWidth(2);
    for (const auto& item : bins)
    {
        const int bin = item.first - first + 1;
        histogram.SetBinContent(bin, item.second);
        histogram.SetBinError(bin, std::sqrt(static_cast<double>(item.second)));
    }
    histogram.ResetStats();
    histogram.SetEntries(nPhotons);

    // The fallback is the centre of the most populated bin. Break ties
    // by choosing the bin closest to the histogram mean.
    int modeBin = histogram.GetMaximumBin();
    const double mean = histogram.GetMean();
    estimate.binnedMeanMM = mean;
    for (int bin = 1; bin <= histogram.GetNbinsX(); ++bin)
    {
        if (histogram.GetBinContent(bin) == histogram.GetBinContent(modeBin) &&
            std::abs(histogram.GetBinCenter(bin) - mean) <
            std::abs(histogram.GetBinCenter(modeBin) - mean))
        {
            modeBin = bin;
        }
    }
    estimate.position = histogram.GetBinCenter(modeBin);
    if (nPhotons < opt.minimumFitPhotons || bins.size() < 4) return estimate;

    const double minSigma = 0.25 * opt.lightBinWidthMM;
    const double maxSigma = high - low;
    TF1 gaussian("lightGaussian", "gaus", low, high, TF1::EAddToList::kNo);
    gaussian.SetParameters(histogram.GetMaximum(), mean,
                           std::clamp(histogram.GetRMS(), minSigma, maxSigma));
    gaussian.SetParLimits(0, 0., 10. * nPhotons);
    gaussian.SetParLimits(1, low, high);
    gaussian.SetParLimits(2, minSigma, maxSigma);

    // A Poisson likelihood fit also uses the empty bins within the profile.
    const TFitResultPtr fit = histogram.Fit(&gaussian, "BILQSN");
    const double fittedMean = gaussian.GetParameter(1);
    const double fittedSigma = gaussian.GetParameter(2);
    estimate.fitStatus = static_cast<int>(fit);
    estimate.fitMeanMM = fittedMean;
    estimate.fitSigmaMM = fittedSigma;
    estimate.fitEdgeDistanceMM = std::min(fittedMean - low, high - fittedMean);
    if (fit.Get())
    {
        estimate.fitCovStatus = fit->CovMatrixStatus();
        const double chi2 = fit->Chi2();
        if (fit->Ndf() > 0 && std::isfinite(chi2) && chi2 >= 0.)
            estimate.fitChi2PerNdf = chi2 / fit->Ndf();
    }
    if (static_cast<int>(fit) == 0 && fit.Get() && fit->IsValid() &&
        fit->CovMatrixStatus() >= 2 && std::isfinite(fittedMean) &&
        fittedMean > low && fittedMean < high &&
        std::isfinite(fittedSigma) && fittedSigma > minSigma && fittedSigma < maxSigma)
    {
        estimate.position = fittedMean;
        estimate.gaussian = true;
        gaussian.SetLineColor(kRed + 1);
        gaussian.SetLineWidth(2);
        histogram.GetListOfFunctions()->Add(gaussian.Clone());
    }
    return estimate;
}

bool BuildCone(Candidate& candidate, const ComptonConeOptions& opt)
{
    auto& cone = candidate.cone;
    const auto& scatterer = candidate.scattererLight;
    const auto& absorber = candidate.absorberLight;
    const double sideSign = cone.side == 1 ? 1. : -1.;

    // The SiPM is on the outward face of each layer. Assume the interaction
    // depth is at the crystal midplane and infer that z from the SiPM hits.
    const double zs = scatterer.sumZ / scatterer.n - sideSign * opt.scattererThicknessMM / 2.;
    const double za = absorber.sumZ / absorber.n - sideSign * opt.absorberThicknessMM / 2.;
    if (!std::isfinite(zs) || !std::isfinite(za) || sideSign * (za - zs) <= 0.) return false;

    cone.nScattererLight = scatterer.n;
    cone.nAbsorberLight = absorber.n;
    cone.light[0] = FitLight(scatterer.xBins, scatterer.n, 0, opt);
    cone.light[1] = FitLight(scatterer.yBins, scatterer.n, 1, opt);
    cone.light[2] = FitLight(absorber.xBins, absorber.n, 2, opt);
    cone.light[3] = FitLight(absorber.yBins, absorber.n, 3, opt);
    cone.scatterer.SetXYZ(cone.light[0].position, cone.light[1].position, zs);
    cone.absorber.SetXYZ(cone.light[2].position, cone.light[3].position, za);

    // The cone axis points back from the absorber toward the source.
    cone.axis = (cone.scatterer - cone.absorber).Unit();
    const double inwardZ = -sideSign * cone.axis.Z();
    cone.tiltXDeg = radToDeg * std::atan2(cone.axis.X(), inwardZ);
    cone.tiltYDeg = radToDeg * std::atan2(cone.axis.Y(), inwardZ);
    return true;
}

bool ReadWorker(const std::string& fileName, int worker, const ComptonConeOptions& opt,
                std::vector<Cone>& cones, SelectionCounts& selection)
{
    TFile input(fileName.c_str(), "READ");
    TTree* comptons = nullptr;
    TTree* photoelectric = nullptr;
    TTree* scintillators = nullptr;
    if (!input.IsZombie())
    {
        input.GetObject("Comptons", comptons);
        input.GetObject("PHeffect", photoelectric);
        if (!opt.selectionOnly) input.GetObject("Scintillators", scintillators);
    }
    if (!comptons || !photoelectric || (!opt.selectionOnly && !scintillators))
    {
        std::cerr << "Need Comptons and PHeffect"
                  << (opt.selectionOnly ? "" : " and Scintillators") << " in " << fileName << '\n';
        return false;
    }

    std::unordered_map<Long64_t, EventHits> events;
    if (!ReadInteractions(*comptons, true, events) ||
        !ReadInteractions(*photoelectric, false, events)) return false;

    const int m = opt.kranosMultiplicity * opt.kranosMultiplicity;
    std::unordered_map<Long64_t, Candidate> candidates;
    std::vector<std::pair<std::size_t, Long64_t>> pairExamples;
    std::vector<Long64_t> energyExamples;
    for (const auto& item : events)
    {
        const auto& hits = item.second;
        ++selection.multiplicities[{hits.nCompton, hits.nPhoto}];
        const auto pair = SelectPair(hits, m);
        const auto result = static_cast<std::size_t>(pair.result);
        ++selection.pairs[result];
        if (pair.result != PairResult::Accepted)
        {
            if (selection.pairs[result] <= opt.debugExamplesPerReason)
                pairExamples.emplace_back(result, item.first);
            continue;
        }

        Candidate candidate;
        auto& cone = candidate.cone;
        cone.worker = worker;
        cone.event = item.first;
        cone.track = pair.scatterer->track;
        cone.side = Layer(hits.photo.module, m) + 1;
        cone.scattererModule = static_cast<int>(pair.scatterer->module);
        // The cone axis uses the first absorber hit's light profile.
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
        if (!opt.selectionOnly) candidates.emplace(cone.event, std::move(candidate));
    }

    std::cout << fileName << '\n';
    PrintSelectionCounts(selection);
    std::sort(pairExamples.begin(), pairExamples.end());
    for (const auto& example : pairExamples)
        PrintInteractionExample(example.second, events.at(example.second), pairLabels[example.first],
                                m, opt.energyToKeV);
    for (const auto event : energyExamples)
        PrintInteractionExample(event, events.at(event), "Energy/angle rejection", m, opt.energyToKeV);

    if (opt.selectionOnly) return true;
    if (!ReadLight(*scintillators, opt, candidates)) return false;

    WorkerCounts counts;
    const std::size_t initialSize = cones.size();
    std::vector<const Candidate*> missingExamples;
    for (auto& item : candidates)
    {
        auto& candidate = item.second;
        const bool missingScatterer = candidate.scattererLight.n == 0;
        const bool missingAbsorber = candidate.absorberLight.n == 0;
        if (missingScatterer || missingAbsorber)
        {
            ++counts.missingLight;
            if (missingScatterer && missingAbsorber) ++counts.missingBoth;
            else if (missingScatterer) ++counts.missingScattererOnly;
            else ++counts.missingAbsorberOnly;
            if (missingExamples.size() < 5) missingExamples.push_back(&candidate);
            continue;
        }
        if (!BuildCone(candidate, opt))
        {
            ++counts.badDepth;
            continue;
        }
        ++counts.reconstructed[candidate.cone.nCompton - 1];
        cones.push_back(std::move(candidate.cone));
    }
    std::cout << "  Scintillators rows: " << scintillators->GetEntries()
              << "\n  Missing matched light: " << counts.missingLight
              << " (scatterer only " << counts.missingScattererOnly
              << ", first absorber only " << counts.missingAbsorberOnly
              << ", both " << counts.missingBoth << ')'
              << "\n  Invalid inferred layer z: " << counts.badDepth
              << "\n  Reconstructed cones: " << cones.size() - initialSize
              << " (" << counts.reconstructed[0] << " two-hit, "
              << counts.reconstructed[1] << " three-hit)\n";
    for (const auto* candidate : missingExamples)
    {
        const auto& cone = candidate->cone;
        std::cout << "  Event " << cone.event << " (" << cone.nCompton + 1 << "-hit)"
                  << " expected scatterer module " << cone.scattererModule
                  << " (" << candidate->scattererLight.n << " usable hits)"
                  << ", first absorber module " << cone.absorberModule
                  << " (" << candidate->absorberLight.n << " usable hits)"
                  << ", photoelectric module " << cone.photoelectricModule
                  << "\n    Scintillators modules for this event (module:rows)";
        if (candidate->lightRowsByModule.empty()) std::cout << " none";
        for (const auto& entry : candidate->lightRowsByModule)
        {
            std::cout << ' ' << entry.first << ':' << entry.second;
        }
        std::cout << '\n';
    }
    return true;
}

struct Voxel
{
    int ix, iy, iz;
    TVector3 point;
    int overlap = 0;
};

std::vector<Voxel> MakeBrainVoxels(const ComptonConeOptions& opt)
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

void DrawLatestCone(const Cone& cone, const ComptonConeOptions& opt)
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
                  int nCones, const OverlapStats& stats, const ComptonConeOptions& opt)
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
                  const ComptonConeOptions& opt)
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
                      const std::vector<Cone>& cones, const ComptonConeOptions& opt)
{
    TH1D theta("hComptonTheta", "Compton opening angle;#theta [deg];Cones", 90, 0., 180.001);
    TH1D tiltX("hAxisTiltX", "Source-facing cone axis;X tilt [deg];Cones", 90, -90., 90.);
    TH1D tiltY("hAxisTiltY", "Source-facing cone axis;Y tilt [deg];Cones", 90, -90., 90.);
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

    TCanvas positionCanvas("cReconstructedPositions", "SiPM position estimates", 1200, 900);
    positionCanvas.Divide(2, 2);
    for (std::size_t axis = 0; axis < positionTitles.size(); ++axis)
    {
        double low = std::numeric_limits<double>::infinity();
        double high = -low;
        for (const auto& cone : cones)
        {
            low = std::min(low, cone.light[axis].position);
            high = std::max(high, cone.light[axis].position);
        }
        const double pad = std::max(opt.lightBinWidthMM, 0.04 * (high - low));
        const std::string title = std::string(positionTitles[axis]) + ";Position [mm];Cones";
        TH1D fit(Form("hPositionGaussian_%zu", axis), title.c_str(), 60, low - pad, high + pad);
        TH1D mpv(Form("hPositionMPV_%zu", axis), title.c_str(), 60, low - pad, high + pad);
        fit.SetDirectory(nullptr);
        mpv.SetDirectory(nullptr);
        fit.SetStats(false);
        mpv.SetStats(false);
        fit.SetLineColor(kAzure + 2);
        mpv.SetLineColor(kOrange + 7);
        fit.SetLineWidth(2);
        mpv.SetLineWidth(2);
        for (const auto& cone : cones)
        {
            const auto& estimate = cone.light[axis];
            (estimate.gaussian ? fit : mpv).Fill(estimate.position);
        }

        positionCanvas.cd(static_cast<int>(axis) + 1);
        gPad->SetGrid();
        fit.SetMinimum(0.);
        fit.SetMaximum(1.22 * std::max(fit.GetMaximum(), mpv.GetMaximum()));
        auto* drawnFit = fit.DrawCopy("HIST");
        auto* drawnMPV = mpv.DrawCopy("HIST SAME");
        auto* legend = new TLegend(0.60, 0.70, 0.89, 0.88);
        legend->SetBorderSize(0);
        legend->SetBit(TObject::kCanDelete);
        legend->AddEntry(drawnFit, Form("Gaussian mean (%lld)",
            static_cast<long long>(fit.GetEntries())), "l");
        legend->AddEntry(drawnMPV, Form("MPV fallback (%lld)",
            static_cast<long long>(mpv.GetEntries())), "l");
        legend->Draw();
        fit.Write();
        mpv.Write();
    }
    positionCanvas.SaveAs((outputPath + "positions.png").c_str());
    positionCanvas.Write();

    const auto& first = cones.front();
    std::cout << "Light-profile example iEvent=" << first.event << " worker=" << first.worker
              << "  " << first.nCompton + 1 << "-hit"
              << "  scattererModule=" << first.scattererModule
              << "  firstAbsorberModule=" << first.absorberModule
              << "  photoelectricModule=" << first.photoelectricModule << '\n';
    TCanvas lightCanvas("cLightExample", "First reconstructed event light profiles", 1200, 900);
    lightCanvas.Divide(2, 2);
    for (std::size_t i = 0; i < first.light.size(); ++i)
    {
        lightCanvas.cd(static_cast<int>(i) + 1);
        const auto& estimate = first.light[i];
        std::cout << "  " << positionTitles[i]
                  << "  position=" << estimate.position << " mm ("
                  << (estimate.gaussian ? "Gaussian" : "MPV") << ')'
                  << "  binned mean=" << estimate.binnedMeanMM << " mm";
        if (estimate.fitStatus != fitNotAttempted)
        {
            std::cout << "  fit status=" << estimate.fitStatus
                      << "  covariance status=" << estimate.fitCovStatus
                      << "  fit mean=" << estimate.fitMeanMM << " mm"
                      << "  sigma=" << estimate.fitSigmaMM << " mm"
                      << "  edge distance=" << estimate.fitEdgeDistanceMM << " mm"
                      << "  chi2/ndf=" << estimate.fitChi2PerNdf;
        }
        std::cout << '\n';
        estimate.histogram->DrawCopy("E");
        TLine line;
        line.SetLineColor(kOrange + 7);
        line.SetLineWidth(2);
        line.SetLineStyle(2);
        line.DrawLine(estimate.position, 0., estimate.position,
                      estimate.histogram->GetMaximum());
        TLatex note;
        note.SetTextSize(0.041);
        note.DrawLatexNDC(0.15, 0.84, Form("%s = %.2f mm",
            estimate.gaussian ? "Gaussian mean" : "MPV", estimate.position));
    }
    lightCanvas.SaveAs((outputPath + "light_profiles_first_event.png").c_str());
    lightCanvas.Write();
}

bool EnsureDirectory(const std::string& directory)
{
    return !gSystem->AccessPathName(directory.c_str()) ||
           gSystem->mkdir(directory.c_str(), true) == 0;
}

bool WriteReconstruction(const std::string& outputPath, const std::vector<Cone>& cones,
                         const ComptonConeOptions& opt)
{
    const std::string rootPath = outputPath + "ComptonConeReconstruction.root";
    TFile output(rootPath.c_str(), "RECREATE");
    if (output.IsZombie())
    {
        std::cerr << "Cannot create " << rootPath << '\n';
        return false;
    }
    auto* profiles = output.mkdir("LightProfiles");
    if (!profiles)
    {
        std::cerr << "Cannot create the LightProfiles directory in " << rootPath << '\n';
        return false;
    }

    Long64_t event = 0, track = 0, nLightS = 0, nLightA = 0, commonVoxels = 0;
    int worker = 0, side = 0, scattererModule = 0, absorberModule = 0, nCones = 0, maxOverlap = 0;
    int photoelectricModule = 0, nCompton = 0;
    double scatterer[3] = {}, absorber[3] = {}, axis[3] = {};
    double eS = 0., eA = 0., energyGap = 0., thetaDeg = 0., tiltX = 0., tiltY = 0.;
    double commonVolume = 0.;
    bool gaussianXY[4] = {};
    int lightFitStatus[4] = {}, lightFitCovStatus[4] = {};
    double lightBinnedMeanMM[4] = {}, lightFitMeanMM[4] = {}, lightFitSigmaMM[4] = {};
    double lightFitEdgeDistanceMM[4] = {}, lightFitChi2PerNdf[4] = {};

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
    tree.Branch("lightBinnedMeanMM", lightBinnedMeanMM, "lightBinnedMeanMM[4]/D");
    tree.Branch("lightFitMeanMM", lightFitMeanMM, "lightFitMeanMM[4]/D");
    tree.Branch("lightFitSigmaMM", lightFitSigmaMM, "lightFitSigmaMM[4]/D");
    tree.Branch("lightFitEdgeDistanceMM", lightFitEdgeDistanceMM, "lightFitEdgeDistanceMM[4]/D");
    tree.Branch("lightFitChi2PerNdf", lightFitChi2PerNdf, "lightFitChi2PerNdf[4]/D");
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
        nLightS = cone.nScattererLight;
        nLightA = cone.nAbsorberLight;
        cone.scatterer.GetXYZ(scatterer);
        cone.absorber.GetXYZ(absorber);
        cone.axis.GetXYZ(axis);
        for (std::size_t i = 0; i < cone.light.size(); ++i)
        {
            const auto& estimate = cone.light[i];
            gaussianXY[i] = estimate.gaussian;
            lightFitStatus[i] = estimate.fitStatus;
            lightFitCovStatus[i] = estimate.fitCovStatus;
            lightBinnedMeanMM[i] = estimate.binnedMeanMM;
            lightFitMeanMM[i] = estimate.fitMeanMM;
            lightFitSigmaMM[i] = estimate.fitSigmaMM;
            lightFitEdgeDistanceMM[i] = estimate.fitEdgeDistanceMM;
            lightFitChi2PerNdf[i] = estimate.fitChi2PerNdf;
        }
        eS = cone.scattererEnergyKeV;
        eA = cone.absorberEnergyKeV;
        energyGap = cone.energyGapKeV;
        thetaDeg = cone.theta * radToDeg;
        tiltX = cone.tiltXDeg;
        tiltY = cone.tiltYDeg;
        tree.Fill();

        auto* eventDirectory = profiles->mkdir(Form("event_%09lld_t%d",
            static_cast<long long>(event), worker));
        if (!eventDirectory)
        {
            std::cerr << "Cannot create the light profile directory for event " << event << '\n';
            return false;
        }
        eventDirectory->cd();
        for (const auto& estimate : cone.light) estimate.histogram->Write();
        output.cd();

        ++nCones;
        const auto stats = AddCone(voxels, cone, nCones, opt.coneHalfWidthDeg);
        maxOverlap = stats.maxOverlap;
        commonVoxels = stats.commonVoxels;
        commonVolume = commonVoxels * voxelVolume;
        progress.Fill();

        if (nCones == 1 || nCones % opt.snapshotEvery == 0 ||
            static_cast<std::size_t>(nCones) == cones.size())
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
    WriteDiagnostics(output, outputPath, cones, opt);
    output.Close();
    std::cout << "Saved " << nCones << " cones in " << rootPath << '\n';
    return true;
}
} // namespace ComptonConeDetail

void ReconstructComptonCones(const std::string& inputPath = "Results/local_0060/",
                            const std::string& outputDir = "ComptonConeReconstruction",
                            const ComptonConeOptions& opt = ComptonConeOptions{})
{
    using namespace ComptonConeDetail;

    if (inputPath.empty() || outputDir.empty() ||
        opt.nThreads < 1 || opt.kranosMultiplicity < 1 ||
        1LL * opt.kranosMultiplicity * opt.kranosMultiplicity >
            std::numeric_limits<int>::max() / 4 ||
        opt.minimumFitPhotons < 1 || opt.voxelsPerAxis < 2 || opt.snapshotEvery < 1 ||
        !(opt.lightBinWidthMM > 0.) || !std::isfinite(opt.lightBinWidthMM) ||
        !(opt.brainRadiusMM > 0.) || !std::isfinite(opt.brainRadiusMM) ||
        !(opt.scattererThicknessMM > 0.) || !std::isfinite(opt.scattererThicknessMM) ||
        !(opt.absorberThicknessMM > 0.) || !std::isfinite(opt.absorberThicknessMM) ||
        !(opt.energyToKeV > 0.) || !std::isfinite(opt.energyToKeV) ||
        !std::isfinite(opt.brainCenterMM.Mag2()) || !std::isfinite(opt.energyGapToleranceKeV) ||
        !(opt.coneHalfWidthDeg > 0. && opt.coneHalfWidthDeg < 180.))
    {
        std::cerr << "Invalid input path, output path, or reconstruction settings.\n";
        return;
    }

    const std::string input = inputPath.back() == '/' ? inputPath : inputPath + '/';
    const std::string output = input + outputDir + (outputDir.back() == '/' ? "" : "/");
    std::cout << "Reading run directory " << input << '\n';
    const int modulesPerLayer = opt.kranosMultiplicity * opt.kranosMultiplicity;
    std::cout << "Module mapping with kranosMultiplicity=" << opt.kranosMultiplicity << '\n';
    for (std::size_t layer = 0; layer < layerNames.size(); ++layer)
    {
        const auto firstModule = layer * modulesPerLayer;
        std::cout << "  " << layerNames[layer] << " modules " << firstModule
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
        std::cerr << "No valid cones. Check the pair selection and matched light counts above.\n";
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
