#include <TAxis.h>
#include <TCanvas.h>
#include <TColor.h>
#include <TEllipse.h>
#include <TFile.h>
#include <TH2.h>
#include <TH3.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLeaf.h>
#include <TList.h>
#include <TMarker.h>
#include <TNamed.h>
#include <TPad.h>
#include <TParameter.h>
#include <TString.h>
#include <TSystem.h>
#include <TTree.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

// ROOT usage from the directory containing Results/
//   root -l -b -q 'FitSubtractComptonConeVoxels.C+()'
// Or in an interactive ROOT session:
//   .L FitSubtractComptonConeVoxels.C+
//   FitSubtractComptonConeVoxels();
// Or supply both reconstruction paths:
//   FitSubtractComptonConeVoxels("Results/local_0031", "Results/local_0033");
// Full results default to the hole run's FitComptonConeSubtraction directory.
// For an MC comparison at x = +50 mm with a 50 mm radius:
//   FitSubtractComptonConeVoxels("full", "hole", 1., "", true, {50.,0.,0.}, 50.);
// To refit a saved, signed XY subtraction directly:
//   RefitSubtractedXY("Results/local_0033/FitComptonConeSubtraction/ComptonConeSubtraction.root");
// Both calls write a one-row HoleFitSummary tree. A standalone refit writes
// <subtraction filename without .root>_xy_refit.root beside the source.
// Set requireContainedXY to false only if testing a hole clipped by the field.
// Edit the default run paths and MC comparison geometry (global mm) below.
// Either input can be a run directory, a reconstruction directory, or a ROOT file.
// holeScale multiplies the hole-run votes before subtraction.
// Use the same voxel grid and cone angular band for both reconstructions.
// The XY contour fit uses the subtraction data alone. The configured hole is
// used for the red truth outlines, ROC AUC, and the comparison after the fit.

namespace FitComptonConeSubtractionDetail
{
std::string WithTrailingSlash(const std::string& path)
{
    return path.back() == '/' ? path : path + '/';
}

std::string ReconstructionFile(const std::string& path)
{
    if (path.size() >= 5 && path.compare(path.size() - 5, 5, ".root") == 0) return path;

    const std::string directory = WithTrailingSlash(path);
    const std::string directFile = directory + "ComptonConeReconstruction.root";
    if (!gSystem->AccessPathName(directFile.c_str())) return directFile;
    const std::string optical = directory + "ComptonConeReconstruction/ComptonConeReconstruction.root";
    if (!gSystem->AccessPathName(optical.c_str())) return optical;
    return directory + "NoLightComptonConeReconstruction/ComptonConeReconstruction.root";
}

std::string DefaultFitDirectory(std::string path)
{
    while (path.size() > 1 && path.back() == '/') path.pop_back();
    std::string name = gSystem->BaseName(path.c_str());
    if (name.size() >= 5 && name.compare(name.size() - 5, 5, ".root") == 0)
    {
        path = gSystem->DirName(path.c_str());
        if (name != "ComptonConeReconstruction.root")
            return WithTrailingSlash(path) + name.substr(0, name.size() - 5) + "_FitComptonConeSubtraction";
        name = gSystem->BaseName(path.c_str());
    }
    if (name == "ComptonConeReconstruction" || name == "NoLightComptonConeReconstruction")
        path = gSystem->DirName(path.c_str());
    return WithTrailingSlash(path) + "FitComptonConeSubtraction";
}

std::vector<double> BinEdges(const TAxis& axis)
{
    std::vector<double> edges;
    for (int bin = 1; bin <= axis.GetNbins() + 1; ++bin)
        edges.push_back(axis.GetBinLowEdge(bin));
    return edges;
}

double SquaredRadiusFraction(const TAxis& axis, int bin)
{
    const double relativeCenter = 2. * (axis.GetBinCenter(bin) - axis.GetXmin()) /
        (axis.GetXmax() - axis.GetXmin()) - 1.;
    return relativeCenter * relativeCenter;
}

double ProjectedHoleAUC(const TH2D& projection, const std::vector<double>& maxima,
                        const std::array<double, 2>& center, double radius)
{
    const double undefined = std::numeric_limits<double>::quiet_NaN();
    if (!(radius > 0.)) return undefined;

    std::vector<double> holeScores, backgroundScores;
    for (int ix = 1; ix <= projection.GetNbinsX(); ++ix)
    {
        const double dx = projection.GetXaxis()->GetBinCenter(ix) - center[0];
        for (int iy = 1; iy <= projection.GetNbinsY(); ++iy)
        {
            const double score = maxima[projection.GetBin(ix, iy)];
            // Unvisited projection bins have -infinity. Real zero and negative scores count.
            if (!std::isfinite(score)) continue;
            const double dy = projection.GetYaxis()->GetBinCenter(iy) - center[1];
            if (dx * dx + dy * dy <= radius * radius) holeScores.push_back(score);
            else backgroundScores.push_back(score);
        }
    }
    if (holeScores.empty() || backgroundScores.empty()) return undefined;

    std::sort(backgroundScores.begin(), backgroundScores.end());
    double wins = 0.;
    for (const double score : holeScores)
    {
        const auto tied = std::equal_range(backgroundScores.begin(), backgroundScores.end(), score);
        wins += (tied.first - backgroundScores.begin()) + 0.5 * (tied.second - tied.first);
    }
    return wins / (static_cast<double>(holeScores.size()) * backgroundScores.size());
}

struct XYBin
{
    double x, y, value;
};

struct XYFit
{
    double x = 0., y = 0., radius = 0., width = 0.;
    double amplitude = 0., improvement = 0.;
    const char* status = "No positive disk fit";
    int brighterQuadrants = 0, measuredQuadrants = 0;
    bool valid() const { return improvement > 0.; }
    const char* positionLabel() const
    {
        return brighterQuadrants == 4 ? "XY centre" : "Tentative XY centre";
    }
};

// Compare measured values inside the fitted disk with the adjacent equal-area
// ring (R to sqrt(2)*R), separately in each quadrant. This only diagnoses the
// selected position and uses the observed part of the ring.
void CheckLocalContrast(const std::vector<XYBin>& bins, XYFit& fit)
{
    std::array<double, 4> insideSum{}, ringSum{};
    std::array<int, 4> insideCount{}, ringCount{};
    const double r2 = fit.radius * fit.radius;
    for (const auto& b : bins)
    {
        const double dx = b.x - fit.x, dy = b.y - fit.y, d2 = dx * dx + dy * dy;
        const int q = (dx >= 0. ? 1 : 0) + (dy >= 0. ? 2 : 0);
        if (d2 <= r2)
        {
            insideSum[q] += b.value;
            ++insideCount[q];
        }
        else if (d2 <= 2. * r2)
        {
            ringSum[q] += b.value;
            ++ringCount[q];
        }
    }
    for (int q = 0; q < 4; ++q)
    {
        if (!insideCount[q] || !ringCount[q]) continue;
        ++fit.measuredQuadrants;
        if (insideSum[q] / insideCount[q] > ringSum[q] / ringCount[q])
            ++fit.brighterQuadrants;
    }
}

// Distance from a centre to the nearest edge of the projected field.
double FieldClearance(double dx, double dy, double hx, double hy)
{
    dx = std::abs(dx);
    dy = std::abs(dy);
    if (hx == hy) return hx - std::hypot(dx, dy);

    // For an elliptical field, minimize the distance to its supporting lines.
    // With hx >= hy the expression is convex in the x component of the normal.
    if (hx < hy) { std::swap(hx, hy); std::swap(dx, dy); }
    auto gap = [&](double nx) {
        const double ny = std::sqrt(1. - nx * nx);
        return std::hypot(hx * nx, hy * ny) - dx * nx - dy * ny;
    };
    double lo = 0., hi = 1.;
    for (int i = 0; i < 48; ++i)
    {
        const double left = lo + (hi - lo) / 3., right = hi - (hi - lo) / 3.;
        if (gap(left) < gap(right)) hi = right;
        else lo = left;
    }
    return std::min({gap(0.), gap(1.), gap(0.5 * (lo + hi))});
}

// Compare the actual signed pixels with a positive blurred disk. Centring
// both vectors is equivalent to fitting one scalar offset and an amplitude.
// The score is the squared positive correlation. At d = R the disk term is A/2.
XYFit FitXYHole(std::vector<XYBin> bins, const TAxis& xAxis, const TAxis& yAxis,
                bool requireContainedXY = true)
{
    XYFit result;
    const double hx = 0.5 * (xAxis.GetXmax() - xAxis.GetXmin());
    const double hy = 0.5 * (yAxis.GetXmax() - yAxis.GetXmin());
    const double mx = xAxis.GetXmin() + hx, my = yAxis.GetXmin() + hy;
    const double pitch = std::max(2. * hx / xAxis.GetNbins(), 2. * hy / yAxis.GetNbins());
    const double maxRadius = std::min(hx, hy);
    if (bins.size() <= 9 || !(pitch > 0. && maxRadius > pitch))
    {
        result.status = "Too few XY bins to resolve a disk";
        return result;
    }
    const auto limits = std::minmax_element(bins.begin(), bins.end(),
        [](const XYBin& a, const XYBin& b) { return a.value < b.value; });
    const double low = limits.first->value, range = limits.second->value - low;
    if (!(range > 0.))
    {
        result.status = "Flat XY projection";
        return result;
    }
    double mean = 0.;
    for (auto& b : bins)
    {
        b.value = (b.value - low) / range;
        mean += b.value;
    }
    mean /= bins.size();
    double dataNorm2 = 0., weightSum = 0., weightedX = 0., weightedY = 0.;
    for (auto& b : bins)
    {
        b.value -= mean;
        dataNorm2 += b.value * b.value;
        const double weight = std::max(0., b.value);
        weightSum += weight;
        weightedX += weight * b.x;
        weightedY += weight * b.y;
    }

    auto evaluate = [&](double x, double y, double radius, double width) -> XYFit
    {
        const double u = (x - mx) / hx, v = (y - my) / hy;
        if (u * u + v * v > 1. || radius < pitch || radius > maxRadius ||
            width < 0.5 * pitch || width > radius) return {};
        if (requireContainedXY && radius > FieldClearance(x - mx, y - my, hx, hy)) return {};
        const double invWidth = 1. / (std::sqrt(2.) * width);
        double signalDot = 0., shapeSum = 0., shapeNorm2 = 0.;
        for (const auto& b : bins)
        {
            const double dx = b.x - x, dy = b.y - y;
            const double d = std::sqrt(dx * dx + dy * dy);
            const double t = 0.5 * std::erfc((d - radius) * invWidth);
            signalDot += b.value * t;
            shapeSum += t;
            shapeNorm2 += t * t;
        }
        const double diskNorm2 = shapeNorm2 - shapeSum * shapeSum / bins.size();
        if (signalDot <= 0. || diskNorm2 <= 1.e-12 * shapeNorm2) return {};
        const double amplitude = signalDot / diskNorm2;
        const double gain = std::min(1., amplitude * signalDot / dataNorm2);
        return {x, y, radius, width, range * amplitude, gain, "Fit completed"};
    };

    // Scan the whole image at several radii. Each tile supplies a regular
    // starting point and its brightest measured bin for small holes.
    constexpr int tiles = 8;
    std::array<const XYBin*, tiles * tiles> peaks{};
    for (const auto& b : bins)
    {
        const int ix = std::min(tiles - 1, static_cast<int>(tiles * (b.x - xAxis.GetXmin()) / (2. * hx)));
        const int iy = std::min(tiles - 1, static_cast<int>(tiles * (b.y - yAxis.GetXmin()) / (2. * hy)));
        auto& peak = peaks[ix + tiles * iy];
        if (!peak || peak->value < b.value) peak = &b;
    }
    std::vector<XYFit> seeds;
    auto scanRadii = [&](double x, double y)
    {
        const double limit = requireContainedXY
            ? std::min(maxRadius, FieldClearance(x - mx, y - my, hx, hy)) : maxRadius;
        if (limit < pitch) return;
        for (double r = pitch; ; r = std::min(limit, 1.7 * r))
        {
            for (double fraction : {0.2, 0.7})
            {
                auto trial = evaluate(x, y, r, std::max(0.5 * pitch, fraction * r));
                if (trial.valid()) seeds.push_back(trial);
            }
            if (r >= limit) break;
        }
    };
    scanRadii(weightedX / weightSum, weightedY / weightSum);
    for (int iy = 0; iy < tiles; ++iy)
        for (int ix = 0; ix < tiles; ++ix)
        {
            const auto* peak = peaks[ix + tiles * iy];
            if (!peak) continue;
            scanRadii(xAxis.GetXmin() + (ix + 0.5) * 2. * hx / tiles,
                      yAxis.GetXmin() + (iy + 0.5) * 2. * hy / tiles);
            scanRadii(peak->x, peak->y);
        }
    std::sort(seeds.begin(), seeds.end(),
        [](const XYFit& a, const XYFit& b) { return a.improvement > b.improvement; });

    // Refine four distinct starts in x, y, radius and edge width.
    std::vector<XYFit> starts;
    for (const auto& s : seeds)
    {
        const bool nearStart = std::any_of(starts.begin(), starts.end(), [&](const XYFit& a) {
            return std::hypot(a.x - s.x, a.y - s.y) + std::abs(a.radius - s.radius) < maxRadius / 8.;
        });
        if (nearStart) continue;
        starts.push_back(s);
        if (starts.size() == 4) break;
    }
    for (auto best : starts)
    {
        for (double step = maxRadius / 8.; step >= pitch / 64.; step *= 0.5)
        {
            for (int sweep = 0; sweep < 24; ++sweep)
            {
                const double previous = best.improvement;
                for (int k = 0; k < 4; ++k)
                {
                    const std::array<double, 4> current = {{best.x, best.y, best.radius, best.width}};
                    for (int sign : {-1, 1})
                    {
                        auto p = current;
                        p[k] += sign * step;
                        const auto trial = evaluate(p[0], p[1], p[2], p[3]);
                        if (trial.improvement > best.improvement) best = trial;
                    }
                }
                if (best.improvement <= previous + 1.e-12) break;
            }
        }
        if (best.improvement > result.improvement) result = best;
    }
    if (result.valid())
    {
        CheckLocalContrast(bins, result);
        const double tol = pitch / 32.;
        if (result.width >= result.radius - tol)
            result.status = "Diffuse edge at width limit, radius weakly constrained";
        else if (result.radius <= pitch + tol || result.radius >= maxRadius - tol)
            result.status = "Radius at fit limit";
        else if (requireContainedXY &&
                 FieldClearance(result.x - mx, result.y - my, hx, hy) - result.radius < tol)
            result.status = "Contour touches the fitted field boundary";
        else if (result.width <= pitch / 2. + tol)
            result.status = "Edge width at fit limit";
        else if (result.measuredQuadrants < 4 || result.brighterQuadrants < 4)
            result.status = "Tentative position: incomplete or inconsistent local contrast";
    }
    return result;
}

double DiskDiceXY(const std::vector<XYBin>& bins, const XYFit& fit,
                  double truthX, double truthY, double truthRadius)
{
    if (!fit.valid() || !(truthRadius > 0.)) return std::numeric_limits<double>::quiet_NaN();
    std::size_t nFit = 0, nTruth = 0, nBoth = 0;
    for (const auto& b : bins)
    {
        const bool inFit = std::hypot(b.x - fit.x, b.y - fit.y) <= fit.radius;
        const bool inTruth = std::hypot(b.x - truthX, b.y - truthY) <= truthRadius;
        nFit += inFit;
        nTruth += inTruth;
        nBoth += inFit && inTruth;
    }
    if (!nTruth) return std::numeric_limits<double>::quiet_NaN();
    return 2. * nBoth / (nFit + nTruth);
}

// Write a row even when fitting fails. Missing coordinates are NaN; (0, 0)
// is a valid position. Existing scalar keys remain available to older readers.
void WriteFitResult(const XYFit& fit, const std::array<double, 3>& mc, double mcRadius,
                    bool hasTruthXY, bool contained, double dice, TEllipse* contour)
{
    const double missing = std::numeric_limits<double>::quiet_NaN();
    bool fitValid = fit.valid();
    bool tentative = fitValid && fit.brighterQuadrants < 4;
    double recoX = fitValid ? fit.x : missing, recoY = fitValid ? fit.y : missing;
    double truthX = hasTruthXY ? mc[0] : missing, truthY = hasTruthXY ? mc[1] : missing;
    double truthZ = hasTruthXY ? mc[2] : missing, truthR = hasTruthXY ? mcRadius : missing;
    double dx = recoX - truthX, dy = recoY - truthY, distance = std::hypot(dx, dy);
    std::string status(fit.status);
    TTree summary("HoleFitSummary", "One attempt to fit the hole in XY, positions in mm");
    summary.SetDirectory(nullptr);
    summary.Branch("fitValid", &fitValid, "fitValid/O");
    summary.Branch("tentative", &tentative, "tentative/O");
    summary.Branch("hasTruthXY", &hasTruthXY, "hasTruthXY/O");
    summary.Branch("status", &status);
    summary.Branch("recoXMM", &recoX, "recoXMM/D");
    summary.Branch("recoYMM", &recoY, "recoYMM/D");
    summary.Branch("truthXMM", &truthX, "truthXMM/D");
    summary.Branch("truthYMM", &truthY, "truthYMM/D");
    summary.Branch("truthZMM", &truthZ, "truthZMM/D");
    summary.Branch("truthRadiusMM", &truthR, "truthRadiusMM/D");
    summary.Branch("residualXMM", &dx, "residualXMM/D");
    summary.Branch("residualYMM", &dy, "residualYMM/D");
    summary.Branch("residualXYMM", &distance, "residualXYMM/D");
    summary.Fill();
    summary.Write();
    TNamed("FitXYStatus", fit.status).Write();
    TNamed("FitXYMethod", "Positive blurred disk, one constant offset, signed XY pixels").Write();
    TParameter<int>("FitXYRequireContained", contained ? 1 : 0).Write();
    if (!fitValid) return;
    if (contour) contour->Write("FitHoleXYContour");
    TParameter<double>("FitXYCenterXMM", fit.x).Write();
    TParameter<double>("FitXYCenterYMM", fit.y).Write();
    TParameter<double>("FitXYRadiusMM", fit.radius).Write();
    TParameter<double>("FitXYEdgeWidthMM", fit.width).Write();
    TParameter<double>("FitXYAmplitude", fit.amplitude).Write();
    TParameter<double>("FitXYFractionSSEReduction", fit.improvement).Write();
    TParameter<int>("FitXYHigherInsideQuadrants", fit.brighterQuadrants).Write();
    TParameter<int>("FitXYMeasuredQuadrants", fit.measuredQuadrants).Write();
    TParameter<double>("FitXYCenterErrorMM", distance).Write();
    TParameter<double>("FitXYRadiusBiasMM", truthR > 0. ? fit.radius - truthR : missing).Write();
    TParameter<double>("FitXYDice", dice).Write();
}

// Older full-fit files kept the configured MC circle on the canvas. Read its
// stored coordinates directly when refitting such a file.
void InheritMCGeometry(TFile& input, std::array<double, 3>& mc, double& radius)
{
    TTree* previous = nullptr;
    input.GetObject("HoleFitSummary", previous);
    if (previous)
    {
        if (previous->GetEntries() != 1 || previous->GetEntry(0) <= 0) return;
        auto value = [&](const char* key) {
            auto* leaf = previous->GetLeaf(key);
            return leaf ? leaf->GetValue() : std::numeric_limits<double>::quiet_NaN();
        };
        if (value("hasTruthXY") == 1.)
        {
            mc = {{value("truthXMM"), value("truthYMM"), value("truthZMM")}};
            radius = value("truthRadiusMM");
        }
        return;
    }
    TCanvas* canvas = nullptr;
    input.GetObject("cFitComptonConeSubtraction", canvas);
    if (!canvas) return;
    auto circleIn = [&](int padNumber) -> TEllipse* {
        auto* pad = canvas->GetPad(padNumber);
        if (!pad) return nullptr;
        TEllipse* circle = nullptr;
        TIter next(pad->GetListOfPrimitives());
        while (auto* obj = next())
        {
            auto* e = dynamic_cast<TEllipse*>(obj);
            if (!e || e->GetLineColor() != kRed || e->GetLineStyle() != kSolid ||
                e->GetR1() <= 0. || e->GetR1() != e->GetR2()) continue;
            if (circle) return nullptr;
            circle = e;
        }
        return circle;
    };
    auto* xy = circleIn(2);
    if (!xy) return;
    mc[0] = xy->GetX1();
    mc[1] = xy->GetY1();
    radius = xy->GetR1();
    auto* xz = circleIn(3);
    if (xz && xz->GetX1() == mc[0] && xz->GetR1() == radius) mc[2] = xz->GetY1();
}

TEllipse* DrawCircle(double x, double y, double radius, Color_t color, Style_t style, Width_t width)
{
    auto* circle = new TEllipse(x, y, radius, radius);
    circle->SetFillStyle(0);
    circle->SetLineColor(color);
    circle->SetLineStyle(style);
    circle->SetLineWidth(width);
    circle->SetBit(TObject::kCanDelete);
    circle->Draw("SAME");
    return circle;
}

TEllipse* DrawXYFit(const XYFit& fit)
{
    const Color_t color = kMagenta + 2;
    auto* circle = DrawCircle(fit.x, fit.y, fit.radius, color, kDashed, 4);
    auto* centre = new TMarker(fit.x, fit.y, kFullCross);
    centre->SetMarkerColor(color);
    centre->SetMarkerSize(1.6);
    centre->SetBit(TObject::kCanDelete);
    centre->Draw("SAME");
    return circle;
}

std::vector<XYBin> SignedXYBins(const TH2& xy, const TAxis* zAxis)
{
    // At least one in-sphere z-bin must have contributed to the maximum.
    // With an even number of z bins the two nearest centres straddle z = 0.
    double nearestZ2 = 0.;
    if (zAxis)
    {
        nearestZ2 = std::numeric_limits<double>::infinity();
        for (int iz = 1; iz <= zAxis->GetNbins(); ++iz)
            nearestZ2 = std::min(nearestZ2, SquaredRadiusFraction(*zAxis, iz));
    }
    std::vector<XYBin> bins;
    const auto& x = *xy.GetXaxis();
    const auto& y = *xy.GetYaxis();
    for (int ix = 1; ix <= x.GetNbins(); ++ix)
        for (int iy = 1; iy <= y.GetNbins(); ++iy)
        {
            const double extent = SquaredRadiusFraction(x, ix) + SquaredRadiusFraction(y, iy);
            const double value = xy.GetBinContent(ix, iy);
            if (extent + nearestZ2 <= 1. && std::isfinite(value))
                bins.push_back({x.GetBinCenter(ix), y.GetBinCenter(iy), value});
        }
    return bins;
}

bool FillDifference(const TH3& full, const TH3& hole, double holeScale, TH3D& difference,
                    const std::array<TH2D*, 3>& projections,
                    const std::array<std::array<double, 2>, 3>& holeCenters, double holeRadius,
                    std::array<double, 3>& holeAUC)
{
    const double outside = -std::numeric_limits<double>::infinity();
    std::array<std::vector<double>, 3> maxima;
    for (std::size_t i = 0; i < projections.size(); ++i)
        maxima[i].resize(projections[i]->GetNcells(), outside);

    const auto& x = *full.GetXaxis();
    const auto& y = *full.GetYaxis();
    const auto& z = *full.GetZaxis();
    for (int ix = 1; ix <= x.GetNbins(); ++ix)
    {
        const double x2 = SquaredRadiusFraction(x, ix);
        for (int iy = 1; iy <= y.GetNbins(); ++iy)
        {
            const double xy2 = x2 + SquaredRadiusFraction(y, iy);
            for (int iz = 1; iz <= z.GetNbins(); ++iz)
            {
                const double residual = full.GetBinContent(ix, iy, iz) -
                    holeScale * hole.GetBinContent(ix, iy, iz);
                if (!std::isfinite(residual)) return false;
                difference.SetBinContent(ix, iy, iz, residual);

                // Project only the spherical reconstruction region, as in DrawProgress.
                // Zeros outside it would otherwise hide negative residuals along a ray.
                if (xy2 + SquaredRadiusFraction(z, iz) > 1.) continue;

                const std::array<int, 3> bins = {projections[0]->GetBin(ix, iy),
                    projections[1]->GetBin(ix, iz), projections[2]->GetBin(iy, iz)};
                for (std::size_t i = 0; i < projections.size(); ++i)
                {
                    auto& maximum = maxima[i][bins[i]];
                    maximum = std::max(maximum, residual);
                }
            }
        }
    }

    for (std::size_t i = 0; i < projections.size(); ++i)
    {
        auto& histogram = *projections[i];
        for (int bin = 0; bin < histogram.GetNcells(); ++bin)
        {
            if (maxima[i][bin] != outside) histogram.SetBinContent(bin, maxima[i][bin]);
        }
        holeAUC[i] = ProjectedHoleAUC(histogram, maxima[i], holeCenters[i], holeRadius);
    }
    return true;
}
} // namespace FitComptonConeSubtractionDetail

void FitSubtractComptonConeVoxels(
                              const std::string& fullBrainRun,
                              const std::string& holeRun,
                              double holeScale = 1.,
                              const std::string& outputDirectory = "",
                              bool requireContainedXY = true,
                              std::array<double, 3> mcCentreMM = {{0., 0., 0.}},
                              double holeRadiusMM = 50.)
{
    using namespace FitComptonConeSubtractionDetail;
    if (fullBrainRun.empty() || holeRun.empty())
    {
        std::cerr << "Please supply both reconstruction paths.\n";
        return;
    }
    // MC geometry only describes the red overlay and evaluation metrics.
    const double holeXMM = mcCentreMM[0], holeYMM = mcCentreMM[1], holeZMM = mcCentreMM[2];
    const std::array<std::array<double, 2>, 3> holeCenters = {{
        {holeXMM, holeYMM}, {holeXMM, holeZMM}, {holeYMM, holeZMM}
    }};
    const std::string fullPath = ReconstructionFile(fullBrainRun);
    const std::string holePath = ReconstructionFile(holeRun);
    TFile fullFile(fullPath.c_str(), "READ");
    TFile holeFile(holePath.c_str(), "READ");
    TH3* full = nullptr;
    TH3* hole = nullptr;
    if (!fullFile.IsZombie()) fullFile.GetObject("hConeOverlap3D", full);
    if (!holeFile.IsZombie()) holeFile.GetObject("hConeOverlap3D", hole);
    if (!full || !hole)
    {
        std::cerr << "Cannot read hConeOverlap3D from " << (!full ? fullPath : holePath) << '\n';
        return;
    }

    const auto x = BinEdges(*full->GetXaxis());
    const auto y = BinEdges(*full->GetYaxis());
    const auto z = BinEdges(*full->GetZaxis());
    if (x != BinEdges(*hole->GetXaxis()) || y != BinEdges(*hole->GetYaxis()) ||
        z != BinEdges(*hole->GetZaxis()))
    {
        std::cerr << "The voxel grids differ. Reconstruct both runs with the same brain center, "
                     "radius and voxelsPerAxis.\n";
        return;
    }
    const int nx = full->GetNbinsX(), ny = full->GetNbinsY(), nz = full->GetNbinsZ();

    TH3D difference("hConeDifference3D", "Full brain minus scaled hole;x [mm];y [mm];z [mm]",
                    nx, x.data(), ny, y.data(), nz, z.data());
    TH2D xy("hConeDifferenceXY", "XY projection;x [mm];y [mm];#Delta compatible cones",
            nx, x.data(), ny, y.data());
    TH2D xz("hConeDifferenceXZ", "XZ projection;x [mm];z [mm];#Delta compatible cones",
            nx, x.data(), nz, z.data());
    TH2D yz("hConeDifferenceYZ", "YZ projection;y [mm];z [mm];#Delta compatible cones",
            ny, y.data(), nz, z.data());
    const std::array<TH2D*, 3> projections = {&xy, &xz, &yz};
    const std::array<const char*, 3> planeNames = {"XY", "XZ", "YZ"};
    std::array<double, 3> holeAUC{};
    difference.SetDirectory(nullptr);
    for (auto* histogram : projections)
    {
        histogram->SetDirectory(nullptr);
        histogram->SetStats(false);
    }

    if (!FillDifference(*full, *hole, holeScale, difference, projections,
                        holeCenters, holeRadiusMM, holeAUC))
    {
        std::cerr << "Non-finite voxel difference. Check the input maps and hole scale.\n";
        return;
    }

    const auto xyBins = SignedXYBins(xy, full->GetZaxis());
    const auto fit = FitXYHole(xyBins, *xy.GetXaxis(), *xy.GetYaxis(), requireContainedXY);
    const bool hasTruthXY = holeRadiusMM > 0. && std::isfinite(holeXMM) && std::isfinite(holeYMM);
    const bool compareTruth = fit.valid() && hasTruthXY;
    const double missing = std::numeric_limits<double>::quiet_NaN();
    const double centerError = compareTruth ? std::hypot(fit.x - holeXMM, fit.y - holeYMM) : missing;
    const double radiusBias = compareTruth ? fit.radius - holeRadiusMM : missing;
    const double dice = DiskDiceXY(xyBins, fit, holeXMM, holeYMM, holeRadiusMM);

    double minimum = 0., maximum = 0.;
    for (const auto* histogram : projections)
    {
        minimum = std::min(minimum, histogram->GetMinimum());
        maximum = std::max(maximum, histogram->GetMaximum());
    }
    const double colorMax = std::max(maximum, -minimum);
    const std::string outputPath = WithTrailingSlash(outputDirectory.empty()
        ? DefaultFitDirectory(holeRun) : outputDirectory);
    if (gSystem->AccessPathName(outputPath.c_str()) && gSystem->mkdir(outputPath.c_str(), true) != 0)
    {
        std::cerr << "Cannot create " << outputPath << '\n';
        return;
    }

    const std::string rootPath = outputPath + "ComptonConeSubtraction.root";
    TFile output(rootPath.c_str(), "RECREATE");
    if (output.IsZombie())
    {
        std::cerr << "Cannot create " << rootPath << '\n';
        return;
    }

    TCanvas canvas("cFitComptonConeSubtraction", "Full brain minus hole", 1450, 1100);
    canvas.Divide(2, 2);
    canvas.cd(1);
    TLatex label;
    label.SetTextSize(0.045);
    label.DrawLatexNDC(0.08, 0.93, "Full brain minus hole");
    label.SetTextSize(0.035);
    label.DrawLatexNDC(0.08, 0.85, Form("Voxel difference = full - %.6g #times hole", holeScale));
    label.DrawLatexNDC(0.08, 0.78, "Maximum difference along the omitted axis");
    if (holeRadiusMM > 0.)
    {
        label.SetTextColor(kRed);
        label.DrawLatexNDC(0.08, 0.71, Form("MC hole in red, R = %.4g mm at (%.4g, %.4g, %.4g) mm",
            holeRadiusMM, holeXMM, holeYMM, holeZMM));
        label.SetTextColor(kBlack);
        label.DrawLatexNDC(0.08, 0.61, "ROC AUC ranks hole pixels against the rest of the brain.");
    }
    TEllipse* fitContour = nullptr;
    if (fit.valid())
    {
        label.DrawLatexNDC(0.08, 0.50, "XY fit (magenta dashed), half-height of the fitted disk");
        label.DrawLatexNDC(0.08, 0.43, Form("%s (%.1f, %.1f) mm, R = %.1f mm",
            fit.positionLabel(), fit.x, fit.y, fit.radius));
        label.DrawLatexNDC(0.08, 0.36, Form("Disk accounts for %.1f%% of signed XY bin variance",
            100. * fit.improvement));
        if (compareTruth)
        {
            label.DrawLatexNDC(0.08, 0.28, Form("Distance to MC centre %.1f mm, radius bias %+.1f mm",
                centerError, radiusBias));
            if (std::isfinite(dice))
                label.DrawLatexNDC(0.08, 0.21, Form("Dice overlap with MC inside the brain = %.3f", dice));
        }
        if (std::string(fit.status) != "Fit completed")
            label.DrawLatexNDC(0.08, 0.13, fit.status);
        label.DrawLatexNDC(0.08, 0.07, Form("Higher inside than in adjacent ring: %d/%d measured quadrants",
            fit.brighterQuadrants, fit.measuredQuadrants));
    }
    else label.DrawLatexNDC(0.08, 0.50, Form("XY fit unavailable (%s)", fit.status));
    for (std::size_t i = 0; i < projections.size(); ++i)
    {
        auto* pad = canvas.cd(static_cast<int>(i) + 2);
        pad->SetRightMargin(0.16);
        if (i == 0) pad->SetTopMargin(0.18);
        auto& histogram = *projections[i];
        const TString aucText = std::isfinite(holeAUC[i])
            ? TString::Format("%.3f", holeAUC[i]) : TString("n/a");
        histogram.SetTitle(Form("%s projection  (ROC AUC = %s);%s;%s;%s",
            planeNames[i], aucText.Data(), histogram.GetXaxis()->GetTitle(),
            histogram.GetYaxis()->GetTitle(), histogram.GetZaxis()->GetTitle()));
        histogram.SetMinimum(minimum < 0. ? -colorMax : 0.);
        histogram.SetMaximum(colorMax > 0. ? colorMax : 1.);
        histogram.DrawCopy("COLZ");

        const bool showFit = i == 0 && fit.valid();
        // Paint the white backing first. The solid MC circle stays visible in
        // the gaps of the dashed fit even when both radii and centres coincide.
        if (showFit) DrawCircle(fit.x, fit.y, fit.radius, kWhite, kSolid, 8);
        TEllipse* truthContour = nullptr;
        if (holeRadiusMM > 0.)
        {
            const auto& center = holeCenters[i];
            truthContour = DrawCircle(center[0], center[1], holeRadiusMM, kRed, kSolid, 3);
        }
        if (showFit)
        {
            fitContour = DrawXYFit(fit);

            auto* legend = new TLegend(0.12, 0.83, 0.85, 0.91);
            legend->SetNColumns(truthContour ? 2 : 1);
            legend->SetBorderSize(0);
            legend->SetFillStyle(0);
            legend->SetTextSize(0.035);
            if (truthContour) legend->AddEntry(truthContour, "MC truth", "l");
            legend->AddEntry(fitContour, "XY fit (+ marks centre)", "l");
            legend->SetBit(TObject::kCanDelete);
            legend->Draw();
        }
        else if (i == 0)
            label.DrawLatexNDC(0.11, 0.85, Form("No XY fit contour (%s)", fit.status));
        pad->Modified();
    }

    canvas.cd();
    canvas.Modified();
    canvas.Update();
    const std::string imagePath = outputPath + "cone_subtraction_projections.png";
    canvas.SaveAs(imagePath.c_str());

    output.cd();
    difference.Write();
    for (std::size_t i = 0; i < projections.size(); ++i)
    {
        projections[i]->Write();
        TParameter<double>(Form("HoleAUC_%s", planeNames[i]), holeAUC[i]).Write();
    }
    TNamed("FullBrainInput", fullPath.c_str()).Write();
    TNamed("HoleInput", holePath.c_str()).Write();
    TParameter<double>("HoleScale", holeScale).Write();
    WriteFitResult(fit, mcCentreMM, holeRadiusMM, hasTruthXY, requireContainedXY, dice, fitContour);
    canvas.Write();
    output.Close();

    std::cout << "Full brain: " << fullPath << "\nHole: " << holePath << "\nXY fit: " << fit.status;
    if (fit.valid())
        std::cout << '\n' << fit.positionLabel() << " [mm] (" << fit.x << ", " << fit.y << "), R = "
                  << fit.radius << " mm, edge width = " << fit.width << " mm\nHigher inside than in adjacent ring in "
                  << fit.brighterQuadrants << " of " << fit.measuredQuadrants << " measured quadrants";
    std::cout << "\nSaved " << rootPath << "\nSaved " << imagePath << '\n';
}

// Keep the existing no-argument and (holeScale, outputDirectory) calls.
void FitSubtractComptonConeVoxels(double holeScale = 1.,
                                  const std::string& outputDirectory = "")
{
    const std::string fullBrainRun = "Results/local_0051";
    const std::string holeRun = "Results/local_0052";
    FitSubtractComptonConeVoxels(fullBrainRun, holeRun, holeScale, outputDirectory);
}

// Run on the actual, already-subtracted histogram. The 3D histogram, when
// present, supplies only the z binning for reproducing the original XY mask.
void RefitSubtractedXY(const std::string& subtractionFile, bool requireContainedXY = true,
                       std::array<double, 3> mcCentreMM = {{NAN, NAN, NAN}},
                       double mcRadiusMM = std::numeric_limits<double>::quiet_NaN())
{
    using namespace FitComptonConeSubtractionDetail;
    TFile input(subtractionFile.c_str(), "READ");
    TH2* xy = nullptr;
    if (!input.IsZombie()) input.GetObject("hConeDifferenceXY", xy);
    if (!xy)
    {
        std::cerr << "Cannot read hConeDifferenceXY from " << subtractionFile << '\n';
        return;
    }
    TH3* difference = nullptr;
    input.GetObject("hConeDifference3D", difference);
    if (!difference)
        std::cout << "XY-only file: using the projected brain ellipse from the XY axes.\n";
    const auto bins = SignedXYBins(*xy, difference ? difference->GetZaxis() : nullptr);
    const auto fit = FitXYHole(bins, *xy->GetXaxis(), *xy->GetYaxis(), requireContainedXY);

    // Explicit MC coordinates only label the result; they never enter FitXYHole.
    if (std::isnan(mcCentreMM[0]) && std::isnan(mcCentreMM[1]))
        InheritMCGeometry(input, mcCentreMM, mcRadiusMM);
    else if (!std::isfinite(mcCentreMM[0]) || !std::isfinite(mcCentreMM[1]))
    {
        std::cerr << "Supply both finite MC coordinates or omit the centre.\n";
        return;
    }
    const bool hasTruthXY = std::isfinite(mcCentreMM[0]) && std::isfinite(mcCentreMM[1]);
    const double dice = hasTruthXY ? DiskDiceXY(bins, fit, mcCentreMM[0], mcCentreMM[1], mcRadiusMM)
                                  : std::numeric_limits<double>::quiet_NaN();
    TEllipse* fitContour = nullptr;
    TCanvas canvas("cRefitSubtractedXY", "Hole position from the XY subtraction", 880, 760);
    canvas.SetLeftMargin(0.14);
    canvas.SetRightMargin(0.17);
    canvas.SetTopMargin(0.18);
    xy->SetStats(false);
    xy->SetTitle("XY subtraction;x [mm];y [mm];#Delta compatible cones");
    xy->DrawCopy("COLZ");
    TLatex label;
    label.SetTextSize(0.029);
    if (fit.valid())
    {
        DrawCircle(fit.x, fit.y, fit.radius, kWhite, kSolid, 7);
        fitContour = DrawXYFit(fit);
        label.DrawLatexNDC(0.10, 0.90, Form("%s (%.1f, %.1f) mm, R = %.1f mm",
            fit.positionLabel(), fit.x, fit.y, fit.radius));
        label.DrawLatexNDC(0.10, 0.86, Form("Higher inside than in adjacent ring: %d/%d measured quadrants",
            fit.brighterQuadrants, fit.measuredQuadrants));
        std::cout << fit.positionLabel() << " [mm] (" << fit.x << ", " << fit.y << "), R = "
                  << fit.radius << " mm, edge width = " << fit.width << " mm"
                  << "\nHigher inside than in adjacent ring in " << fit.brighterQuadrants
                  << " of " << fit.measuredQuadrants << " measured quadrants\n";
    }
    if (std::string(fit.status) != "Fit completed") label.DrawLatexNDC(0.10, 0.825, fit.status);
    std::cout << "XY fit: " << fit.status << " (" << bins.size() << " signed bins)\n";
    std::string stem = subtractionFile;
    if (stem.size() >= 5 && stem.compare(stem.size() - 5, 5, ".root") == 0) stem.resize(stem.size() - 5);
    stem += "_xy_refit";
    canvas.Modified();
    canvas.Update();
    canvas.SaveAs((stem + ".png").c_str());
    TFile output((stem + ".root").c_str(), "RECREATE");
    if (output.IsZombie()) { std::cerr << "Cannot create " << stem << ".root\n"; return; }
    output.cd();
    TNamed("SubtractionInput", subtractionFile.c_str()).Write();
    WriteFitResult(fit, mcCentreMM, mcRadiusMM, hasTruthXY, requireContainedXY, dice, fitContour);
    output.Close();
    std::cout << "Saved " << stem << ".root\n";
}
