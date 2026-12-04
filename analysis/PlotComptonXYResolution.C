#include <TAxis.h>
#include <TCanvas.h>
#include <TColor.h>
#include <TDirectory.h>
#include <TF1.h>
#include <TFile.h>
#include <TFitResult.h>
#include <TFitResultPtr.h>
#include <TGraph.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TH3.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TMultiGraph.h>
#include <TPad.h>
#include <TString.h>
#include <TSystem.h>
#include <TTree.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <memory>
#include <string>
#include <utility>
#include <vector>

// In ROOT, from the directory containing Results/:
//   .L PlotComptonXYResolution.C+
//   PlotComptonXYResolution();
// Or pass your own paths, scan values, and horizontal axis title:
//   PlotComptonXYResolution({"67", "68", "69"}, {5., 10., 15.}, "Gap [mm]");

namespace ComptonXYScan
{
// EDIT THESE FOR EACH SCAN. The run numbers and distances below are examples.
/*
const std::vector<std::string> runPaths = {"Results/local_0014/", "Results/local_0015/", "Results/local_0016/",
                                           "Results/local_0017/", "Results/local_0018/", "Results/local_0013/",
                                           "Results/local_0019/", "Results/local_0020/", "Results/local_0021/",
                                           "Results/local_0022/","Results/local_0023/","Results/local_0024/",};
const std::vector<double> xValues = {0,2,4,6,8,10,12,14,16,18,20,22};  // One value per run, in the same order.

const std::string xAxisTitle = "Scatterer SiPM to absorber gap [mm]";
const std::string outputDirectory = "ComptonXYResolutionScan";
*/
const std::vector<std::string> runPaths = {"Results/local_0025/", "Results/local_0026/", "Results/local_0013/",
                                           "Results/local_0027/", "Results/local_0028/","Results/local_0029/", "Results/local_0030/"};
const std::vector<double> xValues = {2,4,6,8,10,12,14};  // One value per run, in the same order.

const std::string xAxisTitle = "Scatterer Thickness [mm]";
const std::string outputDirectory = "ComptonXYResolutionScan_ScatThick";
// Both widths are saved. This switch selects the two curves on the summary canvas.
const bool plotGaussianSigma = true;  // false selects the full-profile RMS.
const double sourceXMM = 0., sourceYMM = 0.;  // Expected source position for the fit window.
const double fitHalfWidthMM = 40.;            // Same +/- window for every configuration.
// For a no-light spacing scan, reconstruct each run with its own layer-centre z positions.

std::string ReconstructionFile(std::string path)
{
    if (path.empty()) return {};
    if (path.size() >= 5 && path.compare(path.size() - 5, 5, ".root") == 0) return path;
    if (path.find_first_not_of("0123456789") == std::string::npos)
    {
        if (path.size() < 4) path.insert(0, 4 - path.size(), '0');
        path = "Results/local_" + path;
    }
    if (path.back() != '/') path += '/';
    std::vector<std::string> found;
    for (const char* suffix : {"ComptonConeReconstruction.root",
             "ComptonConeReconstruction/ComptonConeReconstruction.root",
             "NoLightComptonConeReconstruction/ComptonConeReconstruction.root"})
    {
        const auto candidate = path + suffix;
        if (!gSystem->AccessPathName(candidate.c_str())) found.push_back(candidate);
    }
    if (found.size() == 1) return found.front();
    if (found.empty()) std::cerr << "No ComptonConeReconstruction.root under " << path << '\n';
    else
    {
        std::cerr << "Multiple reconstructions under " << path << ". Specify the desired file:\n";
        for (const auto& name : found) std::cerr << "  " << name << '\n';
    }
    return {};
}

std::vector<double> BinEdges(const TAxis& axis)
{
    std::vector<double> edges;
    for (int i = 1; i <= axis.GetNbins() + 1; ++i) edges.push_back(axis.GetBinLowEdge(i));
    return edges;
}

std::unique_ptr<TH2D> ReadXY(const std::string& path, int index)
{
    TFile input(path.c_str(), "READ");
    if (input.IsZombie()) return {};
    auto* votes = input.Get<TH3>("hConeOverlap3D");
    if (!votes)
    {
        std::cerr << "Missing hConeOverlap3D in " << path << '\n';
        return {};
    }
    const auto x = BinEdges(*votes->GetXaxis()), y = BinEdges(*votes->GetYaxis());
    auto xy = std::make_unique<TH2D>(Form("hScanXY_%03d", index),
        "XY projection;x [mm];y [mm];Compatible cones", votes->GetNbinsX(), x.data(),
        votes->GetNbinsY(), y.data());
    xy->SetDirectory(nullptr);
    xy->SetStats(false);
    // Same maximum over z as the final XY panel in the cone snapshots.
    for (int ix = 1; ix <= votes->GetNbinsX(); ++ix)
        for (int iy = 1; iy <= votes->GetNbinsY(); ++iy)
        {
            double peak = 0.;
            for (int iz = 1; iz <= votes->GetNbinsZ(); ++iz)
                peak = std::max(peak, votes->GetBinContent(ix, iy, iz));
            xy->SetBinContent(ix, iy, peak);
        }
    if (xy->GetMaximum() > 0.) return xy;
    std::cerr << "No positive cone votes in " << path << '\n';
    return {};
}

struct Width
{
    double rms = std::numeric_limits<double>::quiet_NaN();
    std::unique_ptr<TF1> fit;
    std::string status;
    double GaussianSigma() const
    {
        return fit ? fit->GetParameter(3) : std::numeric_limits<double>::quiet_NaN();
    }
};

Width Measure(TH1D& profile, double centre, double halfWidth)
{
    Width width;
    profile.SetDirectory(nullptr);
    profile.SetStats(false);
    profile.ResetStats();  // Compute moments from the marginal's bin contents and centres.
    width.rms = profile.GetStdDev();
    const auto& axis = *profile.GetXaxis();
    const double low = std::max(axis.GetXmin(), centre - halfWidth);
    const double high = std::min(axis.GetXmax(), centre + halfWidth);
    int first = 1, last = profile.GetNbinsX();
    while (first <= last && axis.GetBinCenter(first) < low) ++first;
    while (first <= last && axis.GetBinCenter(last) > high) --last;
    if (last - first + 1 < 6)
    {
        width.status = "too few bins in fit window";
        return width;
    }
    int peak = first;
    double floor = profile.GetBinContent(first);
    for (int i = first + 1; i <= last; ++i)
    {
        if (profile.GetBinContent(i) > profile.GetBinContent(peak)) peak = i;
        floor = std::min(floor, profile.GetBinContent(i));
    }
    const double top = profile.GetBinContent(peak);
    if (!(top > floor) || peak == first || peak == last)
    {
        width.status = "no interior peak in fit window";
        return width;
    }
    const double span = high - low, minSigma = 0.25 * axis.GetBinWidth(peak);
    auto fit = std::make_unique<TF1>(Form("f_%s", profile.GetName()),
        "[0]+[1]*exp(-0.5*((x-[2])/[3])^2)", low, high);
    fit->SetParNames("Pedestal", "Amplitude", "Mean [mm]", "Sigma [mm]");
    fit->SetParameters(floor, top - floor, axis.GetBinCenter(peak),
                       std::max(minSigma, span / 5.));
    fit->SetParLimits(0, 0., top);
    fit->SetParLimits(1, 0., 2. * top);
    fit->SetParLimits(2, low, high);
    fit->SetParLimits(3, minSigma, span);
    // Equal bin weights, including zeros. Many bins receive votes from the same cone.
    TFitResultPtr result = profile.Fit(fit.get(), "QSNWWR");
    if (!result.Get() || int(result) != 0 || !result->IsValid())
    {
        width.status = Form("fit failed (ROOT status %d)", int(result));
        return width;
    }
    const double mean = fit->GetParameter(2), sigma = fit->GetParameter(3);
    const double eps = 1.e-4 * span;
    if (!(fit->GetParameter(1) > 0. && mean > low + eps && mean < high - eps &&
          sigma > minSigma + eps && sigma < span - eps))
    {
        width.status = "fit width or peak unconstrained";
        return width;
    }
    fit->SetLineColor(kRed + 1);
    fit->SetLineWidth(2);
    width.fit = std::move(fit);
    width.status = "ok";
    return width;
}

struct Run
{
    int index;
    double value;
    std::string file;
    std::unique_ptr<TH2D> xy;
    std::unique_ptr<TH1D> px, py;
    Width wx, wy;
};

void DrawProfile(TH1D& hist, const Width& width, const char* axisName)
{
    hist.SetTitle(Form("%s profile;%s [mm];Sum of XY cone votes", axisName, axisName));
    hist.SetLineColor(kBlack);
    hist.SetMinimum(0.);
    hist.SetMaximum(1.32 * hist.GetMaximum());
    hist.Draw("HIST");
    if (width.fit) width.fit->Draw("SAME");
    TLatex note;
    note.SetTextSize(0.04);
    note.DrawLatexNDC(0.16, 0.84, Form("Full-profile RMS = %.2f mm", width.rms));
    if (width.fit) note.DrawLatexNDC(0.16, 0.78, Form("Fit #sigma = %.2f mm", width.GaussianSigma()));
    else note.DrawLatexNDC(0.16, 0.78, width.status.c_str());
}
} // namespace ComptonXYScan

void PlotComptonXYResolution(const std::vector<std::string>& paths = ComptonXYScan::runPaths,
                             const std::vector<double>& values = ComptonXYScan::xValues,
                             const std::string& axisTitle = ComptonXYScan::xAxisTitle,
                             const std::string& outDir = ComptonXYScan::outputDirectory,
                             bool useGaussianSigma = ComptonXYScan::plotGaussianSigma)
{
    using namespace ComptonXYScan;
    if (paths.empty() || paths.size() != values.size() || outDir.empty() ||
        !(fitHalfWidthMM > 0.) || !std::isfinite(fitHalfWidthMM) ||
        !std::isfinite(sourceXMM) || !std::isfinite(sourceYMM) ||
        !std::all_of(values.begin(), values.end(), [](double v){ return std::isfinite(v); }))
    {
        std::cerr << "Check run paths, one finite scan value per run, output directory and fit window.\n";
        return;
    }
    TDirectory::TContext restoreDirectory;
    std::vector<Run> runs;
    for (std::size_t i = 0; i < paths.size(); ++i)
    {
        Run r{};
        r.index = static_cast<int>(i + 1);
        r.value = values[i];
        r.file = ReconstructionFile(paths[i]);
        if (r.file.empty()) continue;
        r.xy = ReadXY(r.file, r.index);
        if (!r.xy) continue;
        r.px.reset(r.xy->ProjectionX(Form("hScanX_%03d", r.index), 1, r.xy->GetNbinsY()));
        r.py.reset(r.xy->ProjectionY(Form("hScanY_%03d", r.index), 1, r.xy->GetNbinsX()));
        if (!r.px || !r.py)
        {
            std::cerr << "Cannot create the x/y profiles for " << r.file << '\n';
            continue;
        }
        r.wx = Measure(*r.px, sourceXMM, fitHalfWidthMM);
        r.wy = Measure(*r.py, sourceYMM, fitHalfWidthMM);
        std::cout << r.file << " | " << axisTitle << " = " << r.value
                  << " | RMS x/y [mm] = " << r.wx.rms << " / " << r.wy.rms
                  << " | fit sigma x/y [mm] = " << r.wx.GaussianSigma() << " / " << r.wy.GaussianSigma()
                  << " | fit x/y: " << r.wx.status << " / " << r.wy.status << '\n';
        runs.push_back(std::move(r));
    }
    if (runs.empty()) { std::cerr << "No usable reconstructions. No output written.\n"; return; }
    if (gSystem->AccessPathName(outDir.c_str()) && gSystem->mkdir(outDir.c_str(), true) != 0)
    {
        std::cerr << "Cannot create " << outDir << '\n';
        return;
    }
    const std::string dir = outDir.back() == '/' ? outDir : outDir + '/';
    TFile output((dir + "ComptonXYResolution.root").c_str(), "RECREATE");
    if (output.IsZombie()) return;

    int index;
    std::string file, fitStatusX, fitStatusY;
    double xValue, rmsX, rmsY, fitX, fitY;
    TTree table("Widths", "One row per reconstructed configuration");
    table.SetDirectory(nullptr);
    table.Branch("inputIndex", &index, "inputIndex/I");
    table.Branch("inputFile", &file);
    table.Branch("xValue", &xValue, "xValue/D");
    table.Branch("rmsXMM", &rmsX, "rmsXMM/D");
    table.Branch("rmsYMM", &rmsY, "rmsYMM/D");
    table.Branch("fitSigmaXMM", &fitX, "fitSigmaXMM/D");
    table.Branch("fitSigmaYMM", &fitY, "fitSigmaYMM/D");
    table.Branch("fitStatusX", &fitStatusX);
    table.Branch("fitStatusY", &fitStatusY);
    auto gx = std::make_unique<TGraph>(), gy = std::make_unique<TGraph>();
    gx->SetName("gSigmaX"); gy->SetName("gSigmaY");
    for (auto& r : runs)
    {
        index = r.index; file = r.file; xValue = r.value;
        rmsX = r.wx.rms; rmsY = r.wy.rms;
        fitX = r.wx.GaussianSigma(); fitY = r.wy.GaussianSigma();
        fitStatusX = r.wx.status; fitStatusY = r.wy.status;
        table.Fill();
        const double sx = useGaussianSigma ? fitX : rmsX, sy = useGaussianSigma ? fitY : rmsY;
        if (std::isfinite(sx)) gx->SetPoint(gx->GetN(), xValue, sx);
        if (std::isfinite(sy)) gy->SetPoint(gy->GetN(), xValue, sy);

        auto* folder = output.mkdir(Form("config_%03d", index));
        if (!folder) { std::cerr << "Cannot write configuration " << index << '\n'; return; }
        folder->cd();
        TCanvas c(Form("cXYProfiles_%03d", index), file.c_str(), 1450, 465);
        c.Divide(3, 1);
        c.cd(1)->SetRightMargin(0.19);
        r.xy->SetTitle(Form("XY projection, %s = %g;x [mm];y [mm];Compatible cones", axisTitle.c_str(), xValue));
        r.xy->Draw("COLZ");
        c.cd(2)->SetLeftMargin(0.14); DrawProfile(*r.px, r.wx, "x");
        c.cd(3)->SetLeftMargin(0.14); DrawProfile(*r.py, r.wy, "y");
        c.Modified(); c.Update();
        r.xy->Write("xyMaxOverZ"); r.px->Write("xProfile"); r.py->Write("yProfile");
        if (r.wx.fit) r.wx.fit->Write("fitX");
        if (r.wy.fit) r.wy.fit->Write("fitY");
        c.Write();
        c.SaveAs((dir + Form("profiles_%03d.png", index)).c_str());
    }
    output.cd();
    table.Write();
    gx->Sort(); gy->Sort();
    gx->SetMarkerStyle(20); gx->SetMarkerColor(kBlue + 1); gx->SetLineColor(kBlue + 1);
    gy->SetMarkerStyle(24); gy->SetMarkerColor(kRed + 1); gy->SetLineColor(kRed + 1);
    gy->SetMarkerSize(1.35); gy->SetLineStyle(2);
    gx->Write(); gy->Write();

    auto* summary = new TCanvas("cComptonXYResolution", "Point-source width versus configuration", 950, 620);
    if (gx->GetN() || gy->GetN())
    {
        const char* yTitle = useGaussianSigma ? "Fitted Gaussian #sigma [mm]" : "Full-profile RMS [mm]";
        auto* curves = new TMultiGraph("mgComptonXYWidths",
            Form("Point-source width in the XY projection;%s;%s", axisTitle.c_str(), yTitle));
        auto* legend = new TLegend(0.72, 0.73, 0.89, 0.88);
        legend->SetBorderSize(0); legend->SetFillStyle(0);
        if (gx->GetN()) { legend->AddEntry(gx.get(), "#sigma_{x}", "lp"); curves->Add(gx.release(), "LP"); }
        if (gy->GetN()) { legend->AddEntry(gy.get(), "#sigma_{y}", "lp"); curves->Add(gy.release(), "LP"); }
        curves->SetBit(TObject::kCanDelete); curves->Draw("A");
        legend->SetBit(TObject::kCanDelete); legend->Draw();
    }
    else
    {
        TLatex note;
        note.DrawLatexNDC(0.12, 0.55, "No valid peak fits. See the per-run profiles and fit status.");
    }
    summary->Modified(); summary->Update();
    summary->Write();
    summary->SaveAs((dir + "sigma_vs_configuration.png").c_str());
    std::cout << "Saved " << runs.size() << " / " << paths.size() << " configurations in " << dir << '\n';
}
