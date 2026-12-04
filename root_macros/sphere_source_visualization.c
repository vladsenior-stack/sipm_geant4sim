#include <TCanvas.h>
#include <TFile.h>
#include <TH2.h>
#include <TH3.h>

#include <iostream>
#include <string>

void sphere_source_visualization(const std::string& fileName = "Results/local_0001/output0.root",
                                 const std::string& imageName = "")
{
    TFile file(fileName.c_str(), "READ");
    TH3* source = nullptr;
    if (!file.IsZombie()) file.GetObject("ParticleGunDistribution", source);
    if (!source)
    {
        std::cerr << "Cannot read ParticleGunDistribution from " << fileName << '\n';
        return;
    }

    auto* canvas = new TCanvas("cParticleGunDistribution", "Primary vertices", 1500, 500);
    canvas->Divide(3, 1);
    const char* axes[] = {"yx", "zx", "zy"};
    const char* titles[] = {
        "XY projection;x [mm];y [mm]",
        "XZ projection;x [mm];z [mm]",
        "YZ projection;y [mm];z [mm]"
    };
    for (int view = 0; view < 3; ++view)
    {
        canvas->cd(view + 1);
        auto* projection = static_cast<TH2*>(source->Project3D(axes[view]));
        projection->SetDirectory(nullptr);
        projection->SetTitle(titles[view]);
        projection->SetStats(false);
        projection->SetBit(TObject::kCanDelete);
        projection->Draw("COLZ");
    }
    canvas->Modified();
    canvas->Update();
    if (!imageName.empty()) canvas->SaveAs(imageName.c_str());
}
