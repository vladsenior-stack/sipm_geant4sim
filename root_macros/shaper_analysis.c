#include <vector>
#include <string>
#include <iostream>
#include "TChain.h"
#include "TCanvas.h"
#include "TH1F.h"
#include "TSystem.h"
/////////////////////////////////////////        Moved implementation to analys/shaper_analysis.py. Apparently Pandas python is better than whatever nightmarish vector manipulaton C++ has
// Run guide:
//root
//.L root_macros/shaper_analysis.c
//shaper_analysis("run_number")
void shaper_analysis(std::string runNumber) 
{
    std::string absPath = "/home/vlad/Documents/Simu/Geant4/KRANOS/Results/" + runNumber + "/";
    TChain *shaperChain = new TChain("ShaperForm");
    for (int t = 0; t <= 5; ++t)
    // Here we look for data stored in the thread-specific output files
    {
        shaperChain->Add(Form("%s/output0_t%d.root", absPath.c_str(), t));
    }

    int eventID, hitID, samplingTime;
    double shaperOutput, hitTime;
    shaperChain->SetBranchAddress("iEvent", &eventID);
    shaperChain->SetBranchAddress("iHit", &hitID);
    shaperChain->SetBranchAddress("samplingTime", &samplingTime);
    shaperChain->SetBranchAddress("shaperOut", &shaperOutput);
    shaperChain->SetBranchAddress("hitTime", &hitTime);

    Long64_t nEntries = shaperChain->GetEntries();
    for (Long64_t i = 0; i < nEntries; ++i) 
    {
        shaperChain->GetEntry(i);
        if(shaperOutput > 0.1)
        {
            std::cout << "eventID: " << eventID << "hitID: " << hitID << "samplingTime: " << samplingTime
                      << "shaperOutput" << shaperOutput << "hitTime" << hitTime <<'\n';
        }
    }

}