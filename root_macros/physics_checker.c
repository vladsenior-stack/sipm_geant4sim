#include <vector>
#include <string>
#include <iostream>
#include "TChain.h"
#include "TCanvas.h"
#include "TH1F.h"
#include "TSystem.h"

///////////////////// HOW TO USE //////////////////////
// root
// .L root_macros/physics_checker.c
// physics_checker({"0021", "0022", "0023"})


std::string config_output(std::string path, std::string runNumberStr, std::string field)
{
    std::string configPath = path + runNumberStr + "/flags.cfg";
        std::ifstream configFile(configPath);
        std::string line, out = "N/A";

        while (std::getline(configFile, line)) 
        {
            std::istringstream iss(line);
            std::string key;
            if (std::getline(iss, key, '=') && key.find(field) != std::string::npos) 
            {
                std::string value;
                if (std::getline(iss, value)) 
                {
                    // Remove whitespace
                    value.erase(0, value.find_first_not_of(" \t"));
                    value.erase(value.find_last_not_of(" \t\r\n") + 1);
                    out = value;
                    break;
                }
            }
        }
    return out;
}

void physics_checker(std::vector<std::string> runNumbers) 
{
    if (runNumbers.empty()) {
        std::cerr << "Usage: physics_checker <run_number1> [run_number2]" << std::endl;
        return;
    }

    //TFile *file = TFile::Open("/home/vlad/Documents/Simu/Geant4/DECAL/build/output0_t0.root");
    //TTree *tree = (TTree*)file->Get("EnDeposited");
    // Scale it up to include all threads
    std::string path = "/home/vlad/Documents/Simu/Geant4/KRANOS/Results/local_";
    std::vector<TChain*> comptonChainVector;
    std::vector<TChain*> photoChainVector;
    std::vector<TChain*> convChainVector;
    std::vector<TChain*> gammaChainVector;
    std::vector<TH1F*> enDepositedHistogramVector;
    std::vector<std::string> labelVector;
    // Process the input root files and store the histograms in vectors run specificly
    for(const auto& runNumberStr : runNumbers) 
    {
        TChain *comptonChain = new TChain("Comptons");
        TChain *photoChain = new TChain("PHeffect");
        TChain *convChain = new TChain("Conv");
        TChain *gammaChain = new TChain("Photons");
        for (int t = 0; t <= 5; ++t) 
        // Here we look for data stored in the thread-specific output files
        {
            comptonChain->Add(Form("%s%s/output0_t%d.root", path.c_str(), runNumberStr.c_str(), t));
            photoChain->Add(Form("%s%s/output0_t%d.root", path.c_str(), runNumberStr.c_str(), t));
            convChain->Add(Form("%s%s/output0_t%d.root", path.c_str(), runNumberStr.c_str(), t));
            gammaChain->Add(Form("%s%s/output0_t%d.root", path.c_str(), runNumberStr.c_str(), t));
        }
        TFile *file = new TFile(Form("%s%s/output0.root", path.c_str(), runNumberStr.c_str()));
        TH1F *enDepositedHistogram = (TH1F*)file->Get("EnFraction");
        enDepositedHistogramVector.push_back(enDepositedHistogram);

        comptonChainVector.push_back(comptonChain);
        photoChainVector.push_back(photoChain);
        convChainVector.push_back(convChain);
        gammaChainVector.push_back(gammaChain);

        std::string config_value = config_output(path, runNumberStr, "particleEnergy");
        labelVector.push_back(config_value);
    }



    TLegend* legend1 = new TLegend(0.7, 0.7, 0.9, 0.9);
    TLegend* legend2 = new TLegend(0.7, 0.7, 0.9, 0.9);
    TLegend* legend3 = new TLegend(0.7, 0.7, 0.9, 0.9);
    TLegend* legendperc = new TLegend(0.7, 0.7, 0.9, 0.9);
    int eventID;
    double ComptonEn, PhotoEn, ConvEn, GammaDepth, GammaX, GammaY, GammaEn;
    std::vector<TH1F*> histos;
    std::vector<TH1F*> gammaDepthHistos;
    std::vector<TH1F*> gamma10percHistos;
    std::vector<TH1F*> gammaXHistos;
    std::vector<TH1F*> gammaYHistos;
    std::vector<std::vector<double>> gammaInteractionsRates;
    // Plot Compton and Photoelectric preEnergy histograms
    for(size_t i = 0; i < comptonChainVector.size(); ++i) 
    {
        TChain *comptonChain = comptonChainVector[i];
        TChain *photoChain = photoChainVector[i];
        TChain *convChain = convChainVector[i];
        TChain *gammaChain = gammaChainVector[i];

        // Connect branches
        comptonChain->SetBranchAddress("PreEnergy", &ComptonEn);
        photoChain->SetBranchAddress("PreEnergy", &PhotoEn);
        convChain ->SetBranchAddress("PreEnergy", &ConvEn);
        gammaChain->SetBranchAddress("iEvent", &eventID);
        gammaChain->SetBranchAddress("fX", &GammaX);
        gammaChain->SetBranchAddress("fY", &GammaY);
        gammaChain->SetBranchAddress("fZ", &GammaDepth);
        gammaChain->SetBranchAddress("fEnergy", &GammaEn);

        // Define Compton preEnergy 1D histo
        std::string histoName = "ComptonPreEnHisto_" + std::to_string(i);
        TH1F *comptonPreEnHisto = new TH1F (histoName.c_str(), "ComptonPreEnHisto;PreEnergy [MeV];Counts", 100, 0, 0.67);
        TH1F *photoPreEnHisto = new TH1F (histoName.c_str(), "PhotoPreEnHisto;PreEnergy [MeV];Counts", 100, 0, 0.67);
        TH1F *gammaDepthHisto = new TH1F (histoName.c_str(), "Gamma Depth Distribution;Depth [mm];Counts", 100, -50, 400);
        TH1F *gammaXHisto = new TH1F (histoName.c_str(), "Gamma X Distribution;X [mm];Counts", 100, -50, 50);
        TH1F *gammaYHisto = new TH1F (histoName.c_str(), "Gamma Y Distribution;Y [mm];Counts", 100, -50, 50);
        TH1F* gammEn10percHisto = new TH1F("GammaEn10percHisto", "Gamma Energy 10% Distribution;Energy [MeV];Counts", 100, -50, 400);

        //double maxEnergy = ComptonChain->GetMaximum("PreEnergy");
        //double maxEnergy = 0.662;  // CHANGED from just Cs to automated extraction from config file
        double maxEnergy = std::stod(labelVector[i]) / 1000.0;
        double numPrimaryComptons = 0;
        double numPrimaryPhotos = 0;
        double numPrimaryConvs = 0;
        //cout << maxEnergy<< "\n";

        
  









        Long64_t nComptonEntries = comptonChain->GetEntries();
        for (Long64_t j = 0; j < nComptonEntries; ++j) 
        {
            comptonChain->GetEntry(j);
            comptonPreEnHisto->Fill(ComptonEn);

            if (ComptonEn >= maxEnergy) numPrimaryComptons++;
        }
        Long64_t nPhotoEntries = photoChain->GetEntries();
        for (Long64_t j = 0; j < nPhotoEntries; ++j) 
        {
            photoChain->GetEntry(j);
            photoPreEnHisto->Fill(PhotoEn);

            if (PhotoEn >= maxEnergy) numPrimaryPhotos++;
        }

        double nConvEntries = convChain->GetEntries();
        for (Long64_t j = 0; j < nConvEntries; ++j) 
        {
            convChain->GetEntry(j);

            if (ConvEn >= maxEnergy) numPrimaryConvs++;
        }
        Long64_t nGammaEntries = gammaChain->GetEntries();
        int lastEventID = -1;
        std::unordered_map<int, double> energyAccumulated;
        std::unordered_set<int> recordedEvents;
        for (Long64_t j = 0; j < nGammaEntries; ++j) 
        {
            gammaChain->GetEntry(j);
            /*if (eventID != lastEventID) 
            {
                lastEventID = eventID;
            }*/
            //std::cout << 0.1 * std::stod(labelVector[i]) / 1000.0 << "\n";
            gammaDepthHisto->Fill(GammaDepth);
            gammaXHisto->Fill(GammaX);
            gammaYHisto->Fill(GammaY);
            double primaryEnergy = std::stod(labelVector[i]); 
            double targetEnergyLoss = 0.9 * primaryEnergy / 1000.0;
            energyAccumulated[eventID] += GammaEn;
            /*
            std::cout << "Event ID: " << eventID << ", Gamma Depth: " << GammaDepth << ", Energy: " << energyAccumulated[eventID] 
                      << ", Target: " << targetEnergyLoss << "\n";
            */
            if (energyAccumulated[eventID] >= targetEnergyLoss && recordedEvents.find(eventID) == recordedEvents.end())
            {
                gammEn10percHisto->Fill(GammaDepth); // record the depth of 90% energy loss
                recordedEvents.insert(eventID);
            }
            
        }

        cout << "Ratios: Compton = " << (numPrimaryComptons / (numPrimaryComptons + numPrimaryPhotos)) * 100 << " %" 
            << "; Ph = " << (numPrimaryPhotos / (numPrimaryComptons + numPrimaryPhotos)) * 100 << " %"   << "\n";



        double multiCompton = comptonPreEnHisto->Integral(1,comptonPreEnHisto->GetNbinsX() - 1); // Integrate all bins minus the very last one

        cout << "Number of multi Compton interactions: " << multiCompton << "\n";
        // Plot stuff
        //histos.push_back(comptonPreEnHisto);

        histos.push_back(photoPreEnHisto);

        // Shift the gamma depth histogram to the right so taht each histo alligns at 0
        int nBins = gammaDepthHisto->GetNbinsX();
        int firstNonEmpty = 1;
        for (; firstNonEmpty <= nBins; ++firstNonEmpty) 
        {
            if (gammaDepthHisto->GetBinContent(firstNonEmpty) > 0) break;
        }
        double shift = gammaDepthHisto->GetBinCenter(firstNonEmpty);

        // Create a new histogram with shifted x-axis
        double xMin = gammaDepthHisto->GetXaxis()->GetXmin() - shift;
        double xMax = gammaDepthHisto->GetXaxis()->GetXmax() - shift;
        std::string name = std::string(gammaDepthHisto->GetName()) + "_shifted";
        TH1F* shifted = new TH1F(name.c_str(), gammaDepthHisto->GetTitle(), nBins, xMin, xMax);

        // Copy bin contents
        for (int bin = 1; bin <= nBins; ++bin) 
        {
            shifted->SetBinContent(bin, gammaDepthHisto->GetBinContent(bin));
            shifted->SetBinError(bin, gammaDepthHisto->GetBinError(bin));
        }



        gammaInteractionsRates.push_back({numPrimaryComptons, numPrimaryPhotos, numPrimaryConvs});
        //gammaDepthHistos.push_back(shifted);
        gammaDepthHistos.push_back(gammaDepthHisto);
        gamma10percHistos.push_back(gammEn10percHisto);
        gammaXHistos.push_back(gammaXHisto);
        gammaYHistos.push_back(gammaYHisto);
        //gammaDepthHistos.push_back(gammaDepthHisto);
    }
    TCanvas *c1 = new TCanvas ("c1", "Compton PreEnergy", 800, 600);
    for (size_t i = 0; i < histos.size(); ++i) 
    {
        TH1F *histo = histos[i];
        histo->SetLineColor(i + 1); // Set different color for each histogram
        histo->Draw(i == 0 ? "" : "SAME"); // Draw the first histogram normally, others with "SAME"
        legend1->AddEntry(histos[i], labelVector[i].c_str(), "l");
    }
    legend1->SetHeader("Primary Energy [keV]","C"); // Optional: legend title
    legend1->Draw();

    TCanvas *c3 = new TCanvas ("c3", "Gamma Depth Distribution", 800, 600);
    double fullIntegral = 0;
    //gPad->SetLogy();
    for(size_t i = 0; i < gammaDepthHistos.size(); ++i)
    {
        TH1F *gammaDepthHisto = gammaDepthHistos[i];
        gammaDepthHisto->Scale(1.0 / gammaDepthHisto->GetMaximum());
        //std::cout << gammaDepthHisto->Integral() << "\n";
        /*
        double integral = gammaDepthHisto->Integral();
        
        if (i == 0) fullIntegral = integral;    
        integral = (integral / fullIntegral) * 100; // Calculate percentage of absorption
        */
        gammaDepthHisto->SetMinimum(1);
        //gammaDepthHisto->GetYaxis()->SetRangeUser(1, 350000);
        gammaDepthHisto->SetLineColor(i + 1);
        gammaDepthHisto->SetTitle("Gamma Depth Distribution;Depth [mm];Normalized Counts");
        gammaDepthHisto->Draw(i == 0 ? "hist" : "hist SAME");
        /*
        std::ostringstream oss;
        oss << std::fixed << std::setprecision(2) << integral;
        std::string legendLabel = labelVector[i] + " Absorption perc: " + oss.str() + "%";
        */
        std::string legendLabel = labelVector[i];
        legend2->AddEntry(gammaDepthHisto, legendLabel.c_str(), "l");
    }
    legend2->SetHeader("Primary Energy [keV]","C"); // Optional: legend title
    legend2->Draw(); 

    TCanvas *c4 = new TCanvas ("c4", "X Depth Distribution", 800, 600);
    for(size_t i = 0; i < gammaXHistos.size(); ++i)
    {
        TH1F *gammaXHisto = gammaXHistos[i];
        /*
        double integral = gammaDepthHisto->Integral();
        
        if (i == 0) fullIntegral = integral;    
        integral = (integral / fullIntegral) * 100; // Calculate percentage of absorption
        */
        gammaXHisto->SetLineColor(i + 1);
        gammaXHisto->SetTitle("Gamma X Distribution;X [mm];Counts");
        gammaXHisto->Draw(i == 0 ? "hist" : "hist SAME");
        /*
        std::ostringstream oss;
        oss << std::fixed << std::setprecision(2) << integral;
        std::string legendLabel = labelVector[i] + " Absorption perc: " + oss.str() + "%";
        */
        std::string legendLabel = labelVector[i];
        legend3->AddEntry(gammaXHisto, legendLabel.c_str(), "l");
    }
    legend3->SetHeader("Primary Energy [keV]","C"); // Optional: legend title
    legend3->Draw(); 

    // Plot Energy deposited histograms
    TCanvas *c2 = new TCanvas ("c2", "Energy Deposited", 800, 600);    
    for(size_t i = 0; i < enDepositedHistogramVector.size(); ++i) 
    {
        TH1F *enDepositedHistogram = enDepositedHistogramVector[i];
        enDepositedHistogram->SetLineColor(i + 1); // Set different color for each histogram
        enDepositedHistogram->SetTitle("Energy Fraction;Energy Fraction ;Counts");
        enDepositedHistogram->GetXaxis()->SetTitleOffset(1.2);
        enDepositedHistogram->GetYaxis()->SetTitleOffset(1.2);
        enDepositedHistogram->Draw(i == 0 ? "hist" : "hist SAME"); //
        //legend->AddEntry(enDepositedHistogram, labelVector[i].c_str(), "l"); 
           
    }
    //legend->SetHeader("Gamma Energy [MeV]","C"); // Optional: legend title
    //legend->Draw();


    TCanvas *c5 = new TCanvas ("c5", "Gamma Interactions Rates", 800, 600);
    TGraph *gCompton = new TGraph();
    TGraph *gPhoto   = new TGraph();
    TGraph *gConv    = new TGraph();
    TGraph *gTotal    = new TGraph();

    for(size_t i = 0; i < gammaInteractionsRates.size(); ++i) 
    {
        const auto& rates = gammaInteractionsRates[i];
        double comptonRate = rates[0];
        double photoRate = rates[1];
        double convRate = rates[2];
        double energy = std::stod(labelVector[i]);
        gCompton->SetPoint(i, energy, comptonRate);
        gPhoto->SetPoint(i, energy, photoRate);
        gConv->SetPoint(i, energy, convRate);
        gTotal->SetPoint(i, energy, comptonRate + photoRate + convRate);
    }
    // Style
    gCompton->SetLineColor(kRed);
    gCompton->SetLineWidth(2);
    gCompton->SetTitle("Compton");

    gPhoto->SetLineColor(kBlue);
    gPhoto->SetLineWidth(2);
    gPhoto->SetTitle("Photoelectric");

    gConv->SetLineColor(kGreen+2);
    gConv->SetLineWidth(2);
    gConv->SetTitle("Pair Conversion");

    gTotal->SetLineColor(kBlack);
    gTotal->SetLineWidth(2);
    gTotal->SetTitle("Total Interactions");

    // Draw
    gCompton->SetTitle("Gamma Interaction Rates; Primary Energy [keV];Number of Entries");
    gCompton->Draw("AL");
    gPhoto->Draw("L SAME");
    gConv->Draw("L SAME");
    gTotal->Draw("L SAME");

    auto *legendInteractions = new TLegend(0.7, 0.7, 0.9, 0.9);
    legendInteractions->AddEntry(gCompton, "Compton", "l");
    legendInteractions->AddEntry(gPhoto, "Photoelectric", "l");
    legendInteractions->AddEntry(gConv, "Pair Conversion", "l");
    legendInteractions->AddEntry(gTotal, "Total Interactions", "l");
    legendInteractions->Draw();


    TCanvas *cperc = new TCanvas ("cperc", "Gamma 10 perc depth", 800, 600);
    for(size_t i = 0; i < gamma10percHistos.size(); ++i) 
    {
        TH1F *gamma10percHisto = gamma10percHistos[i];
        gamma10percHisto->SetLineColor(i + 1); // Set different color for each histogram
        gamma10percHisto->SetTitle("Depth of 90% Energy deposition;Depth [mm] ;Counts");
        gamma10percHisto->GetXaxis()->SetTitleOffset(1.2);
        gamma10percHisto->GetYaxis()->SetTitleOffset(1.2);
        gamma10percHisto->Draw(i == 0 ? "hist" : "hist SAME");
        legendperc->AddEntry(gamma10percHisto, labelVector[i].c_str(), "l");
    }
    legendperc->SetHeader("Primary Energy [keV]","C"); // Optional: legend title
    legendperc->Draw(); 


}