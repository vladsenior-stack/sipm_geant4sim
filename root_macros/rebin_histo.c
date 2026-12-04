void rebin_histo()
{
    int factorX = 5;
    int factorY = 5;
    TFile *file = new TFile("/home/vlad/Documents/Simu/Geant4/KRANOS/build/output0.root");
    TH2F* h2 = (TH2F*) file->Get("RealisticDetectedScintillators");
    TH2F* rebinned_h2 = (TH2F*) h2->Clone("rebinned_h2");
    rebinned_h2->RebinX(factorX);
    rebinned_h2->RebinY(factorY);
    rebinned_h2->Draw("COLZ");
}