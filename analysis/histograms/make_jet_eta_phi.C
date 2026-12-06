// Jet-axis occupancy maps for finding suspicious calorimeter regions.
// The StPicoHFJetMaker layout is R0.x/<centrality>/JetTree.

#include "TCanvas.h"
#include "TDirectory.h"
#include "TDirectoryFile.h"
#include "TFile.h"
#include "TH2D.h"
#include "TKey.h"
#include "TMath.h"
#include "TROOT.h"
#include "TString.h"
#include "TStyle.h"
#include "TSystem.h"
#include "TTree.h"
#include <iostream>
#include <string>

namespace {
double areaMin(double radius) {
  if (radius < 0.25) return 0.07;
  if (radius < 0.35) return 0.20;
  return 0.40;
}

void drawMap(TH2D *hist, const TString &fileName,
             double ptMin, double ptMax, bool corrected) {
  TCanvas canvas("cJetEtaPhi", "cJetEtaPhi", 1000, 700);
  canvas.SetRightMargin(0.15);
  hist->SetTitle(corrected
    ? Form("%.0f < #it{p}_{T,jet}^{corr} < %.0f GeV/#it{c}", ptMin, ptMax)
    : Form("%.0f < #it{p}_{T,jet}^{reco} < %.0f GeV/#it{c} (no background subtraction)",
           ptMin, ptMax));
  hist->GetXaxis()->SetTitle("#eta_{jet}");
  hist->GetYaxis()->SetTitle("#phi_{jet} [rad]");
  hist->GetZaxis()->SetTitle("number of jets");
  hist->GetZaxis()->SetTitleOffset(1.25);
  hist->Draw("COLZ");
  canvas.SaveAs(fileName);
}
} // namespace

void make_jet_eta_phi(const char *infile = "../../trees/data_merged_HSCalib.root",
                      const char *outfile = "jet_eta_phi.root",
                      double ptMin = 25.0, double ptMax = 40.0,
                      int nEtaBins = 40, int nPhiBins = 72,
                      bool applyQualityCuts = true,
                      bool requireTriggerMatch = true) {
  gROOT->SetBatch(kTRUE);
  gStyle->SetOptStat(0);
  if (ptMax <= ptMin) {
    std::cerr << "ptMax must be greater than ptMin\n";
    return;
  }

  TFile *input = TFile::Open(infile, "READ");
  if (!input || input->IsZombie()) {
    std::cerr << "Cannot open " << infile << "\n";
    return;
  }
  TFile *output = TFile::Open(outfile, "RECREATE");
  if (!output || output->IsZombie()) {
    std::cerr << "Cannot create " << outfile << "\n";
    input->Close();
    return;
  }

  TString plotDir(outfile);
  if (plotDir.EndsWith(".root")) plotDir.Remove(plotDir.Length() - 5);
  plotDir += "_plots";
  gSystem->mkdir(plotDir, kTRUE);

  TIter nextR(input->GetListOfKeys());
  TKey *keyR = 0;
  while ((keyR = static_cast<TKey *>(nextR()))) {
    if (std::string(keyR->GetClassName()) != "TDirectoryFile") continue;
    TString rName = keyR->GetName();
    double radius = 0.0;
    if (sscanf(rName.Data(), "R%lf", &radius) != 1) continue;
    TDirectoryFile *rDir = static_cast<TDirectoryFile *>(keyR->ReadObj());
    if (!rDir) continue;

    const double etaMax = 1.0 - radius; // maker fiducial acceptance
    TH2D *all = new TH2D(Form("hJetEtaPhiPtCorr_%s_all", rName.Data()),
      Form("%s, all centralities", rName.Data()), nEtaBins, -etaMax, etaMax,
      nPhiBins, -TMath::Pi(), TMath::Pi());
    TH2D *allRaw = new TH2D(Form("hJetEtaPhiRecoPt_%s_all", rName.Data()),
      Form("%s, all centralities", rName.Data()), nEtaBins, -etaMax, etaMax,
      nPhiBins, -TMath::Pi(), TMath::Pi());
    output->cd();
    TDirectory *outR = output->mkdir(rName);
    if (!outR) outR = output->GetDirectory(rName);
    TString rPlotDir = plotDir + "/" + rName;
    gSystem->mkdir(rPlotDir, kTRUE);

    TIter nextC(rDir->GetListOfKeys());
    TKey *keyC = 0;
    while ((keyC = static_cast<TKey *>(nextC()))) {
      if (std::string(keyC->GetClassName()) != "TDirectoryFile") continue;
      TString cName = keyC->GetName();
      TDirectoryFile *cDir = static_cast<TDirectoryFile *>(keyC->ReadObj());
      TTree *tree = cDir ? static_cast<TTree *>(cDir->Get("JetTree")) : 0;
      if (!tree) continue;

      bool missing = !tree->GetBranch("reco_pt") ||
                     !tree->GetBranch("reco_pt_corr") ||
                     !tree->GetBranch("reco_eta") || !tree->GetBranch("reco_phi");
      if (applyQualityCuts && (!tree->GetBranch("reco_area") ||
          !tree->GetBranch("reco_neutral_fraction"))) missing = true;
      if (requireTriggerMatch && !tree->GetBranch("reco_trigger_match")) missing = true;
      if (missing) {
        std::cerr << "Skipping " << rName << "/" << cName
                  << ": required branches are missing\n";
        continue;
      }

      TH2D *hist = new TH2D(Form("hJetEtaPhiPtCorr_%s_%s", rName.Data(), cName.Data()),
        Form("%s, %s", rName.Data(), cName.Data()), nEtaBins, -etaMax, etaMax,
        nPhiBins, -TMath::Pi(), TMath::Pi());
      TH2D *histRaw = new TH2D(Form("hJetEtaPhiRecoPt_%s_%s", rName.Data(), cName.Data()),
        Form("%s, %s", rName.Data(), cName.Data()), nEtaBins, -etaMax, etaMax,
        nPhiBins, -TMath::Pi(), TMath::Pi());
      TString commonSelection;
      if (applyQualityCuts)
        commonSelection = Form(" && reco_area>=%g && reco_neutral_fraction<=0.95",
                               areaMin(radius));
      if (requireTriggerMatch) commonSelection += " && reco_trigger_match==1";
      TString corrSelection = Form("reco_pt_corr>%g && reco_pt_corr<%g", ptMin, ptMax);
      TString rawSelection = Form("reco_pt>%g && reco_pt<%g", ptMin, ptMax);
      corrSelection += commonSelection;
      rawSelection += commonSelection;

      // atan2 maps either [0,2pi) or [-pi,pi) input consistently to [-pi,pi).
      tree->Draw(Form("atan2(sin(reco_phi),cos(reco_phi)):reco_eta>>%s",
                      hist->GetName()), corrSelection, "goff");
      tree->Draw(Form("atan2(sin(reco_phi),cos(reco_phi)):reco_eta>>%s",
                      histRaw->GetName()), rawSelection, "goff");
      all->Add(hist); // unweighted: the bin content is the number of jets
      allRaw->Add(histRaw);
      outR->cd();
      TDirectory *outC = outR->mkdir(cName);
      if (!outC) outC = outR->GetDirectory(cName);
      outC->cd();
      hist->Write();
      histRaw->Write();
      drawMap(hist, rPlotDir + "/jet_eta_phi_pt_corr_" + cName + ".pdf",
              ptMin, ptMax, true);
      drawMap(histRaw, rPlotDir + "/jet_eta_phi_reco_pt_" + cName + ".pdf",
              ptMin, ptMax, false);
      std::cout << rName << "/" << cName << ": "
                << static_cast<Long64_t>(hist->GetEntries()) << " corrected-pT jets, "
                << static_cast<Long64_t>(histRaw->GetEntries()) << " raw reco-pT jets\n";
      delete hist;
      delete histRaw;
    }
    outR->cd();
    all->Write();
    allRaw->Write();
    drawMap(all, rPlotDir + "/jet_eta_phi_pt_corr_all.pdf", ptMin, ptMax, true);
    drawMap(allRaw, rPlotDir + "/jet_eta_phi_reco_pt_all.pdf", ptMin, ptMax, false);
    delete all;
    delete allRaw;
  }
  output->Close();
  input->Close();
  std::cout << "Wrote " << outfile << " and " << plotDir << "/\n";
}
