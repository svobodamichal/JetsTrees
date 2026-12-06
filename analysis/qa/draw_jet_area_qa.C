#include <TCanvas.h>
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TLegend.h>
#include <TLine.h>
#include <TMath.h>
#include <TString.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TTree.h>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <vector>

namespace {
double retained(const std::vector<double>& sorted, double cut)
{
  if (sorted.empty() || !TMath::Finite(cut))
    return TMath::QuietNaN();
  return double(sorted.end() - std::lower_bound(sorted.begin(), sorted.end(), cut))
         / sorted.size();
}

void normalize(TH1D& hist)
{
  if (hist.GetEntries() > 0) hist.Scale(1.0 / hist.GetEntries());
}
}

void draw_jet_area_qa(const char* dataPath, const char* embeddingPath,
                      const char* outputDir = "jet_area_qa",
                      const char* cent = "CENT_0_10",
                      double targetRetention = 0.99)
{
  TFile data(dataPath, "READ"), embedding(embeddingPath, "READ");
  if (data.IsZombie() || embedding.IsZombie() ||
      !(targetRetention > 0 && targetRetention <= 1)) {
    std::cerr << "Need readable data and embedding files and a retention in (0,1].\n";
    gSystem->Exit(1);
    return;
  }
  gSystem->mkdir(outputDir, true);
  std::ofstream summary(Form("%s/area_cuts_%s.csv", outputDir, cent));
  if (!summary) {
    std::cerr << "Cannot write area-cut summary in " << outputDir << "\n";
    gSystem->Exit(1);
    return;
  }
  summary.precision(10);
  summary << "radius,centrality,target_retention,n_data,n_matched_8_12,n_matched_18_22,"
             "current_cut,current_data_retention,current_retention_8_12,current_retention_18_22,"
             "candidate_cut,candidate_data_retention,candidate_retention_8_12,candidate_retention_18_22\n";

  gStyle->SetOptStat(0);
  const double currentCuts[] = {0.07, 0.20, 0.40, 0.40, 0.40};
  int plotted = 0;
  for (int ir = 0; ir < 5; ++ir) {
    const double radius = (ir + 2) / 10.0;
    const TString path = Form("R%.1f/%s/JetTree", radius, cent);
    TTree* inclusive = dynamic_cast<TTree*>(data.Get(path));
    TTree* matched = dynamic_cast<TTree*>(embedding.Get(path));
    if (!inclusive || !matched) {
      std::cout << "Skipping " << path << " (missing data or embedding tree)\n";
      continue;
    }
    if (!inclusive->GetBranch("reco_area") || !inclusive->GetBranch("reco_pt_corr") ||
        !matched->GetBranch("reco_area") || !matched->GetBranch("reco_pt") ||
        !matched->GetBranch("mc_pt")) {
      std::cerr << "Skipping " << path << " (missing required branches)\n";
      continue;
    }

    const double maxArea = 2.5 * std::acos(-1.0) * radius * radius;
    TH2D map("area_pt", Form("Au+Au, %s, anti-k_{T} R=%.1f;Jet area;"
                             "Corrected reco jet p_{T} (GeV/c)", cent, radius),
             100, 0, maxArea, 140, -50, 90);
    TH1D all("area_data", ";Jet area;Fraction of jets per bin", 100, 0, maxArea);
    TH1D low("area_low", "", 100, 0, maxArea);
    TH1D high("area_high", "", 100, 0, maxArea);
    map.SetDirectory(0);
    all.SetDirectory(0);
    low.SetDirectory(0);
    high.SetDirectory(0);

    Float_t area = 0, ptCorr = 0, recoPt = 0, mcPt = 0;
    std::vector<double> lowAreas, highAreas;
    matched->SetBranchStatus("*", 0);
    matched->SetBranchStatus("reco_area", 1);
    matched->SetBranchStatus("reco_pt", 1);
    matched->SetBranchStatus("mc_pt", 1);
    matched->SetBranchAddress("reco_area", &area);
    matched->SetBranchAddress("reco_pt", &recoPt);
    matched->SetBranchAddress("mc_pt", &mcPt);
    for (Long64_t i = 0; i < matched->GetEntries(); ++i) {
      if (matched->GetEntry(i) <= 0 || !TMath::Finite(area) || area < 0 ||
          !TMath::Finite(recoPt) || recoPt <= 0 || !TMath::Finite(mcPt)) continue;
      if (mcPt >= 8 && mcPt < 12) {
        low.Fill(area);
        lowAreas.push_back(area);
      } else if (mcPt >= 18 && mcPt < 22) {
        high.Fill(area);
        highAreas.push_back(area);
      }
    }
    matched->ResetBranchAddresses();
    std::sort(lowAreas.begin(), lowAreas.end());
    std::sort(highAreas.begin(), highAreas.end());
    const double current = currentCuts[ir];
    double candidate = TMath::QuietNaN();
    if (!lowAreas.empty() && !highAreas.empty()) {
      const size_t lowIndex = lowAreas.size() - size_t(std::ceil(targetRetention * lowAreas.size()));
      const size_t highIndex = highAreas.size() - size_t(std::ceil(targetRetention * highAreas.size()));
      candidate = std::min(lowAreas[lowIndex], highAreas[highIndex]);
    }
    Long64_t nData = 0, nCurrent = 0, nCandidate = 0;
    inclusive->SetBranchStatus("*", 0);
    inclusive->SetBranchStatus("reco_area", 1);
    inclusive->SetBranchStatus("reco_pt_corr", 1);
    inclusive->SetBranchAddress("reco_area", &area);
    inclusive->SetBranchAddress("reco_pt_corr", &ptCorr);
    for (Long64_t i = 0; i < inclusive->GetEntries(); ++i) {
      if (inclusive->GetEntry(i) <= 0 || !TMath::Finite(area) || area < 0 ||
          !TMath::Finite(ptCorr)) continue;
      map.Fill(area, ptCorr);
      all.Fill(area);
      ++nData;
      if (area >= current) ++nCurrent;
      if (area >= candidate) ++nCandidate;
    }
    inclusive->ResetBranchAddresses();
    double dataCurrent = TMath::QuietNaN();
    double dataCandidate = TMath::QuietNaN();
    if (nData > 0) {
      dataCurrent = double(nCurrent) / nData;
      if (TMath::Finite(candidate)) dataCandidate = double(nCandidate) / nData;
    }

    summary << radius << ',' << cent << ',' << targetRetention << ','
            << nData << ',' << lowAreas.size() << ',' << highAreas.size() << ','
            << current << ',' << dataCurrent << ','
            << retained(lowAreas, current) << ',' << retained(highAreas, current) << ','
            << candidate << ',' << dataCandidate << ','
            << retained(lowAreas, candidate) << ',' << retained(highAreas, candidate) << '\n';

    normalize(all);
    normalize(low);
    normalize(high);
    const double ymax = std::max(0.01, 1.40 * std::max(all.GetMaximum(),
                                    std::max(low.GetMaximum(), high.GetMaximum())));
    all.SetMaximum(ymax);
    all.SetLineColor(kBlue+1);
    low.SetLineColor(kRed+1);
    high.SetLineColor(kMagenta+1);
    high.SetLineStyle(3);
    TCanvas* canvas = new TCanvas("jet_area_qa", "", 1200, 520);
    canvas->Divide(2, 1);
    canvas->cd(1)->SetRightMargin(0.16);
    canvas->cd(1)->SetLogz();
    map.Draw("COLZ");
    TLine currentMap(current, -50, current, 90);
    TLine candidateMap(candidate, -50, candidate, 90);
    currentMap.SetLineStyle(2);
    currentMap.SetLineWidth(2);
    candidateMap.SetLineColor(kGreen+2);
    candidateMap.SetLineWidth(2);
    currentMap.Draw();
    if (TMath::Finite(candidate)) candidateMap.Draw();
    canvas->cd(2);
    all.Draw("HIST");
    low.Draw("HIST SAME");
    high.Draw("HIST SAME");
    TLine currentLine(current, 0, current, ymax);
    TLine candidateLine(candidate, 0, candidate, ymax);
    currentLine.SetLineStyle(2);
    currentLine.SetLineWidth(2);
    candidateLine.SetLineColor(kGreen+2);
    candidateLine.SetLineWidth(2);
    currentLine.Draw();
    if (TMath::Finite(candidate)) candidateLine.Draw();
    TLegend legend(0.48, 0.65, 0.89, 0.89);
    legend.SetBorderSize(0);
    legend.AddEntry(&all, "Inclusive data", "l");
    legend.AddEntry(&low, "Matched, 8 #leq p_{T}^{truth} < 12 GeV/c", "l");
    legend.AddEntry(&high, "Matched, 18 #leq p_{T}^{truth} < 22 GeV/c", "l");
    legend.AddEntry(&currentLine, Form("%s %.2f", ir < 3 ? "Current cut" : "Fallback cut", current), "l");
    if (TMath::Finite(candidate))
      legend.AddEntry(&candidateLine, Form("%.1f%% retention candidate", 100 * targetRetention), "l");
    legend.Draw();
    canvas->SaveAs(Form("%s/jet_area_R%.1f_%s.pdf", outputDir, radius, cent));
    delete canvas;
    ++plotted;
  }
  if (!plotted) {
    std::cerr << "No usable data and embedding radius pairs for " << cent << "\n";
    gSystem->Exit(1);
  }
}
