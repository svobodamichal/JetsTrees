#include <TFile.h>
#include <TDirectory.h>
#include <TKey.h>
#include <TH1.h>
#include <TCanvas.h>
#include <TPad.h>
#include <TLegend.h>
#include <TLatex.h>
#include <TLine.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TString.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <iostream>

// ROOT 5 / CINT compatible (C++03).
void subtractionFatal(const char* message) {
  std::cerr << "Calibration subtraction failed: " << message << std::endl;
  gSystem->Exit(1);
}

// Input spectra are raw event counts produced with useCentralityWeights=false
// in make_hists_data.C. No weight or bin-width scaling is applied here.
// The lower panel is the bin-by-bin difference Hanseul - STAR original.
void draw_calibration_subtraction(const char* hsFile="hists_data_HSCalib.root",
                                  const char* originalFile="hists_data_OrigCalib.root",
                                  const char* outDir="calibration_subtraction",
                                  int rebin=1, double xmin=-20., double xmax=60.) {
  if (rebin<1 || xmin>=xmax) subtractionFatal("Invalid rebin factor or x range");
  TH1::AddDirectory(kFALSE);
  gStyle->SetOptStat(0);

  TFile* fhs=TFile::Open(hsFile,"READ");
  TFile* forig=TFile::Open(originalFile,"READ");
  if (!fhs || fhs->IsZombie() || !forig || forig->IsZombie())
    subtractionFatal("Cannot open one of the input ROOT files");
  if (gSystem->mkdir(outDir,kTRUE)!=0 && gSystem->AccessPathName(outDir))
    subtractionFatal("Cannot create output directory");
  TString output=TString(outDir)+"/calibration_subtraction.root";
  if (output==hsFile || output==originalFile) subtractionFatal("Output matches input");
  TFile* fout=TFile::Open(output.Data(),"RECREATE");
  if (!fout || fout->IsZombie()) subtractionFatal("Cannot create output ROOT file");

  const int leads[]={0,5,7,9};
  int made=0;
  TIter ir(fhs->GetListOfKeys()); TKey* kr=0;
  while ((kr=(TKey*)ir())) {
    TString rn=kr->GetName(); double radius=0.;
    TDirectory* dr=fhs->GetDirectory(rn);
    if (!dr || std::sscanf(rn.Data(),"R%lf",&radius)!=1) continue;
    TDirectory* outR=fout->mkdir(rn);
    TIter ic(dr->GetListOfKeys()); TKey* kc=0;
    while ((kc=(TKey*)ic())) {
      TString cn=kc->GetName(); TDirectory* dc=dr->GetDirectory(cn);
      if (!dc) continue;
      TDirectory* outC=outR->mkdir(cn);
      TString plotDir=TString(outDir)+"/"+rn+"/"+cn;
      if (gSystem->mkdir(plotDir,kTRUE)!=0 && gSystem->AccessPathName(plotDir))
        subtractionFatal("Cannot create plot subdirectory");

      for (int j=0;j<4;++j) {
        TString hn=Form("hSpec_recoPtCorr_ptlead%d_%s_%s",leads[j],rn.Data(),cn.Data());
        TH1* ah=dynamic_cast<TH1*>(dc->Get(hn));
        TH1* ao=dynamic_cast<TH1*>(forig->Get(rn+"/"+cn+"/"+hn));
        if (!ah || !ao) subtractionFatal(Form("Missing histogram: %s/%s/%s",rn.Data(),cn.Data(),hn.Data()));
        if (ah->GetDimension()!=1 || ao->GetDimension()!=1 || ah->GetNbinsX()!=ao->GetNbinsX())
          subtractionFatal("Histogram dimensions/binning differ");
        for (int b=1;b<=ah->GetNbinsX()+1;++b)
          if (std::fabs(ah->GetXaxis()->GetBinLowEdge(b)-ao->GetXaxis()->GetBinLowEdge(b))>1e-9)
            subtractionFatal("Histogram bin edges differ");
        if (ah->GetNbinsX()%rebin) subtractionFatal("Rebin must divide the number of bins");

        TH1* h=(TH1*)ah->Clone(Form("Hanseul_ptlead%d",leads[j]));
        TH1* o=(TH1*)ao->Clone(Form("STAR_original_ptlead%d",leads[j]));
        if (rebin>1) { h->Rebin(rebin); o->Rebin(rebin); }
        TH1* sub=(TH1*)h->Clone(Form("Hanseul_minus_STAR_original_ptlead%d",leads[j]));
        sub->Add(o,-1.); // TH1 propagates the independent statistical errors.

        const double highPtMin=std::max(25.,xmin);
        double lo=1e300, hi=0., maxAbs=0.;
        double highLo=1e300, highHi=0., highMaxAbs=0.;
        for (int b=1;b<=h->GetNbinsX();++b) {
          const double x=h->GetBinCenter(b);
          if (x<xmin || x>xmax) continue;
          if (h->GetBinContent(b)>0.) { lo=std::min(lo,h->GetBinContent(b)); hi=std::max(hi,h->GetBinContent(b)); }
          if (o->GetBinContent(b)>0.) { lo=std::min(lo,o->GetBinContent(b)); hi=std::max(hi,o->GetBinContent(b)); }
          maxAbs=std::max(maxAbs,std::fabs(sub->GetBinContent(b))+sub->GetBinError(b));
          if (x>=highPtMin) {
            if (h->GetBinContent(b)>0.) { highLo=std::min(highLo,h->GetBinContent(b)); highHi=std::max(highHi,h->GetBinContent(b)); }
            if (o->GetBinContent(b)>0.) { highLo=std::min(highLo,o->GetBinContent(b)); highHi=std::max(highHi,o->GetBinContent(b)); }
            highMaxAbs=std::max(highMaxAbs,std::fabs(sub->GetBinContent(b))+sub->GetBinError(b));
          }
        }
        if (hi<=0.) subtractionFatal("No positive spectrum bins in requested range");
        if (maxAbs<=0.) maxAbs=1.;

        TCanvas* c=new TCanvas(Form("calibration_subtraction_ptlead%d",leads[j]),"Calibration subtraction",850,800);
        TPad* top=new TPad("top","",0,.30,1,1);
        TPad* bottom=new TPad("bottom","",0,0,1,.30);
        top->SetLeftMargin(.17); top->SetRightMargin(.04); top->SetBottomMargin(.025); top->SetTopMargin(.05);
        bottom->SetLeftMargin(.17); bottom->SetRightMargin(.04); bottom->SetTopMargin(.025); bottom->SetBottomMargin(.31);
        top->Draw(); bottom->Draw();

        top->cd(); top->SetLogy(); top->SetTicks(1,1);
        h->SetTitle(""); h->SetLineColor(kBlue+1); h->SetMarkerColor(kBlue+1); h->SetMarkerStyle(20); h->SetMarkerSize(.65);
        o->SetLineColor(kRed+1); o->SetMarkerColor(kRed+1); o->SetMarkerStyle(24); o->SetMarkerSize(.65);
        h->GetXaxis()->SetRangeUser(xmin,xmax); h->GetXaxis()->SetLabelSize(0); h->GetXaxis()->SetTitle("");
        h->GetYaxis()->SetTitle("Raw jet counts");
        h->GetYaxis()->SetTitleSize(.045); h->GetYaxis()->SetTitleOffset(1.6); h->GetYaxis()->SetLabelSize(.043);
        h->SetMinimum(lo*.3); h->SetMaximum(hi*20.); h->Draw("E1"); o->Draw("E1 SAME");
        TLegend* leg=new TLegend(.56,.77,.94,.92); leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextSize(.034);
        leg->AddEntry(h,"Hanseul calibration","lep"); leg->AddEntry(o,"STAR original calibration","lep"); leg->Draw();
        TString cent=cn; cent.ReplaceAll("CENT_",""); cent.ReplaceAll("MID_",""); cent.ReplaceAll("PERI_",""); cent.ReplaceAll("_","-");
        TLatex tx; tx.SetNDC(); tx.SetTextFont(42); tx.SetTextSize(.035);
        tx.DrawLatex(.21,.91,Form("Au+Au %s%%, #sqrt{s_{NN}} = 200 GeV",cent.Data()));
        tx.DrawLatex(.21,.85,Form("anti-#it{k}_{T}, R = %.1f",radius));
        tx.DrawLatex(.21,.79,Form("#it{p}_{T,min}^{lead} = %d GeV/#it{c}",leads[j]));

        bottom->cd(); bottom->SetTicks(1,1);
        sub->SetTitle(""); sub->SetLineColor(kBlack); sub->SetMarkerColor(kBlack); sub->SetMarkerStyle(20); sub->SetMarkerSize(.65);
        sub->GetXaxis()->SetRangeUser(xmin,xmax); sub->GetXaxis()->SetTitle("#it{p}_{T,jet}^{reco,corr} [GeV/#it{c}]");
        sub->GetXaxis()->SetTitleSize(.11); sub->GetXaxis()->SetLabelSize(.10); sub->GetXaxis()->SetTitleOffset(1.05);
        sub->GetYaxis()->SetTitle("Hanseul - STAR original"); sub->GetYaxis()->SetTitleSize(.09);
        sub->GetYaxis()->SetTitleOffset(.83); sub->GetYaxis()->SetLabelSize(.085); sub->GetYaxis()->SetNdivisions(505);
        sub->SetMinimum(-1.2*maxAbs); sub->SetMaximum(1.2*maxAbs); sub->Draw("E1");
        TLine* zero=new TLine(xmin,0.,xmax,0.); zero->SetLineStyle(2); zero->Draw();

        TString base=plotDir+Form("/calibration_subtraction_%s_%s_ptlead%d",rn.Data(),cn.Data(),leads[j]);
        c->SaveAs(base+".pdf"); c->SaveAs(base+".png");
        outC->cd(); h->Write(); o->Write(); sub->Write();
        c->Write(Form("full_range_ptlead%d",leads[j]));

        // Also save a high-pT view.  It retains the absolute subtraction;
        // the full-range plot above remains available for features near 15 GeV/c.
        if (highPtMin<xmax && highHi>0.) {
          if (highMaxAbs<=0.) highMaxAbs=1.;
          h->GetXaxis()->SetRangeUser(highPtMin,xmax);
          h->SetMinimum(highLo*.3); h->SetMaximum(highHi*20.);
          sub->GetXaxis()->SetRangeUser(highPtMin,xmax);
          sub->SetMinimum(-1.2*highMaxAbs); sub->SetMaximum(1.2*highMaxAbs);
          zero->SetX1(highPtMin); zero->SetX2(xmax);
          top->cd(); tx.DrawLatex(.70,.70,"high-#it{p}_{T} zoom");
          c->Modified(); c->Update();
          TString highBase=base+"_highpt_25_60";
          c->SaveAs(highBase+".pdf"); c->SaveAs(highBase+".png");
          outC->cd(); c->Write(Form("high_pt_25_60_ptlead%d",leads[j]));
        }
        ++made;
        h->SetBit(TObject::kCanDelete); o->SetBit(TObject::kCanDelete); sub->SetBit(TObject::kCanDelete);
        leg->SetBit(TObject::kCanDelete); zero->SetBit(TObject::kCanDelete); delete c;
      }
    }
  }
  if (!made) subtractionFatal("No matching radius/centrality directories found");
  fout->Close(); fhs->Close(); forig->Close(); delete fout; delete fhs; delete forig;
  std::cout << "Created " << made << " full-range/high-pT plot pairs in " << outDir << std::endl;
}
