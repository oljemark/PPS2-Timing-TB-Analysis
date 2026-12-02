#include "TH1F.h"
#include "TF1.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TFile.h"
#include "TGraphErrors.h"
#include <cmath>

int preTWresolution()
 {
  auto rd=TFile::Open("triple-run069-lgad04-07-08-4GeV-40pct-NOveto-simTrigger0mV-v6.root","READ");
  if (!rd->IsOpen())
   return 1;
  auto mean=new TH1F("PMTtimeOffsetMean","Mean PMT time delay vs LGAD channel (Run 69, no baseline >6sig veto);Channel (number);Fitted mean (ps)",30,-0.5,29.5);
  auto sig=new TH1F("PMTtimeOffsetResolution","PMT time delay vs LGAD channel (Run 69, no baseline >6sig veto), fitted resolution;Channel (number);Fitted sigma (ps)",30,-0.5,29.5);
  Float_t entrie[30]={0};
  Float_t entrieE[30]={0};
  Float_t sigV[30]={0};
  Float_t sigE[30]={0};
  TCanvas c1;
  gStyle->SetOptFit(1);
  for (uint8_t ch=0; ch < 30; ch++)
   {
    std::string hname="timeDiffPMT_ch32_"+std::to_string(ch)+";1";
    c1.Clear();
    auto rms=rd->Get<TH1F>(hname.c_str());
    auto resp=rms->Fit("gaus","S");
    mean->SetBinContent(ch+1,resp->Parameter(1));
    mean->SetBinError(ch+1,resp->ParError(1));
    sig->SetBinContent(ch+1,resp->Parameter(2));
    sig->SetBinError(ch+1,resp->ParError(2));
    entrie[ch]=rms->GetEntries();
    entrieE[ch]=sqrt(1.+rms->GetEntries());
    sigV[ch]=resp->Parameter(2);
    sigE[ch]=resp->ParError(2);
    std::string plname="plots/auto-run69-noiseVetoNO-v6--PMT-delay-gausFit-ch"+std::to_string(ch)+".png";
    c1.Print(plname.c_str());
   }
  c1.Clear();
  gStyle->SetOptStat(0);
  mean->Draw();
  c1.Print("plots/auto-run69-pmtDelay-meanFit-vs-ch-noiseVetoNO-v6-.png");

  c1.Clear();
  sig->Draw();
  c1.Print("plots/auto-run69-pmtDelay-resolution-sigmaFit-vs-ch-noiseVetoNO-v6-.png");

  c1.Clear();
  auto gr=new TGraphErrors(30,entrie,sigV,entrieE,sigE);
  gr->SetTitle("Channel resolution vs statistics;Entries (PMT coincidences);Sigma (ps)");
  gr->SetMarkerStyle(20);
  gr->SetMarkerSize(1.0);
  gr->SetLineWidth(2);
  gr->Draw("APE");
  c1.Print("plots/auto-run69-pmtDelay-resolution-sigmaFit-vs-statistics-noiseVetoNO-v6-.png");

  return 0;
 }
