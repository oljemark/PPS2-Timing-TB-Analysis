#include "TH1F.h"
#include "TF1.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TFile.h"
#include "TGraphErrors.h"
#include <cmath>

int preTWresolution()
 {
  auto rd=TFile::Open("run023-lgad03-3GeV-40pct-YESveto-simTrigger0mV-v3.root","READ");
  const bool triple=false;
  if (!rd->IsOpen())
   return 1;
  auto mean=new TH1F("PMTtimeOffsetMean","Mean PMT time delay vs LGAD channel (Run 23, baseline >6sig veto);Channel (number);Fitted mean (ps)",(triple ? 30 : 10),-0.5,(triple ? 29.5 : 9.5));
  auto sig=new TH1F("PMTtimeOffsetResolution","PMT time delay vs LGAD channel (Run 23, baseline >6sig veto), fitted resolution;Channel (number);Fitted sigma (ps)",(triple ? 30 : 10),-0.5,(triple ? 29.5 : 9.5));
  Float_t entrie[triple ? 30 : 10]={0};
  Float_t entrieE[triple ? 30 : 10]={0};
  Float_t sigV[triple ? 30 : 10]={0};
  Float_t sigE[triple ? 30 : 10]={0};
  TCanvas c1;
  gStyle->SetOptFit(1111);
  for (uint8_t ch=1; ch < (triple ? 30 : 10); ch++)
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
    const auto pVal=resp->Prob();
    std::string good="good";
    if (pVal < 0.05)
     good="bad";
    std::string plname="plots/auto-run23-noiseVetoYES-v3b-PMT-delay-gausFit"+good+"-ch"+std::to_string(ch)+".png";
    c1.Print(plname.c_str());
    c1.Clear();
    auto up=resp->Parameter(1)+2.*resp->Parameter(2);
    auto dwn=resp->Parameter(1)-2.*resp->Parameter(2);
    auto narrow=rms->Fit("gaus","S","",dwn,up);
    plname="plots/auto-run23-noiseVetoYES-v3b-PMT-delay-gausFitNarrow1sig-ch"+std::to_string(ch)+".png";
    c1.Print(plname.c_str());
   }
  c1.Clear();
  gStyle->SetOptStat(0);
  mean->Draw();
  c1.Print("plots/auto-run23-pmtDelay-meanFit-vs-ch-noiseVetoYES-v3b.png");

  c1.Clear();
  sig->Draw();
  c1.Print("plots/auto-run23-pmtDelay-resolution-sigmaFit-vs-ch-noiseVetoYES-v3b.png");

  c1.Clear();
  auto gr=new TGraphErrors(triple ? 30 : 10,entrie,sigV,entrieE,sigE);
  gr->SetTitle("Channel resolution vs statistics;Entries (PMT coincidences);Sigma (ps)");
  gr->SetMarkerStyle(20);
  gr->SetMarkerSize(1.0);
  gr->SetLineWidth(2);
  gr->Draw("APE");
  c1.Print("plots/auto-run23-pmtDelay-resolution-sigmaFit-vs-statistics-noiseVetoYES-v3b.png");

  return 0;
 }
