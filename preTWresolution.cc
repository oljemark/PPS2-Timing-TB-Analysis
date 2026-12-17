#include "TH1F.h"
#include "TF1.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TFile.h"
#include "TGraphErrors.h"
#include <cmath>

int preTWresolution()
 {
  auto rd=TFile::Open("run061-lgad04-flipped-3GeV-40pct-yesveto-simTrigger0mV-v2.root","READ");
  const bool triple=false;
  if (!rd->IsOpen())
   return 1;
  auto mean=new TH1F("PMTtimeOffsetMean","Mean PMT time delay vs LGAD channel (Run 61, baseline no veto);Channel (number);Fitted mean (ps)",(triple ? 30 : 10),-0.5,(triple ? 29.5 : 9.5));
  auto sig=new TH1F("PMTtimeOffsetResolution","PMT time delay vs LGAD channel (Run 61, baseline no veto), fitted resolution;Channel (number);Fitted sigma (ps)",(triple ? 30 : 10),-0.5,(triple ? 29.5 : 9.5));
  Float_t entrie[triple ? 30 : 10]={0};
  Float_t entrieE[triple ? 30 : 10]={0};
  Float_t sigV[triple ? 30 : 10]={0};
  Float_t sigE[triple ? 30 : 10]={0};
  TCanvas c1;
  gStyle->SetOptFit(1111);
  for (uint8_t ch=0; ch < (triple ? 30 : 10); ch++)
   {
    std::string hname="timeDiffPMT_ch32_"+std::to_string(ch)+";1";
    c1.Clear();
    auto rms=rd->Get<TH1F>(hname.c_str());
    auto resp=rms->Fit("gaus","S");
    entrie[ch]=rms->GetEntries();
    entrieE[ch]=sqrt(1.+rms->GetEntries());
    const auto pVal=resp->Prob();
    std::string good="good";
    if (pVal < 0.05)
     good="bad";
    std::string plname="plots/auto-run61-noiseVetoYes-v7c.-PMT-delay-gausFit"+good+"-ch"+std::to_string(ch)+".png";
    c1.Print(plname.c_str());
    c1.Clear();
    auto up=resp->Parameter(1)+2.*resp->Parameter(2);
    auto dwn=resp->Parameter(1)-2.*resp->Parameter(2);
    auto narrow=rms->Fit("gaus","S","",dwn,up);
    sigV[ch]=narrow->Parameter(2);
    sigE[ch]=narrow->ParError(2);
    mean->SetBinContent(ch+1,narrow->Parameter(1));
    mean->SetBinError(ch+1,narrow->ParError(1));
    sig->SetBinContent(ch+1,narrow->Parameter(2));
    sig->SetBinError(ch+1,narrow->ParError(2));
    plname="plots/auto-run61-noiseVetoYes-v7c.-PMT-delay-gausFitNarrow1sig-ch"+std::to_string(ch)+".png";
    c1.Print(plname.c_str());
    c1.Clear();
    auto twog=new TF1("twog","gaus(0)+gaus(3)",0.,1400.);
    const auto amp=narrow->Parameter(0);
    const auto mea=narrow->Parameter(1);
    const auto sigg=narrow->Parameter(2);
    twog->SetParLimits(0, 0.5*amp,2.*amp);
    twog->SetParLimits(3, 0.03*amp,0.5*amp);
    twog->SetParLimits(1, mea-40.,mea+40.);
    twog->SetParLimits(4, mea+20.,(ch == 8 ? 850. : 1400.));
    twog->SetParLimits(2, 0.3*sigg, 1.1*sigg);
    twog->SetParLimits(5, (ch == 4 ? 0.5*sigg : 0.3*sigg), 1.1*sigg);
    auto both=rms->Fit("twog","S","",0.,1400.);
    plname="plots/auto-run61-noiseVetoYes-v7c.-PMT-delay-2gausFit-ch"+std::to_string(ch)+".png";
    c1.Print(plname.c_str());
   }
  c1.Clear();
  gStyle->SetOptStat(0);
  mean->Draw();
  c1.Print("plots/auto-run61-pmtDelay-meanFit-narrow-vs-ch-noiseVetoYes-v7c.png");

  c1.Clear();
  sig->Draw();
  c1.Print("plots/auto-run61-pmtDelay-resolution-sigmaFit-narrow-vs-ch-noiseVetoYes-v7c.png");

  c1.Clear();
  auto gr=new TGraphErrors(triple ? 30 : 10,entrie,sigV,entrieE,sigE);
  gr->SetTitle("Channel resolution vs statistics;Entries (PMT coincidences);Sigma (ps)");
  gr->SetMarkerStyle(20);
  gr->SetMarkerSize(1.0);
  gr->SetLineWidth(2);
  gr->Draw("APE");
  c1.Print("plots/auto-run61-pmtDelay-resolution-sigmaFit-narrow-vs-statistics-noiseVetoYes-v7c.png");

  return 0;
 }
