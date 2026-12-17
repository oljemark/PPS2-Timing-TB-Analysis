#include "TH1F.h"
#include "TF1.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TFile.h"
#include "TGraphErrors.h"
#include <cmath>

int preTWresolution()
 {
  auto rd=TFile::Open("run062-lgad04-unflipped-3GeV-40pct-yesveto-simTrigger0mV-v2.root","READ");
  const bool triple=false;
  if (!rd->IsOpen())
   return 1;
  auto mean=new TH1F("PMTtimeOffsetMean","Mean PMT time delay vs LGAD channel (Run 62, baseline veto);Channel (number);Fitted mean (ps)",(triple ? 30 : 10),-0.5,(triple ? 29.5 : 9.5));
  auto sig=new TH1F("PMTtimeOffsetResolution","PMT time delay vs LGAD channel (Run 62, baseline veto), fitted resolution;Channel (number);Fitted sigma (ps)",(triple ? 30 : 10),-0.5,(triple ? 29.5 : 9.5));
  auto delay=new TH1F("ExtraDelay12","Mean PMT time delay difference between 2-Gaussian fit components for LGAD channel (Run 62, baseline veto);Channel (number);Right minus central component means (ps)",(triple ? 30 : 10),-0.5,(triple ? 29.5 : 9.5));
  auto frac=new TH1F("Frac12","Fitted amplitude ratio for 2-Gaussian fit for LGAD channel (Run 62, baseline veto);Channel (number);Right as fraction of central one (%)",(triple ? 30 : 10),-0.5,(triple ? 29.5 : 9.5));
  auto sig1=new TH1F("PMTtimeOffsetResolution1","PMT time delay vs LGAD channel (Run 62, baseline veto), fitted resolution 1 (main);Channel (number);Fitted sigma 1 (ps)",(triple ? 30 : 10),-0.5,(triple ? 29.5 : 9.5));
  auto sig2=new TH1F("PMTtimeOffsetResolution2","PMT time delay vs LGAD channel (Run 62, baseline veto), fitted resolution 2 (right);Channel (number);Fitted sigma 2 (ps)",(triple ? 30 : 10),-0.5,(triple ? 29.5 : 9.5));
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
    std::string plname="plots/auto-run62-noiseVetoYes-v8b-PMT-delay-gausFit"+good+"-ch"+std::to_string(ch)+".png";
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
    plname="plots/auto-run62-noiseVetoYes-v8b-PMT-delay-gausFitNarrow1sig-ch"+std::to_string(ch)+".png";
    c1.Print(plname.c_str());
    c1.Clear();
    auto twog=new TF1("twog","gaus(0)+gaus(3)",0.,1400.);
    const auto amp=narrow->Parameter(0);
    const auto mea=narrow->Parameter(1);
    const auto sigg=narrow->Parameter(2);
    twog->SetParLimits(0, 0.5*amp,2.*amp);
    twog->SetParLimits(3, 0.03*amp,0.5*amp);
    twog->SetParLimits(1, mea-40.,mea+40.);
    auto lower=1400.;
    if (ch == 3) lower=900.;
    if (ch == 4) lower=1050.;
    if (ch == 5) lower=970.;
    if (ch == 8) lower=810.;
    if (ch == 9) lower=900.;
    twog->SetParLimits(4, mea+20.,lower);
    twog->SetParLimits(2, 0.3*sigg, 1.1*sigg);
    twog->SetParLimits(5, (false ? 0.5*sigg : 0.3*sigg), 1.1*sigg);
    auto both=rms->Fit("twog","S","",0.,1400.);
    const auto amp1=both->Parameter(0);
    const auto amp1e=both->ParError(0);
    const auto amp2=both->Parameter(3);
    const auto amp2e=both->ParError(3);
    const auto mean1=both->Parameter(1);
    const auto mean1e=both->ParError(1);
    const auto mean2=both->Parameter(4);
    const auto mean2e=both->ParError(4);
    const auto sigg1=both->Parameter(2);
    const auto sigg1e=both->ParError(2);
    const auto sigg2=both->Parameter(5);
    const auto sigg2e=both->ParError(5);
    const auto del=mean2-mean1;
    const auto dele=sqrt(mean2e*mean2e+mean1e*mean1e);
    const auto frc=amp2/amp1;
    const auto relfrac=sqrt(amp1e*amp1e/(amp1*amp1)+amp2e*amp2e/(amp2*amp2));
    const auto frce=relfrac*frc;
    delay->SetBinContent(ch+1,del);
    delay->SetBinError(ch+1,dele);
    frac->SetBinContent(ch+1,100.*frc);
    frac->SetBinError(ch+1,100.*frce);
    sig1->SetBinContent(ch+1,sigg1);
    sig1->SetBinError(ch+1,sigg1e);
    sig2->SetBinContent(ch+1,sigg2);
    sig2->SetBinError(ch+1,sigg2e);
    plname="plots/auto-run62-noiseVetoYes-v8b-PMT-delay-2gausFit-ch"+std::to_string(ch)+".png";
    c1.Print(plname.c_str());
   }
  c1.Clear();
  gStyle->SetOptStat(0);
  mean->Draw();
  c1.Print("plots/auto-run62-pmtDelay-meanFit-narrow-vs-ch-noiseVetoYes-v8b.png");

  c1.Clear();
  sig->Draw();
  c1.Print("plots/auto-run62-pmtDelay-resolution-sigmaFit-narrow-vs-ch-noiseVetoYes-v8b.png");

  c1.Clear();
  delay->Draw();
  c1.Print("plots/auto-run62-pmtDelay-2gauss-meanDelay-vs-ch-noiseVetoYes-v8b.png");

  c1.Clear();
  frac->Draw();
  c1.Print("plots/auto-run62-pmtDelay-2gauss-rightShoulderFraction-vs-ch-noiseVetoYes-v8b.png");

  c1.Clear();
  sig1->Draw();
  c1.Print("plots/auto-run62-pmtDelay-2gauss-peakSigma1-vs-ch-noiseVetoYes-v8b.png");

  c1.Clear();
  sig2->Draw();
  c1.Print("plots/auto-run62-pmtDelay-2gauss-shoulderSigma2-vs-ch-noiseVetoYes-v8b.png");

  c1.Clear();
  auto gr=new TGraphErrors(triple ? 30 : 10,entrie,sigV,entrieE,sigE);
  gr->SetTitle("Channel resolution vs statistics;Entries (PMT coincidences);Sigma (ps)");
  gr->SetMarkerStyle(20);
  gr->SetMarkerSize(1.0);
  gr->SetLineWidth(2);
  gr->Draw("APE");
  c1.Print("plots/auto-run62-pmtDelay-resolution-sigmaFit-narrow-vs-statistics-noiseVetoYes-v8b.png");

  return 0;
 }
