// extract_histograms.C
// Saves every histogram stored by pmt_events in each *_pulse_events.root file of a folder,
// one folder per histogram, so the same plot at every HV sits side by side:
//   <folder>/histograms/<histogram>/log_y/<run>.png
//   <folder>/histograms/<histogram>/linear_y/<run>.png
// e.g. histograms/hCharge/log_y/2000V_2000V_20min_6_5_int1_wave_0.png
// With FIT_POLYA = true, hGain, hCharge and hHeight also get a Polya fit (same fit as extract_gain.C),
// drawn on the plot with the results in a legend, and the numbers go to histograms/polya_fits.csv.
//   Polya:  P(x) = A * (x/xm)^theta * exp(-(1+theta) * (x/xm - 1)),  xm = mean of the 1-p.e. peak
//   Fit from POLYA_LO_FRAC x the peak position (never below that histogram's minimum below) to the end,
//   leaving out the artefact spike near zero, the low shoulder and the threshold edge.
//   hGain and hCharge are the same data in different units (gain = Q/e), so they give the same xm.
//
// Run (from the code folder):
//     root -l extract_histograms.C                                   // uses DATA_DIR below
//     root -l 'extract_histograms.C("D:/results/calibration_data")'  // another folder

#include <cstdio>
#include <string>
#include <vector>
#include <algorithm>
#include "TFile.h"
#include "TKey.h"
#include "TH1.h"
#include "TF1.h"
#include "TLegend.h"
#include "TCanvas.h"
#include "TStyle.h"
#include "TSystem.h"
#include "TSystemDirectory.h"
#include "TList.h"

// ---- settings ----
const char *DATA_DIR = "../results/calibration_data_tts_global_min";   // folder with the *_pulse_events.root files
const bool   FIT_POLYA      = true;    // true: Polya fit on hGain, hCharge and hHeight
const double POLYA_LO_FRAC  = 0.85;    // fit from this fraction of the peak position ...
const double GAIN_FIT_MIN   = 2.5e5;   // ... but never below this gain (electrons; the artefact spike sits below it)
const double CHARGE_FIT_MIN = GAIN_FIT_MIN * 1.602176634e-7;   // same cut in pC (0.040 pC)
const double HEIGHT_FIT_MIN = 4.0;     // ... and never below this height (mV; threshold pile-up sits below it)

// Polya fit from POLYA_LO_FRAC x the peak (not below xMin) to the end of the histogram.
// Returns the fit function, or nullptr if there is nothing to fit.
static TF1 *fitPolya(TH1 *h, double xMin, const char *name)
{
   // peak position on a coarser copy (less bin-to-bin noise), above xMin
   TH1 *hc = (TH1 *)h->Clone(Form("%s_coarse", name));
   hc->SetDirectory(nullptr);
   hc->Rebin(5);
   int ip = -1;
   double best = 0;
   for (int b = 1; b <= hc->GetNbinsX(); b++)
      if (hc->GetBinCenter(b) > xMin && hc->GetBinContent(b) > best) { best = hc->GetBinContent(b); ip = b; }
   double mode = ip > 0 ? hc->GetBinCenter(ip) : 0;
   delete hc;
   if (ip < 0) return nullptr;

   double lo = std::max(POLYA_LO_FRAC * mode, xMin), hi = h->GetXaxis()->GetXmax();
   TF1 *f = new TF1(name, "[0]*exp([2]*log(x/[1]) - (1+[2])*(x/[1]-1))", lo, hi);
   f->SetParNames("A", "xm", "theta");
   // start values from the histogram above lo: for a Polya, (1+theta) = mean^2 / variance
   h->GetXaxis()->SetRangeUser(lo, hi);
   double m = h->GetMean(), sd = h->GetStdDev();
   h->GetXaxis()->UnZoom();
   if (m <= 0) { delete f; return nullptr; }
   double th = sd > 0 ? std::min(50.0, std::max(0.5, m * m / (sd * sd) - 1)) : 5.0;
   f->SetParameters(h->GetBinContent(h->FindBin(m)), m, th);
   f->SetParLimits(1, 0.1 * m, 10 * m);
   f->SetParLimits(2, 0, 100);
   h->Fit(f, "QRL0");     // R = fit range, L = binned likelihood (right for low counts), 0 = draw it ourselves
   return f;
}

void extract_histograms(const char *dir = DATA_DIR)
{
   gStyle->SetOptStat(1110);   // entries, mean, std dev
   std::string d = dir;
   std::string outDir = d + "/histograms/";
   const std::string ending = "_pulse_events.root";

   // ---- find the files ----
   std::vector<std::string> names;
   TSystemDirectory sd("d", dir);
   TList *files = sd.GetListOfFiles();
   if (!files) { printf("Cannot read folder %s\n", dir); return; }
   for (TObject *o : *files) {
      std::string n = o->GetName();
      if (n.size() > ending.size() && n.substr(n.size() - ending.size()) == ending) names.push_back(n);
   }
   std::sort(names.begin(), names.end());
   if (names.empty()) { printf("No *%s files in %s\n", ending.c_str(), dir); return; }

   TCanvas *c = new TCanvas("cHist", "histogram", 900, 600);
   int nSaved = 0, nFit = 0;
   gSystem->mkdir(outDir.c_str(), true);
   FILE *csv = FIT_POLYA ? fopen((outDir + "polya_fits.csv").c_str(), "w") : nullptr;
   if (csv) fprintf(csv, "run,histogram,unit,entries,mean,polya_mean,polya_mean_err,theta,theta_err,chi2_ndf,fit_from\n");
   for (const std::string &n : names) {
      TFile *f = TFile::Open((d + "/" + n).c_str());
      if (!f || f->IsZombie()) { printf("Cannot open %s\n", n.c_str()); continue; }
      std::string stem = n.substr(0, n.size() - ending.size());
      printf("%s:", stem.c_str());

      // every histogram in the file (the pulses tree is skipped)
      for (TObject *k : *f->GetListOfKeys()) {
         TH1 *h = dynamic_cast<TH1 *>(((TKey *)k)->ReadObj());
         if (!h) continue;
         std::string hDir = outDir + h->GetName() + "/";
         gSystem->mkdir((hDir + "log_y").c_str(), true);
         gSystem->mkdir((hDir + "linear_y").c_str(), true);
         h->SetTitle(Form("%s  (%s)", h->GetTitle(), stem.c_str()));
         c->cd();
         h->Draw("hist");

         std::string hn = h->GetName();
         double xMin = hn == "hGain" ? GAIN_FIT_MIN : hn == "hCharge" ? CHARGE_FIT_MIN : hn == "hHeight" ? HEIGHT_FIT_MIN : -1;
         TF1 *fp = (FIT_POLYA && xMin >= 0) ? fitPolya(h, xMin, Form("polya_%s_%s", hn.c_str(), stem.c_str())) : nullptr;
         TLegend *lp = nullptr;
         if (fp) {
            const char *unit = hn == "hGain" ? "e" : hn == "hCharge" ? "pC" : "mV";
            double xm = fp->GetParameter(1), xmE = fp->GetParError(1);
            double th = fp->GetParameter(2), thE = fp->GetParError(2);
            double chi = fp->GetNDF() > 0 ? fp->GetChisquare() / fp->GetNDF() : 0;
            fp->SetLineColor(kRed); fp->SetLineWidth(2);
            fp->Draw("same");
            h->SetStats(false);           // the legend has the numbers; the stats box would cover it
            lp = new TLegend(0.52, 0.62, 0.89, 0.88);
            lp->SetTextSize(0.03);
            lp->AddEntry(h, Form("data (%.0f entries)", h->GetEntries()), "l");
            lp->AddEntry(fp, "Polya fit", "l");
            if (hn == "hGain")
               lp->AddEntry((TObject *)nullptr, Form("G_{m} = (%.3g #pm %.2g) #times 10^{6}", xm / 1e6, xmE / 1e6), "");
            else
               lp->AddEntry((TObject *)nullptr, Form("mean = %.4g #pm %.2g %s", xm, xmE, unit), "");
            lp->AddEntry((TObject *)nullptr, Form("#theta = %.2f #pm %.2f", th, thE), "");
            lp->AddEntry((TObject *)nullptr, Form("fit from %.3g %s, #chi^{2}/ndf = %.2f", fp->GetXmin(), unit, chi), "");
            lp->Draw();
            fprintf(csv, "%s,%s,%s,%.0f,%.5g,%.5g,%.3g,%.4g,%.3g,%.3g,%.4g\n", stem.c_str(), hn.c_str(), unit,
                    h->GetEntries(), h->GetMean(), xm, xmE, th, thE, chi, fp->GetXmin());
            nFit++;
         }
         c->SetLogy(1); c->SaveAs((hDir + "log_y/" + stem + ".png").c_str());
         c->SetLogy(0); c->SaveAs((hDir + "linear_y/" + stem + ".png").c_str());
         printf(" %s", h->GetName());
         if (fp) printf("(Polya %.4g)", fp->GetParameter(1));
         delete lp;
         delete fp;
         nSaved++;
      }
      printf("\n");
      f->Close();
   }
   if (csv) fclose(csv);
   printf("%d histograms from %zu files, each with log and linear y -> %s\n", nSaved, names.size(), outDir.c_str());
   if (FIT_POLYA) printf("%d Polya fits -> %spolya_fits.csv\n", nFit, outDir.c_str());
}
