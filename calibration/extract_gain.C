// extract_gain.C
// Takes the gain histogram (hGain) out of every *_pulse_events.root file in a folder and saves,
// in <folder>/gain_plots/:
//   log_y/, linear_y/      every plot twice, with a log and a linear y axis:
//      gain_<file>.png        one plot per file, with a Polya fit
//      gain_overlay.png       all files on one plot (same bins, normalised to area 1)
//      gain_vs_hv.png         Polya gain (and with SHOW_MEAN_MEDIAN mean, median) against HV, with a fit G = G2000 * (HV/2000 V)^b
//                             to the Polya gains of HV >= HV_FIT_MIN; runs below HV_PLOT_MIN are left out
//   gain_vs_hv.csv         the numbers behind that plot
// HV is read from the start of the file name (e.g. 2000V_..._pulse_events.root -> 2000 V).
//
// Polya fit:  P(G) = A * (G/Gm)^theta * exp(-(1+theta) * G/Gm)
//   Gm    = mean gain of the single-photoelectron distribution (the gain to quote)
//   theta = shape: 0 = exponential, larger = narrower; relative width sigma/Gm = 1/sqrt(1+theta)
// The fit starts at POLYA_LO_FRAC x the peak position (and never below SPIKE_GAIN_MAX), leaving out the
// one-sample artefact spike near zero, the low-charge shoulder and the threshold edge. At low HV the
// threshold cuts into the peak itself, so those fits are the least reliable.
//
// Run (from the code folder):
//     root -l extract_gain.C                                   // uses DATA_DIR below
//     root -l 'extract_gain.C("D:/results/calibration_data")'  // another folder

#include <cstdio>
#include <cmath>
#include <vector>
#include <string>
#include <algorithm>
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TGraph.h"
#include "TGraphErrors.h"
#include "TF1.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TStyle.h"
#include "TSystem.h"
#include "TSystemDirectory.h"
#include "TList.h"

// ---- settings ----
const char  *DATA_DIR   = "../results/calibration_data_tts";  // folder with the *_pulse_events.root files
const double GAIN_MAX   = 4e7;     // overlay x range: 0 to this many electrons
const int    N_BINS     = 200;     // overlay bins
const double E_CHARGE_PC = 1.602176634e-7;   // electron charge in pC
const double POLYA_LO_FRAC = 0.85; // Polya fit from this fraction of the peak position (just left of the peak) ...
const double SPIKE_GAIN_MAX = 2.5e5;  // ... but never below this gain (the artefact spike sits below it)
const double HV_FIT_MIN = 1800;    // gain vs HV: power-law fit only to Polya gains at this HV and above
const double HV_PLOT_MIN = 1800;   // gain vs HV plot and overlay: leave out runs below this HV (0 = show all)
const bool   SHOW_MEAN_MEDIAN = false;   // gain vs HV plot: also draw the mean and median gain (true) or only the Polya mean (false)

// Polya fit to a gain histogram, from POLYA_LO_FRAC x the peak (not below SPIKE_GAIN_MAX) to the end.
// Returns the fit function (drawn later), or nullptr if there is nothing to fit.
static TF1 *fitPolya(TH1D *h, const char *name)
{
   // peak position on a coarser copy (less bin-to-bin noise), above the spike region
   TH1D *hc = (TH1D *)h->Clone(Form("%s_coarse", name));
   hc->SetDirectory(nullptr);
   hc->Rebin(5);
   int ip = -1;
   double best = 0;
   for (int b = 1; b <= hc->GetNbinsX(); b++)
      if (hc->GetBinCenter(b) > SPIKE_GAIN_MAX && hc->GetBinContent(b) > best) { best = hc->GetBinContent(b); ip = b; }
   if (ip < 0) { delete hc; return nullptr; }
   double mode = hc->GetBinCenter(ip);
   delete hc;

   double lo = std::max(POLYA_LO_FRAC * mode, SPIKE_GAIN_MAX), hi = h->GetXaxis()->GetXmax();
   // same shape as A' * (G/Gm)^theta * exp(-(1+theta) G/Gm), written so the numbers stay small:
   // A = height at G = Gm
   TF1 *f = new TF1(name, "[0]*exp([2]*log(x/[1]) - (1+[2])*(x/[1]-1))", lo, hi);
   f->SetParNames("A", "Gm", "theta");
   // start values from the histogram above lo: for a Polya, (1+theta) = mean^2 / variance
   h->GetXaxis()->SetRangeUser(lo, hi);
   double gm = h->GetMean(), sd = h->GetStdDev();
   h->GetXaxis()->UnZoom();
   double th = sd > 0 ? std::min(50.0, std::max(0.5, gm * gm / (sd * sd) - 1)) : 5.0;
   f->SetParameters(h->GetBinContent(h->FindBin(gm)), gm, th);
   f->SetParLimits(1, 0.1 * gm, 10 * gm);
   f->SetParLimits(2, 0, 100);
   h->Fit(f, "QRL0");     // R = fit range only, L = likelihood (right for low counts), 0 = draw it ourselves
   return f;
}

// Save a canvas twice: <outDir>log_y/<name> and <outDir>linear_y/<name>
static void saveLogAndLinear(TCanvas *c, const std::string &outDir, const std::string &name)
{
   c->SetLogy(1); c->SaveAs((outDir + "log_y/" + name).c_str());
   c->SetLogy(0); c->SaveAs((outDir + "linear_y/" + name).c_str());
}

void extract_gain(const char *dir = DATA_DIR)
{
   gStyle->SetOptStat(1110);   // entries, mean, std dev
   std::string d = dir;
   std::string outDir = d + "/gain_plots/";
   gSystem->mkdir((outDir + "log_y").c_str(), true);
   gSystem->mkdir((outDir + "linear_y").c_str(), true);

   // ---- find the files, sorted by HV ----
   struct Run { double hv; std::string name; };
   std::vector<Run> runs;
   TSystemDirectory sd("d", dir);
   TList *files = sd.GetListOfFiles();
   if (!files) { printf("Cannot read folder %s\n", dir); return; }
   for (TObject *o : *files) {
      std::string n = o->GetName();
      if (n.size() < 18 || n.substr(n.size() - 18) != "_pulse_events.root") continue;
      runs.push_back({atof(n.c_str()), n});   // atof stops at the 'V': "2000V_..." -> 2000
   }
   std::sort(runs.begin(), runs.end(), [](const Run &a, const Run &b) { return a.hv < b.hv; });
   if (runs.empty()) { printf("No *_pulse_events.root files in %s\n", dir); return; }

   int nShown = 0, nOver = 0;   // runs drawn on the overlay (HV >= HV_PLOT_MIN)
   for (const Run &r : runs) if (r.hv >= HV_PLOT_MIN) nShown++;

   TCanvas *c1 = new TCanvas("cGain", "gain", 900, 600);
   TCanvas *c2 = new TCanvas("cOverlay", "gain overlay", 900, 600);
   TLegend *leg = new TLegend(0.70, 0.45, 0.88, 0.88);
   std::vector<double> hv, mean, median, pHv, pGain, pGainErr;   // p...: Polya fits that worked
   FILE *csv = fopen((outDir + "gain_vs_hv.csv").c_str(), "w");
   fprintf(csv, "hv_V,pulses,mean_gain,median_gain,polya_gain,polya_gain_err,polya_theta,polya_theta_err,polya_chi2_ndf,polya_fit_from\n");
   printf("\n%-8s %8s %12s %12s %20s %13s %10s\n", "HV (V)", "pulses", "mean gain", "median gain",
          "Polya gain", "theta", "chi2/ndf");

   for (size_t i = 0; i < runs.size(); i++) {
      std::string path = d + "/" + runs[i].name;
      TFile *f = TFile::Open(path.c_str());
      if (!f || f->IsZombie()) { printf("Cannot open %s\n", path.c_str()); continue; }
      TH1D *h = (TH1D *)f->Get("hGain");
      TTree *t = (TTree *)f->Get("pulses");
      if (!h || !t) { printf("%s: no hGain or pulses tree\n", runs[i].name.c_str()); f->Close(); continue; }
      h->SetDirectory(nullptr);   // keep the histogram after the file is closed

      // per-file plot, as saved by pmt_events
      std::string stem = runs[i].name.substr(0, runs[i].name.size() - 18);
      c1->cd();
      h->SetTitle(Form("Gain, %g V;gain (electrons);pulses", runs[i].hv));
      TF1 *fp = fitPolya(h, Form("polya%zu", i));
      h->Draw("hist");
      double pg = 0, pgE = 0, pth = 0, pthE = 0, chi = 0, from = 0;
      if (fp) {
         pg = fp->GetParameter(1); pgE = fp->GetParError(1);
         pth = fp->GetParameter(2); pthE = fp->GetParError(2);
         chi = fp->GetNDF() > 0 ? fp->GetChisquare() / fp->GetNDF() : 0;
         from = fp->GetXmin();
         fp->SetLineColor(kRed); fp->SetLineWidth(2);
         fp->Draw("same");
         h->SetStats(false);              // the legend has the numbers; the stats box would cover it
         TLegend *lp = new TLegend(0.52, 0.62, 0.89, 0.88);
         lp->SetTextSize(0.03);
         lp->AddEntry(h, "data", "l");
         lp->AddEntry(fp, "Polya fit", "l");
         lp->AddEntry((TObject *)nullptr, Form("G_{m} = (%.3g #pm %.2g) #times 10^{6}", pg / 1e6, pgE / 1e6), "");
         lp->AddEntry((TObject *)nullptr, Form("#theta = %.2f #pm %.2f", pth, pthE), "");
         lp->AddEntry((TObject *)nullptr, Form("fit from %.3g e, #chi^{2}/ndf = %.2f", from, chi), "");
         lp->Draw();
         if (runs[i].hv >= HV_PLOT_MIN) { pHv.push_back(runs[i].hv); pGain.push_back(pg); pGainErr.push_back(pgE); }
      }
      saveLogAndLinear(c1, outDir, "gain_" + stem + ".png");

      // gain of every pulse from the tree: median, and the overlay with common bins
      std::vector<double> g;
      double q; t->SetBranchAddress("charge_pC", &q);
      TH1D *ho = new TH1D(Form("hO%zu", i), "", N_BINS, 0, GAIN_MAX);
      ho->SetDirectory(nullptr);
      for (Long64_t k = 0; k < t->GetEntries(); k++) {
         t->GetEntry(k);
         g.push_back(q / E_CHARGE_PC);
         ho->Fill(q / E_CHARGE_PC);
      }
      std::sort(g.begin(), g.end());
      double med = g.empty() ? 0 : g[g.size() / 2];
      double avg = h->GetMean();

      if (runs[i].hv >= HV_PLOT_MIN) {   // overlay: only runs at HV_PLOT_MIN and above
         ho->Scale(ho->Integral() > 0 ? 1.0 / ho->Integral() : 1.0);
         ho->SetLineColor(gStyle->GetColorPalette(nOver * (gStyle->GetNumberOfColors() - 1) / std::max(1, nShown - 1)));
         ho->SetLineWidth(2);
         ho->SetStats(false);
         ho->SetTitle("Gain at each HV (normalised);gain (electrons);fraction of pulses");
         c2->cd();
         ho->Draw(nOver == 0 ? "hist" : "hist same");
         leg->AddEntry(ho, Form("%g V", runs[i].hv), "l");
         nOver++;
      }

      if (runs[i].hv >= HV_PLOT_MIN) { hv.push_back(runs[i].hv); mean.push_back(avg); median.push_back(med); }
      fprintf(csv, "%g,%lld,%.4g,%.4g,%.4g,%.3g,%.4g,%.3g,%.3g,%.4g\n", runs[i].hv, (long long)t->GetEntries(),
              avg, med, pg, pgE, pth, pthE, chi, from);
      printf("%-8g %8lld %12.3e %12.3e %11.3e+-%.1e %6.2f+-%.2f %10.2f\n", runs[i].hv, (long long)t->GetEntries(),
             avg, med, pg, pgE, pth, pthE, chi);
      f->Close();
   }
   fclose(csv);
   c2->cd(); leg->Draw();
   saveLogAndLinear(c2, outDir, "gain_overlay.png");

   // ---- gain against HV: mean, median, Polya; fit G = a * HV^b to the Polya gains at HV >= HV_FIT_MIN ----
   TCanvas *c3 = new TCanvas("cHV", "gain vs HV", 900, 600);
   TGraph *gMean = new TGraph(hv.size(), hv.data(), mean.data());
   TGraph *gMed  = new TGraph(hv.size(), hv.data(), median.data());
   std::vector<double> zero(pHv.size(), 0.0);
   TGraphErrors *gPol = new TGraphErrors(pHv.size(), pHv.data(), pGain.data(), zero.data(), pGainErr.data());
   TGraph *gFrame = SHOW_MEAN_MEDIAN ? (TGraph *)gMean : (TGraph *)gPol;   // first graph drawn sets the axes
   gFrame->SetTitle("Gain against HV;HV (V);gain (electrons)");
   gMean->SetMarkerStyle(24); gMean->SetMarkerColor(kBlue + 1);  gMean->SetLineColor(kBlue + 1);
   gMed->SetMarkerStyle(25);  gMed->SetMarkerColor(kGreen + 2);  gMed->SetLineColor(kGreen + 2);
   gPol->SetMarkerStyle(20);  gPol->SetMarkerColor(kRed + 1);    gPol->SetLineColor(kRed + 1);
   gFrame->GetXaxis()->SetLimits(hv.front() - 100, hv.back() + 100);
   double yMin = 1e30, yMax = 0;             // y range covering every point drawn
   std::vector<std::vector<double> *> shown = {&pGain};
   if (SHOW_MEAN_MEDIAN) { shown.push_back(&mean); shown.push_back(&median); }
   for (auto *v : shown)
      for (double y : *v) if (y > 0) { yMin = std::min(yMin, y); yMax = std::max(yMax, y); }
   gFrame->SetMinimum(0.7 * yMin);
   gFrame->SetMaximum(1.4 * yMax);
   if (SHOW_MEAN_MEDIAN) {
      gMean->Draw("AP");
      gMed->Draw("P same");
      gPol->Draw("P same");
   } else {
      gPol->Draw("AP");
   }
   double fLo = std::max(HV_FIT_MIN, hv.front()) - 1, fHi = hv.back() + 1;
   // G = G2000 * (HV/2000)^b: same power law, but both parameters of sensible size for the fitter
   TF1 *fit = new TF1("fitHV", "[0]*pow(x/2000.0,[1])", fLo, fHi);
   fit->SetParNames("G2000", "b");
   double g0 = pGain.empty() ? mean.front() : pGain.back(), v0 = pHv.empty() ? hv.front() : pHv.back();
   fit->SetParameters(g0 / pow(v0 / 2000.0, 8), 8);
   fit->SetLineColor(kRed + 1);
   if (pHv.size() >= 2) gPol->Fit(fit, "QR");
   // the Polya errors are statistical only and the points scatter more than that (chi2/ndf >> 1),
   // so scale the parameter errors by sqrt(chi2/ndf), as is usual when chi2/ndf > 1
   double chiHV = fit->GetNDF() > 0 ? fit->GetChisquare() / fit->GetNDF() : 0;
   double errScale = chiHV > 1 ? std::sqrt(chiHV) : 1;
   TLegend *l3 = new TLegend(0.14, 0.66, 0.60, 0.88);
   l3->AddEntry(gPol, "Polya mean gain G_{m}", "pe");
   if (SHOW_MEAN_MEDIAN) {
      l3->AddEntry(gMean, "mean gain", "p");
      l3->AddEntry(gMed, "median gain", "p");
   }
   l3->AddEntry(fit, Form("fit to Polya, %g V and up: G #propto HV^{%.2f #pm %.2f}", std::max(HV_FIT_MIN, hv.front()),
                          fit->GetParameter(1), errScale * fit->GetParError(1)), "l");
   l3->Draw();
   c3->SetLogy(1); c3->SaveAs((outDir + "log_y/gain_vs_hv.png").c_str());
   gFrame->SetMinimum(0);   // linear axis from 0 (a log axis can't start at 0, so set only here)
   gFrame->SetMaximum(1.15 * yMax);
   c3->SetLogy(0); c3->SaveAs((outDir + "linear_y/gain_vs_hv.png").c_str());

   printf("\nfit to Polya gain (%g V and up): G = (%.3e +/- %.1e) * (HV/2000 V)^(%.2f +/- %.2f)\n"
          "   chi2/ndf = %.1f; errors scaled by sqrt(chi2/ndf) = %.1f\n",
          std::max(HV_FIT_MIN, hv.front()), fit->GetParameter(0), errScale * fit->GetParError(0),
          fit->GetParameter(1), errScale * fit->GetParError(1), chiHV, errScale);
   printf("plots and csv -> %s\n", outDir.c_str());
}
