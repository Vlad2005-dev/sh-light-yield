// Crystal Ball and Polya fits to the PulseCharge histograms (PMT39 scintillation runs), drawn in
// the same style as extract_histograms.C / extract_gain.C (and the report): 900x600 canvas, default
// blue histogram, red fit line, legend with the numbers, charge in pC.
//
// For each model (Crystal Ball, Polya) and sample, two fits over FIT_LO..FIT_HI:
//   with background    : model + exponential background   (red)
//   without background : model only                       (black dashed)
// Each plot is saved zoomed in (FIT_LO..FIT_HI) and zoomed out (FULL_LO..FULL_HI, the whole histogram range),
// with a linear and a log y axis:
//   charge_fits/<crystal_ball|polya>/<zoom|full>/<linear_y|log_y>/<model>_<sample>.pdf/.png
// N_pe = Q * ATT / Q_SPE is given in the legend.
//
// PNGs written by ROOT in batch mode get some line colours/styles wrong (legend data line black,
// dashed lines solid). With PNG_FROM_PDF the PNGs are made from the PDFs instead (macOS qlmanage).
//
// Run from this folder:  root -l -b -q cb_fit_charge.C

#include "TFile.h"
#include "TH1D.h"
#include "TF1.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TStyle.h"
#include "TSystem.h"
#include <cmath>
#include <cstdio>
#include <string>

// ---- settings ----
const char  *IN_DIR   = "button_scintillation_roots/";
const char  *OUT_DIR  = "charge_fits/";
const double Q_SPE    = 1.592;     // pC per photoelectron (LED run, 1700 V, Gaussian peak)
const double ATT      = 3.16228;   // 10 dB attenuator, voltage factor sqrt(10)
const int    REBIN    = 1;         // 1 = original binning (0.5 pC); e.g. 10 = 5 pC bins
const double FIT_LO   = 150, FIT_HI  = 500;    // pC, fit range = zoomed-in x range
const double FULL_LO  = 0,   FULL_HI = 1000;   // pC, zoomed-out x range (full histogram range)
const bool   SHOW_COMPONENTS = true;           // also draw the background part of the red fit
const bool   PNG_FROM_PDF    = true;           // make PNGs from the PDFs (correct colours) instead of ROOT's PNG
const bool   X_NPE           = false;          // default x axis: false = charge (pC), true = photoelectrons N_pe = Q*ATT/Q_SPE
const char  *OUT_DIR_NPE     = "charge_fits_npe/";   // output folder used when the x axis is N_pe
// The N_pe fits are the same fits: every x-range, start value and limit is scaled by ATT/Q_SPE, the bins
// keep their contents, so mu, sigma, chi2 and ndf are the pC results times ATT/Q_SPE (chi2 identical).
// Run both:  root -l -b -q 'cb_fit_charge.C(false)'   and   root -l -b -q 'cb_fit_charge.C(true)'

static void savePlot(TCanvas *c, TH1 *h, const std::string &path, bool logy, double ymax)
{
   c->SetLogy(logy);
   h->SetMinimum(logy ? 0.5 : 0);
   h->SetMaximum(ymax);
   c->SaveAs((path + ".pdf").c_str());
   if (PNG_FROM_PDF) {
      std::string dir = path.substr(0, path.find_last_of('/'));
      gSystem->Exec(Form("qlmanage -t -s 1800 -o '%s' '%s.pdf' >/dev/null 2>&1 && mv '%s.pdf.png' '%s.png'",
                         dir.c_str(), path.c_str(), path.c_str(), path.c_str()));
   } else {
      c->SaveAs((path + ".png").c_str());
   }
}

static double chi2ndf(TF1 *f) { return f->GetNDF() > 0 ? f->GetChisquare() / f->GetNDF() : 0; }

void cb_fit_charge(bool npe = X_NPE)
{
   const double s = ATT / Q_SPE;               // p.e. per pC
   const double X = npe ? s : 1.0;             // x-axis scale relative to pC
   const char  *U = npe ? "p.e." : "pC";       // unit of the x axis
   const char  *U2 = npe ? "pC" : "p.e.";      // the other unit, shown in brackets
   const double toU2 = npe ? 1.0 / s : s;
   const char  *OUT = npe ? OUT_DIR_NPE : OUT_DIR;
   gStyle->SetOptStat(1110);
   const char *models[2] = {"crystal_ball", "polya"};
   const char *mshort[2] = {"cb", "polya"};
   const char *mname[2]  = {"Crystal Ball", "Polya"};
   for (const char *m : models) for (const char *z : {"zoom", "full"}) for (const char *sc : {"linear_y", "log_y"})
      gSystem->mkdir(Form("%s%s/%s/%s", OUT, m, z, sc), true);

   const char *fs[4]  = {"SH_Project_Sem1_26_Nov_27_PMT39_water_10dB.root", "SH_Project_Sem1_26_Nov_28_PMT39_4MU_30ppm_10dB.root",
                         "SH_Project_Sem1_26_Nov_28_PMT39_4MU_100ppm_10dB.root", "SH_Project_Sem1_26_Nov_29_PMT39_4MU_600ppm_10dB.root"};
   const char *lab[4] = {"water", "4MU 30 ppm", "4MU 100 ppm", "4MU 600 ppm"};
   const char *tag[4] = {"water", "4MU_30ppm", "4MU_100ppm", "4MU_600ppm"};

   TCanvas *c = new TCanvas("cFit", "fit", 900, 600);
   FILE *csv = fopen((std::string(OUT) + (npe ? "npe_fits.csv" : "charge_fits.csv")).c_str(), "w");
   fprintf(csv, "sample,model,background,unit,fit_lo,fit_hi,mu,mu_err,sigma,alpha,n,theta,theta_err,chi2,ndf,chi2_ndf,mu_%s,mu_err_%s\n", npe ? "pC" : "npe", npe ? "pC" : "npe");
   printf("\n%-12s %-26s %16s %8s %22s\n", "sample", "model", npe ? "mu (p.e.)" : "mu (pC)", "sigma", "chi2/ndf");

   for (int k = 0; k < 4; k++) {
      TFile *F = TFile::Open(Form("%s%s", IN_DIR, fs[k]));
      if (!F || F->IsZombie()) { printf("Cannot open %s\n", fs[k]); continue; }
      TH1D *hq = (TH1D *)F->Get("PulseCharge");
      hq->SetDirectory(nullptr); F->Close();
      if (REBIN > 1) hq->Rebin(REBIN);
      TH1D *h = hq;
      if (npe) {   // same bins and contents, x axis scaled to photoelectrons
         int nb = hq->GetNbinsX();
         h = new TH1D(Form("hNpe%d", k), "", nb, hq->GetXaxis()->GetXmin() * X, hq->GetXaxis()->GetXmax() * X);
         h->SetDirectory(nullptr);
         for (int i = 0; i <= nb + 1; i++) { h->SetBinContent(i, hq->GetBinContent(i)); h->SetBinError(i, hq->GetBinError(i)); }
         h->SetEntries(hq->GetEntries());
      }
      if (npe) h->SetTitle(Form("Photoelectrons per muon (PMT39, %s, 10 dB corrected);N_{pe};events", lab[k]));
      else     h->SetTitle(Form("Charge per muon (PMT39, %s, 10 dB);charge (pC);events", lab[k]));
      h->SetStats(false);

      h->GetXaxis()->SetRangeUser(200 * X, 450 * X);
      double mu0 = h->GetBinCenter(h->GetMaximumBin()), A0 = h->GetMaximum();
      h->GetXaxis()->SetRangeUser(FIT_LO * X, FIT_HI * X);   double topZoom = h->GetMaximum();
      h->GetXaxis()->SetRangeUser(FULL_LO * X, FULL_HI * X); double topFull = h->GetMaximum();
      h->GetXaxis()->SetRange();

      for (int m = 0; m < 2; m++) {
         TF1 *fb, *fo;   // with / without background
         if (m == 0) {
            fb = new TF1(Form("cbbkg%d", k), "crystalball(0)+exp([5]+[6]*x)", FIT_LO * X, FIT_HI * X);
            fb->SetParameters(A0, mu0, 27 * X, 1.3, 2, log(A0 * 0.25 + 1), -0.005 / X);
            fb->SetParLimits(2, 5 * X, 100 * X); fb->SetParLimits(3, 0.1, 10); fb->SetParLimits(4, 1.01, 100); fb->SetParLimits(6, -0.1 / X, 0);
            fo = new TF1(Form("cb%d", k), "crystalball(0)", FIT_LO * X, FIT_HI * X);
            fo->SetParameters(A0, mu0, 27 * X, 1.0, 2);
            fo->SetParLimits(2, 5 * X, 100 * X); fo->SetParLimits(3, 0.05, 10); fo->SetParLimits(4, 1.01, 1000);
         } else {
            const char *polya = "[0]*exp([2]*log(x/[1])-(1+[2])*(x/[1]-1))";   // [1] = mean, [2] = theta
            fb = new TF1(Form("pbkg%d", k), Form("%s+exp([3]+[4]*x)", polya), FIT_LO * X, FIT_HI * X);
            fb->SetParameters(A0 * 0.8, mu0, 120, log(A0 * 0.25 + 1), -0.005 / X);
            fb->SetParLimits(1, 100 * X, 600 * X); fb->SetParLimits(2, 1, 5000); fb->SetParLimits(4, -0.1 / X, 0);
            fo = new TF1(Form("p%d", k), polya, FIT_LO * X, FIT_HI * X);
            fo->SetParameters(A0 * 0.8, mu0, 40);
            fo->SetParLimits(1, 100 * X, 600 * X); fo->SetParLimits(2, 0.5, 5000);
         }
         h->Fit(fb, "QRL0"); h->Fit(fb, "QRLM0");
         h->Fit(fo, "QRL0"); h->Fit(fo, "QRLM0");

         int ib = (m == 0) ? 5 : 3;   // first background parameter
         TF1 *bg = new TF1(Form("bg%d_%d", m, k), "exp([0]+[1]*x)", FIT_LO * X, FIT_HI * X);
         bg->SetParameters(fb->GetParameter(ib), fb->GetParameter(ib + 1));

         // sigma: Crystal Ball parameter; Polya: mean/sqrt(1+theta)
         auto sigmaOf = [&](TF1 *f) { return m == 0 ? f->GetParameter(2) : f->GetParameter(1) / sqrt(1 + f->GetParameter(2)); };
         auto shapeText = [&](TF1 *f) {
            return m == 0 ? std::string(Form("  #sigma = %.1f %s, #alpha = %.2f, n = %.1f", f->GetParameter(2), U, f->GetParameter(3), f->GetParameter(4)))
                          : std::string(Form("  #theta = %.3g #pm %.2g, #sigma = %.1f %s", f->GetParameter(2), f->GetParError(2), sigmaOf(f), U));
         };

         // ---- draw ----
         c->cd();
         h->SetMinimum(0); h->SetMaximum(-1111);
         h->Draw("hist");
         fb->SetLineColor(kRed);   fb->SetLineWidth(2); fb->SetNpx(1000); fb->Draw("same");
         fo->SetLineColor(kBlack); fo->SetLineWidth(2); fo->SetLineStyle(2); fo->SetNpx(1000); fo->Draw("same");
         if (SHOW_COMPONENTS) { bg->SetLineColor(kGreen + 2); bg->SetLineStyle(3); bg->SetLineWidth(2); bg->Draw("same"); }

         TLegend *l = new TLegend(0.47, SHOW_COMPONENTS ? 0.40 : 0.45, 0.89, 0.88);
         l->SetTextSize(0.026);
         l->AddEntry(h, Form("data (%.0f entries)", h->GetEntries()), "l");
         l->AddEntry(fb, Form("%s + exp background", mname[m]), "l");
         l->AddEntry((TObject *)nullptr, Form(npe ? "  #mu = %.1f #pm %.1f %s (%.1f %s)" : "  #mu = %.1f #pm %.1f %s (%.0f %s)", fb->GetParameter(1), fb->GetParError(1), U, fb->GetParameter(1) * toU2, U2), "");
         l->AddEntry((TObject *)nullptr, shapeText(fb).c_str(), "");
         l->AddEntry((TObject *)nullptr, Form("  #chi^{2}/ndf = %.1f/%d = %.2f", fb->GetChisquare(), fb->GetNDF(), chi2ndf(fb)), "");
         l->AddEntry(fo, Form("%s only", mname[m]), "l");
         l->AddEntry((TObject *)nullptr, Form(npe ? "  #mu = %.1f #pm %.1f %s (%.1f %s)" : "  #mu = %.1f #pm %.1f %s (%.0f %s)", fo->GetParameter(1), fo->GetParError(1), U, fo->GetParameter(1) * toU2, U2), "");
         l->AddEntry((TObject *)nullptr, shapeText(fo).c_str(), "");
         l->AddEntry((TObject *)nullptr, Form("  #chi^{2}/ndf = %.1f/%d = %.2f", fo->GetChisquare(), fo->GetNDF(), chi2ndf(fo)), "");
         if (SHOW_COMPONENTS) l->AddEntry(bg, "exp background (of red fit)", "l");
         l->AddEntry((TObject *)nullptr, Form(npe ? "  fits over %.0f-%.0f p.e. (%g-%g pC)" : "  fits over %g-%g pC", FIT_LO * X, FIT_HI * X, FIT_LO, FIT_HI), "");
         l->Draw();

         std::string base = Form("%s%s/", OUT, models[m]);
         std::string name = Form("%s_%s", mshort[m], tag[k]);
         h->GetXaxis()->SetRangeUser(FIT_LO * X, FIT_HI * X);
         savePlot(c, h, base + "zoom/linear_y/" + name, false, topZoom * 2.9);
         savePlot(c, h, base + "zoom/log_y/" + name,    true,  topZoom * 15);
         h->GetXaxis()->SetRangeUser(FULL_LO * X, FULL_HI * X);
         savePlot(c, h, base + "full/linear_y/" + name, false, topFull * 1.1);
         savePlot(c, h, base + "full/log_y/" + name,    true,  topFull * 15);
         h->GetXaxis()->SetRange();

         TF1 *fits[2] = {fb, fo};
         for (int j = 0; j < 2; j++) {
            TF1 *f = fits[j];
            printf("%-12s %-26s %7.1f +- %4.1f %8.1f %10.1f/%d = %.2f\n", lab[k], Form("%s %s", mname[m], j ? "only" : "+ exp bkg"),
                   f->GetParameter(1), f->GetParError(1), sigmaOf(f), f->GetChisquare(), f->GetNDF(), chi2ndf(f));
            std::string a  = m == 0 ? Form("%.3f", f->GetParameter(3)) : "";
            std::string n  = m == 0 ? Form("%.3f", f->GetParameter(4)) : "";
            std::string th = m == 1 ? Form("%.2f", f->GetParameter(2)) : "";
            std::string te = m == 1 ? Form("%.2f", f->GetParError(2))  : "";
            fprintf(csv, "%s,%s,%s,%s,%g,%g,%.3f,%.3f,%.3f,%s,%s,%s,%s,%.2f,%d,%.3f,%.3f,%.3f\n", lab[k], mname[m], j ? "none" : "exp", U,
                    FIT_LO * X, FIT_HI * X, f->GetParameter(1), f->GetParError(1), sigmaOf(f), a.c_str(), n.c_str(), th.c_str(), te.c_str(),
                    f->GetChisquare(), f->GetNDF(), chi2ndf(f), f->GetParameter(1) * toU2, f->GetParError(1) * toU2);
         }
      }
   }
   fclose(csv);
}
