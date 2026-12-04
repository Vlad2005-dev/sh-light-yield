// extract_tts.C
// TTS (transit time spread) histograms from every *_pulse_events.root file in a folder, made by
// pmt_events v3 or later. Uses hTTSAll: the 50%-height edge time of every pulse in the time gate.
// No fitting and no spike handling (spikes are included).
// Saves, in <folder>/tts_plots/:
//   log_y/, linear_y/      every plot twice, with a log and a linear y axis:
//      tts_<file>.png         TTS histogram of each file (legend: pulses, mean, std dev)
//      tts_overlay.png        every file on one plot, normalised, each shifted so its mean is at 0
//   tts_vs_hv.csv          HV, pulses, mean and std dev of each histogram
// HV is read from the start of the file name (e.g. 2000V_..._pulse_events.root -> 2000 V).
//
// The edge time is measured from the start of the record (the digitiser trigger). In the calibration
// runs it fills a flat ~17 ns box (trigger jitter), so the std dev is mostly that box, not the PMT's TTS.
//
// Run (from the code folder):
//     root -l extract_tts.C                                        // uses DATA_DIR below
//     root -l 'extract_tts.C("D:/results/calibration_data_tts")'   // another folder

#include <cstdio>
#include <cmath>
#include <vector>
#include <string>
#include <algorithm>
#include "TFile.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TStyle.h"
#include "TSystem.h"
#include "TSystemDirectory.h"
#include "TList.h"

// ---- settings ----
const char  *DATA_DIR   = "../results/calibration_data_tts";  // folder with the *_pulse_events.root files
const double ZOOM_NS    = 4.0;    // per-file plots: x range = first to last bin above 5% of the maximum, +/- this
const double OVERLAY_NS = 14.0;   // overlay: x range +/- this many ns around each histogram's mean
const double HV_PLOT_MIN = 1800; // leave out runs below this HV completely (plots and csv); 0 = use all

// x range of a per-file plot: first to last bin above 5% of the maximum, +/- ZOOM_NS
static void histRange(TH1D *h, double &lo, double &hi)
{
   int b1 = 1, b2 = h->GetNbinsX();
   while (b1 < b2 && h->GetBinContent(b1) < 0.05 * h->GetMaximum()) b1++;
   while (b2 > b1 && h->GetBinContent(b2) < 0.05 * h->GetMaximum()) b2--;
   lo = h->GetBinLowEdge(b1) - ZOOM_NS;
   hi = h->GetBinLowEdge(b2 + 1) + ZOOM_NS;
}

// Save a canvas twice: <outDir>log_y/<name> and <outDir>linear_y/<name>
static void saveLogAndLinear(TCanvas *c, const std::string &outDir, const std::string &name)
{
   c->SetLogy(1); c->SaveAs((outDir + "log_y/" + name).c_str());
   c->SetLogy(0); c->SaveAs((outDir + "linear_y/" + name).c_str());
}

void extract_tts(const char *dir = DATA_DIR)
{
   std::string d = dir;
   std::string outDir = d + "/tts_plots/";
   gSystem->mkdir((outDir + "log_y").c_str(), true);
   gSystem->mkdir((outDir + "linear_y").c_str(), true);
   const std::string ending = "_pulse_events.root";

   // ---- find the files, sorted by HV ----
   struct Run { double hv; std::string name; };
   std::vector<Run> runs;
   TSystemDirectory sd("d", dir);
   TList *files = sd.GetListOfFiles();
   if (!files) { printf("Cannot read folder %s\n", dir); return; }
   for (TObject *o : *files) {
      std::string n = o->GetName();
      if (n.size() > ending.size() && n.substr(n.size() - ending.size()) == ending)
         runs.push_back({atof(n.c_str()), n});   // atof stops at the 'V': "2000V_..." -> 2000
   }
   std::sort(runs.begin(), runs.end(), [](const Run &a, const Run &b) { return a.hv < b.hv; });
   runs.erase(std::remove_if(runs.begin(), runs.end(), [](const Run &r) { return r.hv < HV_PLOT_MIN; }), runs.end());
   if (runs.empty()) { printf("No *%s files in %s\n", ending.c_str(), dir); return; }

   gStyle->SetOptStat(0);
   TCanvas *c1 = new TCanvas("cTTS", "TTS", 1000, 650);
   TCanvas *c2 = new TCanvas("cOverlay", "TTS overlay", 1000, 650);
   TLegend *leg2 = new TLegend(0.70, 0.50, 0.89, 0.88);
   FILE *csv = fopen((outDir + "tts_vs_hv.csv").c_str(), "w");
   fprintf(csv, "hv_V,pulses,mean_ns,std_dev_ns\n");
   printf("\n%-8s %8s %10s %10s\n", "HV (V)", "pulses", "mean (ns)", "std (ns)");
   bool first = true;
   TH1D *hFirst = nullptr;   // first overlay histogram (sets the axes)
   double oMax = 0;          // highest overlay bin, so no histogram runs off the top

   for (size_t i = 0; i < runs.size(); i++) {
      std::string path = d + "/" + runs[i].name;
      TFile *f = TFile::Open(path.c_str());
      if (!f || f->IsZombie()) { printf("Cannot open %s\n", path.c_str()); continue; }
      TH1D *h = (TH1D *)f->Get("hTTSAll");
      if (!h) { printf("%s: no hTTSAll (made before pmt_events v3?)\n", runs[i].name.c_str()); f->Close(); continue; }
      h->SetDirectory(nullptr);
      f->Close();
      double m = h->GetMean(), sd = h->GetStdDev();

      // ---- per-file plot ----
      std::string stem = runs[i].name.substr(0, runs[i].name.size() - ending.size());
      c1->cd();
      double lo, hi;
      histRange(h, lo, hi);
      h->GetXaxis()->SetRangeUser(lo, hi);
      h->SetTitle(Form("Time of arrival at 50%% of pulse height, %g V;time of arrival (ns);pulses", runs[i].hv));
      h->SetLineColor(kBlue + 1);
      h->Draw("hist");
      TLegend *le = new TLegend(0.52, 0.80, 0.90, 0.88);
      le->SetTextSize(0.026);
      le->AddEntry(h, Form("#splitline{all pulses (%.0f)}{mean %.2f ns, std dev %.2f ns}", h->GetEntries(), m, sd), "l");
      le->Draw();
      saveLogAndLinear(c1, outDir, "tts_" + stem + ".png");

      // ---- overlay: shifted so each histogram's mean is at 0, normalised ----
      int nb = (int)std::lround(2 * OVERLAY_NS / h->GetBinWidth(1));
      TH1D *ho = new TH1D(Form("hO%zu", i), "Time of arrival at 50% at each HV (shifted to mean, normalised);"
                          "time of arrival - histogram mean (ns);fraction of pulses", nb, -OVERLAY_NS, OVERLAY_NS);
      ho->SetDirectory(nullptr);
      for (int b = 1; b <= h->GetNbinsX(); b++) ho->Fill(h->GetBinCenter(b) - m, h->GetBinContent(b));
      if (ho->Integral() > 0) ho->Scale(1.0 / ho->Integral());
      ho->SetLineColor(gStyle->GetColorPalette(i * (gStyle->GetNumberOfColors() - 1) / std::max<size_t>(1, runs.size() - 1)));
      ho->SetLineWidth(2);
      c2->cd();
      oMax = std::max(oMax, ho->GetMaximum());
      if (first) hFirst = ho;
      ho->Draw(first ? "hist" : "hist same");
      first = false;
      leg2->AddEntry(ho, Form("%g V", runs[i].hv), "l");

      fprintf(csv, "%g,%.0f,%.4f,%.4f\n", runs[i].hv, h->GetEntries(), m, sd);
      printf("%-8g %8.0f %10.3f %10.3f\n", runs[i].hv, h->GetEntries(), m, sd);
   }
   fclose(csv);
   if (first) return;                        // nothing was read
   c2->cd(); leg2->Draw();
   hFirst->SetMaximum(1.1 * oMax);
   saveLogAndLinear(c2, outDir, "tts_overlay.png");
   printf("\nplots and csv -> %s\n", outDir.c_str());
}
