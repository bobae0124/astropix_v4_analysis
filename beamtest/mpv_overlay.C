// mpv_overlay.C : all-pixel overlays of the 3 GeV electron Landau MPVs (2026-12-15)
//
// (1) mpv_distribution_overlay : per-pixel MPV distributions of the four calibrations (source pol2, injection
//     bilinear, s31, s3) in one plot, same binning as mpv_distribution.C (80 bins, 20-60 keV), one statbox per
//     calibration (name, entries, mean, std dev) stacked at the top-right corner of the frame.
// (2) mpv_on_curves_<s3|s31|injection|source> : calibration curves of all pixels, with each pixel's MPV placed on
//     its own curve, (E, ToT) = (MPV, f(MPV)), plus the calibration points:
//       s3, s31   : scaled bilinear f_s(E) = f(E/a) (scaled_injection.root) + corrected (scaled) injection points
//                   + the radioactive source points used for a (s3: 30.85, 59.5, 81 keV; s31: 30.85 keV; scale_factors.csv)
//       injection : bilinear on the design injection energy (inj_bilinear_fit.root) + injection points
//       source    : pol2 (calib_curve_pol2.root), curves and x axis 28-82 keV, + the 3 source points of the pol2 fit
//     Colors: curves transparent blue, injection points blue circles, source points blue squares, MPVs black.
//     Axes as the overlay_scaled plots (0-170 keV, 0-65 us).
// MPVs: valid Landau-Gauss fits in langaus_fit_results.csv (langaus_fit_beam.C; best scan fit, or fixed_range for c5r3).
//
// Output (in <outDir>): mpv_distribution_overlay, mpv_on_curves_{s3,s31,injection,source} (.png/.pdf)
//
// Usage:
//   root -l -b -q 'mpv_overlay.C+("output/langaus/langaus_fit_results.csv", "../calibration", "output/mpv_overlay")'
#include <TFile.h>
#include <TF1.h>
#include <TH1D.h>
#include <TH1F.h>
#include <TGraphErrors.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <TPaveStats.h>
#include <TStyle.h>
#include <TColor.h>
#include <TSystem.h>
#include <TROOT.h>
#include <TString.h>
#include <fstream>
#include <sstream>
#include <iostream>
#include <vector>
#include <map>
#include <cmath>
#include <algorithm>

namespace mpvOv {
const double kLabel = 0.04, kTitle = 1.1 * kLabel, kLegend = 0.9 * kLabel;
const double kXLo = 0, kXHi = 170, kYLo = 0, kYHi = 65;  // as the overlay_scaled plots
const double kInjMarker = 0.47, kMpvMarker = 0.7, kAlpha = 0.15;
const int kInjColor = kBlue, kSrcColor = kBlue, kMpvColor = kBlack;   // curves: transparent blue
const double kSrcMarker = 0.5;   // source points: filled squares (injection points: small circles)
const double kE[3] = {30.85, 59.5, 81.0};   // source peak energies [keV], as fit_scaled_injection.C
const double kPol2Lo = 28., kPol2Hi = 82.;          // drawn energy range of the pol2 curves [keV]

std::vector<std::string> Split(const std::string &s)
{
   std::vector<std::string> v; std::string x; std::stringstream ss(s);
   while (std::getline(ss, x, ',')) v.push_back(x);
   if (!s.empty() && s.back() == ',') v.push_back("");
   return v;
}

// csv -> rows of column-name -> value
std::vector<std::map<std::string, std::string>> ReadCsv(const char *path)
{
   std::vector<std::map<std::string, std::string>> rows;
   std::ifstream in(path);
   if (!in) { std::cerr << "ERROR: cannot open " << path << "\n"; return rows; }
   std::string line; std::getline(in, line);
   std::vector<std::string> head = Split(line);
   while (std::getline(in, line)) {
      std::vector<std::string> v = Split(line);
      std::map<std::string, std::string> r;
      for (size_t i = 0; i < head.size() && i < v.size(); i++) r[head[i]] = v[i];
      rows.push_back(r);
   }
   return rows;
}
double Num(const std::map<std::string, std::string> &r, const char *k)
{
   auto it = r.find(k);
   return (it == r.end() || it->second.empty()) ? NAN : std::stod(it->second);
}
} // namespace mpvOv

void mpv_overlay(const char *langausCsv = "output/langaus/langaus_fit_results.csv",
                 const char *calibDir = "../calibration",
                 const char *outDir = "output/mpv_overlay")
{
   using namespace mpvOv;
   gROOT->SetBatch(kTRUE);
   gSystem->mkdir(outDir, kTRUE);
   gStyle->SetStatFont(42);

   // ---- MPVs of valid fits: mpv[method][pixel] = (MPV, error)
   std::map<std::string, std::map<std::string, std::pair<double, double>>> mpv;
   for (auto &r : ReadCsv(langausCsv)) {
      if (r["valid"] != "1" || r["mpv_keV"].empty()) continue;
      mpv[r["method"]][r["pixel"]] = {Num(r, "mpv_keV"), Num(r, "mpv_err_keV")};
   }

   TCanvas cv("cv", "", 800, 600);

   // ================= (1) four MPV distributions =================
   {
      cv.SetLeftMargin(0.13); cv.SetRightMargin(0.05); cv.SetTopMargin(0.07); cv.SetBottomMargin(0.12);
      const char *meth[4] = {"source", "injection", "s31", "s3"};
      const char *lab[4]  = {"Source (pol2)", "Injection (bilinear)", "Scaled injection (s31)", "Scaled injection (s3)"};
      const int col[4]    = {kBlack, kGreen + 2, kBlue, kRed};
      TH1D *h[4]; double ymax = 0;
      for (int m = 0; m < 4; m++) {
         h[m] = new TH1D(lab[m], ";MPV [keV];Number of Pixels", 80, 20., 60.);   // name = first statbox line
         h[m]->SetDirectory(nullptr);
         for (auto &p : mpv[meth[m]]) h[m]->Fill(p.second.first);
         h[m]->SetLineColor(col[m]); h[m]->SetLineWidth(2);
         ymax = std::max(ymax, h[m]->GetMaximum());
      }
      for (auto *ax : {h[0]->GetXaxis(), h[0]->GetYaxis()}) { ax->SetLabelSize(kLabel); ax->SetTitleSize(kTitle); }
      h[0]->GetYaxis()->SetTitleOffset(1.2);
      h[0]->SetMinimum(0); h[0]->SetMaximum(1.3 * ymax);
      gStyle->SetOptStat(1111);    // name, entries, mean, std dev
      cv.cd(); cv.Clear();
      for (int m = 0; m < 4; m++) h[m]->Draw(m == 0 ? "hist" : "hist sames");
      cv.Update();
      const double bh = 0.15, y2 = 1 - cv.GetTopMargin();
      for (int m = 0; m < 4; m++) {
         TPaveStats *st = (TPaveStats*)h[m]->GetListOfFunctions()->FindObject("stats");
         if (!st) continue;
         st->SetTextSize(kLabel * 0.8); st->SetTextColor(col[m]); st->SetLineColor(col[m]);
         st->SetFillColor(kWhite); st->SetBorderSize(1);
         st->SetX1NDC(0.67); st->SetX2NDC(1 - cv.GetRightMargin());
         st->SetY2NDC(y2 - m * bh); st->SetY1NDC(y2 - (m + 1) * bh);
      }
      cv.Modified(); cv.Update();
      cv.SaveAs(Form("%s/mpv_distribution_overlay.png", outDir));
      cv.SaveAs(Form("%s/mpv_distribution_overlay.pdf", outDir));
      for (int m = 0; m < 4; m++)
         std::cout << Form("%-24s %3.0f pixels, mean %.2f keV, std dev %.2f keV", lab[m], h[m]->GetEntries(), h[m]->GetMean(), h[m]->GetStdDev()) << std::endl;
   }

   // ================= (2) curves + injection + source + MPV points =================

   // source points: ToT of the 31 / 59.5 / 81 keV peaks (scale_factors.csv)
   std::map<std::string, std::map<std::string, std::string>> sf;
   for (auto &r : ReadCsv(Form("%s/scaled_injection/output/scale_factors.csv", calibDir))) sf[r["pixel"]] = r;
   const char *tot[3] = {"tot31_us", "tot59_us", "tot81_us"}, *totE[3] = {"tot31_err_us", "tot59_err_us", "tot81_err_us"};

   cv.SetLeftMargin(0.12); cv.SetRightMargin(0.04); cv.SetTopMargin(0.08); cv.SetBottomMargin(0.12);
   gStyle->SetOptStat(0);
   const int colCurve = TColor::GetColorTransparent(kBlue, kAlpha);
   struct Cfg { const char *method, *file, *fPrefix, *gPrefix, *xTitle, *curveLab, *injLab; int nSrc; };   // nSrc: source points used
   const Cfg cfg[4] = {
      {"s3", "scaled_injection/output/scaled_injection.root", "f_s3_", "inj_s3_", "Scaled Injection Energy [keV]",
       "Bilinear curve", "Corrected injection points", 3},
      {"s31", "scaled_injection/output/scaled_injection.root", "f_s31_", "inj_s31_", "Scaled Injection Energy [keV]",
       "Bilinear curve", "Corrected injection points", 1},
      {"injection", "injection/output/injection_bilinear/inj_bilinear_fit.root", "bilinear_", "inj_", "Energy [keV]",
       "Bilinear curve", "Injection points", 0},
      {"source", "radioactive_source/output/calib_curve/calib_curve_pol2.root", "pol2_", nullptr, "Energy [keV]",
       "Pol2 curve", nullptr, 3}};
   for (const Cfg &k : cfg) {
      TFile *fin = TFile::Open(Form("%s/%s", calibDir, k.file));
      if (!fin || fin->IsZombie()) { std::cerr << "ERROR: cannot open " << k.file << "\n"; continue; }
      std::vector<TF1*> fs; std::vector<TGraphErrors*> gi, gsrc;
      TGraphErrors *gm = new TGraphErrors();
      for (int c = 0; c < 16; c++) for (int r = 0; r < 13; r++) {
         TString pix = Form("c%dr%d", c, r);
         TF1 *f = (TF1*)fin->Get(Form("%s%s", k.fPrefix, pix.Data()));
         if (!f) continue;
         TGraphErrors *g = k.gPrefix ? (TGraphErrors*)fin->Get(Form("%s%s", k.gPrefix, pix.Data())) : nullptr;
         if (k.gPrefix && !g) continue;
         f->SetLineColor(colCurve); f->SetLineWidth(1); f->SetNpx(400);
         if (!k.gPrefix) f->SetRange(kPol2Lo, kPol2Hi);
         fs.push_back(f);
         if (g) { g->SetMarkerStyle(20); g->SetMarkerSize(kInjMarker); g->SetMarkerColor(kInjColor); g->SetLineColor(kInjColor); gi.push_back(g); }
         // radioactive source points used (s3, source: 31, 59.5, 81 keV; s31: 31 keV) = calib_cXrY of the pol2 fit
         if (k.nSrc > 0 && sf.count(pix.Data())) {
            auto &sr = sf[pix.Data()];
            TGraphErrors *gs = new TGraphErrors();
            for (int i = 0; i < k.nSrc; i++) {
               double t = Num(sr, tot[i]), te = Num(sr, totE[i]);
               if (!std::isfinite(t)) continue;
               int n = gs->GetN(); gs->SetPoint(n, kE[i], t); gs->SetPointError(n, 0, std::isfinite(te) ? te : 0);
            }
            gs->SetMarkerStyle(21); gs->SetMarkerSize(kSrcMarker); gs->SetMarkerColor(kSrcColor); gs->SetLineColor(kSrcColor);
            if (gs->GetN()) gsrc.push_back(gs); else delete gs;
         }
         // MPV on its own curve
         auto it = mpv[k.method].find(pix.Data());
         if (it != mpv[k.method].end()) {
            int n = gm->GetN(); double e = it->second.first;
            gm->SetPoint(n, e, f->Eval(e)); gm->SetPointError(n, std::isfinite(it->second.second) ? it->second.second : 0, 0);
         }
      }
      if (fs.empty()) continue;
      gm->SetMarkerStyle(20); gm->SetMarkerSize(kMpvMarker); gm->SetMarkerColor(kMpvColor); gm->SetLineColor(kMpvColor);

      cv.cd(); cv.Clear();
      const double xlo = k.gPrefix ? kXLo : kPol2Lo, xhi = k.gPrefix ? kXHi : kPol2Hi;   // source: x axis = pol2 range
      TH1F *fr = new TH1F(Form("fr_%s", k.method), "", 100, xlo, xhi);
      fr->SetDirectory(nullptr); fr->SetMinimum(kYLo); fr->SetMaximum(kYHi); fr->SetStats(0);
      fr->GetXaxis()->SetTitle(k.xTitle); fr->GetYaxis()->SetTitle("ToT [#mus]");
      for (auto *ax : {fr->GetXaxis(), fr->GetYaxis()}) { ax->SetLabelSize(kLabel); ax->SetTitleSize(kTitle); }
      fr->GetYaxis()->SetTitleOffset(1.2);
      fr->Draw();
      for (auto *f : fs) f->Draw("same");
      for (auto *g : gi) g->Draw("P same");
      for (auto *g : gsrc) g->Draw("P same");
      gm->Draw("P same");

      TLegend lg(0.15, 0.90 - 0.05 * (2 + (k.injLab ? 1 : 0) + (gsrc.empty() ? 0 : 1)), 0.62, 0.90);
      lg.SetBorderSize(0); lg.SetFillStyle(0); lg.SetTextSize(kLegend); lg.SetTextFont(42); lg.SetMargin(0.11);
      TF1 *fl = (TF1*)fs.front()->Clone(); fl->SetLineColor(kBlue); fl->SetLineWidth(2);
      lg.AddEntry(fl, Form("%s (%zu pixels)", k.curveLab, fs.size()), "l");
      if (k.injLab && !gi.empty()) lg.AddEntry(gi.front(), k.injLab, "p");
      if (!gsrc.empty()) lg.AddEntry(gsrc.front(), k.nSrc == 1 ? "Radioactive source peak (^{133}Ba, 30.85 keV)" : "Radioactive source peaks (^{241}Am, ^{133}Ba)", "p");
      lg.AddEntry(gm, "3 GeV electron MPVs", "p");
      lg.Draw();
      cv.SaveAs(Form("%s/mpv_on_curves_%s.png", outDir, k.method));
      cv.SaveAs(Form("%s/mpv_on_curves_%s.pdf", outDir, k.method));
      std::cout << Form("%-9s: %zu curves, %d MPV points", k.method, fs.size(), gm->GetN()) << std::endl;
      delete fr; delete fl;
   }
   std::cout << "-> " << outDir << std::endl;
}
