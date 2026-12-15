// fit_peaks_legacy.C : per-pixel Gaussian fits of the source peaks with the EXISTING method
//   Am-241 59.5 keV            <- v4/analysis/gaus_pixel_fit_indiv.C   (2026-02-24)
//   Ba-133 31 keV and 81 keV   <- v4/analysis/ba133_pixel_fit_indiv.C  (2026-02-24)
//
// Same algorithm, cuts, fit ranges and per-pixel manual ranges as the originals. Changes:
//  - input: merged histograms from csv_to_root.C (0.25 us bins) -> Rebin(2) = 0.5 us bins (default, 4th argument),
//    identical bin edges to the original input (0.1 us bins, Rebin(5))
//  - Ba-133 input = all 3 runs merged (the original read only the 0213 run)
//  - all columns in one call (no exe.sh / baexe.sh loop); outputs in <outDir>, pixel names cXrY
//  - fit option "RQ" (quiet), results in one CSV
//
// Method
//   Am 59.5 keV : search the maximum bin in [mean + 2*stddev (0-100 us range), 100 us];
//                 fit range = peak - 1.75 ... peak + 2.25 us (manual exceptions below)
//   Ba 31 keV   : maximum bin in [3, 100] us; fit range = peak - 1.75 ... peak + 2.25 us
//   Ba 81 keV   : maximum bin in [mean31 + 5*sigma31, 100] us; fit range = peak - 1.25 ... peak + 1.75 us
//                 (manual exceptions below). The original skipped 7 pixels without a visible 81 keV peak
//                 (c7r2, c3r7, c3r9, c8r2, c12r2, c12r7, c14r5); since 2026-12-07 they are fitted like all others
//                 (31 keV here, 81 keV from fit_peaks_invisible81.C, which replaces them in make_peak_fit_final.py)
//   Ba 81 keV, 0.25 us bins (rebin = 1, 2026-12-07): same peak search, then Gaussian + linear background
//                 (parametrized by its values at the window edges, both >= 0) fits in
//                 peak bin +-3, +-5, +-7, +-10 bins; among the valid fits (Valid81: converged, mean > 1 bin inside the
//                 window, 0.5 bin <= sigma < half the window) the one with chi2/ndf closest to 1 is used, the manual ranges are not applied (per-pixel fixed windows: kBa81WinOverride).
//                 unstable81 = 1 if the mean spread over the valid windows is > kSpreadCut81 (3 %) of the chosen mean,
//                 2 if fewer than 2 windows give a valid fit.
//                 All windows -> <outDir>/ba81_window_scan.csv (chosen = 1 for the one used)
//
// Usage:
//   root -l -b -q 'fit_peaks_legacy.C+("output/histo/histo_am241_merged.root", "output/histo/histo_ba133_merged.root", "output/fit_legacy")'
//   same method without rebinning (0.25 us bins): add 1 as 4th argument
//   root -l -b -q 'fit_peaks_legacy.C+("output/histo/histo_am241_merged.root", "output/histo/histo_ba133_merged.root", "output/fit_legacy_0p25us", 1)'
#include <TFile.h>
#include <TH1D.h>
#include <TF1.h>
#include <TCanvas.h>
#include <TStyle.h>
#include <TPaveText.h>
#include <TSystem.h>
#include <TROOT.h>
#include <TError.h>
#include <fstream>
#include <iostream>
#include <map>
#include <cmath>
#include <algorithm>
#include <set>
#include <utility>
#include <vector>
#include <TString.h>

namespace legacy {
const int kNCol = 16, kNRow = 13;
const double kLabel = 0.04, kTitle = 1.1 * kLabel;

// per-pixel manual fit range: 'R' = relative to the peak bin center, 'A' = absolute [us], 'N' = keep default
struct Range { int c, r; char loT; double lo; char hiT; double hi; };

// copied from gaus_pixel_fit_indiv.C (fr1, fr2)
const Range kAmRanges[] = {
   {1,0,'R',-3.75,'R',3.25}, {1,11,'R',-1.25,'R',2.75}, {2,7,'N',0,'R',3.75}, {2,8,'R',-1.25,'R',2.75},
   {3,4,'N',0,'R',5.25}, {3,6,'R',-1.25,'R',5.25}, {3,7,'N',0,'R',5.25}, {3,9,'R',-4.25,'R',5.25},
   {6,12,'R',-1.75,'R',3.75}, {6,2,'R',-1.25,'R',3.75}, {6,4,'R',-1.25,'R',3.75}, {7,2,'R',-2.25,'R',3.75},
   {7,3,'N',0,'R',3.75}, {7,4,'N',0,'R',3.75}, {7,5,'N',0,'R',3.75}, {7,7,'A',14.0,'A',18.0},
   {7,9,'R',-2.75,'R',3.75}, {8,1,'N',0,'R',3.75}, {8,2,'R',-3.25,'R',3.75}, {9,10,'N',0,'R',3.75},
   {9,6,'N',0,'R',3.75}, {9,7,'N',0,'R',3.75}, {9,9,'R',-1.25,'R',3.75}, {12,2,'R',-2.25,'R',3.75},
   {12,3,'R',-2.25,'R',3.75}, {12,5,'R',-1.25,'R',3.75}, {12,7,'R',-4.25,'R',3.75}, {13,1,'R',-1.25,'N',0},
   {13,5,'N',0,'R',3.75}, {13,9,'R',-1.25,'N',0}, {14,10,'R',-1.25,'N',0}
};
// copied from ba133_pixel_fit_indiv.C (fr811, fr812), 81 keV only
const Range kBa81Ranges[] = {
   {0,1,'R',-1.75,'N',0}, {0,4,'R',-1.75,'N',0}, {0,5,'R',-1.75,'N',0}, {0,8,'R',-1.75,'R',1.25},
   {0,9,'N',0,'R',1.25}, {0,10,'N',0,'R',2.25}, {1,0,'R',-1.75,'R',2.25}, {1,6,'R',-1.75,'N',0},
   {2,0,'N',0,'R',1.25}, {2,1,'N',0,'R',2.25}, {2,4,'N',0,'R',1.25}, {2,7,'R',-2.25,'R',1.25},
   {3,10,'R',-1.75,'N',0}, {3,3,'N',0,'R',1.25}, {3,5,'R',-1.75,'R',1.25}, {3,7,'R',-2.25,'R',1.25},
   {3,8,'N',0,'R',1.25}, {4,1,'N',0,'R',2.25}, {4,2,'N',0,'R',0.75}, {4,3,'A',16.0,'A',19.0},
   {4,6,'N',0,'R',1.25}, {4,8,'N',0,'R',1.25}, {5,0,'R',-1.75,'R',1.25}, {5,1,'N',0,'R',1.25},
   {5,11,'N',0,'R',1.25}, {5,12,'R',-1.75,'R',1.25}, {5,2,'R',-1.75,'R',1.25}, {5,3,'R',-1.75,'R',1.25},
   {5,5,'R',-1.25,'R',1.25}, {5,6,'R',-1.75,'R',1.25}, {5,7,'R',-1.25,'R',2.75}, {5,9,'R',-1.75,'R',1.25},
   {6,10,'N',0,'R',1.25}, {6,3,'N',0,'R',1.25}, {6,4,'N',0,'R',2.25}, {6,6,'N',0,'R',1.25},
   {6,7,'N',0,'R',0.75}, {7,0,'R',-1.75,'R',1.25}, {7,1,'N',0,'R',1.25}, {7,8,'N',0,'R',1.25},
   {7,10,'N',0,'R',1.25}, {7,11,'R',-1.75,'R',1.25}, {7,12,'N',0,'R',1.25}, {7,3,'N',0,'R',2.25},
   {7,5,'R',-1.75,'N',0}, {7,6,'R',-1.75,'R',1.25}, {8,0,'R',-1.75,'R',1.25}, {8,11,'R',-1.75,'R',1.25},
   {8,12,'R',-1.75,'R',1.25}, {8,4,'R',-1.75,'R',1.25}, {8,7,'R',-1.75,'R',1.25}, {8,9,'R',-1.75,'R',1.25},
   {9,0,'N',0,'R',0.75}, {9,1,'N',0,'R',1.25}, {9,10,'R',-1.75,'N',0}, {9,12,'N',0,'R',1.25},
   {10,0,'R',-1.75,'R',0.75}, {10,1,'N',0,'R',1.25}, {10,8,'N',0,'R',2.25}, {10,10,'N',0,'R',1.25},
   {10,11,'N',0,'R',1.25}, {10,3,'N',0,'R',1.25}, {10,4,'R',-1.75,'R',1.25}, {10,5,'R',-1.75,'R',1.25},
   {10,9,'N',0,'R',1.25}, {11,9,'R',-1.75,'N',0}, {11,11,'R',-1.75,'N',0}, {11,4,'R',-1.75,'R',1.25},
   {12,0,'R',-1.75,'N',0}, {12,3,'R',-1.75,'N',0}, {12,5,'N',0,'R',2.25}, {12,9,'N',0,'R',2.25},
   {13,4,'R',-1.75,'R',2.75}, {13,5,'R',-1.75,'N',0}, {13,6,'R',-2.25,'R',1.25}
};
// ba133_pixel_fit_indiv.C: "no 81 keV peak" -> pixel skipped
// 0.25 us bins, 81 keV: per-pixel fixed window {bins below, bins above the peak bin} instead of the scan
const std::map<std::pair<int,int>, std::pair<int,int>> kBa81WinOverride = {
   // chosen by eye, 2026-12-07
   {{0,11}, {3,5}}, {{10,4}, {4,4}}, {{15,6}, {5,7}},
   // wider on both sides (+3 bins)
   {{0,10}, {8,8}}, {{9,1}, {6,6}}, {{9,10}, {6,6}},
   // wider on the right (+2 bins)
   {{0,4}, {5,7}}, {{11,10}, {5,9}}, {{12,11}, {5,9}}, {{12,12}, {7,11}}, {{13,4}, {5,9}}, {{1,4}, {5,9}}, {{1,5}, {7,9}},
   {{2,1}, {5,9}}, {{3,6}, {5,7}}, {{6,4}, {7,11}}, {{8,0}, {3,5}}, {{8,3}, {5,7}}, {{9,3}, {7,9}},
   // wider on both sides (+2 bins)
   {{11,9}, {5,5}}, {{15,2}, {7,7}},
   // wider on the left (+2 bins)
   {{13,6}, {7,5}}, {{8,9}, {5,3}},
   // 2026-12-07 round 3: c11r10, c12r11, c12r12, c13r4, c1r4, c2r1, c6r4 another +2 bins on the right (above); c7r5 +-9
   {{7,5}, {9,9}},
   // c6r12: only the +-10 window converges, peak visible -> fixed
   {{6,12}, {10,10}}
};
const double kSpreadCut81 = 3.0;   // [%] mean spread over the scan windows above which the pixel is flagged unstable
// (former kBaSkip of ba133_pixel_fit_indiv.C removed 2026-12-07, see header)

// 81 keV scan fit usable: converged, ndf > 0, mean at least 1 bin inside the window,
// sigma >= half a bin and below half the window width (i.e. not stuck at a limit, not a single-bin spike)
bool Valid81(TF1 *f, int status, double bw)
{
   double lo = f->GetXmin(), hi = f->GetXmax(), m = f->GetParameter(1), s = f->GetParameter(2);
   return status == 0 && f->GetNDF() > 0 && m > lo + bw && m < hi - bw && s >= 0.5 * bw && s < 0.5 * (hi - lo)
          && f->GetParameter(0) > 0;
}

template <size_t N>
void ApplyRange(const Range (&tab)[N], int c, int r, double peak, double &lo, double &hi)
{
   for (const auto &x : tab) {
      if (x.c != c || x.r != r) continue;
      if (x.loT == 'R') lo = peak + x.lo; else if (x.loT == 'A') lo = x.lo;
      if (x.hiT == 'R') hi = peak + x.hi; else if (x.hiT == 'A') hi = x.hi;
      return;
   }
}

double MaxBinCenter(TH1 *h, double xmin, double xmax)
{
   int b1 = h->FindBin(xmin), b2 = h->FindBin(xmax), bmax = -1;
   double ymax = -1;
   for (int b = b1; b <= b2; b++) if (h->GetBinContent(b) > ymax) { ymax = h->GetBinContent(b); bmax = b; }
   return h->GetBinCenter(bmax);
}

void WriteRow(std::ofstream &o, const char *src, const char *peak, int c, int r, TF1 *f, int status,
              std::pair<int,int> win = {-1, -1}, double spread = -1, int unstable = 0)
{
   o << src << "," << peak << "," << c << "," << r << ","
     << f->GetParameter(1) << "," << f->GetParError(1) << "," << f->GetParameter(2) << "," << f->GetParError(2) << ","
     << f->GetParameter(0) << "," << f->GetChisquare() << "," << f->GetNDF() << ","
     << (f->GetNDF() > 0 ? f->GetChisquare() / f->GetNDF() : -1) << ","
     << f->GetXmin() << "," << f->GetXmax() << "," << status << "," << win.first << "," << win.second << "," << spread << "," << unstable << "\n";
}

// per-pixel plot like the original macros: histogram, Gaussian fit(s), box with Entries and fit results
void SavePixelPlot(TCanvas *cv, TH1 *h, const std::vector<TF1*> &fits, const std::vector<TString> &names,
                   const TString &title, const TString &dir, const TString &name)
{
   h->SetTitle(title);
   h->GetXaxis()->SetTitle("ToT [#mus]");
   h->GetYaxis()->SetTitle(Form("Counts / %.2g #mus", h->GetBinWidth(1)));
   h->GetXaxis()->SetLabelSize(kLabel); h->GetXaxis()->SetTitleSize(kTitle);
   h->GetYaxis()->SetLabelSize(kLabel); h->GetYaxis()->SetTitleSize(kTitle);
   h->GetYaxis()->SetTitleOffset(1.3);
   h->GetXaxis()->SetRangeUser(0, 100);
   h->SetLineColor(kBlue + 1);
   const double lineH = 0.052;
   int nLines = 1 + 4 * (int)fits.size();
   TPaveText box(0.58, 0.92 - lineH * nLines, 0.96, 0.92, "NDC");
   box.SetFillColor(kWhite); box.SetBorderSize(1); box.SetTextAlign(12); box.SetTextSize(kLabel); box.SetTextFont(42);
   box.AddText(Form("Entries  %.0f", h->GetEntries()));
   for (size_t i = 0; i < fits.size(); i++) {
      TF1 *f = fits[i];
      box.AddText(Form("#bf{%s}  #chi^{2}/ndf %.1f / %d", names[i].Data(), f->GetChisquare(), f->GetNDF()));
      box.AddText(Form("Constant  %.4g #pm %.2g", f->GetParameter(0), f->GetParError(0)));
      box.AddText(Form("Mean  %.3f #pm %.3f #mus", f->GetParameter(1), f->GetParError(1)));
      box.AddText(Form("Sigma  %.3f #pm %.3f #mus", f->GetParameter(2), f->GetParError(2)));
   }
   for (int logy = 0; logy < 2; logy++) {
      cv->cd(); cv->SetLogy(logy);
      h->SetMinimum(logy ? 0.5 : 0);
      h->SetMaximum(logy ? h->GetMaximum() * 20 : h->GetMaximum() * 1.6);   // room for the box
      h->Draw("hist");
      for (auto *f : fits) { f->SetLineColor(kRed); f->SetLineWidth(2); f->SetNpx(400); f->Draw("same"); }
      box.Draw();
      const char *sub = logy ? "log" : "linear";
      cv->SaveAs(Form("%s/%s/%s_%s.png", dir.Data(), sub, name.Data(), sub));
      h->SetMaximum(-1111);
   }
}
} // namespace legacy

void fit_peaks_legacy(const char *amFile, const char *baFile, const char *outDir = "output/fit_legacy", int rebin = 2)
{
   using namespace legacy;
   gROOT->SetBatch(kTRUE);
   gErrorIgnoreLevel = kWarning;
   gStyle->SetOptStat(0);
   for (auto d : {"", "/png/am241/linear", "/png/am241/log", "/png/ba133/linear", "/png/ba133/log"})
      gSystem->mkdir(Form("%s%s", outDir, d), kTRUE);

   std::ofstream csv(Form("%s/peak_fit_legacy.csv", outDir));
   csv << "source,peak_keV,col,row,mean_us,mean_err_us,sigma_us,sigma_err_us,amplitude,chi2,ndf,chi2_ndf,fit_lo_us,fit_hi_us,fit_status,"
          "win_lo_bins,win_hi_bins,win_mean_spread_pct,unstable81\n";
   // win_lo/hi_bins: 81 keV window in bins below/above the peak bin (-1 = fixed us range / manual range)
   // win_mean_spread_pct: (max - min) mean over the valid scan windows / chosen mean [%] (-1 = not evaluated)
   // unstable81: 0 = ok, 1 = win_mean_spread_pct > kSpreadCut81, 2 = fewer than 2 valid scan windows (spread not evaluated)
   const bool scan81 = (rebin == 1);
   const int kWin81[] = {3, 5, 7, 10};
   std::ofstream scan;
   if (scan81) {
      scan.open(Form("%s/ba81_window_scan.csv", outDir));
      scan << "col,row,win_lo_bins,win_hi_bins,fit_lo_us,fit_hi_us,mean_us,mean_err_us,sigma_us,sigma_err_us,bkg_at_lo,bkg_at_hi,chi2,ndf,chi2_ndf,fit_status,valid,chosen\n";
   }
   TFile fout(Form("%s/peak_fit_legacy.root", outDir), "RECREATE");
   TCanvas *cv = new TCanvas("cv", "", 800, 600);
   cv->SetLeftMargin(0.13); cv->SetRightMargin(0.04); cv->SetTopMargin(0.08);

   // ---------------- Am-241 59.5 keV
   TFile *fa = TFile::Open(amFile);
   if (!fa || fa->IsZombie()) { std::cout << "cannot open " << amFile << std::endl; return; }
   int nAm = 0;
   for (int c = 0; c < kNCol; c++) for (int r = 0; r < kNRow; r++) {
      TH1 *h0 = (TH1*)fa->Get(Form("h_totus_c%dr%d", c, r));
      if (!h0) continue;
      TH1 *h = (TH1*)h0->Rebin(rebin, Form("am241_c%dr%d", c, r)); h->SetDirectory(nullptr);
      if (h->GetEntries() < 10) continue;
      h->GetXaxis()->SetRangeUser(0, 100);
      double peak = MaxBinCenter(h, h->GetMean() + 2 * h->GetStdDev(), 100);
      double lo = peak - 1.75, hi = peak + 2.25;
      ApplyRange(kAmRanges, c, r, peak, lo, hi);
      TF1 *fn = new TF1(Form("fit59_c%dr%d", c, r), "gaus", lo, hi);
      int st = h->Fit(fn, "RQ0");
      WriteRow(csv, "am241", "59.5", c, r, fn, st); ++nAm;
      fout.cd(); h->Write(); fn->Write();
      SavePixelPlot(cv, h, {fn}, {"59.5 keV"}, Form("Am-241 c%dr%d (legacy fit, %.2g #mus bins)", c, r, h->GetBinWidth(1)), Form("%s/png/am241", outDir), Form("am241_c%dr%d", c, r));
   }
   fa->Close();

   // ---------------- Ba-133 31 / 81 keV
   TFile *fb = TFile::Open(baFile);
   if (!fb || fb->IsZombie()) { std::cout << "cannot open " << baFile << std::endl; return; }
   int nBa = 0, nUnstable = 0;
   for (int c = 0; c < kNCol; c++) for (int r = 0; r < kNRow; r++) {
      TH1 *h0 = (TH1*)fb->Get(Form("h_totus_c%dr%d", c, r));
      if (!h0) continue;
      TH1 *h = (TH1*)h0->Rebin(rebin, Form("ba133_c%dr%d", c, r)); h->SetDirectory(nullptr);
      if (h->GetEntries() < 300) continue;
      h->GetXaxis()->SetRangeUser(0, 100);
      double p31 = MaxBinCenter(h, 3, 100);
      TF1 *f31 = new TF1(Form("fit31_c%dr%d", c, r), "gaus", p31 - 1.75, p31 + 2.25);
      int s31 = h->Fit(f31, "RQ0");
      double p81 = MaxBinCenter(h, f31->GetParameter(1) + 5 * f31->GetParameter(2), 100);
      TF1 *f81 = nullptr; int s81 = -1, unstable81 = 0; std::pair<int,int> w81 = {-1, -1}; double spread81 = -1;
      if (!scan81) {
         double lo = p81 - 1.25, hi = p81 + 1.75;
         ApplyRange(kBa81Ranges, c, r, p81, lo, hi);
         f81 = new TF1(Form("fit81_c%dr%d", c, r), "gaus", lo, hi);
         s81 = h->Fit(f81, "RQ0+");
      } else {
         // window scan: peak bin -lo ... +hi bins, Gaussian + linear background (>= 0 at both window edges), keep the valid fit (Valid81) with chi2/ndf closest to 1
         int bp = h->FindBin(p81);
         std::vector<std::pair<int,int>> wins;
         auto ov = kBa81WinOverride.find({c, r});
         if (ov != kBa81WinOverride.end()) wins.push_back(ov->second);
         else for (int w : kWin81) wins.push_back({w, w});
         std::vector<TF1*> fs; std::vector<int> ss; int best = -1; double dBest = 1e30;
         for (auto &w : wins) {
            double lo = h->GetBinLowEdge(bp - w.first), hi = h->GetBinLowEdge(bp + w.second + 1);
            // background = straight line through (lo, [3]) and (hi, [4]); both >= 0
            TF1 *f = new TF1(Form("fit81_w%d_%d_c%dr%d", w.first, w.second, c, r),
                             Form("gaus(0) + [3] + ([4] - [3]) * (x - %.6g) / %.6g", lo, hi - lo), lo, hi);
            // start values: straight line through the first / last 2 bins of the window, Gaussian = excess at the peak bin
            int b1 = bp - w.first, b2 = bp + w.second;
            double y1 = 0.5 * (h->GetBinContent(b1) + h->GetBinContent(b1 + 1)), x1 = 0.5 * (h->GetBinCenter(b1) + h->GetBinCenter(b1 + 1));
            double y2 = 0.5 * (h->GetBinContent(b2) + h->GetBinContent(b2 - 1)), x2 = 0.5 * (h->GetBinCenter(b2) + h->GetBinCenter(b2 - 1));
            double slope = (x2 > x1) ? (y2 - y1) / (x2 - x1) : 0, icpt = y1 - slope * x1;
            double amp = std::max(h->GetBinContent(bp) - (icpt + slope * p81), 0.1 * h->GetBinContent(bp));
            f->SetParameters(amp, p81, 1.0, std::max(icpt + slope * lo, 0.), std::max(icpt + slope * hi, 0.));
            f->SetParLimits(3, 0, 10 * h->GetBinContent(bp));
            f->SetParLimits(4, 0, 10 * h->GetBinContent(bp));
            f->SetParLimits(0, 0, 10 * h->GetBinContent(bp));
            f->SetParLimits(1, lo, hi);
            f->SetParLimits(2, 0.05, hi - lo);
            int st = h->Fit(f, "RQ0N");   // N: do not attach the trial fits to the histogram
            fs.push_back(f); ss.push_back(st);
            if (Valid81(f, st, h->GetBinWidth(1))) {
               double d = std::fabs(f->GetChisquare() / f->GetNDF() - 1);
               if (d < dBest) { dBest = d; best = (int)fs.size() - 1; }
            }
         }
         if (best < 0) best = (wins.size() > 1) ? 1 : 0;   // no valid fit: fall back to +-5 bins (status != 0 is kept in the CSV)
         // stability: spread of the mean over the valid windows, relative to the chosen mean
         double mMin = 1e30, mMax = -1e30; int nValid = 0;
         for (size_t i = 0; i < fs.size(); i++) {
            if (!Valid81(fs[i], ss[i], h->GetBinWidth(1))) continue;
            mMin = std::min(mMin, fs[i]->GetParameter(1)); mMax = std::max(mMax, fs[i]->GetParameter(1)); ++nValid;
         }
         spread81 = (nValid >= 2) ? 100 * (mMax - mMin) / fs[best]->GetParameter(1) : -1;
         unstable81 = (spread81 > kSpreadCut81) ? 1 : (wins.size() > 1 && nValid < 2) ? 2 : 0;
         for (size_t i = 0; i < fs.size(); i++) {
            TF1 *f = fs[i];
            scan << c << "," << r << "," << wins[i].first << "," << wins[i].second << "," << f->GetXmin() << "," << f->GetXmax() << ","
                 << f->GetParameter(1) << "," << f->GetParError(1) << "," << f->GetParameter(2) << "," << f->GetParError(2) << ","
                 << f->GetParameter(3) << "," << f->GetParameter(4) << ","
                 << f->GetChisquare() << "," << f->GetNDF() << "," << (f->GetNDF() > 0 ? f->GetChisquare() / f->GetNDF() : -1) << ","
                 << ss[i] << "," << Valid81(f, ss[i], h->GetBinWidth(1)) << "," << ((int)i == best) << "\n";
         }
         f81 = fs[best]; s81 = ss[best]; w81 = wins[best];
         f81->SetName(Form("fit81_c%dr%d", c, r));
         for (size_t i = 0; i < fs.size(); i++) if ((int)i != best) delete fs[i];
         TF1 *fc = (TF1*)f81->Clone(); fc->SetBit(TF1::kNotDraw); h->GetListOfFunctions()->Add(fc);   // as "RQ0+"
      }
      WriteRow(csv, "ba133", "31", c, r, f31, s31);
      WriteRow(csv, "ba133", "81", c, r, f81, s81, w81, spread81, unstable81); ++nBa; nUnstable += (unstable81 > 0);
      fout.cd(); h->Write(); f31->Write(); f81->Write();
      TString n81 = "81 keV";
      if (w81.first >= 0) n81 = (w81.first == w81.second) ? TString::Format("81 keV (#pm%d bins)", w81.first)
                                                          : TString::Format("81 keV (#minus%d/+%d bins)", w81.first, w81.second);
      if (unstable81 == 1) n81 += TString::Format(" #color[2]{unstable %.1f%%}", spread81);
      if (unstable81 == 2) n81 += " #color[2]{< 2 valid windows}";
      SavePixelPlot(cv, h, {f31, f81}, {"31 keV", n81}, Form("Ba-133 c%dr%d (legacy fit, %.2g #mus bins)", c, r, h->GetBinWidth(1)), Form("%s/png/ba133", outDir), Form("ba133_c%dr%d", c, r));
   }
   fb->Close();
   fout.Close();
   std::cout << "[legacy] Am-241 59.5 keV fitted pixels: " << nAm << " | Ba-133 31+81 keV fitted pixels: " << nBa
             << (scan81 ? Form(" (81 keV unstable: %d)", nUnstable) : "") << " -> " << outDir << "/peak_fit_legacy.csv" << std::endl;
}
