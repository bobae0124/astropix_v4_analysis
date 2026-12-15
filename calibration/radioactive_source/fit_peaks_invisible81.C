// fit_peaks_invisible81.C : Ba-133 81 keV for pixels where the peak is not visible by eye (2026-12-07),
//                           and for the 7 pixels skipped in fit_peaks_legacy.C
//
// For these pixels the Gaussian + linear background fit in fit_peaks_legacy.C cannot separate the 81 keV peak from
// the plateau. Here the background is fitted first on two sidebands, subtracted, and the Gaussian is fitted to the
// residual.
//
// Method (0.25 us bins, no rebinning)
//   31 keV : same as fit_peaks_legacy.C (max bin in [3, 100] us, gaus in peak - 1.75 ... peak + 2.25 us)
//   81 keV : start position m0 per pixel (kPix, by eye / earlier fits), then kNIter iterations of
//            1. background = pol1 fitted only to the sidebands
//                 left  [max(m - kSbOut, mean31 + kTail31 * sigma31), m - kSbIn]   (keeps the 31 keV tail out)
//                 right [m + kSbIn, m + kSbOut]
//               (per-pixel sidebands in kPix override this when given)
//            2. residual = data - background, error = sqrt(data) (+) background fit uncertainty
//            3. peak bin = max of the residual in [m - kSearch, m + kSearch]; Gaussian fits to the residual in
//               peak bin +-5, +-7, +-10 bins (+-3 dropped: window ~ +-1 sigma, sigma biased low); valid = converged, ndf > 0, mean > 1 bin inside the window,
//               0.5 bin <= sigma < half the window, amplitude > 0; the valid fit with chi2/ndf closest to 1 is used
//            4. m = fitted mean
//   unstable81 : 1 = mean spread over the valid windows > kSpreadCut (3 %) of the chosen mean,
//                2 = fewer than 2 valid windows
//
// Outputs (in <outDir>)
//   fit_invisible81.csv          one row per pixel: 31 keV fit, sidebands, background, chosen 81 keV fit, spread, flag
//   fit_invisible81_scan.csv     all windows of the last iteration (valid, chosen)
//   fit_invisible81.root         histograms, residuals, fits
//   png/data/ba133_cXrY_81keV_data.png          data, sideband background, Gaussian + background (zoom on 81 keV)
//   png/residual/ba133_cXrY_81keV_residual.png  data - background, Gaussian fit
//   png/full/<linear|log>/ba133_cXrY_<linear|log>.png  full spectrum: 31 keV fit + 81 keV (Gaussian + sideband bkg, red)
//                                                      + previous 81 keV fit of fit_peaks_legacy.C (magenta dashed, from
//                                                      <legacyRoot>, 4th argument; "" = off)
//   the same full-spectrum plots are also written to <fullDir> (3rd argument, default the 0.25 us legacy png folder,
//   "" = off), replacing the legacy plots of these pixels -> run this macro AFTER fit_peaks_legacy.C
//
// Usage:
//   root -l -b -q 'fit_peaks_invisible81.C+("output/histo/histo_ba133_merged.root", "output/fit_invisible81")'
//   (after fit_peaks_legacy.C ... "output/fit_legacy_0p25us", 1; then python3 make_peak_fit_final.py)
#include <TFile.h>
#include <TH1D.h>
#include <TF1.h>
#include <TGraphErrors.h>
#include <TFitResult.h>
#include <TCanvas.h>
#include <TStyle.h>
#include <TPaveText.h>
#include <TLine.h>
#include <TBox.h>
#include <TSystem.h>
#include <TROOT.h>
#include <TError.h>
#include <TString.h>
#include <fstream>
#include <iostream>
#include <vector>
#include <cmath>
#include <algorithm>

namespace inv81 {
const double kLabel = 0.04, kTitle = 1.1 * kLabel;
const double kSbIn = 2.0, kSbOut = 4.0;   // [us] sideband distance from the peak (inner / outer edge)
const double kTail31 = 3.0;               // left sideband starts at least mean31 + kTail31 * sigma31
const double kSearch = 2.0;               // [us] residual peak search around m
const int kNIter = 3;
const int kWin[] = {5, 7, 10};
const double kSpreadCut = 3.0;            // [%]

// pixel, start position m0 [us]; optional fixed sidebands (lo1, hi1, lo2, hi2) [us], all 0 = automatic;
// optional fixed window win [bins] (0 = scan kWin; with a fixed window the spread is not evaluated)
struct Pix { int c, r; double m0; double sb[4]; int win; };
const Pix kPix[] = {
   {7, 4, 16.0,  {0, 0, 0, 0}, 0},
   {2, 7, 18.5,  {0, 0, 0, 0}, 0},
   {8, 1, 23.9,  {0, 0, 0, 0}, 0},
   {7, 3, 24.4,  {20.0, 21.75, 28.0, 30.0}, 12},   // mean rose with the window: wider fixed window (2026-12-07)
   {1, 0, 44.5,  {0, 0, 0, 0}, 0},
   {10, 8, 15.2, {0, 0, 0, 0}, 0},
   {0, 10, 18.0, {0, 0, 0, 0}, 0},
   {1, 11, 16.2, {0, 0, 0, 0}, 0},
   // pixels skipped in fit_peaks_legacy.C ("no 81 keV peak"); m0 = 1.119 * Am-241 59.5 keV mean (median 81/59.5 ratio)
   {7, 2, 24.67, {0, 0, 0, 0}, 0},
   {3, 7, 19.02, {0, 0, 0, 0}, 0},
   {3, 9, 24.62, {20.75, 22.0, 28.5, 30.5}, 12},    // broad peak: wider window, sidebands moved out
   {8, 2, 23.52, {0, 0, 0, 0}, 0},
   {12, 2, 23.84, {20.0, 21.25, 27.5, 29.5}, 12},   // broad peak: wider window, sidebands moved out (2026-12-07)
   {12, 7, 27.74, {22.5, 24.5, 31.5, 33.5}, 12},    // broad peak: wider window, sidebands moved out
   {14, 5, 19.52, {0, 0, 0, 0}, 0},
   // c7r7: no Ba-133 entries
   // 2026-12-07: peak visible, Gaussian + pol1 background in fit_peaks_legacy.C collapses (bkg -> 0)
   {4, 1, 17.7,  {0, 0, 0, 0}, 0},
};

double MaxBinCenter(TH1 *h, double xmin, double xmax)
{
   int b1 = h->FindBin(xmin), b2 = h->FindBin(xmax), bmax = b1;
   for (int b = b1; b <= b2; b++) if (h->GetBinContent(b) > h->GetBinContent(bmax)) bmax = b;
   return h->GetBinCenter(bmax);
}

bool Valid(TF1 *f, int status, double bw)
{
   double lo = f->GetXmin(), hi = f->GetXmax(), m = f->GetParameter(1), s = f->GetParameter(2);
   return status == 0 && f->GetNDF() > 0 && m > lo + bw && m < hi - bw && s >= 0.5 * bw && s < 0.5 * (hi - lo)
          && f->GetParameter(0) > 0;
}

void StyleAxes(TH1 *h, const char *xt, const char *yt)
{
   h->GetXaxis()->SetTitle(xt); h->GetYaxis()->SetTitle(yt);
   h->GetXaxis()->SetLabelSize(kLabel); h->GetXaxis()->SetTitleSize(kTitle);
   h->GetYaxis()->SetLabelSize(kLabel); h->GetYaxis()->SetTitleSize(kTitle);
   h->GetYaxis()->SetTitleOffset(1.3);
}

TPaveText *Box(int nLines)
{
   const double lineH = 0.052;
   TPaveText *b = new TPaveText(0.50, 0.92 - lineH * nLines, 0.96, 0.92, "NDC");
   b->SetFillColor(kWhite); b->SetBorderSize(1); b->SetTextAlign(12); b->SetTextSize(kLabel); b->SetTextFont(42);
   return b;
}
} // namespace inv81

void fit_peaks_invisible81(const char *baFile = "output/histo/histo_ba133_merged.root", const char *outDir = "output/fit_invisible81",
                           const char *fullDir = "output/fit_legacy_0p25us/png/ba133",
                           const char *legacyRoot = "output/fit_legacy_0p25us/peak_fit_legacy.root")
{
   using namespace inv81;
   gROOT->SetBatch(kTRUE);
   gErrorIgnoreLevel = kWarning;
   gStyle->SetOptStat(0);
   for (auto d : {"", "/png/data", "/png/residual"}) gSystem->mkdir(Form("%s%s", outDir, d), kTRUE);

   TFile *fb = TFile::Open(baFile);
   if (!fb || fb->IsZombie()) { std::cout << "cannot open " << baFile << std::endl; return; }
   // previous 81 keV fit (Gaussian + linear bkg in fit_peaks_legacy.C), drawn for comparison on the full spectrum
   TFile *flg = (legacyRoot && legacyRoot[0]) ? TFile::Open(legacyRoot) : nullptr;
   if (legacyRoot && legacyRoot[0] && (!flg || flg->IsZombie())) { std::cout << "cannot open " << legacyRoot << ", no previous fits drawn" << std::endl; flg = nullptr; }
   std::ofstream csv(Form("%s/fit_invisible81.csv", outDir));
   csv << "col,row,mean31_us,mean31_err_us,sigma31_us,sigma31_err_us,chi2_31,ndf_31,status31,sb_left_lo_us,sb_left_hi_us,sb_right_lo_us,sb_right_hi_us,bkg_p0,bkg_p1,bkg_chi2,bkg_ndf,"
          "win_bins,fit_lo_us,fit_hi_us,mean_us,mean_err_us,sigma_us,sigma_err_us,amplitude,amplitude_err,chi2,ndf,chi2_ndf,"
          "fit_status,n_valid_windows,win_mean_spread_pct,unstable81\n";
   std::ofstream scan(Form("%s/fit_invisible81_scan.csv", outDir));
   scan << "col,row,win_bins,fit_lo_us,fit_hi_us,mean_us,mean_err_us,sigma_us,sigma_err_us,amplitude,chi2,ndf,chi2_ndf,fit_status,valid,chosen\n";
   TFile fout(Form("%s/fit_invisible81.root", outDir), "RECREATE");
   TCanvas *cv = new TCanvas("cv", "", 800, 600);
   cv->SetLeftMargin(0.13); cv->SetRightMargin(0.04); cv->SetTopMargin(0.08);

   std::cout << Form("%-7s %8s %8s %8s %6s %8s %8s", "pixel", "mean31", "mean81", "err", "sigma", "spread%", "unstable") << std::endl;
   for (const auto &P : kPix) {
      const int c = P.c, r = P.r;
      TH1 *h0 = (TH1*)fb->Get(Form("h_totus_c%dr%d", c, r));
      if (!h0) { std::cout << "missing c" << c << "r" << r << std::endl; continue; }
      TH1D *h = (TH1D*)h0->Clone(Form("ba133_c%dr%d", c, r)); h->SetDirectory(nullptr);
      const double bw = h->GetBinWidth(1);

      // 31 keV (as in fit_peaks_legacy.C)
      h->GetXaxis()->SetRangeUser(0, 100);
      double p31 = MaxBinCenter(h, 3, 100);
      TF1 *f31 = new TF1(Form("fit31_c%dr%d", c, r), "gaus", p31 - 1.75, p31 + 2.25);
      int st31 = h->Fit(f31, "RQ0N");
      const double m31 = f31->GetParameter(1), s31 = f31->GetParameter(2);

      double m = P.m0, sb[4] = {0, 0, 0, 0};
      TF1 *bkg = nullptr, *best = nullptr; TH1D *res = nullptr;
      std::vector<TF1*> fs; std::vector<int> ss; std::vector<int> winsUsed; int iBest = -1, nValid = 0; double spread = -1;
      for (int it = 0; it < kNIter; it++) {
         // 1. sideband background
         bool manual = (P.sb[0] != 0 || P.sb[1] != 0 || P.sb[2] != 0 || P.sb[3] != 0);
         if (manual) for (int i = 0; i < 4; i++) sb[i] = P.sb[i];
         else { sb[0] = std::max(m - kSbOut, m31 + kTail31 * s31); sb[1] = m - kSbIn; sb[2] = m + kSbIn; sb[3] = m + kSbOut; }
         TGraphErrors g;
         for (int s = 0; s < 2; s++)
            for (int b = h->FindBin(sb[2 * s] + 1e-6); b <= h->FindBin(sb[2 * s + 1] - 1e-6); b++) {
               g.SetPoint(g.GetN(), h->GetBinCenter(b), h->GetBinContent(b));
               g.SetPointError(g.GetN() - 1, 0, std::max(std::sqrt(h->GetBinContent(b)), 1.));
            }
         delete bkg; bkg = new TF1(Form("bkg81_c%dr%d", c, r), "pol1", 0, 100);
         TFitResultPtr fr = g.Fit(bkg, "Q0NS");
         // 2. residual with errors sqrt(data) (+) background uncertainty
         delete res; res = (TH1D*)h->Clone(Form("res81_c%dr%d", c, r)); res->SetDirectory(nullptr);
         for (int b = 1; b <= res->GetNbinsX(); b++) {
            double x = res->GetBinCenter(b), n = h->GetBinContent(b);
            double vb = fr->CovMatrix(0, 0) + 2 * x * fr->CovMatrix(0, 1) + x * x * fr->CovMatrix(1, 1);
            res->SetBinContent(b, n - bkg->Eval(x));
            res->SetBinError(b, std::sqrt(std::max(n, 1.) + vb));
         }
         // 3. Gaussian window scan on the residual
         for (auto *f : fs) delete f;
         fs.clear(); ss.clear(); iBest = -1;
         int bp = res->FindBin(MaxBinCenter(res, m - kSearch, m + kSearch));
         double dBest = 1e30;
         std::vector<int> wins;
         if (P.win > 0) wins.push_back(P.win); else wins.assign(std::begin(kWin), std::end(kWin));
         winsUsed = wins;
         for (int w : wins) {
            double lo = res->GetBinLowEdge(bp - w), hi = res->GetBinLowEdge(bp + w + 1);
            TF1 *f = new TF1(Form("fit81_w%d_c%dr%d", w, c, r), "gaus", lo, hi);
            f->SetParameters(std::max(res->GetBinContent(bp), 1.), res->GetBinCenter(bp), 0.7);
            f->SetParLimits(0, 0, 10 * h->GetBinContent(bp));
            f->SetParLimits(1, lo, hi);
            f->SetParLimits(2, 0.05, hi - lo);
            int st = res->Fit(f, "RQ0N");
            fs.push_back(f); ss.push_back(st);
            if (Valid(f, st, bw)) {
               double d = std::fabs(f->GetChisquare() / f->GetNDF() - 1);
               if (d < dBest) { dBest = d; iBest = (int)fs.size() - 1; }
            }
         }
         if (iBest < 0) iBest = 0;   // no valid window: +-5 bins, flagged below
         m = fs[iBest]->GetParameter(1);
      }
      // stability over the windows of the last iteration
      double mMin = 1e30, mMax = -1e30; nValid = 0;
      for (size_t i = 0; i < fs.size(); i++) {
         bool v = Valid(fs[i], ss[i], bw);
         if (v) { mMin = std::min(mMin, fs[i]->GetParameter(1)); mMax = std::max(mMax, fs[i]->GetParameter(1)); ++nValid; }
         TF1 *f = fs[i];
         scan << c << "," << r << "," << winsUsed[i] << "," << f->GetXmin() << "," << f->GetXmax() << ","
              << f->GetParameter(1) << "," << f->GetParError(1) << "," << f->GetParameter(2) << "," << f->GetParError(2) << ","
              << f->GetParameter(0) << "," << f->GetChisquare() << "," << f->GetNDF() << ","
              << (f->GetNDF() > 0 ? f->GetChisquare() / f->GetNDF() : -1) << "," << ss[i] << "," << v << "," << ((int)i == iBest) << "\n";
      }
      best = fs[iBest];
      spread = (nValid >= 2) ? 100 * (mMax - mMin) / best->GetParameter(1) : -1;
      int unstable = (spread > kSpreadCut) ? 1 : (winsUsed.size() > 1 && nValid < 2) ? 2 : 0;
      best->SetName(Form("fit81_c%dr%d", c, r));

      csv << c << "," << r << "," << m31 << "," << f31->GetParError(1) << "," << s31 << "," << f31->GetParError(2) << ","
          << f31->GetChisquare() << "," << f31->GetNDF() << "," << st31 << "," << sb[0] << "," << sb[1] << "," << sb[2] << "," << sb[3] << ","
          << bkg->GetParameter(0) << "," << bkg->GetParameter(1) << "," << bkg->GetChisquare() << "," << bkg->GetNDF() << ","
          << winsUsed[iBest] << "," << best->GetXmin() << "," << best->GetXmax() << ","
          << best->GetParameter(1) << "," << best->GetParError(1) << "," << best->GetParameter(2) << "," << best->GetParError(2) << ","
          << best->GetParameter(0) << "," << best->GetParError(0) << "," << best->GetChisquare() << "," << best->GetNDF() << ","
          << (best->GetNDF() > 0 ? best->GetChisquare() / best->GetNDF() : -1) << "," << ss[iBest] << ","
          << nValid << "," << spread << "," << unstable << "\n";
      std::cout << Form("c%dr%-4d %8.3f %8.3f %8.3f %6.2f %8.2f %8d", c, r, m31, best->GetParameter(1), best->GetParError(1),
                        best->GetParameter(2), spread, unstable) << std::endl;

      // total = Gaussian + sideband background, for drawing on the data
      TF1 *tot = new TF1(Form("tot81_c%dr%d", c, r), "gaus(0) + pol1(3)", best->GetXmin(), best->GetXmax());
      tot->SetParameters(best->GetParameter(0), best->GetParameter(1), best->GetParameter(2), bkg->GetParameter(0), bkg->GetParameter(1));
      fout.cd(); h->Write(); res->Write(); f31->Write(); bkg->Write(); best->Write(); tot->Write();

      // previous 81 keV fit (fit_peaks_legacy.C): total and its background line
      TF1 *prev = nullptr, *prevBkg = nullptr;
      if (flg) {
         TF1 *fp = (TF1*)flg->Get(Form("fit81_c%dr%d", c, r));
         if (fp) {
            prev = (TF1*)fp->Clone(Form("prev81_c%dr%d", c, r));
            double lo = prev->GetXmin(), hi = prev->GetXmax();
            prevBkg = new TF1(Form("prevbkg81_c%dr%d", c, r), Form("[0] + ([1] - [0]) * (x - %.6g) / %.6g", lo, hi - lo), lo, hi);
            prevBkg->SetParameters(prev->GetParameter(3), prev->GetParameter(4));
            prev->SetLineColor(kMagenta + 1); prev->SetLineWidth(2); prev->SetNpx(400);
            prevBkg->SetLineColor(kMagenta + 1); prevBkg->SetLineStyle(2); prevBkg->SetLineWidth(2);
         }
      }
      // sideband background line over the sideband span
      TF1 *bkgSpan = (TF1*)bkg->Clone(Form("bkgspan81_c%dr%d", c, r));
      bkgSpan->SetRange(sb[0], sb[3]); bkgSpan->SetLineColor(kRed); bkgSpan->SetLineStyle(2); bkgSpan->SetLineWidth(2);

      // ---- plots (zoom on the 81 keV region)
      const double xlo = std::max(sb[0] - 2, 0.), xhi = sb[3] + 2;
      TString win = TString::Format("#pm%d bins", winsUsed[iBest]);
      TString flag = unstable == 1 ? TString::Format("#color[2]{unstable %.1f%%}", spread)
                   : unstable == 2 ? TString("#color[2]{< 2 valid windows}") : TString("");
      for (int pass = 0; pass < 2; pass++) {
         TH1D *hp = pass == 0 ? h : res;
         hp->SetTitle(Form("Ba-133 c%dr%d 81 keV, %s (%.2g #mus bins)", c, r, pass == 0 ? "sideband bkg" : "data #minus bkg", bw));
         StyleAxes(hp, "ToT [#mus]", Form("Counts / %.2g #mus", bw));
         hp->GetXaxis()->SetRangeUser(xlo, xhi);
         double ymax = -1e30, ymin = 1e30;
         for (int b = hp->FindBin(sb[0]); b <= hp->FindBin(xhi); b++) { ymax = std::max(ymax, hp->GetBinContent(b)); ymin = std::min(ymin, hp->GetBinContent(b)); }
         hp->SetMaximum(pass == 0 ? 1.8 * ymax : ymax + 1.2 * (ymax - std::min(ymin, 0.)));
         hp->SetMinimum(pass == 0 ? 0 : std::min(ymin, 0.) - 0.1 * (ymax - std::min(ymin, 0.)));
         hp->SetLineColor(kBlue + 1);
         cv->cd(); cv->SetLogy(0);
         hp->SetMarkerColor(kBlue + 1); hp->SetMarkerStyle(1);
         hp->Draw(pass == 0 ? "hist" : "e");   // draws the frame and the title
         // sidebands
         std::vector<TBox*> boxes;
         for (int s = 0; s < 2; s++) {
            TBox *bx = new TBox(sb[2 * s], hp->GetMinimum(), sb[2 * s + 1], hp->GetMaximum());
            bx->SetFillColorAlpha(kGreen + 2, 0.12); bx->SetLineWidth(0); bx->Draw(); boxes.push_back(bx);
         }
         hp->Draw(pass == 0 ? "hist same" : "e same");
         gPad->RedrawAxis();
         TLine *zero = nullptr;
         TF1 *bd = nullptr;
         if (pass == 0) {
            bd = (TF1*)bkg->Clone(); bd->SetRange(xlo, xhi); bd->SetLineColor(kGreen + 2); bd->SetLineStyle(2); bd->SetLineWidth(2); bd->Draw("same");
            if (prev) { prev->Draw("same"); prevBkg->Draw("same"); }
            tot->SetLineColor(kRed); tot->SetLineWidth(2); tot->SetNpx(400); tot->Draw("same");
         } else {
            zero = new TLine(xlo, 0, xhi, 0); zero->SetLineStyle(3); zero->Draw();
            best->SetLineColor(kRed); best->SetLineWidth(2); best->SetNpx(400); best->Draw("same");
         }
         TPaveText *bx = Box((flag.Length() ? 6 : 5) + (pass == 0 && prev ? 2 : 0));
         bx->AddText(Form("#bf{81 keV (%s)}  #chi^{2}/ndf %.1f / %d", win.Data(), best->GetChisquare(), best->GetNDF()));
         bx->AddText(Form("Constant  %.4g #pm %.2g", best->GetParameter(0), best->GetParError(0)));
         bx->AddText(Form("Mean  %.3f #pm %.3f #mus", best->GetParameter(1), best->GetParError(1)));
         bx->AddText(Form("Sigma  %.3f #pm %.3f #mus", best->GetParameter(2), best->GetParError(2)));
         if (spread >= 0) bx->AddText(Form("Window spread  %.1f%%", spread));
         else bx->AddText(winsUsed.size() == 1 ? "Fixed window and sidebands" : "Window spread  n/a");
         if (flag.Length()) bx->AddText(flag);
         if (pass == 0 && prev) {
            bx->AddText(Form("#color[%d]{#bf{previous} (gaus + pol1), dashed = bkg}", (int)(kMagenta + 1)));
            bx->AddText(Form("#color[%d]{Mean %.2f #pm %.2f, #sigma %.2f #mus}", (int)(kMagenta + 1),
                             prev->GetParameter(1), prev->GetParError(1), prev->GetParameter(2)));
         }
         bx->Draw();
         const char *sub = pass == 0 ? "data" : "residual";
         cv->SaveAs(Form("%s/png/%s/ba133_c%dr%d_81keV_%s.png", outDir, sub, c, r, sub));
         for (auto *b : boxes) delete b;
         delete bx; delete zero; delete bd;
         hp->SetMaximum(-1111); hp->SetMinimum(-1111);
      }

      // ---- full spectrum in the style of fit_peaks_legacy.C: 31 keV (legacy method) + 81 keV (this method, red)
      //      + previous 81 keV fit from fit_peaks_legacy.C (magenta dashed), if the pixel was fitted there
      h->SetTitle(Form("Ba-133 c%dr%d (%.2g #mus bins)", c, r, bw));
      h->GetXaxis()->SetRangeUser(0, 100);
      h->SetLineColor(kBlue + 1);
      {
         const double lineH = 0.05;
         const int nLines = 10 + (prev ? 2 : 0);
         TPaveText box(0.53, 0.92 - lineH * nLines, 0.96, 0.92, "NDC");
         box.SetFillColor(kWhite); box.SetBorderSize(1); box.SetTextAlign(12); box.SetTextSize(kLabel); box.SetTextFont(42);
         box.AddText(Form("Entries  %.0f", h->GetEntries()));
         box.AddText(Form("#bf{31 keV}  #chi^{2}/ndf %.1f / %d", f31->GetChisquare(), f31->GetNDF()));
         box.AddText(Form("Constant  %.4g #pm %.2g", f31->GetParameter(0), f31->GetParError(0)));
         box.AddText(Form("Mean  %.3f #pm %.3f #mus", f31->GetParameter(1), f31->GetParError(1)));
         box.AddText(Form("Sigma  %.3f #pm %.3f #mus", f31->GetParameter(2), f31->GetParError(2)));
         box.AddText(Form("#bf{81 keV sideband bkg} (%s)", win.Data()));
         box.AddText(Form("#chi^{2}/ndf %.1f / %d", best->GetChisquare(), best->GetNDF()));
         box.AddText(Form("Constant  %.4g #pm %.2g", best->GetParameter(0), best->GetParError(0)));
         box.AddText(Form("Mean  %.3f #pm %.3f #mus", best->GetParameter(1), best->GetParError(1)));
         box.AddText(Form("Sigma  %.3f #pm %.3f #mus", best->GetParameter(2), best->GetParError(2)));
         if (prev) {
            box.AddText("#bf{81 keV previous} (gaus + pol1)");
            box.AddText(Form("Mean %.2f #pm %.2f, #sigma %.2f #mus", prev->GetParameter(1), prev->GetParError(1), prev->GetParameter(2)));
         }
         std::vector<TString> dirs = {Form("%s/png/full", outDir)};
         if (fullDir && fullDir[0]) dirs.push_back(fullDir);
         for (int logy = 0; logy < 2; logy++) {
            cv->cd(); cv->SetLogy(logy);
            h->SetMinimum(logy ? 0.5 : 0);
            h->SetMaximum(logy ? h->GetMaximum() * 20 : h->GetMaximum() * 1.6);
            h->Draw("hist");
            f31->SetLineColor(kRed); f31->SetLineWidth(2); f31->SetNpx(400); f31->Draw("same");
            if (prev) prev->Draw("same");
            tot->SetLineColor(kRed); tot->SetLineWidth(2); tot->SetNpx(400); tot->Draw("same");
            box.Draw();
            const char *sub = logy ? "log" : "linear";
            for (auto &d : dirs) {
               gSystem->mkdir(Form("%s/%s", d.Data(), sub), kTRUE);
               cv->SaveAs(Form("%s/%s/ba133_c%dr%d_%s.png", d.Data(), sub, c, r, sub));
            }
            h->SetMaximum(-1111);
         }
         cv->SetLogy(0);
      }
   }
   fb->Close();
   fout.Close();
   std::cout << "-> " << outDir << "/fit_invisible81.csv" << std::endl;
}
