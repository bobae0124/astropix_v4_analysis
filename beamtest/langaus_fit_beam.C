// langaus_fit_beam.C : Landau (x) Gaussian fit of the per-pixel 3 GeV electron energy histograms, for each calibration
//                      (2026-12-11)
//
// Fit code taken from 2025KEKbeamtest/v4/langaus_fit_astrov4_s31.C (same as languas_fit_astrov4_3sourceinj.C),
// unchanged: the langau function (ROOT langaus tutorial, MP shift -0.22278298, 100 steps, +-5 sigma), start values
// (Width 2, MP 35, Area entries x bin width, GSigma 3), limits (Width, GSigma 0.1-20; MP 10-81; Area 1-1e9),
// fit option "RBS0QN", no rebinning, fit range [xmin, 81 keV] with xmin scanned over the bin low edges in 25-30 keV,
// valid = status 0 or 1, finite MPV error, 0.2 < Width, GSigma < 19.5, xmin < MPV < 81, smooth curve
// (<= 3 slope changes, non-negative), best = valid fit with the smallest MPV error;
// c5r3: fixed range [25, 80] keV, "fixed_range" in the csv; as in the original the fit is used even if it fails the
// quality cuts (only reported in the reason column), valid when it converged (status 0/1, finite MPV error).
// Histograms with fewer than 10 entries are not fitted (as in the original).
// Changed: loops over the four calibrations; all pixels are written to the csv (fitted or not, with the reason);
// plot style 800x600, axis title = 1.1 x label size, statbox at the top-right corner of the frame.
// MPV = parameter 1 (MP) of the langau function (as compare_all_mpv_relative.py / mpv_relative_difference.C).
//
// Input : beam_energy_hists.root of beam_tot_to_energy.C (h_energy_<method>_cXrY)
// Output (in <outDir>):
//   langaus_fit_results.csv     method, pixel, col, row, entries, fit (best | fixed_range | none), valid, reason,
//                               fit range, status, MPV, Width, GSigma (+errors), chi2, ndf, chi2/ndf
//   langaus_fit_scan.csv        every fit of the xmin scan
//   langaus_fits.root           histogram + best fit TF1 per method and pixel (langaus_<method>_cXrY)
//   png/<method>/langaus_<method>_cXrY.png   per pixel, with the fit statbox
//
// Usage:
//   root -l -b -q 'langaus_fit_beam.C+("output/energy/beam_energy_hists.root", "output/langaus")'
//   optional: rebin factor applied before the fit (default 1 = no rebinning) and one calibration only, e.g.
//   root -l -b -q 'langaus_fit_beam.C+("output/energy_0p25keV/beam_energy_hists.root", "output/langaus_s3_0p50keV", 2, "s3")'
#include <TH1.h>
#include <TH1D.h>
#include <TF1.h>
#include <TFitResult.h>
#include <TFitResultPtr.h>
#include <TFile.h>
#include <TCanvas.h>
#include <TStyle.h>
#include <TMath.h>
#include <TPaveStats.h>
#include <TSystem.h>
#include <TROOT.h>
#include <TString.h>
#include <TLatex.h>
#include <iostream>
#include <fstream>
#include <iomanip>
#include <cmath>
#include <limits>
#include <cstring>

namespace beamLangau {
const double kLabel = 0.04, kTitle = 1.1 * kLabel;
const double kScanMin = 25.0, kScanMax = 30.0, kFitMax = 81.0;
const int kNm = 4;
const char *kMethod[kNm] = {"source", "injection", "s31", "s3"};

// ---- unchanged from langaus_fit_astrov4_s31.C
Double_t langau(Double_t *x, Double_t *p)
{
   const double inv = 0.3989422804014;
   const double shift = -0.22278298;
   const double np = 100.;
   const double sc = 5.;
   double mpc = p[1] - shift * p[0];
   double lo = x[0] - sc * p[3];
   double hi = x[0] + sc * p[3];
   double step = (hi - lo) / np;
   double sum = 0;
   for (int i = 1; i <= np / 2; i++) {
      double xx = lo + (i - .5) * step;
      sum += TMath::Landau(xx, mpc, p[0]) / p[0] * TMath::Gaus(x[0], xx, p[3]);
      xx = hi - (i - .5) * step;
      sum += TMath::Landau(xx, mpc, p[0]) / p[0] * TMath::Gaus(x[0], xx, p[3]);
   }
   return p[2] * step * sum * inv / p[3];
}

struct FitResult {
   TF1 *f = nullptr;
   int status = 999;
   double xmin = 0, xmax = 81;
   double mpv = 0, mpvErr = 999;
   double width = 0, widthErr = 0;
   double gsigma = 0, gsigmaErr = 0;
   bool cutsOK = true;   // fixed range (c5r3): result of the quality cuts, reported only
   double chi2 = 0, chi2ndf = 999;
   int ndf = 0;
   bool valid = false;
};

bool smoothFit(TF1 *f, double xmin, double xmax)
{
   const int n = 500;
   double xprev = xmin, yprev = f->Eval(xprev), prevSlope = 0;
   int slopeChanges = 0;
   if (!std::isfinite(yprev) || yprev < 0) return false;
   for (int i = 1; i < n; i++) {
      double x = xmin + (xmax - xmin) * i / (n - 1);
      double y = f->Eval(x);
      if (!std::isfinite(y) || y < 0) return false;
      double slope = (y - yprev) / (x - xprev);
      if (i > 1 && slope * prevSlope < 0) slopeChanges++;
      prevSlope = slope; xprev = x; yprev = y;
   }
   return slopeChanges <= 3;
}

FitResult tryFit(TH1 *h, const TString &name, double xmin, double xmax)
{
   FitResult R;
   R.xmin = xmin; R.xmax = xmax;
   TF1 *f = new TF1(name, langau, xmin, xmax, 4);
   double area = h->GetEntries() * h->GetBinWidth(1);
   f->SetParameters(2., 35., area, 3.);
   f->SetParNames("Width", "MP", "Area", "GSigma");
   f->SetParLimits(0, 0.1, 20.);
   f->SetParLimits(1, 10., 81.);
   f->SetParLimits(2, 1., 1e9);
   f->SetParLimits(3, 0.1, 20.);
   TFitResultPtr res = h->Fit(f, "RBS0QN");   // original fit options
   R.f = f;
   R.status = (int)res;
   R.mpv = f->GetParameter(1); R.mpvErr = f->GetParError(1);
   R.width = f->GetParameter(0); R.widthErr = f->GetParError(0);
   R.gsigma = f->GetParameter(3); R.gsigmaErr = f->GetParError(3);
   R.chi2 = f->GetChisquare(); R.ndf = f->GetNDF();
   R.chi2ndf = R.ndf > 0 ? R.chi2 / R.ndf : 999.;
   bool statusOK = (R.status == 0 || R.status == 1);
   bool errOK = std::isfinite(R.mpvErr) && R.mpvErr > 0;
   bool chiOK = std::isfinite(R.chi2ndf) && R.chi2ndf > 0;
   bool paramOK = R.width > 0.2 && R.width < 19.5 && R.gsigma > 0.2 && R.gsigma < 19.5 && R.mpv > xmin && R.mpv < xmax;
   R.valid = statusOK && errOK && chiOK && paramOK && smoothFit(f, xmin, xmax);
   return R;
}

void writeScan(std::ofstream &out, const char *m, int c, int r, const FitResult &R)
{
   out << m << ",c" << c << "r" << r << "," << c << "," << r << "," << R.xmin << "," << R.xmax << "," << R.status << ","
       << R.mpv << "," << R.mpvErr << "," << R.width << "," << R.gsigma << "," << R.chi2 << "," << R.ndf << ","
       << R.chi2ndf << "," << R.valid << "\n";
}

FitResult autoFit(TH1 *h, const TString &name, std::ofstream &scan, const char *m, int col, int row, bool &fixedRange)
{
   fixedRange = false;
   if (col == 5 && row == 3) {   // original fixed range for c5r3
      fixedRange = true;
      FitResult R = tryFit(h, name + "_fixed25", 25., 80.);
      writeScan(scan, m, col, row, R);
      // as the original: the fixed-range fit is always used, the quality / shape check is only reported.
      // Kept as valid when the fit converged (status 0 or 1, finite MPV error).
      R.cutsOK = R.valid;
      R.valid = R.f && (R.status == 0 || R.status == 1) && std::isfinite(R.mpvErr) && R.mpvErr > 0;
      return R;
   }
   FitResult best;
   double bestErr = std::numeric_limits<double>::infinity();
   const int startBin = h->GetXaxis()->FindBin(kScanMin), stopBin = h->GetXaxis()->FindBin(kScanMax);
   for (int ibin = startBin; ibin <= stopBin; ibin++) {
      const double xmin = h->GetXaxis()->GetBinLowEdge(ibin);
      if (xmin < kScanMin || xmin >= kFitMax) continue;
      FitResult R = tryFit(h, Form("%s_bin%d", name.Data(), ibin), xmin, kFitMax);
      writeScan(scan, m, col, row, R);
      if (R.valid && R.mpvErr < bestErr) { delete best.f; best = R; bestErr = R.mpvErr; }   // smallest MPV error
      else delete R.f;
   }
   return best;
}
} // namespace beamLangau

void langaus_fit_beam(const char *inFile = "output/energy/beam_energy_hists.root", const char *outDir = "output/langaus",
                      int rebin = 1, const char *only = "")
{
   using namespace beamLangau;
   gROOT->SetBatch(kTRUE);
   TH1::AddDirectory(kFALSE);
   gStyle->SetOptStat(0);
   gStyle->SetOptFit(111);
   gStyle->SetStatFont(42);
   TFile *fin = TFile::Open(inFile);
   if (!fin || fin->IsZombie()) { std::cerr << "ERROR: cannot open " << inFile << "\n"; return; }
   for (int m = 0; m < kNm; m++)
      if (!(only && std::strlen(only) > 0) || TString(only) == kMethod[m]) gSystem->mkdir(Form("%s/png/%s", outDir, kMethod[m]), kTRUE);
   TFile fout(Form("%s/langaus_fits.root", outDir), "RECREATE");
   std::ofstream res(Form("%s/langaus_fit_results.csv", outDir)), scan(Form("%s/langaus_fit_scan.csv", outDir));
   res << std::setprecision(8); scan << std::setprecision(8);
   res << "method,pixel,col,row,entries,fit,valid,reason,fit_min,fit_max,status,mpv_keV,mpv_err_keV,width_keV,width_err_keV,"
          "gsigma_keV,gsigma_err_keV,chi2,ndf,chi2_ndf\n";
   scan << "method,pixel,col,row,fit_min,fit_max,status,mpv_keV,mpv_err_keV,width_keV,gsigma_keV,chi2,ndf,chi2_ndf,valid\n";

   TCanvas *cv = new TCanvas("cv", "", 800, 600);
   cv->SetLeftMargin(0.13); cv->SetRightMargin(0.05); cv->SetBottomMargin(0.12); cv->SetTopMargin(0.07);
   for (int m = 0; m < kNm; m++) {
      if (only && std::strlen(only) > 0 && TString(only) != kMethod[m]) continue;
      int nH = 0, nFit = 0, nValid = 0;
      for (int c = 0; c < 16; c++) for (int r = 0; r < 13; r++) {
         TH1 *hin = (TH1*)fin->Get(Form("h_energy_%s_c%dr%d", kMethod[m], c, r));
         if (!hin) continue;
         nH++;
         TH1 *h = (TH1*)hin->Clone(Form("h_energy_%s_c%dr%d_fit", kMethod[m], c, r));
         h->GetListOfFunctions()->Delete();
         if (rebin > 1) h->Rebin(rebin);
         FitResult R; bool fixedRange = false; TString reason = "";
         if (hin->GetEntries() < 10) reason = "fewer than 10 entries";
         else {
            R = autoFit(h, Form("langaus_%s_c%dr%d", kMethod[m], c, r), scan, kMethod[m], c, r, fixedRange);
            if (!R.f) reason = "no valid fit in the xmin scan";
            else if (fixedRange && !R.valid) reason = "fixed range: fit did not converge";
            else if (fixedRange && !R.cutsOK) reason = "fixed range: quality cuts failed (kept as in the original)";
         }
         res << kMethod[m] << ",c" << c << "r" << r << "," << c << "," << r << "," << hin->GetEntries() << ","
             << (R.f ? (fixedRange ? "fixed_range" : "best") : "none") << "," << (R.f && R.valid) << "," << reason;
         if (R.f) {
            res << "," << R.xmin << "," << R.xmax << "," << R.status << "," << R.mpv << "," << R.mpvErr << "," << R.width
                << "," << R.widthErr << "," << R.gsigma << "," << R.gsigmaErr << "," << R.chi2 << "," << R.ndf << "," << R.chi2ndf;
            nFit++; if (R.valid) nValid++;
         } else res << ",,,,,,,,,,,,";
         res << "\n";

         // ---- plot
         cv->cd(); cv->Clear();
         h->SetTitle(Form("c%dr%d", c, r));
         h->GetXaxis()->SetTitle("Calibrated Energy [keV]"); h->GetYaxis()->SetTitle("Number of Events");
         for (auto *ax : {h->GetXaxis(), h->GetYaxis()}) { ax->SetLabelSize(kLabel); ax->SetTitleSize(kTitle); }
         h->GetXaxis()->SetRangeUser(0, 150);
         h->SetLineColor(kBlack); h->SetStats(R.f != nullptr);
         if (R.f) {
            R.f->SetName(Form("langaus_%s_c%dr%d", kMethod[m], c, r));
            R.f->SetLineColor(kRed); R.f->SetLineWidth(2); R.f->SetNpx(1000);
            h->GetListOfFunctions()->Add(R.f);   // h owns the fit (statbox)
         }
         h->SetMaximum(1.6 * h->GetMaximum());
         h->Draw("HIST");
         if (R.f) R.f->Draw("SAME");
         cv->Modified(); cv->Update();
         if (TPaveStats *st = (TPaveStats*)h->GetListOfFunctions()->FindObject("stats")) {
            st->SetTextSize(kLabel * 0.9);
            st->SetX2NDC(1 - cv->GetRightMargin()); st->SetY2NDC(1 - cv->GetTopMargin());
            st->SetX1NDC(0.58); st->SetY1NDC(1 - cv->GetTopMargin() - 0.30);
         }
         TLatex note; note.SetNDC(); note.SetTextFont(42); note.SetTextSize(kLabel * 0.9);
         if (R.f) note.DrawLatex(0.17, 0.86, Form("Fit Range %.2f-%.0f keV", R.xmin, R.xmax));
         if (reason != "") note.DrawLatex(0.17, R.f ? 0.80 : 0.86, reason);
         cv->Modified(); cv->Update();
         cv->SaveAs(Form("%s/png/%s/langaus_%s_c%dr%d.png", outDir, kMethod[m], kMethod[m], c, r));
         fout.cd(); h->Write(Form("h_energy_%s_c%dr%d", kMethod[m], c, r)); if (R.f) R.f->Write();
         delete h;   // also deletes the fit
      }
      std::cout << kMethod[m] << ": histograms " << nH << ", fitted " << nFit << ", valid " << nValid << std::endl;
   }
   fout.Close(); fin->Close();
   std::cout << "saved " << outDir << "/langaus_fit_results.csv, langaus_fit_scan.csv, langaus_fits.root, png/<method>/" << std::endl;
}
