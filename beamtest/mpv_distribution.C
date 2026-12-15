// mpv_distribution.C : distribution of the per-pixel 3 GeV electron Landau MPV with a Gaussian fit (2026-12-11)
//
// Based on 2025KEKbeamtest/v4/plot_four_mpvdistributions.py (same histogram and fit):
//   histogram 0.25 keV bins (original 0.5 keV), one entry per pixel (MPV = langau parameter 1); range 27-50 keV (original 20-60 keV);
//   Gaussian fit over the histogram range, start values (max, mean, RMS), sigma limited to [1e-6, 400], option "QS0R";
//   statbox: entries + fit (chi2/ndf, probability, constant, mean, sigma).
// Pixels: valid Landau-Gauss fits of the chosen calibration in langaus_fit_results.csv (langaus_fit_beam.C).
// Changed: reads the csv instead of the TF1s; plot style 800x600, axis title = 1.1 x label size, statbox at the
// top-right corner of the frame, no title.
//
// Output (in <outDir>):
//   mpv_distribution_<method>.png/.pdf    histogram + Gaussian fit
//   mpv_distribution_<method>.root        histogram, fit function, fit result
//   mpv_gaussian_<method>.csv             pixels, under/overflow, fit status, mean, sigma (+errors), chi2, ndf
//
// Usage:
//   root -l -b -q 'mpv_distribution.C+("output/langaus/langaus_fit_results.csv", "s3", "output/mpv_distribution")'
#include <TH1D.h>
#include <TF1.h>
#include <TFitResult.h>
#include <TCanvas.h>
#include <TPaveStats.h>
#include <TStyle.h>
#include <TROOT.h>
#include <TSystem.h>
#include <TFile.h>
#include <TString.h>
#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <map>
#include <cmath>
#include <algorithm>

namespace mpvDist {
const double kLabel = 0.04, kTitle = 1.1 * kLabel;
const int kNbins = 92;                     // 0.25 keV bins (original 0.5 keV)
const double kXmin = 27., kXmax = 50.;     // original 20-60 keV, narrowed to 27-50 keV (2026-12-15)

std::vector<std::string> Split(const std::string &s)
{
   std::vector<std::string> v; std::string x; std::stringstream ss(s);
   while (std::getline(ss, x, ',')) v.push_back(x);
   if (!s.empty() && s.back() == ',') v.push_back("");
   return v;
}
} // namespace mpvDist

void mpv_distribution(const char *resultCsv = "output/langaus/langaus_fit_results.csv", const char *method = "s3",
                      const char *outDir = "output/mpv_distribution")
{
   using namespace mpvDist;
   gROOT->SetBatch(kTRUE);
   gSystem->mkdir(outDir, kTRUE);

   // ---- MPVs
   std::ifstream in(resultCsv);
   if (!in) { std::cerr << "ERROR: cannot open " << resultCsv << "\n"; return; }
   std::string line; std::getline(in, line);
   std::vector<std::string> head = Split(line);
   auto idx = [&](const char *n) { return int(std::find(head.begin(), head.end(), n) - head.begin()); };
   const int iM = idx("method"), iV = idx("valid"), iMPV = idx("mpv_keV");
   TH1D *h = new TH1D(Form("h_MPV_%s", method), ";MPV [keV];Number of Pixels", kNbins, kXmin, kXmax);
   h->SetDirectory(nullptr);
   int nInvalid = 0;
   while (std::getline(in, line)) {
      std::vector<std::string> v = Split(line);
      if ((int)v.size() <= iMPV || v[iM] != method) continue;
      if (v[iV] != "1" || v[iMPV].empty()) { nInvalid++; continue; }
      h->Fill(std::stod(v[iMPV]));
   }
   if (h->GetEntries() < 5 || h->GetRMS() <= 0) { std::cerr << "ERROR: too few MPVs for a Gaussian fit\n"; return; }

   // ---- Gaussian fit (as plot_four_mpvdistributions.py)
   TF1 *g = new TF1(Form("f_gaussian_MPV_%s", method), "gaus", kXmin, kXmax);
   g->SetParameters(h->GetMaximum(), h->GetMean(), h->GetRMS());
   g->SetParLimits(2, 1e-6, 400.);
   g->SetLineColor(kRed); g->SetLineWidth(2); g->SetNpx(1000);
   TFitResultPtr res = h->Fit(g, "QS0R");
   const int status = int(res);
   if (status != 0) std::cout << "WARNING: Gaussian fit status " << status << "\n";

   // ---- draw
   gStyle->SetOptStat(10);     // entries
   gStyle->SetOptFit(1111);    // chi2/ndf, probability, parameters with errors
   gStyle->SetStatFont(42);
   TCanvas cv("cv", "", 800, 600);
   cv.SetLeftMargin(0.13); cv.SetRightMargin(0.05); cv.SetTopMargin(0.07); cv.SetBottomMargin(0.12);
   for (auto *ax : {h->GetXaxis(), h->GetYaxis()}) { ax->SetLabelSize(kLabel); ax->SetTitleSize(kTitle); }
   h->GetYaxis()->SetTitleOffset(1.2);
   h->SetLineColor(kBlue); h->SetLineWidth(1);   // as plot_four_mpvdistributions.py
   h->SetMinimum(0);
   h->SetMaximum(1.6 * std::max(h->GetMaximum(), g->GetParameter(0)));   // keep the peak below the statbox
   h->Draw("HIST");
   g->Draw("SAME");
   cv.Update();
   if (TPaveStats *st = (TPaveStats*)h->GetListOfFunctions()->FindObject("stats")) {
      st->SetTextSize(kLabel * 0.9);
      st->SetX2NDC(1 - cv.GetRightMargin()); st->SetY2NDC(1 - cv.GetTopMargin());
      st->SetX1NDC(0.60); st->SetY1NDC(1 - cv.GetTopMargin() - 0.32);
      st->SetFillColor(kWhite); st->SetBorderSize(1);
   }
   cv.Modified(); cv.Update();
   cv.SaveAs(Form("%s/mpv_distribution_%s.png", outDir, method));
   cv.SaveAs(Form("%s/mpv_distribution_%s.pdf", outDir, method));

   TFile fout(Form("%s/mpv_distribution_%s.root", outDir, method), "RECREATE");
   h->Write(); g->Write();
   if (res.Get()) res->Write(Form("gaussian_fit_result_%s", method));
   fout.Close();

   std::ofstream csv(Form("%s/mpv_gaussian_%s.csv", outDir, method));
   csv << "method,pixels,invalid_fits,underflow,overflow,hist_mean_keV,hist_rms_keV,fit_status,mean_keV,mean_err_keV,"
          "sigma_keV,sigma_err_keV,sigma_over_mean,chi2,ndf\n";
   csv << method << "," << h->GetEntries() << "," << nInvalid << "," << h->GetBinContent(0) << "," << h->GetBinContent(kNbins + 1)
       << "," << h->GetMean() << "," << h->GetRMS() << "," << status << "," << g->GetParameter(1) << "," << g->GetParError(1) << ","
       << g->GetParameter(2) << "," << g->GetParError(2) << "," << g->GetParameter(2) / g->GetParameter(1) << ","
       << g->GetChisquare() << "," << g->GetNDF() << "\n";
   std::cout << Form("%s: %d pixels (invalid fits %d, under/overflow %.0f/%.0f) | histogram mean %.3f, RMS %.3f keV | "
                     "Gaussian mean %.3f +- %.3f keV, sigma %.3f +- %.3f keV (sigma/mean %.2f%%), chi2/ndf %.1f/%d, status %d",
                     method, int(h->GetEntries()), nInvalid, h->GetBinContent(0), h->GetBinContent(kNbins + 1), h->GetMean(), h->GetRMS(),
                     g->GetParameter(1), g->GetParError(1), g->GetParameter(2), g->GetParError(2),
                     100 * g->GetParameter(2) / g->GetParameter(1), g->GetChisquare(), g->GetNDF(), status) << std::endl;
}
