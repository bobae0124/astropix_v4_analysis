// mpv_mean_sigma.C : Gaussian mean +- 1 sigma of the per-pixel MPV distribution for the four calibrations (2026-12-15)
//
// Input : mpv_gaussian_<method>.csv of mpv_distribution.C (Gaussian fit of the per-pixel MPV distribution)
// Plot  : x = calibration method, y = Gaussian mean, error bar = Gaussian sigma (+-1 sigma), values written above
// Output (in <dir>): mpv_mean_sigma_methods.png/.pdf
//
// Usage:
//   root -l -b -q 'mpv_mean_sigma.C+("output/mpv_distribution")'
#include <TH1F.h>
#include <TGraphErrors.h>
#include <TCanvas.h>
#include <TLatex.h>
#include <TStyle.h>
#include <TROOT.h>
#include <TString.h>
#include <fstream>
#include <sstream>
#include <iostream>
#include <vector>
#include <algorithm>
#include <cmath>

void mpv_mean_sigma(const char *dir = "output/mpv_distribution")
{
   gROOT->SetBatch(kTRUE);
   const double kLabel = 0.04, kTitle = 1.1 * kLabel;
   const int kNm = 4;
   const char *meth[kNm] = {"source", "injection", "s31", "s3"};
   const char *lab[kNm]  = {"Source (pol2)", "Injection", "Scaled (s31)", "Scaled (s3)"};

   TGraphErrors *g = new TGraphErrors();
   double ylo = 1e9, yhi = -1e9;
   for (int m = 0; m < kNm; m++) {
      std::ifstream in(Form("%s/mpv_gaussian_%s.csv", dir, meth[m]));
      if (!in) { std::cerr << "ERROR: missing mpv_gaussian_" << meth[m] << ".csv\n"; continue; }
      std::string line; std::getline(in, line);
      std::vector<std::string> head; { std::stringstream ss(line); std::string x; while (std::getline(ss, x, ',')) head.push_back(x); }
      std::getline(in, line);
      std::vector<std::string> v; { std::stringstream ss(line); std::string x; while (std::getline(ss, x, ',')) v.push_back(x); }
      auto get = [&](const char *n) { int i = std::find(head.begin(), head.end(), n) - head.begin(); return i < (int)v.size() ? std::stod(v[i]) : NAN; };
      const double mean = get("mean_keV"), sigma = get("sigma_keV");
      int n = g->GetN(); g->SetPoint(n, m + 1, mean); g->SetPointError(n, 0, sigma);
      ylo = std::min(ylo, mean - sigma); yhi = std::max(yhi, mean + sigma);
      std::cout << Form("%-24s mean %.2f keV, sigma %.2f keV", lab[m], mean, sigma) << std::endl;
   }
   if (g->GetN() == 0) return;

   TCanvas cv("cv", "", 800, 600);
   cv.SetLeftMargin(0.13); cv.SetRightMargin(0.05); cv.SetTopMargin(0.07); cv.SetBottomMargin(0.12);
   TH1F *fr = new TH1F("fr", "", kNm, 0.5, kNm + 0.5);
   fr->SetDirectory(nullptr); fr->SetStats(0);
   fr->GetXaxis()->SetNdivisions(kNm, kFALSE); fr->GetXaxis()->SetLabelSize(0);   // method names drawn with TLatex below
   const double pad = 0.5 * (yhi - ylo);
   fr->SetMinimum(std::floor(ylo - pad)); fr->SetMaximum(std::ceil(yhi + pad));
   fr->GetYaxis()->SetTitle("MPV Mean #pm 1#sigma [keV]");
   fr->GetYaxis()->SetLabelSize(kLabel); fr->GetYaxis()->SetTitleSize(kTitle);
   fr->GetYaxis()->SetTitleOffset(1.2);
   fr->Draw();
   // method names at the label size of the other axes (bin labels are shrunk by ROOT when they do not fit)
   TLatex tx; tx.SetTextFont(42); tx.SetTextSize(kLabel); tx.SetTextAlign(23);
   const double yl = fr->GetMinimum() - 0.02 * (fr->GetMaximum() - fr->GetMinimum());
   for (int m = 0; m < kNm; m++) tx.DrawLatex(m + 1, yl, lab[m]);
   g->SetMarkerStyle(20); g->SetMarkerSize(1.2); g->SetMarkerColor(kBlack); g->SetLineColor(kBlack); g->SetLineWidth(2);
   gStyle->SetEndErrorSize(6);
   g->Draw("P same");
   // values above each point (above the upper end of the error bar)
   TLatex tv; tv.SetTextFont(42); tv.SetTextSize(kLabel * 0.9); tv.SetTextAlign(21); tv.SetTextColor(kBlack);
   for (int i = 0; i < g->GetN(); i++)
      tv.DrawLatex(g->GetPointX(i) + (i == 0 ? 0.06 : 0.),   // first label: slightly right, clear of the y-axis ticks
                   g->GetPointY(i) + g->GetErrorY(i) + 0.045 * (fr->GetMaximum() - fr->GetMinimum()),
                   Form("%.2f #pm %.2f keV", g->GetPointY(i), g->GetErrorY(i)));
   cv.SaveAs(Form("%s/mpv_mean_sigma_methods.png", dir));
   cv.SaveAs(Form("%s/mpv_mean_sigma_methods.pdf", dir));
}
