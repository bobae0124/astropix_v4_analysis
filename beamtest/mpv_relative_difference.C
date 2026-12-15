// mpv_relative_difference.C : per-pixel relative difference of the 3 GeV electron Landau MPV between calibrations
//                             (2026-12-11)
//
// Based on 2025KEKbeamtest/v4/compare_all_mpv_relative.py and mpv_relative_difference.C:
//   relative difference = 100 x (MPV_A - MPV_B) / MPV_B [%], per pixel, MPV = langau parameter 1.
// Pixels: both calibrations have a valid fit (valid = 1 in langaus_fit_results.csv; the c5r3 fixed-range fit is used
//         when it passes the quality cuts).
//
// Pairs (A vs B):
//   reference s31: source vs s31, injection vs s31, s3 vs s31   = 100 (X - s31) / s31
//   reference s3 : source vs s3,  injection vs s3,  s31 vs s3    = 100 (X - s3) / s3
//   injection vs source
// Output (in <outDir>):
//   mpv_relative_<A>_vs_<B>.png/.pdf   histogram per pair (statbox: entries, mean, std dev)
//   mpv_relative_overlay_vs_<s31|s3>.png/.pdf   the other three calibrations vs s31 (vs s3), pixels common to all four
//   mpv_relative_difference.csv        pixel, MPV of the four calibrations, the six relative differences
//   mpv_relative_difference.root       all histograms
//
// Usage:
//   root -l -b -q 'mpv_relative_difference.C+("output/langaus/langaus_fit_results.csv", "output/relative")'
#include <TH1D.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <TLine.h>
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

namespace mpvRel {
const double kLabel = 0.04, kTitle = 1.1 * kLabel, kLegend = 0.9 * kLabel;
const int kNm = 4;
const char *kMethod[kNm] = {"source", "injection", "s31", "s3"};
const char *kName[kNm] = {"Source", "Injection", "a_{s31}", "a_{s3}"};
const char *kLong[kNm] = {"Radioactive Source (pol2)", "Charge Injection (Bilinear)", "Scaled Injection (a_{s31})",
                          "Scaled Injection (a_{s3})"};
const int kColor[kNm] = {kBlue, kGreen + 2, kRed, kMagenta + 1};
const int kNp = 7;
// {A, B}: 100 (A - B) / B with B the reference: every calibration vs s31 (2) and vs s3 (3), and injection vs source.
// (The original compare_all_mpv_relative.py also had s31 vs injection/source and s3 vs injection/source, i.e. with
//  the reference the other way round; replaced by the reference-s31 / reference-s3 pairs, 2026-12-15.)
const int kPair[kNp][2] = {{0, 2}, {1, 2}, {3, 2},     // reference s31
                           {0, 3}, {1, 3}, {2, 3},     // reference s3
                           {1, 0}};                    // reference source

std::vector<std::string> Split(const std::string &s)
{
   std::vector<std::string> v; std::string x; std::stringstream ss(s);
   while (std::getline(ss, x, ',')) v.push_back(x);
   if (!s.empty() && s.back() == ',') v.push_back("");
   return v;
}

void StyleRel(TH1 *h, const char *xt)
{
   h->GetXaxis()->SetTitle(xt); h->GetYaxis()->SetTitle("Number of Pixels");
   for (auto *ax : {h->GetXaxis(), h->GetYaxis()}) { ax->SetLabelSize(kLabel); ax->SetTitleSize(kTitle); }
   h->GetYaxis()->SetTitleOffset(1.2);
}

TH1D *MakeHist(const char *name, const std::vector<double> &v, double lim)
{
   TH1D *h = new TH1D(name, "", 60, -lim, lim);
   h->SetDirectory(nullptr);
   for (double x : v) h->Fill(x);
   return h;
}
} // namespace mpvRel

void mpv_relative_difference(const char *resultCsv = "output/langaus/langaus_fit_results.csv",
                             const char *outDir = "output/relative")
{
   using namespace mpvRel;
   gROOT->SetBatch(kTRUE);
   gSystem->mkdir(outDir, kTRUE);

   // ---- read the valid MPVs
   std::map<std::string, double> mpv[kNm];
   std::ifstream in(resultCsv);
   if (!in) { std::cerr << "ERROR: cannot open " << resultCsv << "\n"; return; }
   std::string line; std::getline(in, line);
   std::vector<std::string> head = Split(line);
   auto idx = [&](const char *n) { return int(std::find(head.begin(), head.end(), n) - head.begin()); };
   const int iM = idx("method"), iP = idx("pixel"), iV = idx("valid"), iMPV = idx("mpv_keV");
   while (std::getline(in, line)) {
      std::vector<std::string> v = Split(line);
      if ((int)v.size() <= iMPV || v[iV] != "1" || v[iMPV].empty()) continue;
      for (int m = 0; m < kNm; m++) if (v[iM] == kMethod[m]) mpv[m][v[iP]] = std::stod(v[iMPV]);
   }
   for (int m = 0; m < kNm; m++) std::cout << kMethod[m] << ": " << mpv[m].size() << " valid MPVs\n";

   // ---- relative differences
   std::vector<double> rel[kNp];
   std::map<std::string, std::vector<double>> relPix;   // pixel -> six values (NAN if missing)
   std::vector<std::string> common;
   for (int c = 0; c < 16; c++) for (int r = 0; r < 13; r++) {
      const std::string p = Form("c%dr%d", c, r);
      bool all = true, any = false;
      for (int m = 0; m < kNm; m++) { if (mpv[m].count(p)) any = true; else all = false; }
      if (!any) continue;
      if (all) common.push_back(p);
      std::vector<double> d(kNp, NAN);
      for (int k = 0; k < kNp; k++) {
         const int a = kPair[k][0], b = kPair[k][1];
         if (mpv[a].count(p) && mpv[b].count(p)) { d[k] = 100. * (mpv[a][p] - mpv[b][p]) / mpv[b][p]; rel[k].push_back(d[k]); }
      }
      relPix[p] = d;
   }

   std::ofstream csv(Form("%s/mpv_relative_difference.csv", outDir));
   csv << "pixel";
   for (int m = 0; m < kNm; m++) csv << ",mpv_" << kMethod[m] << "_keV";
   for (int k = 0; k < kNp; k++) csv << ",rel_" << kMethod[kPair[k][0]] << "_vs_" << kMethod[kPair[k][1]] << "_percent";
   csv << ",common_to_all\n";
   for (auto &p : relPix) {
      csv << p.first;
      for (int m = 0; m < kNm; m++) { csv << ","; if (mpv[m].count(p.first)) csv << mpv[m][p.first]; }
      for (double x : p.second) { csv << ","; if (std::isfinite(x)) csv << x; }
      csv << "," << (std::find(common.begin(), common.end(), p.first) != common.end()) << "\n";
   }

   // ---- one histogram per pair
   TFile fout(Form("%s/mpv_relative_difference.root", outDir), "RECREATE");
   TCanvas cv("cv", "", 800, 600);
   cv.SetLeftMargin(0.13); cv.SetRightMargin(0.05); cv.SetTopMargin(0.07); cv.SetBottomMargin(0.13);
   gStyle->SetOptStat(1110); gStyle->SetOptFit(0); gStyle->SetStatFont(42);
   for (int k = 0; k < kNp; k++) {
      if (rel[k].empty()) continue;
      const int a = kPair[k][0], b = kPair[k][1];
      double lim = 0; for (double x : rel[k]) lim = std::max(lim, std::fabs(x));
      lim = std::max(0.05, 1.15 * lim);
      TString nm = Form("h_rel_%s_vs_%s", kMethod[a], kMethod[b]);
      TH1D *h = MakeHist(nm, rel[k], lim);
      StyleRel(h, Form("(MPV_{%s} - MPV_{%s}) / MPV_{%s} [%%]", kName[a], kName[b], kName[b]));
      h->SetLineColor(kBlue); h->SetLineWidth(2);
      h->SetMaximum(1.5 * h->GetMaximum());
      cv.cd(); cv.Clear();
      h->Draw("hist");
      cv.Update();
      if (TPaveStats *st = (TPaveStats*)h->GetListOfFunctions()->FindObject("stats")) {
         st->SetTextSize(kLabel); st->SetX2NDC(1 - cv.GetRightMargin()); st->SetY2NDC(1 - cv.GetTopMargin());
         st->SetX1NDC(0.66); st->SetY1NDC(1 - cv.GetTopMargin() - 0.17);
      }
      TLine l0(0, 0, 0, h->GetMaximum()); l0.SetLineStyle(2); l0.SetLineColor(kGray + 2); l0.Draw();
      cv.Modified(); cv.Update();
      cv.SaveAs(Form("%s/mpv_relative_%s_vs_%s.png", outDir, kMethod[a], kMethod[b]));
      cv.SaveAs(Form("%s/mpv_relative_%s_vs_%s.pdf", outDir, kMethod[a], kMethod[b]));
      fout.cd(); h->Write();
      double mean = 0; for (double x : rel[k]) mean += x; mean /= rel[k].size();
      double rms = 0; for (double x : rel[k]) rms += (x - mean) * (x - mean); rms = std::sqrt(rms / rel[k].size());
      std::vector<double> s = rel[k]; std::sort(s.begin(), s.end());
      std::cout << Form("%-9s vs %-9s: %3zu pixels, mean %+.3f%%, median %+.3f%%, RMS %.3f%%, min %+.2f%%, max %+.2f%%",
                        kMethod[a], kMethod[b], rel[k].size(), mean, s[s.size() / 2], rms, s.front(), s.back()) << std::endl;
      delete h;
   }

   // ---- overlays vs s31 and vs s3 (pixels common to all four calibrations)
   gStyle->SetOptStat(0);
   for (int ref : {2, 3}) {
      std::vector<int> others; for (int m = 0; m < kNm; m++) if (m != ref) others.push_back(m);
      std::vector<std::vector<double>> v(others.size());
      double lim = 0;
      for (size_t j = 0; j < others.size(); j++) for (auto &p : common) {
         const double x = 100. * (mpv[others[j]][p] - mpv[ref][p]) / mpv[ref][p];
         v[j].push_back(x); lim = std::max(lim, std::fabs(x));
      }
      lim = 1.15 * lim;
      std::vector<TH1D*> hs; double ymax = 0;
      for (size_t j = 0; j < others.size(); j++) {
         TH1D *h = MakeHist(Form("h_rel_overlay_%s_vs_%s", kMethod[others[j]], kMethod[ref]), v[j], lim);
         h->SetLineColor(kColor[others[j]]); h->SetLineWidth(2); h->SetStats(0);
         hs.push_back(h); ymax = std::max(ymax, h->GetMaximum());
      }
      StyleRel(hs[0], Form("(MPV_{calibration} - MPV_{%s}) / MPV_{%s} [%%]", kName[ref], kName[ref]));
      hs[0]->SetMaximum(1.5 * ymax);
      cv.cd(); cv.Clear();
      hs[0]->Draw("hist"); for (size_t j = 1; j < hs.size(); j++) hs[j]->Draw("hist same");
      TLine l0(0, 0, 0, 1.5 * ymax); l0.SetLineStyle(2); l0.SetLineColor(kGray + 2); l0.Draw();
      TLegend lg(0.16, 0.70, 0.94, 0.92);
      lg.SetBorderSize(0); lg.SetFillStyle(0); lg.SetTextSize(kLegend); lg.SetTextFont(42); lg.SetMargin(0.12);
      lg.SetHeader(Form("Reference: %s, %zu Pixels", kLong[ref], common.size()));
      for (size_t j = 0; j < hs.size(); j++)
         lg.AddEntry(hs[j], Form("%s: Mean %+.2f%%, RMS %.2f%%", kLong[others[j]], hs[j]->GetMean(), hs[j]->GetStdDev()), "l");
      lg.Draw();
      cv.SaveAs(Form("%s/mpv_relative_overlay_vs_%s.png", outDir, kMethod[ref]));
      cv.SaveAs(Form("%s/mpv_relative_overlay_vs_%s.pdf", outDir, kMethod[ref]));
      fout.cd(); for (auto *h : hs) { h->Write(); delete h; }
   }
   fout.Close();
   std::cout << "pixels common to all four: " << common.size() << " -> " << outDir << std::endl;
}
