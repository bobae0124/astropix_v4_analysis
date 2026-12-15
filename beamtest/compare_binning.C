// compare_binning.C : effect of the energy bin size on the Landau-Gauss MPV of one calibration (2026-12-11)
//
// Reads langaus_fit_results.csv of several langaus_fit_beam.C runs (same histograms, different rebin factors) and
// compares the per-pixel MPV with a reference binning: 100 x (MPV_bin - MPV_ref) / MPV_ref [%], pixels with valid fits
// in both. Also reports the median MPV error, Width, GSigma, chi2/ndf and fit start per binning.
//
// Output (in <outDir>):
//   binning_relative_<tag>_vs_<ref>.png/.pdf   histogram per binning (statbox)
//   binning_relative_overlay.png/.pdf          all binnings vs the reference, pixels valid in all
//   binning_compare.csv                        pixel, MPV, MPV error and fit start for every binning
//   binning_summary.csv                        per binning: valid fits, medians, relative difference mean/median/RMS
//
// Usage (comma separated lists; the reference is the first entry):
//   root -l -b -q 'compare_binning.C+("output/langaus_s3_0p75keV,output/langaus_s3_0p25keV,output/langaus_s3_0p50keV,output/langaus_s3_1p00keV,output/langaus_s3_1p50keV", "0.75 keV,0.25 keV,0.50 keV,1.00 keV,1.50 keV", "s3", "output/binning_s3")'
#include <TH1D.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPaveStats.h>
#include <TStyle.h>
#include <TROOT.h>
#include <TSystem.h>
#include <TString.h>
#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <map>
#include <cmath>
#include <algorithm>

namespace binCmp {
const double kLabel = 0.04, kTitle = 1.1 * kLabel, kLegend = 0.9 * kLabel;
const int kColor[8] = {kBlack, kBlue, kRed, kGreen + 2, kMagenta + 1, kOrange + 7, kCyan + 2, kGray + 2};

std::vector<std::string> Split(const std::string &s, char d = ',')
{
   std::vector<std::string> v; std::string x; std::stringstream ss(s);
   while (std::getline(ss, x, d)) v.push_back(x);
   if (!s.empty() && s.back() == d) v.push_back("");
   return v;
}
double Median(std::vector<double> v) { if (v.empty()) return NAN; std::sort(v.begin(), v.end()); return v[v.size() / 2]; }
struct Fit { double mpv, err, width, gsigma, chi2ndf, xmin; };
std::string Tag(std::string s) { s.erase(std::remove(s.begin(), s.end(), ' '), s.end()); std::replace(s.begin(), s.end(), '.', 'p'); return s; }
} // namespace binCmp

void compare_binning(const char *dirs, const char *labels, const char *method = "s3", const char *outDir = "output/binning_s3")
{
   using namespace binCmp;
   gROOT->SetBatch(kTRUE);
   gSystem->mkdir(outDir, kTRUE);
   std::vector<std::string> dir = Split(dirs), lab = Split(labels);
   if (dir.size() != lab.size() || dir.size() < 2) { std::cerr << "ERROR: need >= 2 directories and one label each\n"; return; }
   const int n = dir.size();

   std::vector<std::map<std::string, Fit>> fit(n);
   for (int i = 0; i < n; i++) {
      std::ifstream in(dir[i] + "/langaus_fit_results.csv");
      if (!in) { std::cerr << "ERROR: cannot open " << dir[i] << "/langaus_fit_results.csv\n"; return; }
      std::string line; std::getline(in, line);
      std::vector<std::string> h = Split(line);
      auto idx = [&](const char *k) { return int(std::find(h.begin(), h.end(), k) - h.begin()); };
      const int iM = idx("method"), iP = idx("pixel"), iV = idx("valid"), iMPV = idx("mpv_keV"), iE = idx("mpv_err_keV"),
                iW = idx("width_keV"), iG = idx("gsigma_keV"), iC = idx("chi2_ndf"), iX = idx("fit_min");
      while (std::getline(in, line)) {
         std::vector<std::string> v = Split(line);
         if ((int)v.size() <= iC || v[iM] != method || v[iV] != "1") continue;
         fit[i][v[iP]] = {std::stod(v[iMPV]), std::stod(v[iE]), std::stod(v[iW]), std::stod(v[iG]), std::stod(v[iC]), std::stod(v[iX])};
      }
   }

   // pixels valid in all binnings
   std::vector<std::string> common;
   for (auto &p : fit[0]) {
      bool all = true;
      for (int i = 1; i < n; i++) if (!fit[i].count(p.first)) all = false;
      if (all) common.push_back(p.first);
   }

   std::ofstream csv(Form("%s/binning_compare.csv", outDir));
   csv << "pixel";
   for (int i = 0; i < n; i++) { std::string t = Tag(lab[i]); csv << ",mpv_" << t << ",mpv_err_" << t << ",fit_min_" << t; }
   csv << "\n";
   std::map<std::string, bool> any;
   for (int i = 0; i < n; i++) for (auto &p : fit[i]) any[p.first] = true;
   for (auto &p : any) {
      csv << p.first;
      for (int i = 0; i < n; i++) {
         if (fit[i].count(p.first)) csv << "," << fit[i][p.first].mpv << "," << fit[i][p.first].err << "," << fit[i][p.first].xmin;
         else csv << ",,,";
      }
      csv << "\n";
   }

   std::ofstream sum(Form("%s/binning_summary.csv", outDir));
   sum << "binning,valid_fits,median_mpv_keV,median_mpv_err_keV,median_width_keV,median_gsigma_keV,median_chi2_ndf,"
          "paired_pixels,rel_mean_percent,rel_median_percent,rel_rms_percent,n_abs_rel_gt_1percent,n_abs_rel_gt_3percent\n";
   TCanvas cv("cv", "", 800, 600);
   cv.SetLeftMargin(0.13); cv.SetRightMargin(0.05); cv.SetTopMargin(0.07); cv.SetBottomMargin(0.13);
   gStyle->SetStatFont(42);
   std::vector<TH1D*> hov;
   double limAll = 0;
   std::vector<std::vector<double>> relCommon(n);
   for (int i = 0; i < n; i++) {
      std::vector<double> mpv, err, w, g, c, rel;
      for (auto &p : fit[i]) { mpv.push_back(p.second.mpv); err.push_back(p.second.err); w.push_back(p.second.width); g.push_back(p.second.gsigma); c.push_back(p.second.chi2ndf); }
      int n1 = 0, n3 = 0;
      if (i > 0) for (auto &p : fit[i]) if (fit[0].count(p.first)) {
         const double x = 100. * (p.second.mpv - fit[0][p.first].mpv) / fit[0][p.first].mpv;
         rel.push_back(x); if (std::fabs(x) > 1) n1++; if (std::fabs(x) > 3) n3++;
      }
      if (i > 0) for (auto &p : common) {
         const double x = 100. * (fit[i][p].mpv - fit[0][p].mpv) / fit[0][p].mpv;
         relCommon[i].push_back(x); limAll = std::max(limAll, std::fabs(x));
      }
      double mean = 0, rms = 0;
      for (double x : rel) mean += x;
      if (!rel.empty()) mean /= rel.size();
      for (double x : rel) rms += (x - mean) * (x - mean);
      if (!rel.empty()) rms = std::sqrt(rms / rel.size());
      sum << lab[i] << "," << fit[i].size() << "," << Median(mpv) << "," << Median(err) << "," << Median(w) << "," << Median(g)
          << "," << Median(c) << "," << rel.size() << "," << (i ? mean : 0) << "," << (i ? Median(rel) : 0) << "," << rms
          << "," << n1 << "," << n3 << "\n";
      std::cout << Form("%-9s valid %3zu | median MPV %.2f keV, MPV err %.3f keV, Width %.2f, GSigma %.2f, chi2/ndf %.2f",
                        lab[i].c_str(), fit[i].size(), Median(mpv), Median(err), Median(w), Median(g), Median(c));
      if (i > 0) std::cout << Form(" | vs %s: %zu px, mean %+.3f%%, median %+.3f%%, RMS %.3f%%, |d|>1%% %d, |d|>3%% %d",
                                   lab[0].c_str(), rel.size(), mean, Median(rel), rms, n1, n3);
      std::cout << std::endl;
      if (i == 0 || rel.empty()) continue;

      // ---- histogram for this binning
      double lim = 0; for (double x : rel) lim = std::max(lim, std::fabs(x));
      lim = std::max(0.5, 1.15 * lim);
      TH1D *h = new TH1D(Form("h_rel_%s", Tag(lab[i]).c_str()), "", 60, -lim, lim);
      for (double x : rel) h->Fill(x);
      h->GetXaxis()->SetTitle(Form("(MPV_{%s} - MPV_{%s}) / MPV_{%s} [%%]", lab[i].c_str(), lab[0].c_str(), lab[0].c_str()));
      h->GetYaxis()->SetTitle("Number of Pixels");
      for (auto *ax : {h->GetXaxis(), h->GetYaxis()}) { ax->SetLabelSize(kLabel); ax->SetTitleSize(kTitle); }
      h->SetLineColor(kBlue); h->SetLineWidth(2); h->SetMaximum(1.5 * h->GetMaximum());
      gStyle->SetOptStat(1110);
      cv.cd(); cv.Clear(); h->Draw("hist"); cv.Update();
      if (TPaveStats *st = (TPaveStats*)h->GetListOfFunctions()->FindObject("stats")) {
         st->SetTextSize(kLabel); st->SetX2NDC(1 - cv.GetRightMargin()); st->SetY2NDC(1 - cv.GetTopMargin());
         st->SetX1NDC(0.66); st->SetY1NDC(1 - cv.GetTopMargin() - 0.17);
      }
      TLine l0(0, 0, 0, h->GetMaximum()); l0.SetLineStyle(2); l0.SetLineColor(kGray + 2); l0.Draw();
      cv.Modified(); cv.Update();
      cv.SaveAs(Form("%s/binning_relative_%s_vs_%s.png", outDir, Tag(lab[i]).c_str(), Tag(lab[0]).c_str()));
      cv.SaveAs(Form("%s/binning_relative_%s_vs_%s.pdf", outDir, Tag(lab[i]).c_str(), Tag(lab[0]).c_str()));
      delete h;
   }

   // ---- overlay, pixels valid in all binnings
   gStyle->SetOptStat(0);
   limAll = std::max(0.5, 1.15 * limAll);
   double ymax = 0;
   for (int i = 1; i < n; i++) {
      TH1D *h = new TH1D(Form("h_rel_overlay_%d", i), "", 60, -limAll, limAll);
      for (double x : relCommon[i]) h->Fill(x);
      h->SetLineColor(kColor[i % 8]); h->SetLineWidth(2);
      hov.push_back(h); ymax = std::max(ymax, h->GetMaximum());
   }
   hov[0]->GetXaxis()->SetTitle(Form("(MPV_{binning} - MPV_{%s}) / MPV_{%s} [%%]", lab[0].c_str(), lab[0].c_str()));
   hov[0]->GetYaxis()->SetTitle("Number of Pixels");
   for (auto *ax : {hov[0]->GetXaxis(), hov[0]->GetYaxis()}) { ax->SetLabelSize(kLabel); ax->SetTitleSize(kTitle); }
   hov[0]->SetMaximum(1.6 * ymax);
   cv.cd(); cv.Clear();
   hov[0]->Draw("hist"); for (size_t j = 1; j < hov.size(); j++) hov[j]->Draw("hist same");
   TLine l0(0, 0, 0, 1.6 * ymax); l0.SetLineStyle(2); l0.SetLineColor(kGray + 2); l0.Draw();
   TLegend lg(0.16, 0.66, 0.94, 0.92);
   lg.SetBorderSize(0); lg.SetFillStyle(0); lg.SetTextSize(kLegend); lg.SetTextFont(42); lg.SetMargin(0.12);
   lg.SetHeader(Form("Reference: %s bins, %zu Pixels", lab[0].c_str(), common.size()));
   for (int i = 1; i < n; i++)
      lg.AddEntry(hov[i - 1], Form("%s bins: Mean %+.2f%%, RMS %.2f%%", lab[i].c_str(), hov[i - 1]->GetMean(), hov[i - 1]->GetStdDev()), "l");
   lg.Draw();
   cv.SaveAs(Form("%s/binning_relative_overlay.png", outDir));
   cv.SaveAs(Form("%s/binning_relative_overlay.pdf", outDir));
   for (auto *h : hov) delete h;
   std::cout << "pixels valid in all binnings: " << common.size() << " -> " << outDir << std::endl;
}
