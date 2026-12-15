// fit_injection_tot.C : charge-injection ToT distributions per pixel and injection voltage, Gaussian peak fit (2026-12-07)
//
// Combines the two steps of the original analysis in 2025KEKbeamtest/v4/injectionscan/:
//   saveroot.C        : file list of per-pixel CSVs (rXcY_<V>VInj_<time>.csv, column tot_us) -> ToT histograms
//                       2000 bins in 0-500 us, entries with tot > 0; all files of one (pixel, voltage) are merged
//                       (0.2 V: two runs per pixel)
//   fit_tot_peaks3.py : histograms with < 100 entries skipped; Rebin(2) -> 0.5 us bins (not for c5r12);
//                       fit range = peak bin +-5 bins (+-10 if < 150 entries) or the per-(pixel, voltage) manual range;
//   since 2026-12-07: histograms, fits and plots use 0.25 us bins (as the radioactive-source fits); the peak search
//   and the automatic fit range are still done on the 0.5 us copy, so the fit ranges are the original ones
//                       Gaussian start values: height and position of the highest bin in the range, sigma = RMS
//                       of the histogram; fit option "RQ"
// Same algorithm; changes: one macro, pixel names cXrY, masked pixels skipped (mask file, "" = none),
// plots in the common style with a fit statbox.
//
// Output (in <outDir>)
//   inj_tot_gaus_fit_results.csv   Col, Row, injV, FitMin, FitMax, Mean, MeanErr, Sigma, SigmaErr, FitStatus, Entries
//                                  (same columns as v4_inj_tot_gaus_fit_results.txt + Entries; read by fit_injection_bilinear.C)
//   inj_tot_gaus_fits.root         histograms h_cXrY_<V>V (0.25 us bins) and fits fit_cXrY_<V>V
//   png/cXrY/inj_tot_cXrY_<V>V.png ToT distribution with the Gaussian fit and statbox
//   png/overlay/inj_tot_overlay_cXrY.png  all injection voltages of one pixel, normalized to unit area, 0-100 us
//                                  (as the overlay of saveroot2.C; one color per voltage)
//
// Usage:
//   root -l -b -q 'fit_injection_tot.C+("../../../2025KEKbeamtest/v4/injectionscan/filelist.txt", "../../../2025KEKbeamtest/v4/injectionscan/csvfiles", "output/injection_tot")'
#include <TFile.h>
#include <TH1F.h>
#include <TF1.h>
#include <TCanvas.h>
#include <TPaveText.h>
#include <TLegend.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TROOT.h>
#include <TError.h>
#include <TString.h>
#include <fstream>
#include <sstream>
#include <iostream>
#include <vector>
#include <map>
#include <set>
#include <regex>
#include <tuple>
#include <algorithm>

namespace injtot {
const double kLabel = 0.04, kTitle = 1.1 * kLabel;
const int kMinEntries = 100;

// manual fit ranges [us] from fit_tot_peaks3.py, keyed (col, row, voltage label); original keys were (row, col)
const std::map<std::tuple<int,int,std::string>, std::pair<double,double>> kManual = {
   {{0,0,"0p1"},{0,7}},     {{1,0,"0p1"},{0,15}},    {{15,0,"0p1"},{0,10}},   {{1,0,"0p15"},{10,20}},
   {{3,4,"0p1"},{0,11}},    {{13,4,"0p1"},{0,11}},   {{7,5,"0p1"},{0,11}},    {{12,5,"0p1"},{0,11}},
   {{13,5,"0p1"},{0,11}},   {{1,11,"0p7"},{15,22}},  {{1,11,"0p8"},{17,23}},  {{3,4,"0p6"},{25,33}},
   {{12,5,"0p6"},{22,32}},  {{12,5,"0p9"},{30,40}},  {{12,5,"1p0"},{30,40}},  {{7,5,"0p6"},{26,32}},
   {{3,9,"0p5"},{20,30}},   {{3,9,"0p6"},{20,30}},   {{3,9,"0p9"},{26,36}},   {{3,9,"1p0"},{30,40}},
   {{12,12,"0p7"},{19,36}}, {{12,2,"0p5"},{15,30}},  {{3,2,"0p9"},{23,40}},   {{7,2,"0p5"},{15,30}},
   {{7,2,"0p6"},{17,33}},   {{8,2,"0p6"},{17,33}},   {{7,4,"0p7"},{15,20}},   {{14,5,"0p7"},{19,36}},
   {{12,7,"0p5"},{15,30}},  {{2,7,"0p6"},{17,33}},   {{2,7,"0p7"},{19,36}},   {{2,7,"0p8"},{21,38}},
   {{3,7,"0p6"},{17,33}},   {{9,7,"0p5"},{15,30}},   {{9,7,"1p0"},{25,43}},   {{12,9,"0p7"},{19,36}},
   {{12,9,"1p0"},{25,43}},  {{7,9,"1p0"},{25,43}},   {{5,12,"0p8"},{17,19}},
};
// peak search on 0.5 us bins except for this pixel (fit_tot_peaks3.py skip_rebin, original key (12,5) = (row, col))
const std::set<std::pair<int,int>> kNoRebin = {{5, 12}};

std::string Trim(const std::string &s)
{
   size_t a = s.find_first_not_of(" \t\r\n"), b = s.find_last_not_of(" \t\r\n");
   return a == std::string::npos ? "" : s.substr(a, b - a + 1);
}
} // namespace injtot

void fit_injection_tot(const char *listFile = "../../../2025KEKbeamtest/v4/injectionscan/filelist.txt",
                       const char *csvDir = "../../../2025KEKbeamtest/v4/injectionscan/csvfiles",
                       const char *outDir = "output/injection_tot",
                       const char *maskFile = "../../../2025KEKbeamtest/v4/injectS-curve_test/mask.txt")
{
   using namespace injtot;
   gROOT->SetBatch(kTRUE);
   gErrorIgnoreLevel = kWarning;
   gStyle->SetOptStat(0); gStyle->SetOptFit(0);
   TH1::AddDirectory(kFALSE);
   gSystem->mkdir(Form("%s/png", outDir), kTRUE);

   std::set<std::pair<int,int>> masked;
   if (maskFile && maskFile[0]) {
      std::ifstream fm(maskFile);
      if (!fm) { std::cout << "cannot open " << maskFile << std::endl; return; }
      std::string l; std::getline(fm, l);
      int mc, mr; while (fm >> mc >> mr) masked.insert({mc, mr});
   }

   // ---- step 1 (saveroot.C): histograms from the CSV file list
   std::ifstream flist(listFile);
   if (!flist) { std::cout << "cannot open " << listFile << std::endl; return; }
   std::regex re(R"((?:th\d+)?(?:inj\d+)?r(\d+)c(\d+)_*([0-9]+(?:\.[0-9]+)?)VInj_.*\.csv)");
   struct Key { int c, r; std::string v; bool operator<(const Key &o) const { return std::tie(c, r, v) < std::tie(o.c, o.r, o.v); } };
   std::map<Key, TH1F*> hmap;
   std::string fname;
   int nFiles = 0, nMaskedFiles = 0;
   while (std::getline(flist, fname)) {
      fname = Trim(fname);
      if (fname.empty() || fname[0] == '#') continue;
      std::smatch m;
      if (!std::regex_match(fname, m, re)) { std::cout << "skip unparsable file name: " << fname << std::endl; continue; }
      int r = std::stoi(m[1]), c = std::stoi(m[2]);
      std::string v = m[3];
      if (masked.count({c, r})) { ++nMaskedFiles; continue; }
      Key k{c, r, v};
      if (!hmap.count(k)) {
         TString lab = v; lab.ReplaceAll(".", "p");
         hmap[k] = new TH1F(Form("h_c%dr%d_%sV", c, r, lab.Data()), "", 2000, 0, 500);
      }
      std::ifstream fin(Form("%s/%s", csvDir, fname.c_str()));
      if (!fin) { std::cout << "cannot open " << csvDir << "/" << fname << std::endl; continue; }
      std::string line; std::getline(fin, line);
      int itot = -1, i = 0;
      { std::stringstream ss(Trim(line)); std::string x; while (std::getline(ss, x, ',')) { if (x == "tot_us" || x == "ToT" || x == "TOT") itot = i; i++; } }
      if (itot < 0) { std::cout << "no ToT column in " << fname << std::endl; continue; }
      while (std::getline(fin, line)) {
         line = Trim(line); if (line.empty()) continue;
         std::stringstream ss(line); std::string x; int j = 0; double tot = 0; bool ok = false;
         while (std::getline(ss, x, ',')) { if (j == itot) { try { tot = std::stod(x); ok = true; } catch (...) {} break; } j++; }
         if (ok && tot > 0) hmap[k]->Fill(tot);
      }
      ++nFiles;
   }

   // ---- step 2 (fit_tot_peaks3.py): Gaussian fit of the peak
   std::ofstream csv(Form("%s/inj_tot_gaus_fit_results.csv", outDir));
   csv << "Col,Row,injV,FitMin,FitMax,Mean,MeanErr,Sigma,SigmaErr,FitStatus,Entries\n";
   TFile fout(Form("%s/inj_tot_gaus_fits.root", outDir), "RECREATE");
   TCanvas *cv = new TCanvas("cv", "", 800, 600);
   cv->SetLeftMargin(0.13); cv->SetRightMargin(0.04); cv->SetTopMargin(0.08); cv->SetBottomMargin(0.12);
   int nFit = 0, nLow = 0, nBad = 0;
   std::map<std::pair<int,int>, std::vector<std::pair<double, TH1F*>>> byPixel;   // fitted histograms per pixel
   for (auto &it : hmap) {
      const Key &k = it.first;
      TH1F *h0 = it.second;
      TString lab = k.v; lab.ReplaceAll(".", "p");
      if (h0->GetEntries() < kMinEntries) { ++nLow; std::cout << "skip " << h0->GetName() << ": " << h0->GetEntries() << " entries" << std::endl; continue; }
      TH1F *h = (TH1F*)h0->Clone();   // 0.25 us bins
      h->SetName(h0->GetName());
      double xlo, xhi;
      auto mr = kManual.find({k.c, k.r, lab.Data()});
      if (mr != kManual.end()) { xlo = mr->second.first; xhi = mr->second.second; }
      else {
         // peak search and fit range on a 0.5 us copy, exactly as in fit_tot_peaks3.py (c5r12: 0.25 us, as there);
         // with 0.25 us bins the low-ToT component at high V_inj can exceed the peak bin
         TH1F *hs = kNoRebin.count({k.c, k.r}) ? (TH1F*)h0->Clone("hs") : (TH1F*)h0->Rebin(2, "hs");
         int bp = hs->GetMaximumBin(), ns = hs->GetEntries() < 150 ? 10 : 5;
         int b1 = std::max(1, bp - ns), b2 = std::min(hs->GetNbinsX(), bp + ns);
         xlo = hs->GetBinLowEdge(b1); xhi = hs->GetBinLowEdge(b2 + 1);
         delete hs;
      }
      int bmax = h->FindBin(xlo); double ymax = -1;
      for (int b = h->FindBin(xlo); b <= h->FindBin(xhi); b++) if (h->GetBinContent(b) > ymax) { ymax = h->GetBinContent(b); bmax = b; }
      double rms = h->GetRMS(); if (rms <= 0) rms = (xhi - xlo) / 6.0;
      TF1 *g = new TF1(Form("fit_c%dr%d_%sV", k.c, k.r, lab.Data()), "gaus", xlo, xhi);
      g->SetParameters(h->GetBinContent(bmax), h->GetBinCenter(bmax), rms);
      int st = h->Fit(g, "RQ0");
      if (st != 0) ++nBad;
      csv << k.c << "," << k.r << "," << k.v << "," << Form("%.2f,%.2f,%.4f,%.4f,%.4f,%.4f", xlo, xhi, g->GetParameter(1), g->GetParError(1),
                                                         g->GetParameter(2), g->GetParError(2)) << "," << st << "," << (long)h->GetEntries() << "\n";
      fout.cd(); h->Write(); g->Write();

      // plot: ToT distribution, Gaussian fit, statbox (top right)
      h->SetTitle(Form("c%dr%d, V_{inj} = %s V", k.c, k.r, k.v.c_str()));
      h->GetXaxis()->SetTitle("ToT [#mus]");
      h->GetYaxis()->SetTitle(Form("Counts / %.2g #mus", h->GetBinWidth(1)));
      h->GetXaxis()->SetLabelSize(kLabel); h->GetXaxis()->SetTitleSize(kTitle);
      h->GetYaxis()->SetLabelSize(kLabel); h->GetYaxis()->SetTitleSize(kTitle);
      h->GetYaxis()->SetTitleOffset(1.3);
      h->GetXaxis()->SetRangeUser(std::max(0., xlo - 10), xhi + 10);   // zoom: fit range +-10 us
      h->SetMaximum(1.6 * h->GetMaximum());
      h->SetLineColor(kBlue + 1); h->SetLineWidth(1);
      cv->cd(); cv->Clear();
      h->Draw("hist");
      g->SetLineColor(kRed); g->SetLineWidth(2); g->SetNpx(400); g->Draw("same");
      TPaveText sb(0.62, 0.92 - 5 * 0.055, 1 - cv->GetRightMargin(), 1 - cv->GetTopMargin(), "NDC");
      sb.SetFillColor(kWhite); sb.SetBorderSize(1); sb.SetTextAlign(12); sb.SetTextFont(42); sb.SetTextSize(kLabel);
      sb.AddText(Form("Entries  %.0f", h->GetEntries()));
      sb.AddText(Form("#chi^{2} / ndf  %.1f / %d", g->GetChisquare(), g->GetNDF()));
      sb.AddText(Form("Constant  %.4g #pm %.2g", g->GetParameter(0), g->GetParError(0)));
      sb.AddText(Form("Mean  %.3f #pm %.3f #mus", g->GetParameter(1), g->GetParError(1)));
      sb.AddText(Form("Sigma  %.3f #pm %.3f #mus", g->GetParameter(2), g->GetParError(2)));
      sb.Draw();
      gSystem->mkdir(Form("%s/png/c%dr%d", outDir, k.c, k.r), kTRUE);
      cv->SaveAs(Form("%s/png/c%dr%d/inj_tot_c%dr%d_%sV.png", outDir, k.c, k.r, k.c, k.r, lab.Data()));
      byPixel[{k.c, k.r}].push_back({std::stod(k.v), h});
      ++nFit;
   }

   // ---- per-pixel overlay of all injection voltages
   gSystem->mkdir(Form("%s/png/overlay", outDir), kTRUE);
   const int colors[] = {kBlack, kRed + 1, kBlue + 1, kGreen + 2, kMagenta + 1, kOrange + 7, kCyan + 1, kViolet + 1,
                         kAzure + 2, kPink + 7, kTeal + 2, kSpring + 5, kGray + 2};
   const int nCol = sizeof(colors) / sizeof(colors[0]);
   for (auto &px : byPixel) {
      auto &hs = px.second;
      std::sort(hs.begin(), hs.end(), [](const std::pair<double, TH1F*> &a, const std::pair<double, TH1F*> &b) { return a.first < b.first; });
      std::vector<TH1F*> hn; double ymax = 0;
      for (auto &vh : hs) {
         TH1F *x = (TH1F*)vh.second->Clone(Form("%s_norm", vh.second->GetName()));
         if (x->Integral() > 0) x->Scale(1. / x->Integral());
         ymax = std::max(ymax, x->GetMaximum());
         hn.push_back(x);
      }
      cv->cd(); cv->Clear();
      TLegend lg(0.74, 0.92 - 0.05 * hn.size(), 0.95, 0.92);
      lg.SetBorderSize(0); lg.SetFillStyle(0); lg.SetTextSize(0.9 * kLabel); lg.SetTextFont(42);
      for (size_t i = 0; i < hn.size(); i++) {
         TH1F *x = hn[i];
         x->SetTitle(Form("c%dr%d", px.first.first, px.first.second));
         x->GetXaxis()->SetTitle("ToT [#mus]"); x->GetYaxis()->SetTitle("Normalized Counts");
         x->GetXaxis()->SetLabelSize(kLabel); x->GetXaxis()->SetTitleSize(kTitle);
         x->GetYaxis()->SetLabelSize(kLabel); x->GetYaxis()->SetTitleSize(kTitle);
         x->GetYaxis()->SetTitleOffset(1.3);
         x->GetXaxis()->SetRangeUser(0, 100);
         x->SetMinimum(0); x->SetMaximum(1.15 * ymax);
         x->SetLineColor(colors[i % nCol]); x->SetLineWidth(2);
         x->Draw(i == 0 ? "hist" : "hist same");
         lg.AddEntry(x, Form("V_{inj} = %g V", hs[i].first), "l");
      }
      lg.Draw();
      cv->SaveAs(Form("%s/png/overlay/inj_tot_overlay_c%dr%d.png", outDir, px.first.first, px.first.second));
      for (auto *x : hn) delete x;
   }
   fout.Close();
   std::cout << "files read: " << nFiles << " (masked pixels skipped: " << masked.size() << ", " << nMaskedFiles << " files) | histograms: "
             << hmap.size() << " | fitted: " << nFit << " (< " << kMinEntries << " entries: " << nLow << ", fit status != 0: " << nBad
             << ") -> " << outDir << "/inj_tot_gaus_fit_results.csv" << std::endl;
}
