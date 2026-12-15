// fit_injection_bilinear.C : per-pixel charge-injection calibration ToT(E_inj) with a smooth bilinear function (2026-12-07)
//
// Based on 2025KEKbeamtest/v4/injectionscan/fitcalib_bilinear.py (fit) and drawallcal_bilinear.py (overlay):
//   masked pixels (3rd argument, mask.txt of the injection S-curve analysis: c1r2, c6r1, c8r6, c8r8, c9r2) are skipped
//   input : Gaussian ToT peak per injection voltage (fit_injection_tot.C output / v4_inj_tot_gaus_fit_results.txt: Col, Row, injV, FitMin, FitMax,
//           Mean, MeanErr, Sigma, SigmaErr, FitStatus); points with FitStatus != 0 are dropped, pixels need >= 5 points
//   energy: E_inj [keV] = C_inj * V_inj / e * 3.62 eV, C_inj = 7 fF
//   fit   : ToT = amp + (R + L)/2 (E - x_break) + (R - L)/(2c) ln cosh(c (E - x_break))
//           (slope L below and R above x_break, c = sharpness of the transition)
//           ln cosh(z) is evaluated as |z| + ln(1 + exp(-2|z|)) - ln 2 (same function, no overflow for large c)
//           start values and limits as in fitcalib_bilinear.py; in addition starts with x_break = 20, 30, 45 keV and
//           c = 0.005, 0.03; the converged fit with the lowest chi2 and c below its limit is used
//
// Output (in <outDir>)
//   inj_bilinear_fit.csv              pixel, n_points, fit_status, amp, R, L, x_break, c (+ errors), chi2, ndf, chi2_ndf
//   inj_bilinear_fit.root             TGraphErrors inj_cXrY with TF1 bilinear_cXrY, TMultiGraph mg_all
//   png/inj_bilinear_cXrY.png         per pixel, with the fit statbox (top right)
//   inj_bilinear_all_overlay.png/.pdf all pixels overlaid, no statbox
//
// Usage:
//   root -l -b -q 'fit_injection_bilinear.C+("output/injection_tot/inj_tot_gaus_fit_results.csv", "output/injection_bilinear", "../../../2025KEKbeamtest/v4/injectS-curve_test/mask.txt")'
//   (input from fit_injection_tot.C; identical to 2025KEKbeamtest/v4/injectionscan/v4_inj_tot_gaus_fit_results.txt for the non-masked pixels)
#include <TFile.h>
#include <TF1.h>
#include <TGraphErrors.h>
#include <TMultiGraph.h>
#include <TH1F.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <TPaveText.h>
#include <TStyle.h>
#include <TColor.h>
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
#include <algorithm>
#include <cmath>

namespace injbl {
const double kLabel = 0.04, kTitle = 1.1 * kLabel, kLegend = 0.9 * kLabel;
const double kCinj = 7e-15, kQe = 1.602176634e-19, kEh = 3.62;   // F, C, eV per e-h pair
const double kXLo = 12, kXHi = 162, kYLo = 0, kYHi = 65;         // overlay axes (as drawallcal_bilinear.py)
const double kAlpha = 0.15;
const int kMinPoints = 5;

struct Pt { double e, tot, err; };

std::string Trim(const std::string &s)
{
   size_t a = s.find_first_not_of(" \t\r"), b = s.find_last_not_of(" \t\r");
   return a == std::string::npos ? "" : s.substr(a, b - a + 1);
}

TH1F *Frame(const char *name, const char *title, double ymax)
{
   TH1F *fr = new TH1F(name, title, 100, kXLo, kXHi);
   fr->SetMinimum(kYLo); fr->SetMaximum(ymax); fr->SetStats(0); fr->SetDirectory(nullptr);
   fr->GetXaxis()->SetTitle("Injected Energy [keV]"); fr->GetYaxis()->SetTitle("ToT [#mus]");
   fr->GetXaxis()->SetLabelSize(kLabel); fr->GetXaxis()->SetTitleSize(kTitle);
   fr->GetYaxis()->SetLabelSize(kLabel); fr->GetYaxis()->SetTitleSize(kTitle);
   fr->GetYaxis()->SetTitleOffset(1.2);
   return fr;
}
} // namespace injbl

void fit_injection_bilinear(const char *inFile = "output/injection_tot/inj_tot_gaus_fit_results.csv",
                            const char *outDir = "output/injection_bilinear",
                            const char *maskFile = "../../../2025KEKbeamtest/v4/injectS-curve_test/mask.txt")
{
   using namespace injbl;
   gROOT->SetBatch(kTRUE);
   gErrorIgnoreLevel = kWarning;
   gStyle->SetOptStat(0); gStyle->SetOptFit(0);
   gSystem->mkdir(Form("%s/png", outDir), kTRUE);

   // ---- masked pixels (header line, then "col row" per line); "" = none
   std::set<std::pair<int,int>> masked;
   if (maskFile && maskFile[0]) {
      std::ifstream fm(maskFile);
      if (!fm) { std::cout << "cannot open " << maskFile << std::endl; return; }
      std::string l; std::getline(fm, l);
      int mc, mr; while (fm >> mc >> mr) masked.insert({mc, mr});
   }

   // ---- read the injection peak table
   std::ifstream in(inFile);
   if (!in) { std::cout << "cannot open " << inFile << std::endl; return; }
   std::string line; std::getline(in, line);
   std::map<std::string, int> idx;
   { std::stringstream ss(line); std::string x; int i = 0; while (std::getline(ss, x, ',')) idx[Trim(x)] = i++; }
   for (auto k : {"Col", "Row", "injV", "Mean", "MeanErr", "FitStatus"})
      if (!idx.count(k)) { std::cout << "missing column " << k << " in " << inFile << std::endl; return; }
   std::map<std::pair<int,int>, std::vector<Pt>> pix;
   int nRows = 0, nBad = 0;
   while (std::getline(in, line)) {
      if (Trim(line).empty()) continue;
      std::vector<std::string> v; std::stringstream ss(line); std::string x;
      while (std::getline(ss, x, ',')) v.push_back(Trim(x));
      ++nRows;
      if (std::stoi(v[idx["FitStatus"]]) != 0) { ++nBad; continue; }
      int c = std::stoi(v[idx["Col"]]), r = std::stoi(v[idx["Row"]]);
      double e = kCinj * std::stod(v[idx["injV"]]) / kQe * kEh / 1000.;
      pix[{c, r}].push_back({e, std::stod(v[idx["Mean"]]), std::stod(v[idx["MeanErr"]])});
   }

   std::ofstream csv(Form("%s/inj_bilinear_fit.csv", outDir));
   csv << "pixel,n_points,fit_status,amp,amp_err,R,R_err,L,L_err,x_break,x_break_err,c,c_err,chi2,ndf,chi2_ndf\n";
   TFile fout(Form("%s/inj_bilinear_fit.root", outDir), "RECREATE");
   TMultiGraph *mg = new TMultiGraph("mg_all", "");
   std::vector<TF1*> fits;
   TCanvas *cv = new TCanvas("cv", "", 800, 600);
   cv->SetLeftMargin(0.12); cv->SetRightMargin(0.04); cv->SetTopMargin(0.08); cv->SetBottomMargin(0.12);
   const int colCurve = TColor::GetColorTransparent(kBlue, kAlpha);
   const char *formula = "[0] + ([1] + [2]) / 2. * (x - [3]) + ([1] - [2]) / (2. * [4]) * "
                         "(abs([4] * (x - [3])) + log(1. + exp(-2. * abs([4] * (x - [3])))) - log(2.))";

   int nUsed = 0, nFew = 0, nFail = 0;
   for (int c = 0; c < 16; c++) for (int r = 0; r < 13; r++) {
      if (masked.count({c, r})) continue;
      auto it = pix.find({c, r});
      if (it == pix.end() || (int)it->second.size() < kMinPoints) { ++nFew; continue; }
      std::vector<Pt> pts = it->second;
      std::sort(pts.begin(), pts.end(), [](const Pt &a, const Pt &b) { return a.e < b.e; });
      const int n = pts.size();
      TString name = Form("c%dr%d", c, r);
      TGraphErrors *g = new TGraphErrors(n);
      std::vector<double> ys;
      for (int i = 0; i < n; i++) { g->SetPoint(i, pts[i].e, pts[i].tot); g->SetPointError(i, 0, pts[i].err); ys.push_back(pts[i].tot); }
      g->SetName("inj_" + name); g->SetTitle(name + ";Injected Energy [keV];ToT [#mus]");
      g->SetMarkerStyle(20); g->SetMarkerSize(0.45); g->SetMarkerColor(kBlue); g->SetLineColor(kBlue);   // round markers for injection points

      // start values and limits as in fitcalib_bilinear.py
      std::vector<double> xs; for (auto &p : pts) xs.push_back(p.e);
      auto median = [](std::vector<double> v) { std::sort(v.begin(), v.end()); size_t m = v.size() / 2; return v.size() % 2 ? v[m] : 0.5 * (v[m - 1] + v[m]); };
      double ampI = median(ys), xbI = median(xs);
      double LI = (pts[1].tot - pts[0].tot) / (pts[1].e - pts[0].e);
      double RI = (pts[n - 1].tot - pts[n - 2].tot) / (pts[n - 1].e - pts[n - 2].e);
      TF1 *f = new TF1("bilinear_" + name, formula, pts.front().e, pts.back().e);
      f->SetParNames("amp", "R", "L", "x_break", "c");
      f->SetParLimits(3, pts.front().e, pts.back().e);
      f->SetParLimits(4, 1e-8, 10.);
      // first the start values of fitcalib_bilinear.py, then a few other starts (x_break, c);
      // keep the converged fit with the lowest chi2 (c at its upper limit = a kink, not accepted)
      int st = -1; double bestChi2 = 1e300; std::vector<double> bestPar(5, 0);
      const double xbStarts[] = {xbI, 20., 30., 45.}, cStarts[] = {5e-3, 0.03};
      for (double xb0 : xbStarts) for (double c0 : cStarts) {
         TF1 ft(*f);
         ft.SetParameters(xb0 == xbI ? ampI : g->Eval(xb0), RI, LI, xb0, c0);   // amp = ToT at x_break
         int s1 = g->Fit(&ft, "Q R N");
         bool atLimit = ft.GetParameter(4) > 9.9;
         if (s1 == 0 && !atLimit && ft.GetChisquare() < bestChi2) {
            bestChi2 = ft.GetChisquare(); st = 0;
            for (int i = 0; i < 5; i++) bestPar[i] = ft.GetParameter(i);
         }
      }
      if (st == 0) {   // refit from the best start so that errors, chi2 and ndf belong to it
         f->SetParameters(bestPar.data());
         st = g->Fit(f, "Q R N");
      } else {
         f->SetParameters(ampI, RI, LI, xbI, 5e-3);
         st = g->Fit(f, "Q R N");
         if (st == 0) st = -2;   // only the original start converged, with c at its limit
      }
      if (st != 0) ++nFail;
      f->SetLineColor(colCurve); f->SetLineWidth(1); f->SetNpx(400);
      g->GetListOfFunctions()->Add(f);

      csv << name << "," << n << "," << st;
      for (int i = 0; i < 5; i++) csv << "," << f->GetParameter(i) << "," << f->GetParError(i);
      csv << "," << f->GetChisquare() << "," << f->GetNDF() << "," << (f->GetNDF() > 0 ? f->GetChisquare() / f->GetNDF() : -1) << "\n";

      // per-pixel plot: y range scaled so the points stay below the statbox
      double ymax = std::max(kYHi, 1.75 * *std::max_element(ys.begin(), ys.end()));
      cv->cd(); cv->Clear();
      TH1F *fr = Frame("fr_" + name, name, ymax);
      fr->Draw();
      f->Draw("same");
      g->Draw("P same");
      const int nl = 6;
      TPaveText *sb = new TPaveText(0.60, 0.92 - nl * 0.052, 1 - cv->GetRightMargin(), 1 - cv->GetTopMargin(), "NDC");
      sb->SetFillColor(kWhite); sb->SetBorderSize(1); sb->SetTextAlign(12); sb->SetTextFont(42); sb->SetTextSize(kLabel);
      sb->AddText(Form("#chi^{2} / ndf  %.2f / %d", f->GetChisquare(), f->GetNDF()));
      sb->AddText(Form("amp  %.4g #pm %.2g #mus", f->GetParameter(0), f->GetParError(0)));
      sb->AddText(Form("R  %.4g #pm %.2g #mus/keV", f->GetParameter(1), f->GetParError(1)));
      sb->AddText(Form("L  %.4g #pm %.2g #mus/keV", f->GetParameter(2), f->GetParError(2)));
      sb->AddText(Form("x_{break}  %.4g #pm %.2g keV", f->GetParameter(3), f->GetParError(3)));
      sb->AddText(Form("c  %.4g #pm %.2g keV^{-1}", f->GetParameter(4), f->GetParError(4)));
      sb->Draw();
      cv->SaveAs(Form("%s/png/inj_bilinear_%s.png", outDir, name.Data()));
      delete sb; delete fr;

      fout.cd(); g->Write(); f->Write();
      mg->Add(g, "P"); fits.push_back(f);
      ++nUsed;
   }

   // ---- overlay of all pixels (no title, no statbox)
   cv->cd(); cv->Clear();
   TH1F *fr = Frame("fr_all", "", kYHi);
   fr->Draw();
   for (auto *f : fits) f->Draw("same");
   mg->Draw("P");
   TLegend *lg = new TLegend(0.15, 0.74, 0.62, 0.90);
   lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(kLegend); lg->SetTextFont(42); lg->SetMargin(0.11);
   TF1 *fl = (TF1*)fits.front()->Clone(); fl->SetLineColor(kBlue); fl->SetLineWidth(2);
   TGraph *gl = (TGraph*)mg->GetListOfGraphs()->First()->Clone();
   lg->AddEntry(fl, Form("Bilinear Fits (%d Pixels)", nUsed), "l");
   lg->AddEntry(gl, "Charge Injection Points", "p");
   lg->Draw();
   cv->SaveAs(Form("%s/inj_bilinear_all_overlay.png", outDir));
   cv->SaveAs(Form("%s/inj_bilinear_all_overlay.pdf", outDir));
   fout.cd(); mg->Write();
   fout.Close();
   std::cout << "masked pixels skipped: " << masked.size() << " | input rows " << nRows << " (FitStatus != 0: " << nBad << ") | bilinear fits: " << nUsed << " pixels ("
             << nFail << " with fit status != 0, " << nFew << " pixels with < " << kMinPoints << " points) -> "
             << outDir << "/inj_bilinear_fit.csv" << std::endl;
}
