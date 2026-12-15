// fit_calib_curve.C : per-pixel energy calibration curve ToT(E) = pol2, from the final peak fits (2026-12-07)
//
// Based on 2025KEKbeamtest/v4/analysis/draw_CalibCurve_woStatbox.C and fit_calibration_all_Forpaper.C:
//   points: Gaussian peak means (ToT [us]) with their errors at 30.85 keV (Ba-133), 59.5 keV (Am-241), 81 keV (Ba-133)
//   fit   : pol2 in 28-83 keV (TGraphErrors::Fit, "Q R"; the range only sets where the curve is drawn)
// Note: 3 points and 3 parameters -> the pol2 goes exactly through the points (ndf = 0).
//
// Input : output/peak_fit_final.csv (make_peak_fit_final.py); pixels with all three peaks are used
// Output (in <outDir>)
//   calib_curve_pol2.csv            pixel, p0, p0_err, p1, p1_err, p2, p2_err, chi2, ndf, the three points, note
//   calib_curve_pol2.root           TGraphErrors calib_cXrY with the TF1 pol2_cXrY, TMultiGraph mg_all
//   png/calib_cXrY.png              per pixel, with the pol2 fit statbox (top right), no legend
//   calib_curve_all_overlay.png/.pdf  all pixels overlaid, no statbox
//
// Usage:
//   root -l -b -q 'fit_calib_curve.C+("output/peak_fit_final.csv", "output/calib_curve")'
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

namespace calib {
const double kLabel = 0.04, kTitle = 1.1 * kLabel, kLegend = 0.9 * kLabel;
const double kE31 = 30.85, kE59 = 59.5, kE81 = 81.0;   // [keV]
const double kFitLo = 28, kFitHi = 83;                 // pol2 range [keV] (contains all points; drawn over the full x range)
const double kXLo = 28, kXHi = 83, kYLo = 0, kYHi = 60;
const double kAlpha = 0.15;

std::vector<std::string> Split(const std::string &s)
{
   std::vector<std::string> v; std::string x; std::stringstream ss(s);
   while (std::getline(ss, x, ',')) v.push_back(x);
   if (!s.empty() && s.back() == ',') v.push_back("");
   return v;
}

TH1F *Frame(const char *name, const char *title)
{
   TH1F *fr = new TH1F(name, title, 100, kXLo, kXHi);
   fr->SetMinimum(kYLo); fr->SetMaximum(kYHi); fr->SetStats(0); fr->SetDirectory(nullptr);
   fr->GetXaxis()->SetTitle("Energy [keV]"); fr->GetYaxis()->SetTitle("ToT [#mus]");
   fr->GetXaxis()->SetLabelSize(kLabel); fr->GetXaxis()->SetTitleSize(kTitle);
   fr->GetYaxis()->SetLabelSize(kLabel); fr->GetYaxis()->SetTitleSize(kTitle);
   fr->GetYaxis()->SetTitleOffset(1.2);
   return fr;
}

TLegend *Legend(TF1 *f, TGraph *g, const char *curveLabel)
{
   TLegend *lg = new TLegend(0.15, 0.74, 0.62, 0.90);
   lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(kLegend); lg->SetTextFont(42); lg->SetMargin(0.11);   // shorter line sample
   // opaque copies for the legend symbols, so the entries are readable
   TF1 *fl = (TF1*)f->Clone(); fl->SetLineColor(kBlue); fl->SetLineWidth(2);
   TGraph *gl = (TGraph*)g->Clone(); gl->SetMarkerColor(kBlue); gl->SetLineColor(kBlue);
   lg->AddEntry(fl, curveLabel, "l");
   lg->AddEntry(gl, "Radioactive Source Peaks (^{241}Am, ^{133}Ba)", "p");
   return lg;
}
} // namespace calib

void fit_calib_curve(const char *peakCsv = "output/peak_fit_final.csv", const char *outDir = "output/calib_curve")
{
   using namespace calib;
   gROOT->SetBatch(kTRUE);
   gErrorIgnoreLevel = kWarning;
   gStyle->SetOptStat(0); gStyle->SetOptFit(0);
   gSystem->mkdir(Form("%s/png", outDir), kTRUE);

   std::ifstream in(peakCsv);
   if (!in) { std::cout << "cannot open " << peakCsv << std::endl; return; }
   std::string line; std::getline(in, line);
   std::vector<std::string> head = Split(line);
   std::map<std::string, int> idx;
   for (size_t i = 0; i < head.size(); i++) idx[head[i]] = (int)i;
   for (auto k : {"pixel", "am59_mean_us", "am59_mean_err_us", "ba31_mean_us", "ba31_mean_err_us", "ba81_mean_us", "ba81_mean_err_us"})
      if (!idx.count(k)) { std::cout << "missing column " << k << " in " << peakCsv << std::endl; return; }

   std::ofstream csv(Form("%s/calib_curve_pol2.csv", outDir));
   csv << "pixel,p0,p0_err,p1,p1_err,p2,p2_err,chi2,ndf,fit_status,"
          "tot31_us,tot31_err_us,tot59_us,tot59_err_us,tot81_us,tot81_err_us,note\n";
   TFile fout(Form("%s/calib_curve_pol2.root", outDir), "RECREATE");
   TMultiGraph *mg = new TMultiGraph("mg_all", "");
   std::vector<TF1*> fits;
   TCanvas *cv = new TCanvas("cv", "", 800, 600);
   cv->SetLeftMargin(0.12); cv->SetRightMargin(0.04); cv->SetTopMargin(0.08); cv->SetBottomMargin(0.12);
   const int colCurve = TColor::GetColorTransparent(kBlue, kAlpha);

   int nUsed = 0, nSkip = 0;
   while (std::getline(in, line)) {
      if (!line.empty() && line.back() == '\r') line.pop_back();
      std::vector<std::string> v = Split(line);
      if (v.size() < head.size()) v.resize(head.size());
      const std::string pix = v[idx["pixel"]];
      auto val = [&](const char *k) { return v[idx[k]]; };
      if (val("am59_mean_us").empty() || val("ba31_mean_us").empty() || val("ba81_mean_us").empty()) { ++nSkip; continue; }
      double E[3] = {kE31, kE59, kE81};
      double T[3] = {std::stod(val("ba31_mean_us")), std::stod(val("am59_mean_us")), std::stod(val("ba81_mean_us"))};
      double dT[3] = {std::stod(val("ba31_mean_err_us")), std::stod(val("am59_mean_err_us")), std::stod(val("ba81_mean_err_us"))};

      TGraphErrors *g = new TGraphErrors(3, E, T, nullptr, dT);
      g->SetName(Form("calib_%s", pix.c_str()));
      g->SetTitle(Form("%s;Energy [keV];ToT [#mus]", pix.c_str()));
      g->SetMarkerStyle(21); g->SetMarkerSize(0.6); g->SetMarkerColor(kBlue); g->SetLineColor(kBlue);
      TF1 *f = new TF1(Form("pol2_%s", pix.c_str()), "pol2", kFitLo, kFitHi);
      int st = g->Fit(f, "Q R N");
      f->SetLineColor(colCurve); f->SetLineWidth(1); f->SetNpx(200);
      g->GetListOfFunctions()->Add(f);

      csv << pix;
      for (int i = 0; i < 3; i++) csv << "," << f->GetParameter(i) << "," << f->GetParError(i);
      csv << "," << f->GetChisquare() << "," << f->GetNDF() << "," << st;
      for (int i = 0; i < 3; i++) csv << "," << T[i] << "," << dT[i];
      std::string note = idx.count("note") ? val("note") : "";
      csv << "," << note << "\n";

      // per-pixel plot
      cv->cd(); cv->Clear();
      TH1F *fr = Frame(Form("fr_%s", pix.c_str()), pix.c_str());
      fr->Draw();
      f->Draw("same");
      g->Draw("P same");
      // fit statbox (top right), per-pixel plots only
      TPaveText *sb = new TPaveText(0.62, 0.92 - 3 * 0.055, 1 - cv->GetRightMargin(), 1 - cv->GetTopMargin(), "NDC");
      sb->SetFillColor(kWhite); sb->SetBorderSize(1); sb->SetTextAlign(12); sb->SetTextFont(42); sb->SetTextSize(kLabel);
      sb->AddText(Form("p0  %.4g #pm %.2g", f->GetParameter(0), f->GetParError(0)));
      sb->AddText(Form("p1  %.4g #pm %.2g", f->GetParameter(1), f->GetParError(1)));
      sb->AddText(Form("p2  %.4g #pm %.2g", f->GetParameter(2), f->GetParError(2)));
      sb->Draw();
      cv->SaveAs(Form("%s/png/calib_%s.png", outDir, pix.c_str()));
      delete sb; delete fr;

      fout.cd(); g->Write(); f->Write();
      mg->Add(g, "P"); fits.push_back(f);
      ++nUsed;
   }

   // overlay of all pixels (no title on the summary plot)
   cv->cd(); cv->Clear();
   TH1F *fr = Frame("fr_all", "");
   fr->Draw();
   for (auto *f : fits) f->Draw("same");
   mg->Draw("P");
   TLegend *lg = Legend(fits.front(), (TGraph*)mg->GetListOfGraphs()->First(), Form("2nd-Order Polynomial Fits (%d Pixels)", nUsed));
   lg->Draw();
   cv->SaveAs(Form("%s/calib_curve_all_overlay.png", outDir));
   cv->SaveAs(Form("%s/calib_curve_all_overlay.pdf", outDir));
   fout.cd(); mg->Write();
   fout.Close();
   std::cout << "calibration curves: " << nUsed << " pixels (" << nSkip << " without all three peaks) -> "
             << outDir << "/calib_curve_pol2.csv" << std::endl;
}
