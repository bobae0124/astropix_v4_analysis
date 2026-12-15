// fit_scaled_injection.C : per-pixel energy scale factor of the charge-injection calibration from the radioactive-source
//                          peaks (2026-12-07)
//
// Based on 2025KEKbeamtest/v4/: thridcalib_scaledbilinear.py (1 source point), thridcalib_fit3sources.py (3 source
// points, "scale" model), thrid_sfhist.py (scale factor histograms), thrid_overlayallpixel_start1point.py (overlays).
//
//   injection curve : ToT = f(E_inj), bilinear fit of fit_injection_bilinear.C (E_inj = 7 fF x V x 3.62 eV / e)
//   scaled curve    : ToT = f(E / a), i.e. the injection energy axis is multiplied by a (E = a x E_inj);
//                     the injection points move to (a x E_inj, ToT), the source points stay at their energies
//   s31 (1 point)   : a = E_31 / f^-1(ToT_31); error from the 31 keV ToT mean error (da/a = dE_inj/E_inj)
//   s3 (3 points)   : a from a chi2 fit of f(E/a) to the 31, 59.5, 81 keV peak means with their ToT mean errors
//                     (bilinear shape fixed, a in [81/E_inj,max, E_31/E_inj,min] so the points stay on the curve)
//   pixels          : those with a bilinear fit (masked pixels are not there) and the needed source peaks
//
// Inputs : <injRoot>   inj_bilinear_fit.root (TGraphErrors inj_cXrY, TF1 bilinear_cXrY)
//          <peakCsv>   peak_fit_final.csv (am59_*, ba31_*, ba81_* mean and mean error)
// Output (in <outDir>)
//   scale_factors.csv                         pixel, source ToTs, a_s31 (+err), a_s3 (+err, chi2, ndf, status)
//   scaled_injection.root                     scaled curves f_<s31|s3>_cXrY, scaled injection graphs, histograms
//   overlay_bilinear_source31.png/.pdf        unscaled bilinear curves + 31 keV source points (pixels with the 31 keV peak)
//   overlay_bilinear_source3.png/.pdf         unscaled bilinear curves + 31, 59.5, 81 keV source points (pixels with all three)
//   scale_factor_<s31|s3|s59>.png/.pdf        scale factor histogram with Gaussian fit (statbox)
//   scale_factor_overlay.png/.pdf             a_s31, a_s3, a_s59 distributions overlaid (same binning)
//   png/<s31|s3>/scaled_<s31|s3>_cXrY.png     per pixel: scaled injection points, scaled curve, source points (statbox)
//   overlay_scaled_<s31|s3>.png/.pdf          all pixels: scaled curves, scaled injection points, source points
//   overlay_bilinear_source3_visible81, overlay_scaled_s3_visible81, overlay_scaled_s31_visible81 (.png/.pdf): as above,
//                                             only pixels with a visible
//                                             81 keV peak (81 keV not from the sideband method of fit_peaks_invisible81.C)
//   map_scale_factor_<s31|s3|s59>.png/.pdf    2D map (column, row) of a with values; s59 = 59.5 keV only (diagnostic)
//
// Usage:
//   root -l -b -q 'fit_scaled_injection.C+("../injection/output/injection_bilinear/inj_bilinear_fit.root", "../radioactive_source/output/peak_fit_final.csv", "output")'
#include <TFile.h>
#include <TF1.h>
#include <TH1D.h>
#include <TH1F.h>
#include <TH2D.h>
#include <TGraphErrors.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <TPaveText.h>
#include <TFitResult.h>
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
#include <cmath>
#include <algorithm>

namespace scinj {
const double kLabel = 0.04, kTitle = 1.1 * kLabel, kLegend = 0.9 * kLabel;
const double kE31 = 30.85, kE59 = 59.5, kE81 = 81.0;   // [keV], 31 keV as in fit_calib_curve.C
const double kAlpha = 0.15;
const double kInjMarker = 0.45, kSrcMarker = 0.6;
const double kPixInjMarker = 0.9, kPixSrcMarker = 1.1;   // per-pixel plots
const double kXLo = 0, kXHi = 170, kYLo = 0, kYHi = 65;
const char *kBilinear = "[0] + ([1] + [2]) / 2. * (x - [3]) + ([1] - [2]) / (2. * [4]) * "
                        "(abs([4] * (x - [3])) + log(1. + exp(-2. * abs([4] * (x - [3])))) - log(2.))";

struct Src { bool vis81 = true; bool ok = false; double t[3] = {0, 0, 0}, e[3] = {0, 0, 0}; bool has[3] = {false, false, false}; };

std::vector<std::string> Split(const std::string &s)
{
   std::vector<std::string> v; std::string x; std::stringstream ss(s);
   while (std::getline(ss, x, ',')) v.push_back(x);
   if (!s.empty() && s.back() == ',') v.push_back("");
   return v;
}

void StyleAxes(TH1 *h, const char *xt, const char *yt)
{
   h->GetXaxis()->SetTitle(xt); h->GetYaxis()->SetTitle(yt);
   h->GetXaxis()->SetLabelSize(kLabel); h->GetXaxis()->SetTitleSize(kTitle);
   h->GetYaxis()->SetLabelSize(kLabel); h->GetYaxis()->SetTitleSize(kTitle);
   h->GetYaxis()->SetTitleOffset(1.2);
}

TH1F *Frame(const char *name, const char *title, const char *xt, double xlo = kXLo, double xhi = kXHi)
{
   TH1F *fr = new TH1F(name, title, 100, xlo, xhi);
   fr->SetMinimum(kYLo); fr->SetMaximum(kYHi); fr->SetStats(0); fr->SetDirectory(nullptr);
   StyleAxes(fr, xt, "ToT [#mus]");
   return fr;
}

// copy of f with the energy axis scaled by a: f(E/a)
TF1 *Scaled(TF1 *f, double a, const char *name)
{
   TF1 *g = new TF1(name, kBilinear, a * f->GetXmin(), a * f->GetXmax());
   g->SetParameters(f->GetParameter(0), f->GetParameter(1) / a, f->GetParameter(2) / a, a * f->GetParameter(3), f->GetParameter(4) / a);
   g->SetParNames("amp", "R", "L", "x_break", "c");
   g->SetNpx(400);
   return g;
}

TLegend *Legend(double y1 = 0.74)
{
   TLegend *lg = new TLegend(0.15, y1, 0.62, 0.90);
   lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(kLegend); lg->SetTextFont(42); lg->SetMargin(0.11);
   return lg;
}

TPaveText *Box(int n, TCanvas *cv)
{
   TPaveText *b = new TPaveText(0.60, 0.92 - n * 0.055, 1 - cv->GetRightMargin(), 1 - cv->GetTopMargin(), "NDC");
   b->SetFillColor(kWhite); b->SetBorderSize(1); b->SetTextAlign(12); b->SetTextFont(42); b->SetTextSize(kLabel);
   return b;
}
// statbox in the bottom-right corner of the frame
TPaveText *BoxBR(int n, TCanvas *cv)
{
   const double y0 = cv->GetBottomMargin();   // flush with the frame's bottom-right corner
   TPaveText *b = new TPaveText(0.56, y0, 1 - cv->GetRightMargin(), y0 + n * 0.05, "NDC");
   b->SetFillColor(kWhite); b->SetBorderSize(1); b->SetTextAlign(12); b->SetTextFont(42); b->SetTextSize(kLabel);
   return b;
}
} // namespace scinj

void fit_scaled_injection(const char *injRoot = "../injection/output/injection_bilinear/inj_bilinear_fit.root",
                          const char *peakCsv = "../radioactive_source/output/peak_fit_final.csv",
                          const char *outDir = "output")
{
   using namespace scinj;
   gROOT->SetBatch(kTRUE);
   gErrorIgnoreLevel = kWarning;
   gStyle->SetOptStat(0); gStyle->SetOptFit(0);
   gStyle->SetHistLineColor(kBlue);
   TH1::AddDirectory(kFALSE);
   for (auto d : {"", "/png/s31", "/png/s3"}) gSystem->mkdir(Form("%s%s", outDir, d), kTRUE);
   const double E[3] = {kE31, kE59, kE81};

   // ---- source peaks
   std::map<std::string, Src> src;
   {
      std::ifstream in(peakCsv);
      if (!in) { std::cout << "cannot open " << peakCsv << std::endl; return; }
      std::string line; std::getline(in, line);
      std::vector<std::string> head = Split(line); std::map<std::string, int> idx;
      for (size_t i = 0; i < head.size(); i++) idx[head[i]] = (int)i;
      const char *mk[3] = {"ba31_mean_us", "am59_mean_us", "ba81_mean_us"}, *ek[3] = {"ba31_mean_err_us", "am59_mean_err_us", "ba81_mean_err_us"};
      while (std::getline(in, line)) {
         if (!line.empty() && line.back() == '\r') line.pop_back();
         std::vector<std::string> v = Split(line); v.resize(head.size());
         Src s;
         for (int i = 0; i < 3; i++)
            if (!v[idx[mk[i]]].empty()) { s.t[i] = std::stod(v[idx[mk[i]]]); s.e[i] = std::stod(v[idx[ek[i]]]); s.has[i] = s.e[i] > 0; }
         s.ok = true;
         // 81 keV from the sideband method (peak not visible): marked in the note of peak_fit_final.csv
         if (idx.count("note") && v[idx["note"]].find("invisible-sideband") != std::string::npos) s.vis81 = false;
         src[v[idx["pixel"]]] = s;
      }
   }
   TFile *fin = TFile::Open(injRoot);
   if (!fin || fin->IsZombie()) { std::cout << "cannot open " << injRoot << std::endl; return; }

   std::ofstream csv(Form("%s/scale_factors.csv", outDir));
   csv << "pixel,tot31_us,tot31_err_us,tot59_us,tot59_err_us,tot81_us,tot81_err_us,"
          "E_inj_at_tot31_keV,a_s31,a_s31_err,a_s3,a_s3_err,s3_chi2,s3_ndf,s3_fit_status,a_s59,note\n";
   // a_s59: diagnostic only, 1-point scale factor from the 59.5 keV peak (as s59 of thridcalib_scaledbilinear.py)
   TH2D *hMap[3];
   const char *mapTag[3] = {"s31", "s3", "s59"};
   const char *mapZ[3] = {"Energy Scale Factor a (31 keV)", "Energy Scale Factor a (31, 59.5, 81 keV)", "Energy Scale Factor a (59.5 keV)"};
   for (int m = 0; m < 3; m++) hMap[m] = new TH2D(Form("map_a_%s", mapTag[m]), Form(";Column;Row;%s", mapZ[m]), 16, 0, 16, 13, 0, 13);
   TFile fout(Form("%s/scaled_injection.root", outDir), "RECREATE");
   TCanvas *cv = new TCanvas("cv", "", 800, 600);
   cv->SetLeftMargin(0.12); cv->SetRightMargin(0.04); cv->SetTopMargin(0.08); cv->SetBottomMargin(0.12);
   const int colCurve = TColor::GetColorTransparent(kBlue, kAlpha);

   // collected objects for the overlays
   std::vector<TF1*> fOrig, fOrig31, fOrig3, fS31, fS3;   // fOrig31/fOrig3: pixels with the 31 keV / all three peaks
   std::vector<TGraphErrors*> gS31, gS3, src31, src3, gOrig31, gOrig3;   // gOrig: unscaled injection points
   // subset with a visible 81 keV peak (81 keV not from the sideband method)
   std::vector<TF1*> fOrig3v, fS3v, fS31v; std::vector<TGraphErrors*> gOrig3v, gS3v, gS31v, src3v, src31v;
   std::vector<double> aS31, aS3, aS59;

   for (int c = 0; c < 16; c++) for (int r = 0; r < 13; r++) {
      TString pix = Form("c%dr%d", c, r);
      TGraphErrors *g = (TGraphErrors*)fin->Get("inj_" + pix);
      TF1 *f = (TF1*)fin->Get("bilinear_" + pix);
      if (!g || !f) continue;                                  // masked pixel / no injection fit
      Src s = src.count(pix.Data()) ? src[pix.Data()] : Src();
      const double emin = f->GetXmin(), emax = f->GetXmax();
      f->SetLineColor(colCurve); f->SetLineWidth(1); f->SetNpx(400);
      g->SetMarkerStyle(20); g->SetMarkerSize(kInjMarker); g->SetMarkerColor(kBlue); g->SetLineColor(kBlue);
      fOrig.push_back(f);
      std::string note;

      // source graphs (true energies)
      if (s.has[0]) {
         fOrig31.push_back(f); gOrig31.push_back(g);
         TGraphErrors *g1 = new TGraphErrors(1); g1->SetPoint(0, kE31, s.t[0]); g1->SetPointError(0, 0, s.e[0]);
         g1->SetName("src31_" + pix); src31.push_back(g1);
      }
      bool all3 = s.has[0] && s.has[1] && s.has[2];
      TGraphErrors *g3 = nullptr;
      if (all3) {
         fOrig3.push_back(f); gOrig3.push_back(g);
         if (s.vis81) { fOrig3v.push_back(f); gOrig3v.push_back(g); }
         g3 = new TGraphErrors(3);
         for (int i = 0; i < 3; i++) { g3->SetPoint(i, E[i], s.t[i]); g3->SetPointError(i, 0, s.e[i]); }
         g3->SetName("src3_" + pix); src3.push_back(g3);
         if (s.vis81) src3v.push_back(g3);
      }

      // ---- s31: invert the injection curve at the 31 keV ToT
      double a31 = NAN, a31e = NAN, einj = NAN;
      if (s.has[0]) {
         if (s.t[0] >= f->Eval(emin) && s.t[0] <= f->Eval(emax)) {
            einj = f->GetX(s.t[0], emin, emax);
            a31 = kE31 / einj;
            a31e = a31 * (s.e[0] / f->Derivative(einj)) / einj;
         } else note += "31 keV ToT outside the injection curve; ";
      } else note += "no 31 keV peak; ";

      // ---- s3: chi2 fit of f(E/a) to the three source points
      double a3 = NAN, a3e = NAN, chi3 = NAN; int ndf3 = -1, st3 = -1;
      if (all3) {
         double amin = std::max(0.05, kE81 / emax), amax = std::min(5.0, kE31 / emin);
         TF1 fa("fa_" + pix, Form("[0] + ([1] + [2]) / 2. * (x/[5] - [3]) + ([1] - [2]) / (2. * [4]) * "
                                  "(abs([4] * (x/[5] - [3])) + log(1. + exp(-2. * abs([4] * (x/[5] - [3])))) - log(2.))"), kE31 - 1, kE81 + 1);
         for (int i = 0; i < 5; i++) fa.FixParameter(i, f->GetParameter(i));
         fa.SetParameter(5, std::isfinite(a31) ? a31 : 1.0);
         fa.SetParLimits(5, amin, amax);
         TFitResultPtr fr = g3->Fit(&fa, "Q R N S");
         st3 = int(fr); a3 = fa.GetParameter(5); a3e = fa.GetParError(5); chi3 = fa.GetChisquare(); ndf3 = fa.GetNDF();
         if (std::min(a3 - amin, amax - a3) < 1e-6 * (amax - amin)) { note += "s3 at the limit; "; st3 = st3 ? st3 : -2; }
      } else note += "not all three source peaks; ";

      // ---- s59 (diagnostic): invert at the 59.5 keV ToT
      double a59 = NAN;
      if (s.has[1] && s.t[1] >= f->Eval(emin) && s.t[1] <= f->Eval(emax)) a59 = kE59 / f->GetX(s.t[1], emin, emax);
      if (std::isfinite(a31)) hMap[0]->SetBinContent(c + 1, r + 1, a31);
      if (std::isfinite(a3) && st3 == 0) hMap[1]->SetBinContent(c + 1, r + 1, a3);
      if (std::isfinite(a59)) { hMap[2]->SetBinContent(c + 1, r + 1, a59); aS59.push_back(a59); }

      csv << pix;
      for (int i = 0; i < 3; i++) { if (s.has[i]) csv << "," << s.t[i] << "," << s.e[i]; else csv << ",,"; }
      auto num = [](double x) { return std::isfinite(x) ? TString::Format("%.6g", x) : TString(""); };
      csv << "," << num(einj) << "," << num(a31) << "," << num(a31e) << "," << num(a3) << "," << num(a3e) << "," << num(chi3)
          << "," << (ndf3 >= 0 ? TString::Format("%d", ndf3) : TString("")) << "," << (all3 ? TString::Format("%d", st3) : TString(""))
          << "," << num(a59) << "," << note << "\n";

      // ---- scaled curves, scaled injection points, per-pixel plots
      for (int m = 0; m < 2; m++) {
         double a = m == 0 ? a31 : a3, ae = m == 0 ? a31e : a3e;
         if (!std::isfinite(a) || (m == 1 && st3 != 0)) continue;
         const char *tag = m == 0 ? "s31" : "s3";
         TF1 *fs = Scaled(f, a, Form("f_%s_%s", tag, pix.Data()));
         TGraphErrors *gs = new TGraphErrors(g->GetN());
         gs->SetName(Form("inj_%s_%s", tag, pix.Data()));
         for (int i = 0; i < g->GetN(); i++) { gs->SetPoint(i, a * g->GetPointX(i), g->GetPointY(i)); gs->SetPointError(i, 0, g->GetErrorY(i)); }
         gs->SetMarkerStyle(20); gs->SetMarkerSize(kInjMarker); gs->SetMarkerColor(kBlue); gs->SetLineColor(kBlue);
         TGraphErrors *gsrc = m == 0 ? (TGraphErrors*)src31.back() : g3;
         gsrc->SetMarkerStyle(21); gsrc->SetMarkerSize(kSrcMarker); gsrc->SetMarkerColor(kBlack); gsrc->SetLineColor(kBlack);
         (m == 0 ? fS31 : fS3).push_back(fs); (m == 0 ? gS31 : gS3).push_back(gs); (m == 0 ? aS31 : aS3).push_back(a);
         if (m == 1 && s.vis81) { fS3v.push_back(fs); gS3v.push_back(gs); }
         if (m == 0 && s.vis81 && all3) { fS31v.push_back(fs); gS31v.push_back(gs); src31v.push_back(src31.back()); }
         fout.cd(); fs->Write(); gs->Write();

         cv->cd(); cv->Clear();
         TH1F *fr = Frame(Form("fr_%s_%s", tag, pix.Data()), pix, "Scaled Injection Energy [keV]");
         // per-pixel y range (not fixed): largest of curve, injection and source points; headroom for the statbox
         double ymax = fs->GetMaximum(kXLo, kXHi);
         for (auto *gg : {gs, gsrc})
            for (int i = 0; i < gg->GetN(); i++) ymax = std::max(ymax, gg->GetPointY(i) + gg->GetErrorY(i));
         fr->SetMinimum(0); fr->SetMaximum(1.15 * ymax);
         fr->Draw();
         TF1 *fd = (TF1*)fs->Clone(); fd->SetLineColor(kBlue); fd->SetLineWidth(1); fd->Draw("same");
         // larger markers on the per-pixel plot only (overlays keep kInjMarker / kSrcMarker)
         TGraphErrors *gsd = (TGraphErrors*)gs->Clone();   gsd->SetMarkerSize(kPixInjMarker);  gsd->Draw("P same");
         TGraphErrors *gsrcd = (TGraphErrors*)gsrc->Clone(); gsrcd->SetMarkerSize(kPixSrcMarker); gsrcd->Draw("P same");
         // statbox (bottom right): scale factor + scaled bilinear parameters, f_s(E) = f(E/a)
         // errors from the unscaled fit, propagated with a fixed: amp, R/a, L/a, a*x_break, c/a
         TPaveText *sb = BoxBR(m == 0 ? 7 : 9, cv);
         sb->AddText(Form("a  %.4f #pm %.2g", a, ae));
         if (m == 1) { sb->AddText(Form("#chi^{2} / ndf  %.1f / %d", chi3, ndf3)); sb->AddText(Form("a (31 keV only)  %.4f", a31)); }
         // 31 keV source ToT reconstructed with this scaled curve (s31: 30.85 keV by construction)
         double erec = s.has[0] ? fs->GetX(s.t[0], fs->GetXmin(), fs->GetXmax()) : NAN;
         sb->AddText(std::isfinite(erec) ? Form("E_{rec}(ToT_{31})  %.2f keV", erec) : "E_{rec}(ToT_{31})  n/a");
         const double esc[5] = {1., 1. / a, 1. / a, a, 1. / a};
         const char *pnm[5] = {"amp [#mus]", "R [#mus/keV]", "L [#mus/keV]", "x_{break} [keV]", "c [keV^{-1}]"};
         for (int k = 0; k < 5; k++)
            sb->AddText(Form("%s  %.4g #pm %.2g", pnm[k], fs->GetParameter(k), esc[k] * f->GetParError(k)));
         sb->Draw();
         cv->SaveAs(Form("%s/png/%s/scaled_%s_%s.png", outDir, tag, tag, pix.Data()));
         delete sb; delete fr; delete fd; delete gsd; delete gsrcd;
      }
   }

   // ---- overlays of the unscaled bilinear curves with the source points
   auto drawOverlay = [&](const std::vector<TF1*> &fs, const std::vector<TGraphErrors*> &gi, const std::vector<TGraphErrors*> &gsrc,
                          const char *xt, const char *curveLab, const char *srcLab, const char *injLab, const char *base) {
      cv->cd(); cv->Clear();
      TH1F *fr = Frame(Form("fr_%s", base), "", xt);
      fr->Draw();
      for (auto *f : fs) { f->SetLineColor(colCurve); f->SetLineWidth(1); f->Draw("same"); }
      for (auto *g : gi) g->Draw("P same");
      for (auto *g : gsrc) { g->SetMarkerStyle(21); g->SetMarkerSize(kSrcMarker); g->SetMarkerColor(kBlack); g->SetLineColor(kBlack); g->Draw("P same"); }
      TLegend *lg = Legend(injLab ? 0.69 : 0.74);
      TF1 *fl = (TF1*)fs.front()->Clone(); fl->SetLineColor(kBlue); fl->SetLineWidth(2);
      lg->AddEntry(fl, Form("%s (%d Pixels)", curveLab, (int)fs.size()), "l");
      lg->AddEntry(gsrc.front(), srcLab, "p");
      if (injLab) lg->AddEntry(gi.front(), injLab, "p");
      lg->Draw();
      cv->SaveAs(Form("%s/%s.png", outDir, base));
      cv->SaveAs(Form("%s/%s.pdf", outDir, base));
      delete lg; delete fr; delete fl;
   };
   drawOverlay(fOrig31, gOrig31, src31, "Energy [keV]", "Bilinear Fits", "Radioactive Source Peaks (^{133}Ba, 31 keV)",
               "Charge Injection Points", "overlay_bilinear_source31");
   drawOverlay(fOrig3, gOrig3, src3, "Energy [keV]", "Bilinear Fits", "Radioactive Source Peaks (^{241}Am, ^{133}Ba)",
               "Charge Injection Points", "overlay_bilinear_source3");

   // ---- scale factor histograms with Gaussian fit
   const std::vector<double> *aVec[3] = {&aS31, &aS3, &aS59};
   const char *aTitle[3] = {"Energy Scale Factor a (31 keV Source Peak)", "Energy Scale Factor a (31, 59.5, 81 keV Source Peaks)",
                            "Energy Scale Factor a (59.5 keV Source Peak)"};
   for (int m = 0; m < 3; m++) {
      const std::vector<double> &v = *aVec[m];
      const char *tag = mapTag[m];
      if (v.empty()) continue;
      double lo = *std::min_element(v.begin(), v.end()), hi = *std::max_element(v.begin(), v.end()), pad = 0.05 * (hi - lo);
      TH1D *h = new TH1D(Form("h_a_%s", tag), "", 60, lo - pad, hi + pad);
      for (double x : v) h->Fill(x);
      StyleAxes(h, aTitle[m], "Number of Pixels");
      h->SetLineColor(kBlue); h->SetMarkerColor(kBlue); h->SetLineWidth(1);
      TF1 *gf = new TF1(Form("gaus_a_%s", tag), "gaus", lo - pad, hi + pad);
      gf->SetParameters(h->GetMaximum(), h->GetMean(), h->GetStdDev());
      h->Fit(gf, "Q R N L");
      cv->cd(); cv->Clear(); cv->SetLeftMargin(0.13);
      h->SetMaximum(1.9 * std::max(h->GetMaximum(), gf->GetParameter(0)));   // keep the peak below the statbox
      h->Draw("hist");
      gf->SetLineColor(kRed); gf->SetLineWidth(2); gf->SetNpx(400); gf->Draw("same");
      TPaveText *sb = Box(6, cv);
      sb->AddText(Form("Entries  %.0f", h->GetEntries()));
      sb->AddText(Form("#chi^{2} / ndf  %.1f / %d", gf->GetChisquare(), gf->GetNDF()));
      sb->AddText(Form("Constant  %.3g #pm %.2g", gf->GetParameter(0), gf->GetParError(0)));
      sb->AddText(Form("Mean  %.4f #pm %.4f", gf->GetParameter(1), gf->GetParError(1)));
      sb->AddText(Form("Sigma  %.4f #pm %.4f", gf->GetParameter(2), gf->GetParError(2)));
      sb->AddText(Form("RMS  %.4f", h->GetStdDev()));
      sb->Draw();
      cv->SaveAs(Form("%s/scale_factor_%s.png", outDir, tag));
      cv->SaveAs(Form("%s/scale_factor_%s.pdf", outDir, tag));
      cv->SetLeftMargin(0.12);
      fout.cd(); h->Write(); gf->Write();
      std::cout << tag << ": " << v.size() << " pixels, mean " << h->GetMean() << ", RMS " << h->GetStdDev()
                << " | Gaussian mean " << gf->GetParameter(1) << ", sigma " << gf->GetParameter(2) << std::endl;
      delete sb;
   }
   // ---- overlay of the three scale factor distributions (same binning)
   {
      double lo = 1e9, hi = -1e9;
      for (int m = 0; m < 3; m++) for (double x : *aVec[m]) { lo = std::min(lo, x); hi = std::max(hi, x); }
      const double pad = 0.05 * (hi - lo);
      const int col[3] = {kBlue, kRed, kGreen + 2};
      const char *lab[3] = {"a_{s31} (31 keV)", "a_{s3} (31, 59.5, 81 keV)", "a_{s59} (59.5 keV)"};
      TH1D *ho[3]; double ymax = 0;
      for (int m = 0; m < 3; m++) {
         ho[m] = new TH1D(Form("h_a_overlay_%s", mapTag[m]), "", 60, lo - pad, hi + pad);
         for (double x : *aVec[m]) ho[m]->Fill(x);
         ho[m]->SetLineColor(col[m]); ho[m]->SetLineWidth(2); ho[m]->SetStats(0);
         ymax = std::max(ymax, ho[m]->GetMaximum());
      }
      StyleAxes(ho[0], "Energy Scale Factor a", "Number of Pixels");
      ho[0]->SetMaximum(1.45 * ymax);
      cv->cd(); cv->Clear(); cv->SetLeftMargin(0.13);
      ho[0]->Draw("hist"); ho[1]->Draw("hist same"); ho[2]->Draw("hist same");
      TLegend *lg = Legend(0.73); lg->SetX2NDC(0.94);
      for (int m = 0; m < 3; m++)
         lg->AddEntry(ho[m], Form("%s: %d Pixels, Mean %.3f, RMS %.3f", lab[m], int(ho[m]->GetEntries()), ho[m]->GetMean(), ho[m]->GetStdDev()), "l");
      lg->Draw();
      cv->SaveAs(Form("%s/scale_factor_overlay.png", outDir));
      cv->SaveAs(Form("%s/scale_factor_overlay.pdf", outDir));
      cv->SetLeftMargin(0.12);
      fout.cd(); for (int m = 0; m < 3; m++) ho[m]->Write();
      delete lg;
   }

   // ---- overlays of the scaled curves
   drawOverlay(fS31, gS31, src31, "Scaled Injection Energy [keV]", "Scaled Bilinear Fits", "Radioactive Source Peak (^{133}Ba, 31 keV)",
               "Scaled Charge Injection Points", "overlay_scaled_s31");
   drawOverlay(fS3, gS3, src3, "Scaled Injection Energy [keV]", "Scaled Bilinear Fits", "Radioactive Source Peaks (^{241}Am, ^{133}Ba)",
               "Scaled Charge Injection Points", "overlay_scaled_s3");
   // only pixels with a visible 81 keV peak
   drawOverlay(fOrig3v, gOrig3v, src3v, "Energy [keV]", "Bilinear Fits", "Radioactive Source Peaks (^{241}Am, ^{133}Ba)",
               "Charge Injection Points", "overlay_bilinear_source3_visible81");
   drawOverlay(fS3v, gS3v, src3v, "Scaled Injection Energy [keV]", "Scaled Bilinear Fits", "Radioactive Source Peaks (^{241}Am, ^{133}Ba)",
               "Scaled Charge Injection Points", "overlay_scaled_s3_visible81");
   drawOverlay(fS31v, gS31v, src31v, "Scaled Injection Energy [keV]", "Scaled Bilinear Fits", "Radioactive Source Peak (^{133}Ba, 31 keV)",
               "Scaled Charge Injection Points", "overlay_scaled_s31_visible81");
   // ---- 2D maps of the scale factors (empty = no value: masked, no injection fit or no source peak)
   gStyle->SetPaintTextFormat(".2f");
   for (int m = 0; m < 3; m++) {
      TCanvas cm(Form("cm_%s", mapTag[m]), "", 800, 600);
      cm.SetRightMargin(0.18); cm.SetLeftMargin(0.10); cm.SetBottomMargin(0.10);
      TH2D *h = hMap[m];
      double lo = 1e9, hi = -1e9;
      for (int bx = 1; bx <= 16; bx++) for (int by = 1; by <= 13; by++) {
         double v = h->GetBinContent(bx, by); if (v > 0) { lo = std::min(lo, v); hi = std::max(hi, v); }
      }
      h->SetMinimum(lo - 1e-4); h->SetMaximum(hi);
      for (auto *ax : {h->GetXaxis(), h->GetYaxis(), h->GetZaxis()}) { ax->SetLabelSize(kLabel); ax->SetTitleSize(kTitle); }
      h->GetXaxis()->SetNdivisions(16); h->GetYaxis()->SetNdivisions(13);
      h->GetZaxis()->SetTitleOffset(1.25);
      h->SetMarkerSize(0.85);   // text size of the values
      h->Draw("COLZ TEXT");
      cm.SaveAs(Form("%s/map_scale_factor_%s.png", outDir, mapTag[m]));
      cm.SaveAs(Form("%s/map_scale_factor_%s.pdf", outDir, mapTag[m]));
      fout.cd(); h->Write();
   }
   fout.Close();
   std::cout << "pixels with an injection curve: " << fOrig.size() << " | s31: " << aS31.size() << " | s3: " << aS3.size()
             << " -> " << outDir << "/scale_factors.csv" << std::endl;
}
