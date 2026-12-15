// snr_analysis.C : per-pixel signal-to-noise ratio of the 3 GeV electrons, SNR = MPV / ENC (2026-12-11)
//
// Based on 2025KEKbeamtest/v4/snr2.C (SNR = MPV / ENC per pixel, histogram, text table) and snr.C (MPV/ENC).
//   signal : Landau MPV [keV] of the s3-calibrated beam energy (langaus_fit_beam.C, valid fits only)
//   noise  : ENC [keV] per pixel from enc_threshold/enc_analysis.C (enc_keV = ENC [e] x 3.62 eV)
//   SNR    = MPV / ENC, error from the MPV and ENC errors added in quadrature (relative)
// Energy scale: the s3 MPV is on the scaled energy axis E = a_s3 x E_inj, so the ENC must use the same scale,
// Q_inj = a_s3 x C_inj x V_inj (decided 2026-12-11). Both ENC files work:
//   - enc_analysis.C run with the a_s3 scale factors (scale_factor column = a_s3): enc_keV is used as it is;
//   - run without scale factors (scale_factor = 1): enc_keV is multiplied by a_s3 from <scaleCsv>.
// For reference the csv and the *_design plots also give the SNR with the design injection charge (a = 1),
// MPV / ENC_design = SNR x a_s3.
// Fixed w.r.t. snr2.C: the text table had a Pedestal_e column in the header but not in the rows (columns shifted);
// the saved histogram is the drawn one (snr2.C wrote it before Rebin(2)).
//
// Output (in <outDir>):
//   snr_results.csv                     pixel, col, row, MPV (+err), a_s3, ENC [keV] (+err), SNR (+err),
//                                       design-C ENC and SNR
//   snr_distribution.png/.pdf           SNR = MPV / ENC (a_s3), statbox (entries, mean, std dev)
//   snr_distribution_gausfit.png/.pdf   same with a Gaussian fit (also snr_design_distribution_gausfit)
//   snr_gaussian.csv                    Gaussian fit of both SNR distributions (mean, sigma, chi2/ndf)
//   snr_map_with_values.png/.pdf        2D map (column, row) of the SNR
//   snr_design_distribution, snr_design_map_with_values (.png/.pdf)   same with the design C_inj ENC (reference)
//   snr_overlay.png/.pdf                both distributions
//   snr_results.root                    histograms and maps
//
// Usage:
//   root -l -b -q 'snr_analysis.C+("output/langaus/langaus_fit_results.csv", "../enc_threshold/output_s3/enc_results.csv", "../calibration/scaled_injection/output/scale_factors.csv", "output/snr")'
#include <TH1D.h>
#include <TF1.h>
#include <TFitResult.h>
#include <TH2D.h>
#include <TCanvas.h>
#include <TLegend.h>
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

namespace snrA {
const double kLabel = 0.04, kTitle = 1.1 * kLabel, kLegend = 0.9 * kLabel;
const double kEVperPair = 3.62;   // same as enc_analysis.C

std::vector<std::string> Split(const std::string &s)
{
   std::vector<std::string> v; std::string x; std::stringstream ss(s);
   while (std::getline(ss, x, ',')) v.push_back(x);
   if (!s.empty() && s.back() == ',') v.push_back("");
   return v;
}

// csv with header -> rows as column-name maps
std::vector<std::map<std::string, std::string>> ReadCsv(const char *path)
{
   std::vector<std::map<std::string, std::string>> rows;
   std::ifstream in(path);
   if (!in) { std::cerr << "ERROR: cannot open " << path << "\n"; return rows; }
   std::string line; std::getline(in, line);
   std::vector<std::string> head = Split(line);
   while (std::getline(in, line)) {
      if (line.empty()) continue;
      std::vector<std::string> v = Split(line);
      std::map<std::string, std::string> r;
      for (size_t i = 0; i < head.size() && i < v.size(); i++) r[head[i]] = v[i];
      rows.push_back(r);
   }
   return rows;
}

void StyleH(TH1 *h, const char *xt, const char *yt)
{
   h->GetXaxis()->SetTitle(xt); h->GetYaxis()->SetTitle(yt);
   for (auto *ax : {h->GetXaxis(), h->GetYaxis()}) { ax->SetLabelSize(kLabel); ax->SetTitleSize(kTitle); }
   h->GetYaxis()->SetTitleOffset(1.2);
}
} // namespace snrA

void snr_analysis(const char *langausCsv = "output/langaus/langaus_fit_results.csv",
                  const char *encCsv = "../enc_threshold/output_s3/enc_results.csv",
                  const char *scaleCsv = "../calibration/scaled_injection/output/scale_factors.csv",
                  const char *outDir = "output/snr", const char *method = "s3")
{
   using namespace snrA;
   gROOT->SetBatch(kTRUE);
   gSystem->mkdir(outDir, kTRUE);

   // ---- inputs
   struct V { double v, e; };
   struct E { double keV, errKeV, s; };   // ENC as in the file, its error, scale factor used in the file
   std::map<std::string, V> mpv;
   std::map<std::string, E> enc;
   std::map<std::string, double> aS3;
   for (auto &r : ReadCsv(langausCsv))
      if (r["method"] == method && r["valid"] == "1" && !r["mpv_keV"].empty())
         mpv[r["pixel"]] = {std::stod(r["mpv_keV"]), std::stod(r["mpv_err_keV"])};
   int nScaled = 0;
   for (auto &r : ReadCsv(encCsv)) {
      if (r["enc_keV"].empty()) continue;
      const double s = r["scale_factor"].empty() ? 1. : std::stod(r["scale_factor"]);
      if (s != 1.) nScaled++;
      // enc_err_e already contains the scale factor (enc_analysis.C: ENC = sigma x s x Q / DeltaThr)
      enc[Form("c%sr%s", r["col"].c_str(), r["row"].c_str())] = {std::stod(r["enc_keV"]), std::stod(r["enc_err_e"]) * kEVperPair * 1e-3, s};
   }
   for (auto &r : ReadCsv(scaleCsv))
      if (!r["a_s3"].empty() && r["s3_fit_status"] == "0") aS3[r["pixel"]] = std::stod(r["a_s3"]);
   std::cout << "MPV (" << method << ", valid): " << mpv.size() << " | ENC: " << enc.size() << " (" << nScaled
             << " with scale factor != 1) | a_s3: " << aS3.size() << std::endl;

   // ---- SNR per pixel
   TH1D *hS = new TH1D("h_snr", "", 60, 0, 120);          // 2 per bin, as drawn in snr2.C (120 bins, Rebin(2))
   TH1D *hD = new TH1D("h_snr_design", "", 60, 0, 120);
   TH2D *map = new TH2D("map_snr", ";Column;Row;SNR", 16, 0, 16, 13, 0, 13);
   TH2D *mapD = new TH2D("map_snr_design", ";Column;Row;SNR", 16, 0, 16, 13, 0, 13);
   for (TH1 *h : {(TH1*)hS, (TH1*)hD, (TH1*)map, (TH1*)mapD}) h->SetDirectory(nullptr);
   std::ofstream csv(Form("%s/snr_results.csv", outDir));
   csv << "pixel,col,row,mpv_keV,mpv_err_keV,a_s3,enc_keV,enc_err_keV,snr,snr_err,enc_design_keV,snr_design\n";
   int nNoEnc = 0, nNoA = 0, nMismatch = 0;
   std::vector<double> vS, vD;
   for (int c = 0; c < 16; c++) for (int r = 0; r < 13; r++) {
      const std::string p = Form("c%dr%d", c, r);
      if (!mpv.count(p)) continue;
      if (!enc.count(p) || !(enc[p].keV > 0)) { std::cerr << "no ENC for " << p << "\n"; nNoEnc++; continue; }
      if (!aS3.count(p)) { std::cerr << "no a_s3 for " << p << "\n"; nNoA++; continue; }
      const double a = aS3[p], m = mpv[p].v, me = mpv[p].e;
      const E &e = enc[p];
      double n, ne;
      if (e.s != 1.) {   // ENC file already made with the scale factors: must be a_s3
         if (std::fabs(e.s / a - 1) > 1e-4) { std::cerr << p << ": ENC scale factor " << e.s << " != a_s3 " << a << "\n"; nMismatch++; continue; }
         n = e.keV; ne = e.errKeV;
      } else { n = a * e.keV; ne = a * e.errKeV; }
      const double nD = n / a;
      const double snr = m / n, snrE = snr * std::hypot(me / m, ne / n), snrD = m / nD;
      hS->Fill(snr); map->SetBinContent(c + 1, r + 1, snr); vS.push_back(snr);
      hD->Fill(snrD); mapD->SetBinContent(c + 1, r + 1, snrD); vD.push_back(snrD);
      csv << p << "," << c << "," << r << "," << m << "," << me << "," << a << "," << n << "," << ne << "," << snr << "," << snrE
          << "," << nD << "," << snrD << "\n";
   }
   if (nNoEnc) std::cout << nNoEnc << " pixels with an MPV but no ENC\n";
   if (nNoA) std::cout << nNoA << " pixels without a_s3\n";
   if (nMismatch) std::cout << nMismatch << " pixels where the ENC file scale factor is not a_s3 (skipped)\n";

   // ---- plots
   TFile fout(Form("%s/snr_results.root", outDir), "RECREATE");
   TCanvas cv("cv", "", 800, 600);
   cv.SetLeftMargin(0.13); cv.SetRightMargin(0.05); cv.SetTopMargin(0.07); cv.SetBottomMargin(0.12);
   gStyle->SetStatFont(42);
   // Gaussian fit of each SNR distribution (as mpv_distribution.C: "gaus" over the histogram range, option "QS0R")
   std::ofstream gcsv(Form("%s/snr_gaussian.csv", outDir));
   gcsv << "distribution,pixels,fit_status,mean,mean_err,sigma,sigma_err,chi2,ndf\n";
   auto drawOne = [&](TH1D *h, const char *xt, const char *name) {
      StyleH(h, xt, "Number of Pixels");
      h->SetLineColor(kBlue); h->SetLineWidth(2);
      // (1) without fit: <name>.png/.pdf, statbox entries / mean / std dev (drawn from a clone)
      {
         TH1D *hn = (TH1D*)h->Clone(Form("%s_nofit", h->GetName())); hn->SetDirectory(nullptr);
         hn->SetMinimum(0); hn->SetMaximum(1.4 * hn->GetMaximum());
         gStyle->SetOptStat(1110); gStyle->SetOptFit(0);
         cv.cd(); cv.Clear(); hn->Draw("hist"); cv.Update();
         if (TPaveStats *st = (TPaveStats*)hn->GetListOfFunctions()->FindObject("stats")) {
            st->SetTextSize(kLabel); st->SetX2NDC(1 - cv.GetRightMargin()); st->SetY2NDC(1 - cv.GetTopMargin());
            st->SetX1NDC(0.68); st->SetY1NDC(1 - cv.GetTopMargin() - 0.17);
         }
         cv.Modified(); cv.Update();
         cv.SaveAs(Form("%s/%s.png", outDir, name)); cv.SaveAs(Form("%s/%s.pdf", outDir, name));
         delete hn;
      }
      // (2) with Gaussian fit: <name>_gausfit.png/.pdf
      TF1 *g = new TF1(Form("f_gaussian_%s", h->GetName()), "gaus", h->GetXaxis()->GetXmin(), h->GetXaxis()->GetXmax());
      g->SetParameters(h->GetMaximum(), h->GetMean(), h->GetStdDev());
      g->SetParLimits(2, 1e-6, 400.);
      g->SetLineColor(kRed); g->SetLineWidth(2); g->SetNpx(1000);
      TFitResultPtr res = h->Fit(g, "QS0R");
      const int status = int(res);
      if (status != 0) std::cout << "WARNING: Gaussian fit status " << status << " (" << name << ")\n";
      h->SetMinimum(0);
      h->SetMaximum(1.6 * std::max(h->GetMaximum(), g->GetParameter(0)));   // keep the peak below the statbox
      gStyle->SetOptStat(10);     // entries
      gStyle->SetOptFit(1111);    // chi2/ndf, probability, parameters with errors
      cv.cd(); cv.Clear(); h->Draw("hist"); g->Draw("same"); cv.Update();
      if (TPaveStats *st = (TPaveStats*)h->GetListOfFunctions()->FindObject("stats")) {
         st->SetTextSize(kLabel * 0.9);
         st->SetX2NDC(1 - cv.GetRightMargin()); st->SetY2NDC(1 - cv.GetTopMargin());
         st->SetX1NDC(0.60); st->SetY1NDC(1 - cv.GetTopMargin() - 0.32);
         st->SetFillColor(kWhite); st->SetBorderSize(1);
      }
      cv.Modified(); cv.Update();
      cv.SaveAs(Form("%s/%s_gausfit.png", outDir, name)); cv.SaveAs(Form("%s/%s_gausfit.pdf", outDir, name));
      fout.cd(); h->Write(); g->Write();
      gcsv << name << "," << h->GetEntries() << "," << status << "," << g->GetParameter(1) << "," << g->GetParError(1) << ","
           << g->GetParameter(2) << "," << g->GetParError(2) << "," << g->GetChisquare() << "," << g->GetNDF() << "\n";
      std::cout << Form("%-28s Gaussian mean %.2f +- %.2f, sigma %.2f +- %.2f, chi2/ndf %.1f/%d",
                        name, g->GetParameter(1), g->GetParError(1), g->GetParameter(2), g->GetParError(2), g->GetChisquare(), g->GetNDF()) << std::endl;
   };
   drawOne(hS, "Signal-to-Noise Ratio", "snr_distribution");
   drawOne(hD, "Signal-to-Noise Ratio (Design C_{inj} ENC)", "snr_design_distribution");

   // overlay
   gStyle->SetOptStat(0); gStyle->SetOptFit(0);
   TH1D *h1 = (TH1D*)hS->Clone("h_snr_ov"), *h2 = (TH1D*)hD->Clone("h_snr_design_ov");
   h1->GetListOfFunctions()->Clear(); h2->GetListOfFunctions()->Clear();   // no Gaussian curves on the overlay
   h1->SetMinimum(0);
   h1->SetLineColor(kRed); h2->SetLineColor(kBlue); h1->SetStats(0); h2->SetStats(0);
   h1->GetXaxis()->SetTitle("Signal-to-Noise Ratio");
   h1->SetMaximum(1.5 * std::max(hS->GetBinContent(hS->GetMaximumBin()), hD->GetBinContent(hD->GetMaximumBin())));
   cv.cd(); cv.Clear(); h1->Draw("hist"); h2->Draw("hist same");
   TLegend lg(0.16, 0.76, 0.94, 0.92);
   lg.SetBorderSize(0); lg.SetFillStyle(0); lg.SetTextSize(kLegend); lg.SetTextFont(42); lg.SetMargin(0.12);
   lg.AddEntry(h1, Form("ENC with a_{s3}: %d Pixels, Mean %.1f, RMS %.1f", int(h1->GetEntries()), h1->GetMean(), h1->GetStdDev()), "l");
   lg.AddEntry(h2, Form("ENC with Design C_{inj}: %d Pixels, Mean %.1f, RMS %.1f", int(h2->GetEntries()), h2->GetMean(), h2->GetStdDev()), "l");
   lg.Draw();
   cv.SaveAs(Form("%s/snr_overlay.png", outDir)); cv.SaveAs(Form("%s/snr_overlay.pdf", outDir));

   // maps
   gStyle->SetPaintTextFormat(".0f");
   auto drawMap = [&](TH2D *m, const std::vector<double> &v, const char *name) {
      if (v.empty()) return;
      TCanvas cm(Form("cm_%s", name), "", 800, 600);
      cm.SetRightMargin(0.18); cm.SetLeftMargin(0.10); cm.SetBottomMargin(0.10);
      m->SetMinimum(*std::min_element(v.begin(), v.end()) - 1e-3); m->SetMaximum(*std::max_element(v.begin(), v.end()));
      for (auto *ax : {m->GetXaxis(), m->GetYaxis(), m->GetZaxis()}) { ax->SetLabelSize(kLabel); ax->SetTitleSize(kTitle); }
      m->GetXaxis()->SetNdivisions(16); m->GetYaxis()->SetNdivisions(13); m->GetZaxis()->SetTitleOffset(1.25);
      m->SetMarkerSize(0.85); m->SetStats(0);
      m->Draw("COLZ TEXT");
      cm.SaveAs(Form("%s/%s.png", outDir, name)); cm.SaveAs(Form("%s/%s.pdf", outDir, name));
      fout.cd(); m->Write();
   };
   drawMap(map, vS, "snr_map_with_values");
   drawMap(mapD, vD, "snr_design_map_with_values");
   fout.Close();

   auto med = [](std::vector<double> v) { std::sort(v.begin(), v.end()); return v.empty() ? NAN : v[v.size() / 2]; };
   if (vS.empty()) { std::cerr << "no SNR computed\n"; return; }
   std::cout << Form("SNR (ENC with a_s3)       : %zu pixels, mean %.2f, median %.2f, RMS %.2f, min %.1f, max %.1f",
                     vS.size(), hS->GetMean(), med(vS), hS->GetStdDev(), *std::min_element(vS.begin(), vS.end()), *std::max_element(vS.begin(), vS.end())) << std::endl;
   std::cout << Form("SNR (ENC with design C)   : %zu pixels, mean %.2f, median %.2f, RMS %.2f, min %.1f, max %.1f",
                     vD.size(), hD->GetMean(), med(vD), hD->GetStdDev(), *std::min_element(vD.begin(), vD.end()), *std::max_element(vD.begin(), vD.end())) << std::endl;
   std::cout << "-> " << outDir << std::endl;
}
