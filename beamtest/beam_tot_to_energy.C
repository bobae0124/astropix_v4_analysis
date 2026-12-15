// beam_tot_to_energy.C : 3 GeV electron beam (KEK) ToT -> energy with the four per-pixel calibrations (2026-12-11)
//
// Based on 2025KEKbeamtest/v4/: allcalibhisto_pol2_bilinear.py (source pol2 and injection bilinear),
//                               thridcalib_convertenergy.py (scaled bilinear s31), thridcalib_fit3sources_3GeVelectron.py.
//
// Calibrations (all ToT = f(E), inverted per hit):
//   source     : pol2 through the 31, 59.5, 81 keV source peaks     (calibration/radioactive_source, pol2_cXrY)
//                inverse as in allcalibhisto_pol2_bilinear.py: analytic, smallest non-negative root;
//                no root (ToT above the pol2 maximum) -> hit not filled (counted as "no_inverse")
//   injection  : bilinear fit of the charge injection points         (calibration/injection, bilinear_cXrY)
//   s31        : injection bilinear with the energy axis scaled by a_s31 (31 keV peak)  (calibration/scaled_injection, f_s31_cXrY)
//   s3         : same with a_s3 (31, 59.5, 81 keV peaks)                                 (f_s3_cXrY)
//   bilinear inverse: TF1::GetX in 0-150 keV (the range of the injection inverse of allcalibhisto_pol2_bilinear.py;
//                the bilinear curves are monotonic), result checked with |f(E) - ToT| < 1e-6 as in thridcalib_convertenergy.py.
//                Note: thridcalib_convertenergy.py used only the injection range of f_s31 (about 14-145 keV);
//                the Landau-Gauss fit range (25-81 keV) is inside it, so the fitted MPVs do not depend on this choice.
// Hits: all hits of the ntuple with 0 <= col < 16, 0 <= row < 13 (no other cut, as the original beam converters).
// Histograms: 200 bins, 0-150 keV (0.75 keV per bin, binning of the s31 / 3-source beam histograms the Landau-Gauss
//             scan was made for), no rebinning. Same bin size for all four calibrations (decided 2026-12-11) so that
//             their MPVs are compared at equal binning; the original source pol2 and injection-only fits used 1.0 keV
//             (0.5 keV histograms with Rebin(2), and 1.0 keV histograms), s31 and the 3-source fits 0.75 keV. The 4th argument sets the number of bins: 600 -> 0.25 keV per bin,
//             the finest binning, which langaus_fit_beam.C can rebin (x2 = 0.5, x3 = 0.75 keV with the same bin edges).
//
// Output (in <outDir>):
//   beam_energy_hists.root      h_energy_<source|injection|s31|s3>_cXrY (TH1D, unnormalized counts),
//                               h_tot_cXrY (ToT, 0.25 us bins, 0-100 us), TNamed "summary" (hit counts)
//   png/overlay/cXrY.png        per pixel: energy histograms of the four calibrations overlaid
//   beam_energy_counts.csv      per pixel and calibration: hits, filled, no calibration curve, no inverse
//
// Usage:
//   root -l -b -q 'beam_tot_to_energy.C+("output/ntuple/3GeV+HV175THR140_20251210-030247.root", "../calibration", "output/energy")'
#include <TFile.h>
#include <TTree.h>
#include <TF1.h>
#include <TH1D.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <TStyle.h>
#include <TROOT.h>
#include <TSystem.h>
#include <TNamed.h>
#include <TString.h>
#include <iostream>
#include <fstream>
#include <vector>
#include <map>
#include <cmath>
#include <algorithm>

namespace beamE {
const double kLabel = 0.04, kTitle = 1.1 * kLabel, kLegend = 0.9 * kLabel;
const double kEmin = 0., kEmax = 150.;
const int kNm = 4;
const char *kMethod[kNm] = {"source", "injection", "s31", "s3"};
const char *kLabelM[kNm] = {"Radioactive Source (pol2)", "Charge Injection (Bilinear)", "Scaled Injection (a_{s31})",
                            "Scaled Injection (a_{s3})"};
const int kColor[kNm] = {kBlue, kGreen + 2, kRed, kMagenta + 1};

// smallest non-negative root of p0 + p1 E + p2 E^2 = tot (allcalibhisto_pol2_bilinear.py: inv_pol2)
double InvPol2(const TF1 *f, double tot)
{
   const double p0 = f->GetParameter(0), p1 = f->GetParameter(1), p2 = f->GetParameter(2);
   if (std::fabs(p2) < 1e-20) {
      if (p1 == 0) return NAN;
      const double E = (tot - p0) / p1;
      return std::isfinite(E) && E >= 0 ? E : NAN;
   }
   const double d = p1 * p1 - 4 * p2 * (p0 - tot);
   if (d < 0) return NAN;
   const double s = std::sqrt(d);
   double best = NAN;
   for (double E : {(-p1 + s) / (2 * p2), (-p1 - s) / (2 * p2)})
      if (std::isfinite(E) && E >= 0 && !(E >= best)) best = E;
   return best;
}

// bilinear (monotonic) inverse in [kEmin, kEmax]
double InvBilinear(TF1 *f, double tot, double tlo, double thi)
{
   if (!(tot >= tlo && tot <= thi)) return NAN;
   const double E = f->GetX(tot, kEmin, kEmax);
   if (!std::isfinite(E) || E < kEmin || E > kEmax) return NAN;
   if (std::fabs(f->Eval(E) - tot) > 1e-6 * std::max(1., std::fabs(tot))) return NAN;
   return E;
}

void StyleAxes(TH1 *h, const char *xt, const char *yt)
{
   h->GetXaxis()->SetTitle(xt); h->GetYaxis()->SetTitle(yt);
   h->GetXaxis()->SetLabelSize(kLabel); h->GetXaxis()->SetTitleSize(kTitle);
   h->GetYaxis()->SetLabelSize(kLabel); h->GetYaxis()->SetTitleSize(kTitle);
   h->GetYaxis()->SetTitleOffset(1.2);
}
} // namespace beamE

void beam_tot_to_energy(const char *ntupleFile = "output/ntuple/3GeV+HV175THR140_20251210-030247.root",
                        const char *calibDir = "../calibration", const char *outDir = "output/energy", int kNbins = 200)
{
   using namespace beamE;
   gROOT->SetBatch(kTRUE);
   gStyle->SetOptStat(0);
   TH1::AddDirectory(kFALSE);

   // ---- calibration curves
   const TString file[kNm] = {Form("%s/radioactive_source/output/calib_curve/calib_curve_pol2.root", calibDir),
                              Form("%s/injection/output/injection_bilinear/inj_bilinear_fit.root", calibDir),
                              Form("%s/scaled_injection/output/scaled_injection.root", calibDir),
                              Form("%s/scaled_injection/output/scaled_injection.root", calibDir)};
   const char *prefix[kNm] = {"pol2_", "bilinear_", "f_s31_", "f_s3_"};
   std::map<int, TF1*> curve[kNm];   // key = 100 * col + row
   std::map<int, std::pair<double, double>> totRange[kNm];
   for (int m = 0; m < kNm; m++) {
      TFile *fc = TFile::Open(file[m]);
      if (!fc || fc->IsZombie()) { std::cerr << "ERROR: cannot open " << file[m] << "\n"; return; }
      for (int c = 0; c < 16; c++) for (int r = 0; r < 13; r++) {
         TF1 *f = (TF1*)fc->Get(Form("%sc%dr%d", prefix[m], c, r));
         if (!f) continue;
         TF1 *g = (TF1*)f->Clone(Form("calib_%s_c%dr%d", kMethod[m], c, r));
         if (m > 0) {   // bilinear family: invert in 0-150 keV
            g->SetRange(kEmin, kEmax);
            totRange[m][100 * c + r] = {g->Eval(kEmin), g->Eval(kEmax)};
         }
         curve[m][100 * c + r] = g;
      }
      fc->Close();
      std::cout << kMethod[m] << ": " << curve[m].size() << " pixel curves from " << file[m] << "\n";
   }

   // ---- histograms
   gSystem->mkdir(Form("%s/png/overlay", outDir), kTRUE);
   std::map<int, TH1D*> hE[kNm], hT;
   std::map<int, long> nHit, nFill[kNm], nNoInv[kNm];
   auto getE = [&](int m, int key) {
      auto it = hE[m].find(key);
      if (it != hE[m].end()) return it->second;
      const int c = key / 100, r = key % 100;
      TH1D *h = new TH1D(Form("h_energy_%s_c%dr%d", kMethod[m], c, r), Form("c%dr%d", c, r), kNbins, kEmin, kEmax);
      StyleAxes(h, "Energy [keV]", "Number of Events");
      return hE[m][key] = h;
   };

   TFile *fin = TFile::Open(ntupleFile);
   if (!fin || fin->IsZombie()) { std::cerr << "ERROR: cannot open " << ntupleFile << "\n"; return; }
   TTree *t = (TTree*)fin->Get("astrov4");
   if (!t) { std::cerr << "ERROR: no tree astrov4 in " << ntupleFile << "\n"; return; }
   std::vector<int> *vrow = nullptr, *vcol = nullptr; std::vector<float> *vtot = nullptr;   // tot_us is std::vector<Float_t> in csv_to_root.C
   t->SetBranchAddress("row", &vrow); t->SetBranchAddress("col", &vcol); t->SetBranchAddress("tot_us", &vtot);
   long nAll = 0, nOut = 0;
   for (Long64_t i = 0; i < t->GetEntries(); i++) {
      t->GetEntry(i);
      for (size_t k = 0; k < vtot->size(); k++) {
         nAll++;
         const int r = vrow->at(k), c = vcol->at(k); const double tot = vtot->at(k);
         if (c < 0 || c >= 16 || r < 0 || r >= 13 || !std::isfinite(tot)) { nOut++; continue; }
         const int key = 100 * c + r;
         nHit[key]++;
         if (!hT.count(key)) {
            hT[key] = new TH1D(Form("h_tot_c%dr%d", c, r), Form("c%dr%d", c, r), 400, 0, 100);
            StyleAxes(hT[key], "ToT [#mus]", "Number of Events");
         }
         hT[key]->Fill(tot);
         for (int m = 0; m < kNm; m++) {
            auto it = curve[m].find(key);
            if (it == curve[m].end()) continue;
            const double E = m == 0 ? InvPol2(it->second, tot)
                                    : InvBilinear(it->second, tot, totRange[m][key].first, totRange[m][key].second);
            if (!std::isfinite(E)) { nNoInv[m][key]++; continue; }
            getE(m, key)->Fill(E);
            nFill[m][key]++;
         }
      }
   }
   fin->Close();

   // ---- write
   TFile fout(Form("%s/beam_energy_hists.root", outDir), "RECREATE");
   for (int m = 0; m < kNm; m++) for (auto &p : hE[m]) p.second->Write();
   for (auto &p : hT) p.second->Write();
   TString sum = Form("hits %ld, out of the pixel matrix %ld;", nAll, nOut);
   std::ofstream csv(Form("%s/beam_energy_counts.csv", outDir));
   csv << "pixel,hits";
   for (int m = 0; m < kNm; m++) csv << "," << kMethod[m] << "_curve," << kMethod[m] << "_filled," << kMethod[m] << "_no_inverse";
   csv << "\n";
   for (auto &p : nHit) {
      const int c = p.first / 100, r = p.first % 100;
      csv << Form("c%dr%d", c, r) << "," << p.second;
      for (int m = 0; m < kNm; m++)
         csv << "," << curve[m].count(p.first) << "," << nFill[m][p.first] << "," << nNoInv[m][p.first];
      csv << "\n";
   }
   for (int m = 0; m < kNm; m++) {
      long f = 0, n = 0;
      for (auto &p : nFill[m]) f += p.second;
      for (auto &p : nNoInv[m]) n += p.second;
      sum += Form(" %s: %zu pixels, filled %ld, no inverse %ld;", kMethod[m], hE[m].size(), f, n);
      std::cout << kMethod[m] << ": " << hE[m].size() << " pixels, filled " << f << ", no inverse " << n << "\n";
   }
   TNamed("summary", sum.Data()).Write();
   fout.Close();

   // ---- per-pixel overlay of the four calibrations
   TCanvas cv("cv", "", 800, 600);
   cv.SetLeftMargin(0.13); cv.SetRightMargin(0.05); cv.SetTopMargin(0.07); cv.SetBottomMargin(0.12);
   for (auto &p : nHit) {
      const int c = p.first / 100, r = p.first % 100;
      std::vector<TH1D*> hs; double ymax = 0;
      for (int m = 0; m < kNm; m++) if (hE[m].count(p.first)) {
         TH1D *h = hE[m][p.first];
         h->SetLineColor(kColor[m]); h->SetLineWidth(2);
         hs.push_back(h); ymax = std::max(ymax, h->GetMaximum());
      }
      if (hs.empty()) continue;
      cv.Clear();
      TH1D *fr = (TH1D*)hs[0]->Clone("frame"); fr->Reset(); fr->SetTitle(Form("c%dr%d", c, r));
      fr->SetMaximum(1.5 * ymax); fr->SetMinimum(0); fr->Draw("axis");
      TLegend lg(0.50, 0.66, 0.94, 0.90);
      lg.SetBorderSize(0); lg.SetFillStyle(0); lg.SetTextSize(kLegend); lg.SetTextFont(42); lg.SetMargin(0.12);
      for (int m = 0; m < kNm; m++) if (hE[m].count(p.first)) { hE[m][p.first]->Draw("hist same"); lg.AddEntry(hE[m][p.first], kLabelM[m], "l"); }
      lg.Draw();
      cv.SaveAs(Form("%s/png/overlay/c%dr%d.png", outDir, c, r));
      delete fr;
   }
   std::cout << "saved " << outDir << "/beam_energy_hists.root, beam_energy_counts.csv, png/overlay/" << std::endl;
}
