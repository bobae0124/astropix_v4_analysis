// fit_peaks_new.C : per-pixel source peak fits with an automatic peak finder (no per-pixel manual ranges)
//   Am-241 59.5 keV, Ba-133 31 keV and 81 keV, on 0.25 us ToT bins (histograms from csv_to_root.C)
//
// Peak finder
//   1) smooth a copy of the histogram (5-bin running mean) and list local maxima ("candidates")
//   2) continuum estimate with the SNIP algorithm (TSpectrum::Background, window kSnipWindow bins);
//      for each candidate: prominence = smoothed height above the (smoothed) continuum,
//      net counts = raw counts in the 5 bins around the maximum minus the continuum,
//      significance = net / sqrt(raw counts); candidates need net >= kMinNet and significance >= kMinSig;
//      width from the half-prominence crossings
//   3) choose the peak:
//        Am 59.5 keV : the highest-ToT candidate with significance >= kMinSig
//                      (59.5 keV is the highest-energy line; below it are the noise / low-energy region)
//        Ba 31 keV   : the most significant candidate above 3 us
//        Ba 81 keV   : the most significant candidate in a ToT window set by the 31 keV peak:
//                      pass 1: ToT81/ToT31 in [1.4, 2.8]; pass 2: within +-20% of the median ratio of pass 1
// Fit
//   core fit: Gaussian in mean +- 1.5 sigma (mean kept near the candidate), iterated until mean and sigma
//   change by < 5% / 10% of sigma (max 8 iterations). Initial sigma from the half-prominence width.
//   Am 59.5 keV and Ba 31 keV: core fit = final result (background under the peak core is small / flat).
//   Ba 81 keV (small peak on the Compton continuum): Gaussian + linear background in mean +- 2.5 sigma,
//   start from the candidate (position, half-prominence width <= 0.05*ToT), one refinement of the range;
//   the mean is limited to +- 1 sigma around the start (no sliding down the continuum) and
//   sigma <= 0.10*ToT (the Gaussian must not absorb the Compton shoulder).
//   peak significance = net peak counts / sqrt(all counts) within mean +- 2 sigma
// Quality flag (CSV column "flag")
//   0 ok | 1 no candidate | 2 fit failed | 3 sigma at limit | 4 low peak significance (< kMinPeakSig) or
//   unconstrained fit (ndf < 2, sigma error > 50%, amplitude error > 100%)
//   | 5 core fit not converged
//
// Usage:
//   root -l -b -q 'fit_peaks_new.C+("output/histo/histo_am241_merged.root", "output/histo/histo_ba133_merged.root", "output/fit_new")'
#include <TFile.h>
#include <TH1D.h>
#include <TF1.h>
#include <TPaveText.h>
#include <TCanvas.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TROOT.h>
#include <TError.h>
#include <TMath.h>
#include <TSpectrum.h>
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <vector>

namespace pf {
const int    kNCol = 16, kNRow = 13;
const int    kSmooth = 2;          // running mean half width in bins (5 bins = 1.25 us)
const int    kSnipWindow = 16;     // SNIP continuum window [bins] (4 us), wider than the peaks (FWHM <~ 3 us)
const double kMinSig = 5.;         // candidate significance threshold
const double kMinNet = 10.;        // candidate net counts threshold
const double kMinPeakSig = 5.;     // fitted peak significance threshold
const double kCoreNSigma = 1.5;    // core Gaussian fit range = mean +- kCoreNSigma * sigma
const double kBkgNSigma = 2.5;     // Gaussian + pol1 fit range (81 keV) = mean +- kBkgNSigma * sigma
const double kBkgSigRel = 0.05;    // 81 keV: start sigma <= 0.05 * ToT, sigma limit 0.10 * ToT (Am 59.5 keV: sigma/ToT ~ 0.03)
const double kSigMin = 0.1, kSigMax = 5.;   // allowed sigma [us]
const double kRatioLo = 1.4, kRatioHi = 2.8, kRatioWin = 0.2;  // 81/31 keV ToT ratio windows
const double kLabel = 0.04, kTitle = 1.1 * kLabel;

struct Cand { double x, height, prom, sig, width; };
struct Result {
   int flag = 1; int nCand = 0;
   double mean = 0, meanErr = 0, sigma = 0, sigmaErr = 0, amp = 0, ampErr = 0, b0 = 0, b1 = 0;
   double chi2 = 0; int ndf = 0; double lo = 0, hi = 0, candSig = 0, peakSig = 0;
   TF1 *f = nullptr;
};

std::vector<double> Smooth(TH1 *h)
{
   int n = h->GetNbinsX();
   std::vector<double> s(n + 2, 0.);
   for (int b = 1; b <= n; b++) {
      double sum = 0; int k = 0;
      for (int j = b - kSmooth; j <= b + kSmooth; j++) if (j >= 1 && j <= n) { sum += h->GetBinContent(j); ++k; }
      s[b] = sum / k;
   }
   return s;
}

std::vector<Cand> FindCandidates(TH1 *h, double xmin, double xmax)
{
   std::vector<Cand> out;
   std::vector<double> s = Smooth(h);
   // continuum (SNIP), smoothed the same way
   TSpectrum sp;
   TH1 *bk = sp.Background(h, kSnipWindow, "nosmoothing BackOrder2 nodraw");
   std::vector<double> bs = Smooth(bk);
   delete bk;
   int n = h->GetNbinsX();
   int b1 = std::max(2, h->FindBin(xmin)), b2 = std::min(n - 1, h->FindBin(xmax));
   for (int b = b1; b <= b2; b++) {
      if (!(s[b] > s[b-1] && s[b] >= s[b+1]) || s[b] <= 0) continue;
      double prom = s[b] - bs[b];
      if (prom <= 0) continue;
      double raw = 0;
      for (int j = b - kSmooth; j <= b + kSmooth; j++) if (j >= 1 && j <= n) raw += h->GetBinContent(j);
      double net = prom * (2 * kSmooth + 1);
      if (raw <= 0 || net < kMinNet) continue;
      double sig = net / std::sqrt(raw);
      // width at half prominence (above the continuum)
      int jl = b, jr = b;
      while (jl > 1 && s[jl] - bs[jl] > 0.5 * prom) --jl;
      while (jr < n && s[jr] - bs[jr] > 0.5 * prom) ++jr;
      double width = (h->GetBinCenter(jr) - h->GetBinCenter(jl)) / 2.355;
      out.push_back({h->GetBinCenter(b), s[b], prom, sig, width});
   }
   return out;
}

// Gaussian fit around x0; withBkg: final Gaussian + pol1 fit (81 keV)
Result FitPeak(TH1 *h, double x0, double w0, const char *name, bool withBkg)
{
   Result R;
   double mu = x0, sg = std::min(std::max(w0, 0.2), 3.0), bw = h->GetBinWidth(1);
   TF1 *g = new TF1(Form("%s_core", name), "gaus", 0, 500);
   TF1 *f = new TF1(name, "gaus(0)+pol1(3)", 0, 500);
   int st = -1; bool conv = false;
   if (!withBkg) {
      // core Gaussian fit, iterated; the mean must stay within +-max(sigma0, 0.5 us) of the candidate
      const double mlo = x0 - std::max(sg, 0.5), mhi = x0 + std::max(sg, 0.5);
      for (int it = 0; it < 8; it++) {
         double lo = mu - kCoreNSigma * sg, hi = mu + kCoreNSigma * sg;
         if (hi - lo < 5 * bw) { lo = mu - 2.5 * bw; hi = mu + 2.5 * bw; }
         g->SetRange(lo, hi);
         g->SetParameters(std::max(h->GetBinContent(h->FindBin(mu)), 1.), std::min(std::max(mu, mlo), mhi), sg);
         g->SetParLimits(0, 0, 10 * h->GetMaximum() + 10);
         g->SetParLimits(1, std::max(lo, mlo), std::min(hi, mhi));
         g->SetParLimits(2, kSigMin, kSigMax);
         st = h->Fit(g, "RQ0");
         double nmu = g->GetParameter(1), nsg = g->GetParameter(2);
         bool stable = std::fabs(nmu - mu) < 0.05 * nsg && std::fabs(nsg - sg) < 0.10 * nsg;
         mu = nmu; sg = nsg;
         if (stable && it > 0) { conv = true; break; }
      }
      f->SetRange(g->GetXmin(), g->GetXmax());     // store as gaus + (zero) pol1
      f->SetParameters(g->GetParameter(0), g->GetParameter(1), g->GetParameter(2), 0, 0);
      for (int k = 0; k < 3; k++) f->SetParError(k, g->GetParError(k));
      f->SetChisquare(g->GetChisquare()); f->SetNDF(g->GetNDF());
   } else {
      // Gaussian + linear background (peak on a continuum): range from the candidate, then one refinement;
      // the mean is kept within +-1 sigma of the start so the fit cannot slide down the continuum.
      // Start width capped at kBkgSigRel * ToT and sigma limited to 2 * kBkgSigRel * ToT, so that the
      // Gaussian cannot absorb the broad Compton shoulder.
      sg = std::max(0.3, std::min(w0, kBkgSigRel * x0));
      const double sgMax = 2 * kBkgSigRel * x0;
      for (int it = 0; it < 2; it++) {
         double lo = mu - kBkgNSigma * sg, hi = mu + kBkgNSigma * sg;
         f->SetRange(lo, hi);
         double yl = h->GetBinContent(h->FindBin(lo)), yr = h->GetBinContent(h->FindBin(hi));
         double slope = (yr - yl) / (hi - lo), off = yl - slope * lo;
         f->SetParameters(std::max(h->GetBinContent(h->FindBin(mu)) - (off + slope * mu), 1.), mu, sg, off, slope);
         f->SetParLimits(0, 0, 10 * h->GetMaximum() + 10);
         f->SetParLimits(1, mu - sg, mu + sg);
         f->SetParLimits(2, kSigMin, sgMax);
         st = h->Fit(f, "RQ0");
         if (st != 0) break;
         double nmu = f->GetParameter(1), nsg = f->GetParameter(2);
         conv = std::fabs(nmu - mu) < 0.05 * nsg && std::fabs(nsg - sg) < 0.05 * nsg;
         mu = nmu; sg = nsg;
      }
      conv = (st == 0);                            // 2 fixed steps; convergence not required
   }
   delete g;
   R.f = f; R.mean = f->GetParameter(1); R.meanErr = f->GetParError(1);
   R.sigma = f->GetParameter(2); R.sigmaErr = f->GetParError(2);
   R.amp = f->GetParameter(0); R.ampErr = f->GetParError(0);
   R.b0 = f->GetParameter(3); R.b1 = f->GetParameter(4);
   R.chi2 = f->GetChisquare(); R.ndf = f->GetNDF(); R.lo = f->GetXmin(); R.hi = f->GetXmax();
   // peak significance within mean +- 2 sigma
   int b1 = h->FindBin(R.mean - 2 * R.sigma), b2 = h->FindBin(R.mean + 2 * R.sigma);
   double all = h->Integral(b1, b2);
   double net = R.amp * R.sigma * std::sqrt(2 * TMath::Pi()) / bw * 0.9545;
   R.peakSig = all > 0 ? net / std::sqrt(all) : 0;
   if (st != 0) R.flag = 2;
   else if (R.sigma <= kSigMin * 1.001 || R.sigma >= (withBkg ? 2 * kBkgSigRel * x0 : kSigMax) * 0.999) R.flag = 3;
   else if (R.peakSig < kMinPeakSig || R.ndf < 2 || R.sigmaErr > 0.5 * R.sigma || R.ampErr > R.amp) R.flag = 4;  // weak / unconstrained
   else if (!conv) R.flag = 5;
   else R.flag = 0;
   return R;
}

void WriteRow(std::ofstream &o, const char *src, const char *peak, int c, int r, const Result &R)
{
   o << src << "," << peak << "," << c << "," << r << "," << R.mean << "," << R.meanErr << "," << R.sigma << ","
     << R.sigmaErr << "," << R.amp << "," << R.chi2 << "," << R.ndf << "," << (R.ndf > 0 ? R.chi2 / R.ndf : -1) << ","
     << R.lo << "," << R.hi << "," << R.ampErr << "," << R.b0 << "," << R.b1 << "," << R.candSig << "," << R.peakSig << ","
     << R.nCand << "," << R.flag << "\n";
}

// per-pixel plot: histogram, fit(s) (red = flag 0, magenta = flagged), background line (grey dashed),
// box with Entries and fit results
void SavePixelPlot(TCanvas *cv, TH1 *h, const std::vector<Result*> &res, const std::vector<TString> &names,
                   const TString &title, const TString &dir, const TString &name)
{
   static const char *flagName[6] = {"ok", "no peak", "fit failed", "#sigma at limit", "low significance", "not converged"};
   h->SetTitle(title);
   h->GetXaxis()->SetTitle("ToT [#mus]"); h->GetYaxis()->SetTitle("Counts / 0.25 #mus");
   h->GetXaxis()->SetLabelSize(kLabel); h->GetXaxis()->SetTitleSize(kTitle);
   h->GetYaxis()->SetLabelSize(kLabel); h->GetYaxis()->SetTitleSize(kTitle);
   h->GetYaxis()->SetTitleOffset(1.3); h->GetXaxis()->SetRangeUser(0, 60); h->SetLineColor(kBlue + 1);
   std::vector<TF1*> bkg;
   for (auto *R : res) {
      if (!R->f || (R->b0 == 0 && R->b1 == 0)) continue;
      TF1 *b = new TF1(Form("%s_bkg", R->f->GetName()), "pol1", R->lo, R->hi);
      b->SetParameters(R->b0, R->b1); b->SetLineColor(kGray + 1); b->SetLineStyle(2); b->SetLineWidth(2);
      bkg.push_back(b);
   }
   const double lineH = 0.052;
   int nLines = 1;
   for (auto *R : res) nLines += R->f ? 4 : 1;
   TPaveText box(0.58, 0.92 - lineH * nLines, 0.96, 0.92, "NDC");
   box.SetFillColor(kWhite); box.SetBorderSize(1); box.SetTextAlign(12); box.SetTextSize(kLabel); box.SetTextFont(42);
   box.AddText(Form("Entries  %.0f", h->GetEntries()));
   for (size_t i = 0; i < res.size(); i++) {
      Result *R = res[i];
      if (!R->f) { box.AddText(Form("#bf{%s}  %s", names[i].Data(), flagName[R->flag])); continue; }
      box.AddText(Form("#bf{%s}  #chi^{2}/ndf %.1f / %d (%s)", names[i].Data(), R->chi2, R->ndf, flagName[R->flag]));
      box.AddText(Form("Constant  %.4g #pm %.2g", R->amp, R->ampErr));
      box.AddText(Form("Mean  %.3f #pm %.3f #mus", R->mean, R->meanErr));
      box.AddText(Form("Sigma  %.3f #pm %.3f #mus", R->sigma, R->sigmaErr));
   }
   for (int logy = 0; logy < 2; logy++) {
      cv->cd(); cv->SetLogy(logy); h->SetMinimum(logy ? 0.5 : 0);
      h->SetMaximum(logy ? h->GetMaximum() * 20 : h->GetMaximum() * 1.6);
      h->Draw("hist");
      for (auto *R : res) if (R->f) {
         R->f->SetLineColor(R->flag == 0 ? kRed : kMagenta); R->f->SetLineWidth(2); R->f->SetNpx(400); R->f->Draw("same");
      }
      for (auto *b : bkg) b->Draw("same");
      box.Draw();
      const char *sub = logy ? "log" : "linear";
      cv->SaveAs(Form("%s/%s/%s_%s.png", dir.Data(), sub, name.Data(), sub));
      h->SetMaximum(-1111);
   }
   for (auto *b : bkg) delete b;
}
} // namespace pf

void fit_peaks_new(const char *amFile, const char *baFile, const char *outDir = "output/fit_new")
{
   using namespace pf;
   gROOT->SetBatch(kTRUE);
   gErrorIgnoreLevel = kWarning;
   gStyle->SetOptStat(0);
   for (auto d : {"", "/png/am241/linear", "/png/am241/log", "/png/ba133/linear", "/png/ba133/log"})
      gSystem->mkdir(Form("%s%s", outDir, d), kTRUE);
   std::ofstream csv(Form("%s/peak_fit_new.csv", outDir));
   csv << "source,peak_keV,col,row,mean_us,mean_err_us,sigma_us,sigma_err_us,amplitude,chi2,ndf,chi2_ndf,fit_lo_us,fit_hi_us,"
          "amplitude_err,bkg_p0,bkg_p1,cand_significance,peak_significance,n_candidates,flag\n";
   TFile fout(Form("%s/peak_fit_new.root", outDir), "RECREATE");
   TCanvas *cv = new TCanvas("cv", "", 800, 600);
   cv->SetLeftMargin(0.13); cv->SetRightMargin(0.04); cv->SetTopMargin(0.08);
   int nFlag[3][6] = {{0}};

   // ---------------- Am-241 59.5 keV
   TFile *fa = TFile::Open(amFile);
   if (!fa || fa->IsZombie()) { std::cout << "cannot open " << amFile << std::endl; return; }
   for (int c = 0; c < kNCol; c++) for (int r = 0; r < kNRow; r++) {
      TH1 *h0 = (TH1*)fa->Get(Form("h_totus_c%dr%d", c, r));
      if (!h0 || h0->GetEntries() < 10) continue;
      TH1 *h = (TH1*)h0->Clone(Form("am241_c%dr%d", c, r)); h->SetDirectory(nullptr);
      auto cands = FindCandidates(h, 1., 100.);
      Result R; R.nCand = cands.size();
      const Cand *best = nullptr;
      for (auto &x : cands) if (x.sig >= kMinSig && (!best || x.x > best->x)) best = &x;
      if (best) { R = FitPeak(h, best->x, best->width, Form("fit59_c%dr%d", c, r), false); R.nCand = cands.size(); R.candSig = best->sig; }
      WriteRow(csv, "am241", "59.5", c, r, R); nFlag[0][R.flag]++;
      fout.cd(); h->Write(); if (R.f) R.f->Write();
      SavePixelPlot(cv, h, {&R}, {"59.5 keV"}, Form("Am-241 c%dr%d (new peak finder)", c, r), Form("%s/png/am241", outDir), Form("am241_c%dr%d", c, r));
   }
   fa->Close();

   // ---------------- Ba-133: 31 keV, then 81 keV in two passes
   TFile *fb = TFile::Open(baFile);
   if (!fb || fb->IsZombie()) { std::cout << "cannot open " << baFile << std::endl; return; }
   struct Pix { int c, r; TH1 *h; Result r31; std::vector<Cand> cands81; };
   std::vector<Pix> pix;
   for (int c = 0; c < kNCol; c++) for (int r = 0; r < kNRow; r++) {
      TH1 *h0 = (TH1*)fb->Get(Form("h_totus_c%dr%d", c, r));
      if (!h0 || h0->GetEntries() < 300) continue;
      TH1 *h = (TH1*)h0->Clone(Form("ba133_c%dr%d", c, r)); h->SetDirectory(nullptr);
      auto cands = FindCandidates(h, 3., 100.);
      Pix p{c, r, h, Result(), {}};
      const Cand *best = nullptr;
      for (auto &x : cands) if (x.sig >= kMinSig && (!best || x.sig > best->sig)) best = &x;
      if (best) { p.r31 = FitPeak(h, best->x, best->width, Form("fit31_c%dr%d", c, r), false); p.r31.candSig = best->sig; }
      p.r31.nCand = cands.size();
      if (p.r31.flag == 0) p.cands81 = FindCandidates(h, p.r31.mean + 3 * p.r31.sigma, 100.);
      pix.push_back(p);
   }
   auto pick81 = [&](const Pix &p, double rlo, double rhi) -> const Cand* {
      const Cand *best = nullptr;
      for (auto &x : p.cands81) {
         double ratio = x.x / p.r31.mean;
         if (ratio < rlo || ratio > rhi || x.sig < kMinSig) continue;
         if (!best || x.sig > best->sig) best = &x;
      }
      return best;
   };
   // pass 1: wide ratio window -> median ratio
   std::vector<double> ratios;
   for (auto &p : pix) if (p.r31.flag == 0) if (auto *b = pick81(p, kRatioLo, kRatioHi)) ratios.push_back(b->x / p.r31.mean);
   double med = ratios.empty() ? 0.5 * (kRatioLo + kRatioHi) : TMath::Median(ratios.size(), ratios.data());
   std::cout << "[new] Ba-133 81/31 keV ToT ratio, pass 1: median " << med << " (" << ratios.size() << " pixels)" << std::endl;
   // pass 2
   for (auto &p : pix) {
      Result r81;
      if (p.r31.flag == 0) {
         const Cand *b = pick81(p, med * (1 - kRatioWin), med * (1 + kRatioWin));
         r81.nCand = p.cands81.size();
         if (b) { r81 = FitPeak(p.h, b->x, b->width, Form("fit81_c%dr%d", p.c, p.r), true); r81.nCand = p.cands81.size(); r81.candSig = b->sig; }
      }
      WriteRow(csv, "ba133", "31", p.c, p.r, p.r31); nFlag[1][p.r31.flag]++;
      WriteRow(csv, "ba133", "81", p.c, p.r, r81);   nFlag[2][r81.flag]++;
      fout.cd(); p.h->Write(); if (p.r31.f) p.r31.f->Write(); if (r81.f) r81.f->Write();
      SavePixelPlot(cv, p.h, {&p.r31, &r81}, {"31 keV", "81 keV"}, Form("Ba-133 c%dr%d (new peak finder)", p.c, p.r), Form("%s/png/ba133", outDir), Form("ba133_c%dr%d", p.c, p.r));
   }
   fb->Close();
   fout.Close();
   const char *nm[3] = {"Am-241 59.5 keV", "Ba-133 31 keV  ", "Ba-133 81 keV  "};
   for (int i = 0; i < 3; i++)
      std::cout << "[new] " << nm[i] << "  ok " << nFlag[i][0] << " | no peak " << nFlag[i][1] << " | fit failed " << nFlag[i][2]
                << " | sigma at limit " << nFlag[i][3] << " | low significance " << nFlag[i][4] << " | not converged " << nFlag[i][5] << std::endl;
   std::cout << "-> " << outDir << "/peak_fit_new.csv" << std::endl;
}
