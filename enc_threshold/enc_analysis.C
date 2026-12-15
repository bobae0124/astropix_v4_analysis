// enc_analysis.C
//
// AstroPix v4 ENC from a threshold scan with fixed injection charge (0.15 V injection only), in one macro:
//   [1] injection CSV -> number of hits per pixel/threshold (+ v4 col/row check)   (was thresholdscan.C)
//   [2] normalized S-curve erf fit per pixel: y = 0.5*(1 - Erf((x-T50)/(sqrt2*sigma)))  (was fit_erf2.C)
//   [3] ENC per pixel with the noise scan result (pedestal, noise sigma)            (was cal_enc.C)
//         DeltaThr = T50_inj - T50_noise,  dQ/dThr = Q_inj / DeltaThr,  ENC = sigma_noise * dQ/dThr
//         Q_inj = s * C_inj * V_inj, s = optional per-pixel scale factor (default 1 = design capacitance)
//   [4] plots: all-pixel S-curve overlay, DeltaThr and ENC distributions           (was overlay_norm_erf.C, enc_minmax2.C)
//         ENC [keV] = ENC * 3.62 eV
//         effective threshold [keV] = (140 mV - T50_noise) * dQ/dThr * 3.62 eV          (was effectivethreshold_global140mV.py)
//
// Usage:
//   root -l -b -q 'enc_analysis.C+("/path/to/injection_csv_dir", "/path/to/noise_fit_results.csv", "output_dir")'
//   # with per-pixel injection-charge scale factors: CSV with columns col,row,scale, or scale_factors.csv of
//   # calibration/scaled_injection (5th argument = column, default a_s3; pixels without a scale factor are skipped):
//   root -l -b -q 'enc_analysis.C+("/path/to/injection_csv_dir", "/path/to/noise_fit_results.csv", "output_dir", "/path/to/scale_factors.csv", "a_s3")'
//   noise_fit_results.csv: output of thresholdscan_analysis.C (or fit_noise.C), columns
//     col,row,t50_mV,t50_err_mV,sigma_mV,sigma_err_mV,chi2,ndf,chi2_ndf,fit_xmin,fit_xmax,fit_status
//
// Input file names: th<thr>r<row>c<col>_<V>VInj__<YYYYMMDD-HHMMSS>.csv
//
// Outputs (in output_dir):
//   injscan_summary.csv          col,row,threshold,vinj_V,n_hits,n_badpix,timestamp,used (one row per 0.15 V file)
//   col_row_mismatch.csv         rows = pixel, columns = threshold, cell = "wrong col/row hits / all hits (%)"
//   erf_fit_results.csv          col,row,t50_mV,t50_err_mV,sigma_mV,sigma_err_mV,chi2,ndf,chi2_ndf,fit_xmin,fit_xmax,fit_status
//   enc_results.csv              col,row,signal_t50_mV,signal_t50_err_mV,pedestal_mV,pedestal_err_mV,noise_sigma_mV,
//                                noise_sigma_err_mV,delta_thr_mV,delta_thr_err_mV,dqdthr_e_per_mV,dqdthr_err_e_per_mV,enc_e,enc_err_e,
//                                scale_factor,q_inj_e,enc_keV,eff_thr_140mV_keV
//                                (input of drawmap.C, drawmaskmap.C, effectivethreshold_global140mV.py)
//   enc_analysis_results.root    gCount/gNorm/fErf_c*r*, hT50Inj, distributions (hSignalT50, hPedestal, hNoiseSigma, hDeltaThr,
//                                hdQdThr, hENC and their errors), overlay canvas (canvas_normalized_erf_overlay_150mVinj)
//   png/erf_fit/erf_fit_c*r*.png                 per-pixel S-curve + erf fit
//   normalized_erf_overlay_150mVinj.png/.pdf     all pixels: S-curves (points) + fits (red)
//   raw_t50_inj_distribution.png/.pdf            raw T50_inj distribution (successful erf fit, masked pixels excluded)
//   delta_threshold.png/.pdf                     DeltaThr = T50_inj - T50_noise distribution
//   enc_distribution.png/.pdf                    ENC distribution
//   enc_map_with_values.png/.pdf                 2D ENC map (Column x Row, value in each pixel)
//   enc_keV_distribution / enc_keV_map_with_values .png/.pdf                         ENC [keV] = ENC * 3.62 eV
//   effective_threshold_140mV_distribution / effective_threshold_140mV_map_with_values .png/.pdf
//                                                (140 mV - T50_noise) * dQ/dThr * 3.62 eV
//   raw_t50_inj_map_with_values.png/.pdf         2D maps (Column x Row, value in each pixel):
//   delta_threshold_map_with_values.png/.pdf       raw T50_inj (masked pixels excluded), DeltaThr,
//   dqdthr_map_with_values.png/.pdf                dQ/dThr, noise sigma (pixels used for ENC)
//   noise_sigma_map_with_values.png/.pdf

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <regex>
#include <set>
#include <sstream>
#include <cstdio>
#include <string>
#include <tuple>
#include <vector>

#include "TCanvas.h"
#include "TColor.h"
#include "TError.h"
#include "TF1.h"
#include "TFile.h"
#include "TFitResult.h"
#include "TGraphErrors.h"
#include "TH1D.h"
#include "TH1F.h"
#include "TH2D.h"
#include "TLine.h"
#include "TMath.h"
#include "TPaveStats.h"
#include "TROOT.h"
#include "TStyle.h"
#include "TSystem.h"

// ---------------------------------------------------------------- settings
namespace cfg {
const double kVinj_V  = 0.15;   // use only *_0.15VInj_* files (fixed injection charge)
const double kCinj_fF = 7.0;    // injection capacitance
const double kQinj_e  = kCinj_fF * 1e-15 * kVinj_V / 1.602176634e-19; // injected charge [e-]

const double kEVperPair   = 3.62;  // energy per e-h pair in Si [eV]: ENC [keV] and effective threshold [keV]
const double kGlobalThr_mV = 140.0; // global threshold setting for the effective threshold [mV]

const int    kMinPoints = 4;    // minimum thresholds per pixel for the fit
const double kSigmaInit = 20.0; // initial erf sigma [mV]
const double kSigmaMin = 1e-3, kSigmaMax = 200.0;

const double kOverlayXmin = 140.0, kOverlayXmax = 400.0; // all-pixel overlay x range [mV]

// Plot style: axis title size = 1.1 x axis label size, stat box text = label size
const double kLabelSize = 0.040;
const double kTitleSize = 1.1 * kLabelSize;

// Masked pixels (col, row), from v4/injectS-curve_test/mask.txt; excluded from the raw T50_inj distribution
const std::set<std::pair<int, int>> kMaskedPixels = {{1, 2}, {6, 1}, {8, 6}, {8, 8}, {9, 2}};

// Duplicate measurements of the same (pixel, threshold): use the latest timestamp.
}

struct InjPoint {
  int col = -1, row = -1, th = -1;
  double vinj = 0;
  std::string ts;
  long nHits = 0, nBadPix = 0;
  bool used = false;
};

struct NoiseFit { double t50, t50Err, sigma, sigmaErr; int status; };

using PixKey = std::pair<int, int>; // (col, row)

// ================================================================ [1] CSV -> hits
static bool CountCsv(const std::string &path, InjPoint &p)
{
  std::ifstream in(path);
  if (!in) return false;
  std::string line;
  if (!std::getline(in, line)) return true; // empty file -> 0 hits

  int iRow = -1, iCol = -1;
  {
    std::stringstream ss(line);
    std::string tok;
    for (int i = 0; std::getline(ss, tok, ','); ++i) {
      if (tok == "row") iRow = i;
      else if (tok == "col") iCol = i;
    }
  }
  if (iRow < 0 || iCol < 0) { std::cerr << "ERROR: missing row/col column in " << path << "\n"; return false; }
  const int iLast = std::max(iRow, iCol);

  while (std::getline(in, line)) {
    if (line.empty()) continue;
    long row = -1, col = -1;
    const char *c = line.c_str();
    for (int i = 0; i <= iLast && c; ++i) {
      const long v = std::strtol(c, nullptr, 10);
      if (i == iRow) row = v; else if (i == iCol) col = v;
      c = std::strchr(c, ',');
      if (c) ++c;
    }
    ++p.nHits;
    if (col != p.col || row != p.row) ++p.nBadPix; // v4 check: hit col/row must match the injected pixel (file name)
  }
  return true;
}

static std::vector<InjPoint> ReadCsvDir(const std::string &dir)
{
  std::vector<InjPoint> pts;
  const std::regex re(R"(^th(\d+)r(\d+)c(\d+)_([0-9.]+)VInj_+(\d{8}-\d{6})\.csv$)");
  void *dp = gSystem->OpenDirectory(dir.c_str());
  if (!dp) { std::cerr << "ERROR: cannot open directory " << dir << "\n"; return pts; }
  std::vector<std::string> names;
  while (const char *e = gSystem->GetDirEntry(dp)) names.emplace_back(e);
  gSystem->FreeDirectory(dp);

  long nOtherV = 0;
  for (const auto &name : names) {
    std::smatch m;
    if (!std::regex_match(name, m, re)) continue;
    const double v = std::stod(m[4]);
    if (std::abs(v - cfg::kVinj_V) > 1e-6) { ++nOtherV; continue; }
    InjPoint p;
    p.th = std::stoi(m[1]); p.row = std::stoi(m[2]); p.col = std::stoi(m[3]); p.vinj = v; p.ts = m[5];
    if (CountCsv(dir + "/" + name, p)) pts.push_back(p);
  }
  std::cout << "[1] CSV files read: " << pts.size() << " (" << cfg::kVinj_V << " V injection; skipped "
            << nOtherV << " files with other injection voltages)\n";

  // duplicates: keep the latest timestamp per (pixel, threshold)
  std::sort(pts.begin(), pts.end(), [](const InjPoint &a, const InjPoint &b) {
    return std::tie(a.col, a.row, a.th, a.ts) < std::tie(b.col, b.row, b.th, b.ts);
  });
  long nDup = 0;
  for (size_t i = 0; i < pts.size(); ++i) {
    pts[i].used = (i + 1 == pts.size()) || pts[i + 1].col != pts[i].col ||
                  pts[i + 1].row != pts[i].row || pts[i + 1].th != pts[i].th;
    if (!pts[i].used) ++nDup;
  }
  std::cout << "[1] duplicate measurements (older, not used): " << nDup << "\n";
  return pts;
}

static void WriteSummaries(const std::vector<InjPoint> &pts, const std::string &out)
{
  std::ofstream s(out + "/injscan_summary.csv");
  s << "col,row,threshold,vinj_V,n_hits,n_badpix,timestamp,used\n";
  for (const auto &p : pts)
    s << p.col << ',' << p.row << ',' << p.th << ',' << p.vinj << ',' << p.nHits << ','
      << p.nBadPix << ',' << p.ts << ',' << int(p.used) << '\n';

  // col/row mismatch table: rows = pixel, columns = threshold
  std::map<PixKey, std::map<int, const InjPoint *>> tab;
  std::map<int, bool> ths;
  long nFiles = 0;
  for (const auto &p : pts) {
    if (!p.used) continue;
    tab[{p.col, p.row}][p.th] = &p;
    ths[p.th] = true;
    if (p.nBadPix > 0) ++nFiles;
  }
  std::ofstream t(out + "/col_row_mismatch.csv");
  t << "pixel";
  for (const auto &th : ths) t << ",th" << th.first;
  t << '\n';
  for (const auto &kv : tab) {
    t << 'c' << kv.first.first << 'r' << kv.first.second;
    for (const auto &th : ths) {
      t << ',';
      auto it = kv.second.find(th.first);
      if (it == kv.second.end()) continue;
      const InjPoint *p = it->second;
      t << p->nBadPix << '/' << p->nHits << " (" << Form("%.2f", p->nHits > 0 ? 100.0 * p->nBadPix / p->nHits : 0.0) << "%)";
    }
    t << '\n';
  }
  std::cout << "[1] col/row mismatch: " << nFiles << " files have hits with wrong col/row -> " << out << "/col_row_mismatch.csv\n";
}

// ================================================================ noise scan result
static std::map<PixKey, NoiseFit> ReadNoiseFits(const std::string &path)
{
  std::map<PixKey, NoiseFit> m;
  std::ifstream in(path);
  if (!in) { std::cerr << "ERROR: cannot open " << path << "\n"; return m; }
  std::string line;
  std::getline(in, line);
  while (std::getline(in, line)) {
    std::stringstream ss(line);
    std::string f[12];
    for (auto &s : f) std::getline(ss, s, ',');
    if (f[11].empty()) continue;
    const int col = std::stoi(f[0]), row = std::stoi(f[1]);
    m[{col, row}] = {std::stod(f[2]), std::stod(f[3]), std::stod(f[4]), std::stod(f[5]), std::stoi(f[11])};
  }
  std::cout << "[3] noise fit results loaded: " << m.size() << " pixels from " << path << "\n";
  return m;
}

// ================================================================ per-pixel injection-charge scale factors
// Two CSV formats (header line required), Q_inj(pixel) = scale * C_inj * V_inj:
//   (a) col,row,scale (first three columns)
//   (b) scale_factors.csv of calibration/scaled_injection/fit_scaled_injection.C: column "pixel" (cXrY) and the
//       column named scaleColumn (a_s3, a_s31 or a_s59); for a_s3 only rows with s3_fit_status == 0 are used.
static std::map<PixKey, double> ReadScaleFactors(const std::string &path, const std::string &scaleColumn)
{
  std::map<PixKey, double> m;
  std::ifstream in(path);
  if (!in) { std::cerr << "ERROR: cannot open scale factor file " << path << "\n"; return m; }
  auto split = [](const std::string &l) {
    std::vector<std::string> v; std::stringstream ss(l); std::string x;
    while (std::getline(ss, x, ',')) v.push_back(x);
    if (!l.empty() && l.back() == ',') v.push_back("");
    return v;
  };
  std::string line;
  std::getline(in, line);
  const std::vector<std::string> head = split(line);
  auto col = [&](const std::string &n) { auto it = std::find(head.begin(), head.end(), n); return it == head.end() ? -1 : int(it - head.begin()); };
  const int iPix = col("pixel");
  const int iVal = iPix >= 0 ? col(scaleColumn) : 2;
  const int iSt = (iPix >= 0 && scaleColumn == "a_s3") ? col("s3_fit_status") : -1;
  if (iVal < 0) { std::cerr << "ERROR: no column " << scaleColumn << " in " << path << "\n"; return m; }
  while (std::getline(in, line)) {
    const std::vector<std::string> f = split(line);
    if ((int)f.size() <= iVal || f[iVal].empty()) continue;
    if (iSt >= 0 && ((int)f.size() <= iSt || f[iSt] != "0")) continue;
    int c = -1, r = -1;
    if (iPix >= 0) { if (std::sscanf(f[iPix].c_str(), "c%dr%d", &c, &r) != 2) continue; }
    else { c = std::stoi(f[0]); r = std::stoi(f[1]); }
    m[{c, r}] = std::stod(f[iVal]);
  }
  std::cout << "[3] scale factors loaded: " << m.size() << " pixels from " << path
            << (iPix >= 0 ? " (column " + scaleColumn + ")" : std::string(" (col,row,scale)")) << "\n";
  return m;
}

// ================================================================ helpers
static double ErfScurve(double *x, double *p) // Floor = 0, Amplitude = 1 (normalized S-curve)
{
  return (p[1] <= 0) ? 0.0 : 0.5 * (1.0 - TMath::Erf((x[0] - p[0]) / (std::sqrt(2.0) * p[1])));
}

// Stat box attached to the top-right corner of the plot frame (w, h in NDC)
static void PlaceStatBox(TObject *obj, TPad *pad, double w, double h)
{
  pad->Update();
  auto *st = dynamic_cast<TPaveStats *>(obj->FindObject("stats"));
  if (!st) return;
  const double x2 = 1.0 - pad->GetRightMargin(), y2 = 1.0 - pad->GetTopMargin();
  st->SetX1NDC(x2 - w); st->SetX2NDC(x2);
  st->SetY1NDC(y2 - h); st->SetY2NDC(y2);
  st->SetTextSize(cfg::kLabelSize);
  pad->Modified();
  pad->Update();
}

// ================================================================ main
void enc_analysis(const char *csvDir, const char *noiseFitCsv, const char *outDir = "output", const char *scaleCsv = "",
                  const char *scaleColumn = "a_s3")
{
  using namespace cfg;
  gROOT->SetBatch(kTRUE);
  gErrorIgnoreLevel = kWarning; // hide ROOT Info messages
  gStyle->SetLabelSize(kLabelSize, "XYZ");
  gStyle->SetTitleSize(kTitleSize, "XYZ");
  gStyle->SetTitleOffset(1.0, "X");
  gStyle->SetTitleOffset(1.2, "Y");
  const std::string out = outDir;
  gSystem->mkdir((out + "/png/erf_fit").c_str(), true);

  // ---- [1]
  std::vector<InjPoint> pts = ReadCsvDir(csvDir);
  if (pts.empty()) return;
  WriteSummaries(pts, out);
  std::map<PixKey, std::map<int, double>> pix; // (col,row) -> threshold -> hits
  for (const auto &p : pts)
    if (p.used) pix[{p.col, p.row}][p.th] = p.nHits;
  std::cout << "[1] pixels: " << pix.size() << "  (Q_inj = " << kQinj_e << " e-)\n";

  TFile fout((out + "/enc_analysis_results.root").c_str(), "RECREATE");
  std::ofstream fitCsv(out + "/erf_fit_results.csv");
  fitCsv << "col,row,t50_mV,t50_err_mV,sigma_mV,sigma_err_mV,chi2,ndf,chi2_ndf,fit_xmin,fit_xmax,fit_status\n";

  struct InjFit { std::vector<double> x, y; double t50, t50Err, sigma; int status; };
  std::map<PixKey, InjFit> injFits;

  gStyle->SetOptStat(0);
  gStyle->SetOptFit(1111);
  TCanvas cv("cv", "", 800, 600);
  cv.SetMargin(0.12, 0.05, 0.12, 0.08);
  int nOk = 0;
  TH1D hT50Inj("hT50Inj", ";T50_{inj} (150 mV injection) [mV];Number of Pixels", 100, 100, 500); // raw T50, fitted unmasked pixels
  hT50Inj.SetDirectory(nullptr);

  // ---- [2] per-pixel normalized S-curve + erf fit
  for (const auto &kv : pix) {
    const int c = kv.first.first, r = kv.first.second;
    const int n = kv.second.size();
    if (n < kMinPoints) { std::cerr << "WARNING c" << c << "r" << r << ": too few thresholds (" << n << ")\n"; continue; }

    std::vector<double> x, y, ex(n, 0.0), ey;
    for (const auto &tc : kv.second) { x.push_back(tc.first); y.push_back(tc.second); ey.push_back(std::sqrt(tc.second)); }
    TGraphErrors gCount(n, x.data(), y.data(), ex.data(), ey.data());
    gCount.SetNameTitle(Form("gCount_c%dr%d", c, r), Form("Counts c%dr%d;Threshold [mV];Number of Hits", c, r));

    const double ymaxv = *std::max_element(y.begin(), y.end());
    std::vector<double> yn(n, 0.0), eyn(n, 0.0);
    if (ymaxv > 0)
      for (int i = 0; i < n; ++i) { yn[i] = y[i] / ymaxv; eyn[i] = ey[i] / ymaxv; } // normalize by max count (Poisson errors)
    TGraphErrors gNorm(n, x.data(), yn.data(), ex.data(), eyn.data());
    gNorm.SetNameTitle(Form("gNorm_c%dr%d", c, r), Form("Normalized S-curve c%dr%d;Threshold [mV];Normalized Counts", c, r));
    gNorm.SetMarkerStyle(20); gNorm.SetMarkerSize(0.9);

    const double xmin = x.front(), xmax = x.back();
    double t50g = 0.5 * (xmin + xmax), best = 1e30;
    for (int i = 0; i < n; ++i)
      if (std::abs(yn[i] - 0.5) < best) { best = std::abs(yn[i] - 0.5); t50g = x[i]; }

    TF1 f(Form("fErf_c%dr%d", c, r), ErfScurve, xmin, xmax, 2);
    f.SetParNames("T50", "Sigma");
    f.SetParameters(t50g, kSigmaInit);
    f.SetParLimits(0, xmin, xmax);
    f.SetParLimits(1, kSigmaMin, kSigmaMax);
    f.SetLineWidth(2);
    const int status = int(gNorm.Fit(&f, "RQS"));
    const double t50 = f.GetParameter(0), sigma = f.GetParameter(1);
    const int ndf = f.GetNDF();
    const double chi2 = f.GetChisquare();
    if (status == 0) {
      ++nOk;
      if (!kMaskedPixels.count({c, r})) hT50Inj.Fill(t50); // exclude masked pixels
    }

    fitCsv << c << ',' << r << ',' << t50 << ',' << f.GetParError(0) << ',' << sigma << ',' << f.GetParError(1) << ','
           << chi2 << ',' << ndf << ',' << (ndf > 0 ? chi2 / ndf : -1.0) << ',' << xmin << ',' << xmax << ',' << status << '\n';
    fout.cd(); gCount.Write(); gNorm.Write(); f.Write();
    injFits[{c, r}] = {x, yn, t50, f.GetParError(0), sigma, status};

    cv.cd(); cv.Clear();
    gNorm.SetMinimum(0.0); gNorm.SetMaximum(1.15);
    gNorm.Draw("AP");
    gNorm.GetXaxis()->SetLimits(xmin, xmax);
    f.Draw("SAME");
    PlaceStatBox(&gNorm, &cv, 0.35, 0.24);
    cv.SaveAs(Form("%s/png/erf_fit/erf_fit_c%dr%d.png", out.c_str(), c, r));
  }
  fitCsv.close();
  std::cout << "[2] erf fits OK: " << nOk << " / " << pix.size()
            << " | raw T50_inj entries (masked pixels excluded): " << hT50Inj.GetEntries() << "\n";

  // ---- [3] ENC per pixel
  const auto noise = ReadNoiseFits(noiseFitCsv);
  const bool useScale = scaleCsv && std::strlen(scaleCsv) > 0;
  std::map<PixKey, double> scale;
  if (useScale) {
    scale = ReadScaleFactors(scaleCsv, scaleColumn);
    if (scale.empty()) return;
  } else {
    std::cout << "[3] no scale factor file: Q_inj = " << kQinj_e << " e- for all pixels (scale = 1)\n";
  }
  TH1D hSignalT50("hSignalT50", ";T50 of injection [mV];Number of Pixels", 100, 0, 400);
  TH1D hSignalT50Err("hSignalT50Err", ";T50 Error of injection [mV];Number of Pixels", 100, 0, 10);
  TH1D hPedestal("hPedestal", ";Pedestal (noise T50) [mV];Number of Pixels", 100, 0, 120);
  TH1D hPedestalErr("hPedestalErr", ";Pedestal Error [mV];Number of Pixels", 100, 0, 5);
  TH1D hNoiseSigma("hNoiseSigma", ";Noise Sigma [mV];Number of Pixels", 100, 0, 20);
  TH1D hNoiseSigmaErr("hNoiseSigmaErr", ";Noise Sigma Error [mV];Number of Pixels", 100, 0, 5);
  TH1D hDeltaThr("hDeltaThr", ";#DeltaThreshold = T50_{inj} #minus T50_{noise} [mV];Number of Pixels", 100, 0, 350);
  TH1D hDeltaThrErr("hDeltaThrErr", ";#DeltaThreshold Error [mV];Number of Pixels", 100, 0, 10);
  TH1D hdQdThr("hdQdThr", ";dQ/dThr [e^{-}/mV];Number of Pixels", 100, 0, 100);
  TH1D hdQdThrErr("hdQdThrErr", ";dQ/dThr Error [e^{-}/mV];Number of Pixels", 100, 0, 20);
  TH1D hENC("hENC", ";ENC [e^{-}];Number of Pixels", 100, 0, 500);
  TH1D hENCErr("hENCErr", ";ENC Error [e^{-}];Number of Pixels", 100, 0, 300);
  std::vector<TH1D *> hists = {&hSignalT50, &hSignalT50Err, &hPedestal, &hPedestalErr, &hNoiseSigma, &hNoiseSigmaErr,
                               &hDeltaThr, &hDeltaThrErr, &hdQdThr, &hdQdThrErr, &hENC, &hENCErr};
  for (auto *h : hists) h->SetDirectory(nullptr);

  std::ofstream enc(out + "/enc_results.csv");
  enc << "col,row,signal_t50_mV,signal_t50_err_mV,pedestal_mV,pedestal_err_mV,noise_sigma_mV,noise_sigma_err_mV,"
         "delta_thr_mV,delta_thr_err_mV,dqdthr_e_per_mV,dqdthr_err_e_per_mV,enc_e,enc_err_e,scale_factor,q_inj_e,"
         "enc_keV,eff_thr_140mV_keV\n";
  enc << std::fixed << std::setprecision(6);
  int nEnc = 0, nNoNoise = 0, nBadFit = 0, nNoScale = 0;
  struct EncRow { int c, r; double dThr, dQdThr, sigma, enc, encKeV, effThr; };
  TH1D hENCkeV("hENCkeV", ";ENC [keV];Number of Pixels", 100, 0, 2);
  TH1D hEffThr("hEffThr", ";Effective Threshold [keV];Number of Pixels", 60, 0, 30);
  hENCkeV.SetDirectory(nullptr);
  hEffThr.SetDirectory(nullptr);
  std::vector<EncRow> encRows; // for the 2D maps
  double encMin = 1e30, encMax = -1e30;
  PixKey pMin{-1, -1}, pMax{-1, -1};
  for (const auto &kv : injFits) {
    const int c = kv.first.first, r = kv.first.second;
    const InjFit &inj = kv.second;
    auto it = noise.find(kv.first);
    if (it == noise.end()) { ++nNoNoise; continue; }
    const NoiseFit &nz = it->second;
    if (inj.status != 0 || nz.status != 0) { ++nBadFit; continue; }

    double sf = 1.0;
    if (useScale) {
      auto is = scale.find(kv.first);
      if (is == scale.end()) { ++nNoScale; continue; } // no scale factor -> pixel skipped
      sf = is->second;
    }
    const double qInj = sf * kQinj_e;

    const double dThr = inj.t50 - nz.t50;
    if (dThr <= 0) { ++nBadFit; continue; }
    const double dThrErr = std::hypot(inj.t50Err, nz.t50Err);
    const double dQdThr = qInj / dThr;
    const double dQdThrErr = dQdThr * dThrErr / dThr;
    const double ENC = nz.sigma * dQdThr;
    const double ENCErr = ENC * std::hypot(nz.sigmaErr / nz.sigma, dQdThrErr / dQdThr);
    const double encKeV = ENC * kEVperPair / 1000.0;                              // noise in energy
    const double effThr = (kGlobalThr_mV - nz.t50) * dQdThr * kEVperPair / 1000.0; // 140 mV threshold in energy

    enc << c << ',' << r << ',' << inj.t50 << ',' << inj.t50Err << ',' << nz.t50 << ',' << nz.t50Err << ','
        << nz.sigma << ',' << nz.sigmaErr << ',' << dThr << ',' << dThrErr << ',' << dQdThr << ',' << dQdThrErr << ','
        << ENC << ',' << ENCErr << ',' << sf << ',' << qInj << ',' << encKeV << ',' << effThr << '\n';
    if (ENC < encMin) { encMin = ENC; pMin = kv.first; }
    if (ENC > encMax) { encMax = ENC; pMax = kv.first; }
    hSignalT50.Fill(inj.t50);  hSignalT50Err.Fill(inj.t50Err);
    hPedestal.Fill(nz.t50);    hPedestalErr.Fill(nz.t50Err);
    hNoiseSigma.Fill(nz.sigma); hNoiseSigmaErr.Fill(nz.sigmaErr);
    hDeltaThr.Fill(dThr);      hDeltaThrErr.Fill(dThrErr);
    hdQdThr.Fill(dQdThr);      hdQdThrErr.Fill(dQdThrErr);
    hENC.Fill(ENC);            hENCErr.Fill(ENCErr);
    encRows.push_back({c, r, dThr, dQdThr, nz.sigma, ENC, encKeV, effThr});
    hENCkeV.Fill(encKeV);
    hEffThr.Fill(effThr);
    ++nEnc;
  }
  enc.close();
  fout.cd();
  for (auto *h : hists) h->Write();
  hT50Inj.Write();
  hENCkeV.Write();
  hEffThr.Write();
  std::cout << "[3] ENC computed: " << nEnc << " pixels (no noise result: " << nNoNoise
            << ", failed fit or DeltaThr<=0: " << nBadFit;
  if (useScale) std::cout << ", no scale factor: " << nNoScale;
  std::cout << ")\n";
  std::cout << "[3] ENC mean = " << hENC.GetMean() << " e-, RMS = " << hENC.GetRMS() << " e-"
            << " | min = " << encMin << " (c" << pMin.first << "r" << pMin.second << ")"
            << " | max = " << encMax << " (c" << pMax.first << "r" << pMax.second << ")\n";

  // ---- [4] all-pixel normalized S-curve overlay
  gStyle->SetOptStat(0);
  TCanvas co("co", "", 800, 600);
  co.SetMargin(0.12, 0.04, 0.12, 0.07);
  co.DrawFrame(kOverlayXmin, 0.0, kOverlayXmax, 1.05, ";Threshold at 150 mV injection [mV];Normalized Events");
  const int red = TColor::GetColorTransparent(kRed + 1, 0.45);
  std::vector<TGraph *> keep;
  for (const auto &kv : injFits) {
    auto *gd = new TGraph(kv.second.x.size(), kv.second.x.data(), kv.second.y.data());
    gd->SetMarkerStyle(20); gd->SetMarkerSize(0.35);
    gd->Draw("P SAME");
    keep.push_back(gd);
  }
  for (const auto &kv : injFits) {
    const InjFit &fp = kv.second;
    if (fp.sigma <= 0) continue;
    auto *gf = new TGraph(1000);
    for (int i = 0; i < 1000; ++i) {
      const double xx = kOverlayXmin + (kOverlayXmax - kOverlayXmin) * i / 999.0;
      gf->SetPoint(i, xx, 0.5 * (1.0 - TMath::Erf((xx - fp.t50) / (std::sqrt(2.0) * fp.sigma))));
    }
    gf->SetLineColor(red); gf->SetLineWidth(1);
    gf->Draw("L SAME");
    keep.push_back(gf);
  }
  TLine l50(kOverlayXmin, 0.5, kOverlayXmax, 0.5), l1(kOverlayXmin, 1, kOverlayXmax, 1);
  l50.SetLineColor(kBlue); l50.SetLineStyle(2); l50.Draw();
  l1.SetLineColor(kGray);  l1.SetLineStyle(2);  l1.Draw();
  co.RedrawAxis();
  co.SaveAs((out + "/normalized_erf_overlay_150mVinj.png").c_str());
  co.SaveAs((out + "/normalized_erf_overlay_150mVinj.pdf").c_str());
  fout.cd(); co.Write("canvas_normalized_erf_overlay_150mVinj");
  for (auto *g : keep) delete g;

  // ---- [4] DeltaThr and ENC distributions
  gStyle->SetOptStat(1110);
  TCanvas cd("cd", "", 800, 600);
  cd.SetMargin(0.12, 0.05, 0.12, 0.08);
  struct DistPlot { TH1D *h; const char *name; double boxW; };
  for (const DistPlot &d : {DistPlot{&hT50Inj, "raw_t50_inj_distribution", 0.22}, // no fit -> narrow stat box
                            DistPlot{&hDeltaThr, "delta_threshold", 0.22},
                            DistPlot{&hENC, "enc_distribution", 0.22},
                            DistPlot{&hENCkeV, "enc_keV_distribution", 0.22},
                            DistPlot{&hEffThr, "effective_threshold_140mV_distribution", 0.22}}) {
    cd.cd(); cd.Clear();
    d.h->SetLineWidth(1);
    d.h->Draw("HIST");
    PlaceStatBox(d.h, &cd, d.boxW, 0.18);
    cd.SaveAs((out + "/" + d.name + ".png").c_str());
    cd.SaveAs((out + "/" + d.name + ".pdf").c_str());
  }

  // ---- [4] 2D pixel maps with values (Column x Row), like drawmap.C noise_map_with_values
  TH2D mENC("mapENC", ";Column;Row;ENC [e^{-}]", 16, 0, 16, 13, 0, 13);
  TH2D mENCkeV("mapENCkeV", ";Column;Row;ENC [keV]", 16, 0, 16, 13, 0, 13);
  TH2D mEffThr("mapEffThr", ";Column;Row;Effective Threshold [keV]", 16, 0, 16, 13, 0, 13);
  TH2D mT50Inj("mapT50Inj", ";Column;Row;T50_{inj} (150 mV injection) [mV]", 16, 0, 16, 13, 0, 13);
  TH2D mDThr("mapDeltaThr", ";Column;Row;#DeltaThreshold [mV]", 16, 0, 16, 13, 0, 13);
  TH2D mDQ("mapdQdThr", ";Column;Row;dQ/dThr [e^{-}/mV]", 16, 0, 16, 13, 0, 13);
  TH2D mSig("mapNoiseSigma", ";Column;Row;Noise Sigma [mV]", 16, 0, 16, 13, 0, 13);
  for (const auto &kv : injFits) // raw T50_inj: successful fit, masked pixels excluded
    if (kv.second.status == 0 && !kMaskedPixels.count(kv.first))
      mT50Inj.SetBinContent(mT50Inj.FindBin(kv.first.first, kv.first.second), kv.second.t50);
  for (const auto &e : encRows) { // pixels used for ENC
    mDThr.SetBinContent(mDThr.FindBin(e.c, e.r), e.dThr);
    mDQ.SetBinContent(mDQ.FindBin(e.c, e.r), e.dQdThr);
    mSig.SetBinContent(mSig.FindBin(e.c, e.r), e.sigma);
    mENC.SetBinContent(mENC.FindBin(e.c, e.r), e.enc);
    mENCkeV.SetBinContent(mENCkeV.FindBin(e.c, e.r), e.encKeV);
    mEffThr.SetBinContent(mEffThr.FindBin(e.c, e.r), e.effThr);
  }
  gStyle->SetOptStat(0);
  gStyle->SetNumberContours(100);
  TCanvas cm("cm", "", 800, 600);
  cm.SetMargin(0.10, 0.16, 0.10, 0.07); // left, right (z palette), bottom, top
  struct MapPlot { TH2D *h; const char *name; const char *fmt; };
  for (const MapPlot &m : {MapPlot{&mENC, "enc_map_with_values", ".0f"},
                           MapPlot{&mENCkeV, "enc_keV_map_with_values", ".2f"},
                           MapPlot{&mEffThr, "effective_threshold_140mV_map_with_values", ".1f"},
                           MapPlot{&mT50Inj, "raw_t50_inj_map_with_values", ".0f"},
                           MapPlot{&mDThr, "delta_threshold_map_with_values", ".0f"},
                           MapPlot{&mDQ, "dqdthr_map_with_values", ".1f"},
                           MapPlot{&mSig, "noise_sigma_map_with_values", ".1f"}}) {
    cm.cd(); cm.Clear();
    gStyle->SetPaintTextFormat(m.fmt);
    m.h->SetMinimum(0);
    m.h->GetYaxis()->SetTitleOffset(0.9); // row labels are short (0-12): bring the Y title closer
    m.h->GetZaxis()->SetTitleOffset(1.2); // Z (palette) title closer to the color bar
    m.h->Draw("COLZ TEXT");
    cm.SaveAs((out + "/" + m.name + ".png").c_str());
    cm.SaveAs((out + "/" + m.name + ".pdf").c_str());
    fout.cd(); m.h->Write();
  }

  fout.Close();
  std::cout << "Done. Outputs in " << out << "/\n";
}
