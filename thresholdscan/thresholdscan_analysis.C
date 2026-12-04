// thresholdscan_analysis.C
//
// AstroPix v4 threshold (noise) scan analysis, in one macro:
//   [1] DAQ CSV -> count (dec_order==0) and rate per pixel/threshold   (was sum.py)
//   [2] S-curve graphs with plateau / isolated-point correction        (was draw_noise2.C)
//   [3] erfc fit per pixel: y = 0.5*Erfc((x-T50)/(sqrt2*sigma))        (was fit_noise.C)
//   [4] T50 / sigma distributions and all-pixel overlay                (was draw_t50.C, draw_all_fit_overlay3.C)
//   [5] data corruption rate (hits with wrong col/row) vs threshold, per pixel, overlaid
//
// Usage:
//   root -l -b -q 'thresholdscan_analysis.C+("/path/to/csv_dir", "output_dir")'
//   # re-run [2]-[4] only, reusing output_dir/noise_summary.csv (no CSV reading):
//   root -l -b -q 'thresholdscan_analysis.C+("", "output_dir", false)'
//
// Input file names: testv4_noise_c<col>r<row>_<T>s_th<thr>_<YYYYMMDD-HHMMSS>[_offline].csv
//
// Outputs (in output_dir):
//   noise_summary.csv            col,row,threshold,count,rate,n_hits,n_badpix,timestamp,used
//   col_row_mismatch.csv         rows = pixel, columns = threshold, cell = "wrong col/row hits / all hits (%)"
//   noise_fit_results.csv        col,row,t50_mV,t50_err_mV,sigma_mV,sigma_err_mV,chi2,ndf,chi2_ndf,fit_xmin,fit_xmax,fit_status
//   thresholdscan_results.root   gCount/gNorm/ghz_c*r* (corrected), gCountRaw_c*r* (before correction),
//                                gNormFit_c*r* + fScurve_c*r*, hT50, hT50_rebin2, hSigma
//   png/noise_count/noise_count_c*r*.png                  S-curve after correction
//   png/noise_count_raw/noise_count_raw_c*r*.png          S-curve before correction
//   png/noise_count_overlay/noise_count_overlay_c*r*.png  before (blue, open) / after (red, filled)
//   png/noise_fit/noise_fit_c*r*.png
//   t50_distribution.png/.pdf (1 mV bins), t50_distribution_rebin2.png/.pdf (2 mV bins), sigma_distribution.png/.pdf
//   all_pixel_scurve_fit_overlay.png/.pdf
//   data_corruption_vs_threshold.png/.pdf   [5] hits with wrong col/row [%] vs threshold, one curve per pixel (overlay)

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <map>
#include <regex>
#include <sstream>
#include <string>
#include <tuple>
#include <vector>

#include "TCanvas.h"
#include "TError.h"
#include "TColor.h"
#include "TF1.h"
#include "TFile.h"
#include "TFitResult.h"
#include "TGraphErrors.h"
#include "TH1D.h"
#include "TH1F.h"
#include "TLegend.h"
#include "TLine.h"
#include "TMath.h"
#include "TPaveStats.h"
#include "TROOT.h"
#include "TStyle.h"
#include "TSystem.h"

// ---------------------------------------------------------------- settings
namespace cfg {
const int    kMeasTimeS = 3;        // use only *_3s_* files; rate = count / 3 s
const double kMaxCount  = 500.0;    // events recorded per threshold point
const int    kXmin = 0, kXmax = 130; // S-curve threshold range [mV]

const double kPlateauMin = 490.0, kPlateauMax = 501.0; // stable plateau window
const int    kPlateauN   = 3;                          // consecutive points
const double kIsoDiff    = 10.0;    // isolated dip/spike: min deviation from neighbor interpolation
const double kIsoUpper   = 480.0;   // no isolated correction when all 3 points are above this
const int    kIsoPasses  = 20;

const double kFitDispMin = 0.0, kFitDispMax = 150.0;
const double kFitMargin  = 5.0;     // fit range = [x(95%), x(5%)] +- margin
const int    kFitMinPts  = 8;

// Plot style: axis title size = 1.1 x axis label size, stat box text = label size (all plots)
const double kLabelSize = 0.040;
const double kTitleSize = 1.1 * kLabelSize;

// Duplicate measurements of the same (pixel, threshold): use the latest timestamp.
}

struct ScanPoint {
  int col = -1, row = -1, th = -1;
  std::string ts;
  long nHits = 0, count = 0, nBadPix = 0;
  bool used = false;
};

using PixKey = std::pair<int, int>;

// ================================================================ [1] CSV -> count
static bool CountCsv(const std::string &path, ScanPoint &p)
{
  std::ifstream in(path);
  if (!in) return false;
  std::string line;
  if (!std::getline(in, line)) return true; // empty file -> count 0

  int iDec = -1, iRow = -1, iCol = -1;
  {
    std::stringstream ss(line);
    std::string tok;
    for (int i = 0; std::getline(ss, tok, ','); ++i) {
      if (tok == "dec_order") iDec = i;
      else if (tok == "row") iRow = i;
      else if (tok == "col") iCol = i;
    }
  }
  if (iDec < 0 || iRow < 0 || iCol < 0) {
    std::cerr << "ERROR: missing dec_order/row/col column in " << path << "\n";
    return false;
  }
  const int iLast = std::max({iDec, iRow, iCol});

  while (std::getline(in, line)) {
    if (line.empty()) continue;
    long dec = -1, row = -1, col = -1;
    const char *c = line.c_str();
    for (int i = 0; i <= iLast && c; ++i) {
      const long v = std::strtol(c, nullptr, 10);
      if (i == iDec) dec = v; else if (i == iRow) row = v; else if (i == iCol) col = v;
      c = std::strchr(c, ',');
      if (c) ++c;
    }
    ++p.nHits;
    if (dec == 0) ++p.count;
    if (col != p.col || row != p.row) ++p.nBadPix; // v4 check: hit col/row must match the scanned pixel (file name)
  }
  return true;
}

static std::vector<ScanPoint> ReadCsvDir(const std::string &dir)
{
  std::vector<ScanPoint> pts;
  const std::regex re(R"(^testv4_noise_c(\d+)r(\d+)_(\d+)s_th(\d+)_(\d{8}-\d{6})(_offline)?\.csv$)");

  void *dp = gSystem->OpenDirectory(dir.c_str());
  if (!dp) { std::cerr << "ERROR: cannot open directory " << dir << "\n"; return pts; }
  std::vector<std::string> names;
  while (const char *e = gSystem->GetDirEntry(dp)) names.emplace_back(e);
  gSystem->FreeDirectory(dp);
  std::sort(names.begin(), names.end());

  long nSkipTime = 0;
  for (const auto &name : names) {
    std::smatch m;
    if (!std::regex_match(name, m, re)) continue;
    if (std::stoi(m[3]) != cfg::kMeasTimeS) { ++nSkipTime; continue; }
    ScanPoint p;
    p.col = std::stoi(m[1]); p.row = std::stoi(m[2]); p.th = std::stoi(m[4]); p.ts = m[5];
    if (!CountCsv(dir + "/" + name, p)) continue;
    pts.push_back(p);
    if (pts.size() % 2000 == 0) std::cout << "  read " << pts.size() << " files...\n";
  }
  std::cout << "[1] CSV files read: " << pts.size() << " (skipped " << nSkipTime
            << " files with measurement time != " << cfg::kMeasTimeS << " s)\n";
  return pts;
}

static void MarkUsed(std::vector<ScanPoint> &pts)
{
  std::sort(pts.begin(), pts.end(), [](const ScanPoint &a, const ScanPoint &b) {
    return std::tie(a.col, a.row, a.th, a.ts) < std::tie(b.col, b.row, b.th, b.ts);
  });
  long nDup = 0;
  for (size_t i = 0; i < pts.size(); ++i) {
    const bool lastOfGroup = (i + 1 == pts.size()) || pts[i + 1].col != pts[i].col ||
                             pts[i + 1].row != pts[i].row || pts[i + 1].th != pts[i].th;
    pts[i].used = lastOfGroup; // latest timestamp
    if (!lastOfGroup) ++nDup;
  }
  std::cout << "[1] duplicate measurements (older, not used): " << nDup << "\n";
}

static void WriteSummary(const std::vector<ScanPoint> &pts, const std::string &path)
{
  std::ofstream out(path);
  out << "col,row,threshold,count,rate,n_hits,n_badpix,timestamp,used\n";
  for (const auto &p : pts)
    out << p.col << ',' << p.row << ',' << p.th << ',' << p.count << ','
        << double(p.count) / cfg::kMeasTimeS << ',' << p.nHits << ',' << p.nBadPix << ','
        << p.ts << ',' << int(p.used) << '\n';
  std::cout << "[1] saved " << path << "\n";
}

// col/row mismatch table (used files only): rows = pixel, columns = threshold, cell = "bad/hits (x.xx%)"
static void WriteMismatchTable(const std::vector<ScanPoint> &pts, const std::string &path)
{
  std::map<PixKey, std::map<int, const ScanPoint *>> tab;
  std::map<int, bool> ths;
  long nFiles = 0;
  for (const auto &p : pts) {
    if (!p.used) continue;
    tab[{p.col, p.row}][p.th] = &p;
    ths[p.th] = true;
    if (p.nBadPix > 0) ++nFiles;
  }
  std::ofstream out(path);
  out << "pixel";
  for (const auto &t : ths) out << ",th" << t.first;
  out << "\n";
  for (const auto &kv : tab) {
    out << 'c' << kv.first.first << 'r' << kv.first.second;
    for (const auto &t : ths) {
      out << ',';
      auto it = kv.second.find(t.first);
      if (it == kv.second.end()) continue; // not measured
      const ScanPoint *p = it->second;
      const double pct = p->nHits > 0 ? 100.0 * p->nBadPix / p->nHits : 0.0;
      out << p->nBadPix << '/' << p->nHits << " (" << Form("%.2f", pct) << "%)";
    }
    out << "\n";
  }
  std::cout << "[1] col/row mismatch: " << nFiles << " files have hits with wrong col/row -> " << path << "\n";
}

static std::vector<ScanPoint> ReadSummary(const std::string &path)
{
  std::vector<ScanPoint> pts;
  std::ifstream in(path);
  if (!in) { std::cerr << "ERROR: cannot open " << path << "\n"; return pts; }
  std::string line;
  std::getline(in, line);
  while (std::getline(in, line)) {
    std::stringstream ss(line);
    std::string f[9];
    for (auto &s : f) std::getline(ss, s, ',');
    ScanPoint p;
    p.col = std::stoi(f[0]); p.row = std::stoi(f[1]); p.th = std::stoi(f[2]);
    p.count = std::stol(f[3]); p.nHits = std::stol(f[5]); p.nBadPix = std::stol(f[6]);
    p.ts = f[7]; p.used = (f[8] == "1");
    pts.push_back(p);
  }
  std::cout << "[1] loaded " << pts.size() << " rows from " << path << "\n";
  return pts;
}

// ================================================================ [2] S-curve correction
static int gNInserted = 0;        // number of missing 0/10/20 mV points filled with 500
static std::string gNoPlateau;    // pixels without a stable plateau
static void CorrectScurve(int c, int r, const std::map<int, double> &raw,
                          std::vector<double> &xs, std::vector<double> &ys)
{
  using namespace cfg;
  std::map<int, double> pts;
  for (const auto &kv : raw) {
    if (kv.first < kXmin || kv.first > kXmax) continue;
    double y = kv.second;
    if (y > kMaxCount && y <= kMaxCount + 1.0) y = kMaxCount; // 501 -> 500
    pts[kv.first] = y;
  }
  if (pts.empty()) return;
  for (int t : {0, 10, 20})
    if (!pts.count(t)) { pts[t] = kMaxCount; ++gNInserted; }

  for (const auto &kv : pts) { xs.push_back(kv.first); ys.push_back(kv.second); }
  const int n = ys.size();

  // first stable plateau (kPlateauN points in [490,501]); everything before -> 500
  int start = -1;
  for (int j = 0; j + kPlateauN <= n && start < 0; ++j) {
    bool ok = true;
    for (int k = 0; k < kPlateauN; ++k) ok &= (ys[j + k] >= kPlateauMin && ys[j + k] <= kPlateauMax);
    if (ok) start = j;
  }
  if (start >= 0) {
    for (int j = 0; j < start + kPlateauN; ++j) ys[j] = kMaxCount;
  } else {
    gNoPlateau += Form(" c%dr%d", c, r);
  }

  // isolated dip / spike -> linear interpolation of neighbors (iterate)
  for (int pass = 0; pass < kIsoPasses; ++pass) {
    std::vector<double> cor = ys;
    bool changed = false;
    for (int j = 1; j + 1 < n; ++j) {
      const double y0 = ys[j - 1], y1 = ys[j], y2 = ys[j + 1];
      if (y0 > kIsoUpper && y1 > kIsoUpper && y2 > kIsoUpper) continue;
      const double expect = y0 + (xs[j] - xs[j - 1]) / (xs[j + 1] - xs[j - 1]) * (y2 - y0);
      const bool dip   = y1 < y0 && y1 < y2 && expect - y1 >= kIsoDiff;
      const bool spike = y1 > y0 && y1 > y2 && y1 - expect >= kIsoDiff;
      if (dip || spike) { cor[j] = expect; changed = true; }
    }
    ys = cor;
    if (!changed) break;
  }

  // missing points above the last measured threshold -> 0 (1 mV step)
  for (int t = int(std::lround(xs.back())) + 1; t <= kXmax; ++t) { xs.push_back(t); ys.push_back(0.0); }
}

// ================================================================ [3] erfc fit
static double ScurveErfc(double *x, double *p)
{
  return (p[1] <= 0) ? 0.0 : 0.5 * TMath::Erfc((x[0] - p[0]) / (std::sqrt(2.0) * p[1]));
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
  st->SetTextSize(cfg::kLabelSize); // stat box text = axis label size
  pad->Modified();
  pad->Update();
}

static double FindCrossing(const std::vector<double> &x, const std::vector<double> &y, double target)
{
  for (size_t i = 0; i + 1 < x.size(); ++i) {
    if (!((y[i] >= target && y[i + 1] <= target) || (y[i] <= target && y[i + 1] >= target))) continue;
    if (std::abs(y[i + 1] - y[i]) < 1e-12) return 0.5 * (x[i] + x[i + 1]);
    return x[i] + (target - y[i]) / (y[i + 1] - y[i]) * (x[i + 1] - x[i]);
  }
  return -999.0;
}

// ================================================================ main
void thresholdscan_analysis(const char *csvDir = ".", const char *outDir = "output", bool readCsv = true)
{
  using namespace cfg;
  gROOT->SetBatch(kTRUE);
  gErrorIgnoreLevel = kWarning; // hide ROOT "Info in <TCanvas::Print>" messages
  gStyle->SetLabelSize(kLabelSize, "XYZ");
  gStyle->SetTitleSize(kTitleSize, "XYZ");
  gStyle->SetTitleOffset(1.0, "X");
  gStyle->SetTitleOffset(1.2, "Y");
  gNInserted = 0;
  gNoPlateau.clear();
  const std::string out = outDir;
  gSystem->mkdir((out + "/png/noise_count").c_str(), true);
  gSystem->mkdir((out + "/png/noise_count_raw").c_str(), true);
  gSystem->mkdir((out + "/png/noise_count_overlay").c_str(), true);
  gSystem->mkdir((out + "/png/noise_fit").c_str(), true);

  // ---- [1]
  std::vector<ScanPoint> pts;
  if (readCsv) {
    pts = ReadCsvDir(csvDir);
    MarkUsed(pts);
    WriteSummary(pts, out + "/noise_summary.csv");
  } else {
    pts = ReadSummary(out + "/noise_summary.csv");
  }
  std::map<PixKey, std::map<int, double>> pix;
  for (const auto &p : pts)
    if (p.used) pix[{p.col, p.row}][p.th] = p.count;
  WriteMismatchTable(pts, out + "/col_row_mismatch.csv");
  std::cout << "[1] pixels: " << pix.size() << "\n";
  if (pix.empty()) return;

  TFile fout((out + "/thresholdscan_results.root").c_str(), "RECREATE");
  std::ofstream csv(out + "/noise_fit_results.csv");
  csv << "col,row,t50_mV,t50_err_mV,sigma_mV,sigma_err_mV,chi2,ndf,chi2_ndf,fit_xmin,fit_xmax,fit_status\n";

  TH1D *hT50   = new TH1D("hT50", ";T50 [mV];Number of Pixels", 150, 0, 150);
  TH1D *hSigma = new TH1D("hSigma", ";Sigma [mV];Number of Pixels", 100, 0, 20);
  hT50->SetDirectory(nullptr);
  hSigma->SetDirectory(nullptr);

  struct Fitted { std::vector<double> x, y; double t50, sigma; bool ok; };
  std::vector<Fitted> fitted;

  gStyle->SetOptStat(0);
  gStyle->SetOptFit(1111);
  TCanvas cv("cv", "", 800, 600);
  cv.SetMargin(0.12, 0.05, 0.12, 0.08);
  int nOk = 0;

  for (const auto &kv : pix) {
    const int c = kv.first.first, r = kv.first.second;

    // ---- [2]
    std::vector<double> x, y;
    CorrectScurve(c, r, kv.second, x, y);
    const int n = x.size();
    if (n == 0) continue;
    std::vector<double> yn(n), yhz(n);
    for (int j = 0; j < n; ++j) { yn[j] = y[j] / kMaxCount; yhz[j] = y[j] / kMeasTimeS; }

    TGraphErrors gCount(n, x.data(), y.data()), gNorm(n, x.data(), yn.data()), gHz(n, x.data(), yhz.data());
    gCount.SetNameTitle(Form("gCount_c%dr%d", c, r), Form("Noise count c%dr%d;Threshold [mV];Count", c, r));
    gNorm.SetNameTitle(Form("gNorm_c%dr%d", c, r), Form("Normalized noise count c%dr%d;Threshold [mV];Normalized Count", c, r));
    gHz.SetNameTitle(Form("ghz_c%dr%d", c, r), Form("Dark count rate c%dr%d;Threshold [mV];Dark Count Rate [Hz]", c, r));
    for (auto *g : {&gCount, &gNorm, &gHz}) { g->SetMarkerStyle(20); g->SetMarkerSize(0.7); }
    gCount.SetMinimum(0); gCount.SetMaximum(900);
    gNorm.SetMinimum(0);  gNorm.SetMaximum(1.5);
    gHz.SetMinimum(0);    gHz.SetMaximum(300);
    fout.cd(); gCount.Write(); gNorm.Write(); gHz.Write();

    cv.cd(); cv.Clear();
    gCount.Draw("APL");
    gCount.GetXaxis()->SetLimits(kXmin, kXmax);
    cv.SaveAs(Form("%s/png/noise_count/noise_count_c%dr%d.png", out.c_str(), c, r));

    // raw S-curve (before correction): measured counts as they are
    std::vector<double> xr, yr;
    for (const auto &tc : kv.second)
      if (tc.first >= kXmin && tc.first <= kXmax) { xr.push_back(tc.first); yr.push_back(tc.second); }
    TGraphErrors gRaw(xr.size(), xr.data(), yr.data());
    gRaw.SetNameTitle(Form("gCountRaw_c%dr%d", c, r), Form("Noise count (before correction) c%dr%d;Threshold [mV];Count", c, r));
    gRaw.SetMarkerStyle(24); gRaw.SetMarkerSize(0.9);
    gRaw.SetMarkerColor(kBlue + 1); gRaw.SetLineColor(kBlue + 1);
    gRaw.SetMinimum(0); gRaw.SetMaximum(900);
    fout.cd(); gRaw.Write();

    cv.cd(); cv.Clear();
    gRaw.Draw("APL");
    gRaw.GetXaxis()->SetLimits(kXmin, kXmax);
    cv.SaveAs(Form("%s/png/noise_count_raw/noise_count_raw_c%dr%d.png", out.c_str(), c, r));

    // overlay: before (blue, open) vs after (red, filled) correction
    cv.cd(); cv.Clear();
    TGraphErrors gCor(gCount);
    gCor.SetMarkerColor(kRed + 1); gCor.SetLineColor(kRed + 1);
    gRaw.SetTitle(Form("Noise count c%dr%d: before / after correction;Threshold [mV];Count", c, r));
    gRaw.Draw("APL");
    gRaw.GetXaxis()->SetLimits(kXmin, kXmax);
    gCor.Draw("PL SAME");
    TLegend leg(0.55, 0.75, 0.93, 0.90);
    leg.AddEntry(&gRaw, "Before correction", "lp");
    leg.AddEntry(&gCor, "After correction", "lp");
    leg.Draw();
    cv.SaveAs(Form("%s/png/noise_count_overlay/noise_count_overlay_c%dr%d.png", out.c_str(), c, r));

    // ---- [3]
    if (n < kFitMinPts) { std::cerr << "WARNING c" << c << "r" << r << ": not enough points\n"; continue; }
    double t50g = FindCrossing(x, yn, 0.50);
    const double x95 = FindCrossing(x, yn, 0.95), x05 = FindCrossing(x, yn, 0.05);
    if (t50g < -900) t50g = 60.0;
    double lo, hi;
    if (x95 > -900 && x05 > -900) {
      lo = std::max(kFitDispMin, std::min(x95, x05) - kFitMargin);
      hi = std::min(kFitDispMax, std::max(x95, x05) + kFitMargin);
    } else {
      lo = std::max(kFitDispMin, t50g - 20.0);
      hi = std::min(kFitDispMax, t50g + 20.0);
    }
    if (hi - lo < 10.0) { lo = std::max(kFitDispMin, t50g - 15.0); hi = std::min(kFitDispMax, t50g + 15.0); }
    const int nIn = std::count_if(x.begin(), x.end(), [&](double v) { return v >= lo && v <= hi; });
    if (nIn < kFitMinPts) {
      std::cerr << "WARNING c" << c << "r" << r << ": too few fit-range points (" << nIn << ")\n";
      csv << c << ',' << r << ",nan,nan,nan,nan,nan,0,nan," << lo << ',' << hi << ",-100\n";
      continue;
    }

    TF1 f(Form("fScurve_c%dr%d", c, r), ScurveErfc, lo, hi, 2);
    f.SetParNames("T50", "Sigma");
    f.SetParameters(t50g, 3.0);
    f.SetParLimits(0, lo, hi);
    f.SetParLimits(1, 0.1, 30.0);
    TGraphErrors gFit(gNorm);
    gFit.SetNameTitle(Form("gNormFit_c%dr%d", c, r), Form("S-curve fit c%dr%d;Threshold [mV];Normalized Count", c, r));
    const int status = int(gFit.Fit(&f, "SRQ"));
    const double t50 = f.GetParameter(0), sigma = f.GetParameter(1);
    const int ndf = f.GetNDF();
    const double chi2 = f.GetChisquare();
    const bool ok = (status == 0 && std::isfinite(t50) && std::isfinite(sigma));
    if (ok) { ++nOk; hT50->Fill(t50); hSigma->Fill(sigma); }

    csv << c << ',' << r << ',' << t50 << ',' << f.GetParError(0) << ',' << sigma << ',' << f.GetParError(1) << ','
        << chi2 << ',' << ndf << ',' << (ndf > 0 ? chi2 / ndf : -1.0) << ',' << lo << ',' << hi << ',' << status << '\n';
    fout.cd(); gFit.Write(); f.Write();

    cv.cd(); cv.Clear();
    gFit.SetMinimum(-0.05); gFit.SetMaximum(1.10);
    gFit.Draw("AP");
    gFit.GetXaxis()->SetLimits(kFitDispMin, kFitDispMax);
    f.Draw("SAME");
    PlaceStatBox(&gFit, &cv, 0.35, 0.24);
    cv.SaveAs(Form("%s/png/noise_fit/noise_fit_c%dr%d.png", out.c_str(), c, r));

    fitted.push_back({x, yn, t50, sigma, ok});
  }
  csv.close();
  std::cout << "[2] inserted missing 0/10/20 mV points: " << gNInserted
            << " | no stable plateau:" << (gNoPlateau.empty() ? " none" : gNoPlateau) << "\n";
  std::cout << "[3] pixels fitted OK: " << nOk << " / " << pix.size() << "\n";

  // ---- [4] T50 / sigma distributions
  gStyle->SetOptStat(1110);
  gStyle->SetOptFit(111);
  TCanvas cd("cd", "", 800, 600);
  cd.SetMargin(0.12, 0.05, 0.12, 0.08);
  TH1D *hT50r2 = static_cast<TH1D *>(hT50->Clone("hT50_rebin2")); // 2 mV bins (for paper)
  hT50r2->SetDirectory(nullptr);
  hT50r2->Rebin(2);
  struct DistPlot { TH1D *h; const char *name; bool fitGaus; double boxH; };
  for (const DistPlot &d : {DistPlot{hT50, "t50_distribution", true, 0.40},
                            DistPlot{hT50r2, "t50_distribution_rebin2", true, 0.40},
                            DistPlot{hSigma, "sigma_distribution", false, 0.22}}) {
    TH1D *h = d.h;
    cd.cd(); cd.Clear();
    h->SetLineWidth(1);
    h->Draw("HIST");
    if (d.fitGaus && h->GetEntries() > 2) { h->Fit("gaus", "Q"); h->GetFunction("gaus")->Draw("SAME"); }
    PlaceStatBox(h, &cd, 0.35, d.boxH);
    const std::string base = out + "/" + d.name;
    cd.SaveAs((base + ".png").c_str());
    cd.SaveAs((base + ".pdf").c_str());
    fout.cd(); h->Write();
  }
  std::cout << "[4] T50 mean = " << hT50->GetMean() << " mV, RMS = " << hT50->GetRMS()
            << " | sigma mean = " << hSigma->GetMean() << " mV, RMS = " << hSigma->GetRMS() << "\n";

  // ---- [4] all-pixel overlay
  gStyle->SetOptStat(0);
  TCanvas co("co", "", 800, 600);
  co.SetMargin(0.11, 0.04, 0.11, 0.07);
  TH1F *frame = co.DrawFrame(0, 0, 120, 1.05, ";Threshold [mV];Normalized Dark Count");
  const int red = TColor::GetColorTransparent(kRed + 1, 0.45);
  std::vector<TGraph *> keep;
  for (const auto &fp : fitted) {
    auto *gd = new TGraph(fp.x.size(), fp.x.data(), fp.y.data());
    gd->SetMarkerStyle(20); gd->SetMarkerSize(0.35);
    gd->Draw("P SAME");
    keep.push_back(gd);
  }
  for (const auto &fp : fitted) {
    if (!fp.ok || fp.sigma <= 0) continue;
    auto *gf = new TGraph(500);
    for (int i = 0; i < 500; ++i) {
      const double xx = 120.0 * i / 499.0;
      gf->SetPoint(i, xx, 0.5 * TMath::Erfc((xx - fp.t50) / (std::sqrt(2.0) * fp.sigma)));
    }
    gf->SetLineColor(red); gf->SetLineWidth(1);
    gf->Draw("L SAME");
    keep.push_back(gf);
  }
  TLine l1(0, 1, 120, 1), l0(0, 0, 120, 0), l50(0, 0.5, 120, 0.5);
  for (TLine *l : {&l1, &l0, &l50}) { l->SetLineStyle(2); l->SetLineColor(kGray); l->Draw(); }
  l50.SetLineColor(kBlue);
  co.RedrawAxis();
  co.SaveAs((out + "/all_pixel_scurve_fit_overlay.png").c_str());
  co.SaveAs((out + "/all_pixel_scurve_fit_overlay.pdf").c_str());
  fout.cd(); co.Write("canvas_all_pixel_scurve_fit_overlay");
  for (auto *g : keep) delete g;

  // ---- [5] data corruption rate vs threshold, one curve per pixel, all pixels overlaid (used files only)
  //      corruption [%] = 100 * (hits with wrong col/row) / (all hits) for each pixel and threshold
  std::map<PixKey, std::map<int, const ScanPoint *>> cpix;
  for (const auto &p : pts)
    if (p.used && p.nHits > 0) cpix[{p.col, p.row}][p.th] = &p;
  gStyle->SetPalette(kRainBow);
  const int nPal = gStyle->GetNumberOfColors();
  TCanvas cc("cc", "", 800, 600);
  cc.SetMargin(0.12, 0.04, 0.11, 0.07);
  std::vector<TGraph *> gcs;
  double cmax = 0;
  int ip = 0;
  for (const auto &kv : cpix) {
    auto *g = new TGraph();
    g->SetName(Form("gDataCorruption_c%dr%d", kv.first.first, kv.first.second));
    for (const auto &tp : kv.second) {
      const double pct = 100.0 * tp.second->nBadPix / tp.second->nHits;
      g->SetPoint(g->GetN(), tp.first, pct);
      cmax = std::max(cmax, pct);
    }
    const int col = TColor::GetColorTransparent(gStyle->GetColorPalette(ip * (nPal - 1) / std::max<int>(1, cpix.size() - 1)), 0.6);
    g->SetLineColor(col); g->SetMarkerColor(col);
    g->SetLineWidth(1); g->SetMarkerStyle(20); g->SetMarkerSize(0.3);
    gcs.push_back(g);
    ++ip;
  }
  TH1F *cframe = cc.DrawFrame(kXmin, 0, kXmax, cmax > 0 ? 1.1 * cmax : 1.0, ";Threshold [mV];Data Corruption [%]");
  for (auto *g : gcs) g->Draw("PL SAME");
  cc.RedrawAxis();
  cc.SaveAs((out + "/data_corruption_vs_threshold.png").c_str());
  cc.SaveAs((out + "/data_corruption_vs_threshold.pdf").c_str());
  fout.cd();
  for (auto *g : gcs) { g->Write(); delete g; }
  std::cout << "[5] data corruption vs threshold (" << gcs.size() << " pixels overlaid) -> "
            << out << "/data_corruption_vs_threshold.png/.pdf\n";

  fout.Close();
  delete hT50;
  delete hT50r2;
  delete hSigma;
  std::cout << "Done. Outputs in " << out << "/\n";
}
