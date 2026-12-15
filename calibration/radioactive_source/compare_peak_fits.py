#!/usr/bin/env python3
"""Compare two peak-fit results (A = reference, B = compared), e.g. legacy vs new peak finder,
or legacy 0.5 us vs legacy 0.25 us bins. Each folder must contain one peak_fit_*.csv and peak_fit_*.root
(from fit_peaks_legacy.C or fit_peaks_new.C).

Usage:
  python3 compare_peak_fits.py <dirA> <dirB> <outDir> [labelA] [labelB]
  python3 compare_peak_fits.py output/fit_legacy output/fit_new output/fit_compare legacy new
  python3 compare_peak_fits.py output/fit_legacy output/fit_legacy_0p25us output/fit_compare_legacy_binning "legacy 0.5us" "legacy 0.25us"

Outputs (in the 3rd argument):
  peak_fit_compare.csv                       one row per pixel and peak: A and B mean/sigma, differences, B flag
  delta_mean_<peak>.png                      (B - A) / A mean [%] per pixel
  delta_sigma_<peak>.png                     (B - A) / A sigma [%]
  mean_B_vs_A_<peak>.png                     B vs A mean
  overlay/<linear|log>/<src>_cXrY_*.png      pixels with |delta mean| > 2 %, a fit in only one of A/B, or B flag != 0:
                                             finest-binned histogram, B fit (red), A fit (blue dashed), both scaled to that binning
  (a missing "flag" column counts as 0 = ok)
"""
import csv
import os
import statistics as st
import sys

import ROOT

ROOT.gROOT.SetBatch(True)
ROOT.gErrorIgnoreLevel = ROOT.kWarning
ROOT.gStyle.SetOptStat(0)
LABEL = 0.04
TITLE = 1.1 * LABEL
PEAKS = [("am241", "59.5", "fit59"), ("ba133", "31", "fit31"), ("ba133", "81", "fit81")]
FLAGS = {"0": "ok", "1": "no peak", "2": "fit failed", "3": "sigma at limit", "4": "low significance", "5": "core not converged"}
DIFF_CUT = 2.0  # % for overlay plots


def find(d, ext):
    fs = sorted(f for f in os.listdir(d) if f.startswith("peak_fit_") and f.endswith(ext))
    if not fs:
        sys.exit(f"no peak_fit_*{ext} in {d}")
    return os.path.join(d, fs[0])


def read(path):
    with open(path) as f:
        out = {}
        for r in csv.DictReader(f):
            r.setdefault("flag", "0")
            out[(r["source"], r["peak_keV"], int(r["col"]), int(r["row"]))] = r
        return out


def style(h, xt, yt):
    h.GetXaxis().SetTitle(xt)
    h.GetYaxis().SetTitle(yt)
    for ax in (h.GetXaxis(), h.GetYaxis()):
        ax.SetLabelSize(LABEL)
        ax.SetTitleSize(TITLE)
    h.GetYaxis().SetTitleOffset(1.3)


def stat_box(pad, h):
    pad.Update()
    s = h.FindObject("stats")
    if s:
        s.SetX1NDC(0.66); s.SetX2NDC(1 - pad.GetRightMargin())
        s.SetY1NDC(0.70); s.SetY2NDC(1 - pad.GetTopMargin())
        s.SetTextSize(LABEL)
    pad.Modified()


def main():
    defaults = ["output/fit_legacy", "output/fit_new", "output/fit_compare", "legacy", "new"]
    args = sys.argv[1:6] + defaults[len(sys.argv[1:6]):]
    leg_dir, new_dir, out, labA, labB = args
    for sub in ("", "overlay/linear", "overlay/log"):
        os.makedirs(os.path.join(out, sub), exist_ok=True)
    L = read(find(leg_dir, ".csv"))
    N = read(find(new_dir, ".csv"))
    fL = ROOT.TFile.Open(find(leg_dir, ".root"))
    fN = ROOT.TFile.Open(find(new_dir, ".root"))
    print(f"A = {labA} ({leg_dir})\nB = {labB} ({new_dir})")

    cv = ROOT.TCanvas("cv", "", 800, 600)
    cv.SetLeftMargin(0.13); cv.SetRightMargin(0.04); cv.SetTopMargin(0.08)
    rows, overlay = [], set()
    print(f"{'peak':16s}{'A fits':>8s}{'B ok':>8s}{'both':>6s}{'dmean % median':>16s}{'RMS':>7s}{'|d|>2%':>8s}{'dsigma % median':>17s}  B flags")
    for src, pk, fname in PEAKS:
        keys = sorted({k for k in list(L) + list(N) if k[:2] == (src, pk)}, key=lambda k: (k[2], k[3]))
        dm, ds, big = [], [], []
        hD = ROOT.TH1D(f"hD_{pk}", "", 80, -4, 4)
        hS = ROOT.TH1D(f"hS_{pk}", "", 80, -40, 40)
        g = ROOT.TGraph()
        for k in keys:
            l, n = L.get(k), N.get(k)
            nok = n is not None and n["flag"] == "0"
            row = {"source": src, "peak_keV": pk, "col": k[2], "row": k[3],
                   "A_mean_us": l["mean_us"] if l else "", "A_sigma_us": l["sigma_us"] if l else "",
                   "B_mean_us": n["mean_us"] if n else "", "B_sigma_us": n["sigma_us"] if n else "",
                   "B_flag": n["flag"] if n else "", "delta_mean_pct": "", "delta_sigma_pct": ""}
            if l and nok:
                d = 100 * (float(n["mean_us"]) / float(l["mean_us"]) - 1)
                s = 100 * (float(n["sigma_us"]) / float(l["sigma_us"]) - 1)
                row["delta_mean_pct"], row["delta_sigma_pct"] = f"{d:.4f}", f"{s:.4f}"
                dm.append(d); ds.append(s); hD.Fill(d); hS.Fill(s)
                g.SetPoint(g.GetN(), float(l["mean_us"]), float(n["mean_us"]))
                if abs(d) > DIFF_CUT:
                    big.append(k)
            if (l is None) != (n is None) or (n and n["flag"] != "0") or k in big:
                overlay.add((src, k[2], k[3]))
            rows.append(row)
        flags = {}
        for k in keys:
            if k in N:
                flags[N[k]["flag"]] = flags.get(N[k]["flag"], 0) + 1
        nleg = sum(1 for k in keys if k in L)
        nnew = flags.get("0", 0)
        fl = ", ".join(f"{FLAGS[f]} {c}" for f, c in sorted(flags.items()) if f != "0")
        print(f"{src + ' ' + pk + ' keV':16s}{nleg:8d}{nnew:8d}{len(dm):6d}{st.median(dm):+16.2f}{st.pstdev(dm):7.2f}{len(big):8d}{st.median(ds):+17.1f}  {fl}")
        if big:
            print("    |d mean| > 2%:", ", ".join(f"c{k[2]}r{k[3]} ({float(L[k]['mean_us']):.2f} -> {float(N[k]['mean_us']):.2f})" for k in big))
        # plots
        name = f"{pk.replace('.', 'p')}keV"
        label = f"{'Am-241' if src == 'am241' else 'Ba-133'} {pk} keV"
        for h, xt, fn in ((hD, f"#Delta mean ({labB} #minus {labA}) / {labA} [%], {label}", "delta_mean"),
                          (hS, f"#Delta #sigma ({labB} #minus {labA}) / {labA} [%], {label}", "delta_sigma")):
            cv.SetLogy(0)
            style(h, xt, "Number of Pixels"); h.SetLineWidth(2)
            ROOT.gStyle.SetOptStat(1110); h.SetStats(1); h.Draw("hist"); stat_box(cv, h)
            cv.SaveAs(os.path.join(out, f"{fn}_{name}.png")); ROOT.gStyle.SetOptStat(0)
        fr = cv.DrawFrame(0, 0, 40, 40)
        style(fr, f"{labA} mean [#mus], {label}", f"{labB} mean [#mus]")
        g.SetMarkerStyle(20); g.SetMarkerSize(0.7); g.Draw("P")
        ln = ROOT.TLine(0, 0, 40, 40); ln.SetLineStyle(2); ln.Draw()
        cv.SaveAs(os.path.join(out, f"mean_B_vs_A_{name}.png"))

    with open(os.path.join(out, "peak_fit_compare.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader(); w.writerows(rows)

    # overlay plots
    for src, c, r in sorted(overlay):
        hA, hB = fL.Get(f"{src}_c{c}r{r}"), fN.Get(f"{src}_c{c}r{r}")
        if not hA and not hB:
            continue
        h = hB if (hB and (not hA or hB.GetBinWidth(1) <= hA.GetBinWidth(1))) else hA
        bw = h.GetBinWidth(1)
        scA = bw / hA.GetBinWidth(1) if hA else 1.
        scB = bw / hB.GetBinWidth(1) if hB else 1.
        h = h.Clone(f"ov_{src}_c{c}r{r}"); h.SetDirectory(0)
        style(h, "ToT [#mus]", f"Counts / {bw:.2g} #mus"); h.SetTitle(f"{'Am-241' if src == 'am241' else 'Ba-133'} c{c}r{r}")
        h.GetXaxis().SetRangeUser(0, 40); h.SetLineColor(ROOT.kBlack)
        fits = []
        lg = ROOT.TLegend(0.50, 0.70, 0.95, 0.91); lg.SetBorderSize(0); lg.SetFillStyle(0); lg.SetTextSize(0.03)
        for s2, pk, fname in PEAKS:
            if s2 != src:
                continue
            k = (src, pk, c, r)
            fn_ = fN.Get(f"{fname}_c{c}r{r}")
            if fn_:
                fn_ = fn_.Clone(); fn_.SetParameter(0, fn_.GetParameter(0) * scB)
                if fn_.GetNpar() >= 5:
                    fn_.SetParameter(3, fn_.GetParameter(3) * scB); fn_.SetParameter(4, fn_.GetParameter(4) * scB)
                fn_.SetLineColor(ROOT.kRed); fn_.SetLineWidth(2); fn_.SetNpx(400); fits.append(fn_)
                lg.AddEntry(fn_, f"{labB} {pk} keV: {float(N[k]['mean_us']):.2f} #mus ({FLAGS[N[k]['flag']]})", "l")
            fl_ = fL.Get(f"{fname}_c{c}r{r}")
            if fl_:
                fl_ = fl_.Clone(); fl_.SetParameter(0, fl_.GetParameter(0) * scA)
                if fl_.GetNpar() >= 5:
                    fl_.SetParameter(3, fl_.GetParameter(3) * scA); fl_.SetParameter(4, fl_.GetParameter(4) * scA)
                fl_.SetLineColor(ROOT.kBlue); fl_.SetLineStyle(2); fl_.SetLineWidth(2); fl_.SetNpx(400); fits.append(fl_)
                lg.AddEntry(fl_, f"{labA} {pk} keV: {float(L[k]['mean_us']):.2f} #mus", "l")
        for logy, sub in ((0, "linear"), (1, "log")):
            cv.SetLogy(logy); h.SetMinimum(0.5 if logy else 0)
            h.Draw("hist")
            for f_ in fits:
                f_.Draw("same")
            lg.Draw()
            cv.SaveAs(os.path.join(out, "overlay", sub, f"{src}_c{c}r{r}_{sub}.png"))
    print(f"overlay plots: {len(overlay)} pixels -> {os.path.join(out, 'overlay')}")


if __name__ == "__main__":
    main()
