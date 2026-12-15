#!/usr/bin/env python3
"""Merge the per-pixel peak fits into one final table (2026-12-07).

Inputs
  output/fit_legacy_0p25us/peak_fit_legacy.csv/.root   fit_peaks_legacy.C, 0.25 us bins (rebin = 1)
      Am-241 59.5 keV, Ba-133 31 keV, Ba-133 81 keV (Gaussian + linear background, window scan or manual window)
  output/fit_invisible81/fit_invisible81.csv/.root     fit_peaks_invisible81.C
      Ba-133 81 keV with sideband background subtraction, for pixels without a visible 81 keV peak
      (incl. the 7 pixels skipped in the original ba133_pixel_fit_indiv.C)

Rules
  59.5 keV : legacy
  31 keV   : legacy (invisible only if a pixel were missing in the legacy Ba-133 output)
  81 keV   : invisible if the pixel is there, else legacy
             ba81_method = sideband_bkg_sub | manual_window | window_scan
  ba81_amp_signif = Gaussian amplitude / its error
  note     : missing data, unstable flags, and remarks from the visual review (REVIEW below)

Outputs
  <outCsv>                  compact table for the calibration, one row per pixel:
                            pixel (cXrY), mean / mean_err / sigma / sigma_err of 59.5, 31, 81 keV, note
                            note starts with the 81 keV method if it is not the default window scan:
                            "ba133 81keV: manual window" or "ba133 81keV: invisible-sideband"
  <outCsv>_detail.csv       same order (pixel, then per peak mean / mean_err / sigma / sigma_err), followed per peak by
                            amp, amp_err, chi2, ndf, chi2_ndf, status, fit_lo/hi; 31 keV source; 81 keV method,
                            window [bins], amplitude significance, window spread, unstable flag, background model,
                            background at the fit edges, sidebands (sideband method); note

Usage:
  python3 make_peak_fit_final.py [legacyDir] [invisibleDir] [outCsv]
  python3 make_peak_fit_final.py output/fit_legacy_0p25us output/fit_invisible81 output/peak_fit_final.csv
  -> output/peak_fit_final.csv + output/peak_fit_final_detail.csv
"""
import csv
import os
import sys

import ROOT

NCOL, NROW = 16, 13

# skipped in the original ba133_pixel_fit_indiv.C (no visible 81 keV peak); now 81 keV from the sideband method
ORIG_SKIP = {(7, 2), (3, 7), (3, 9), (8, 2), (12, 2), (12, 7), (14, 5)}

# remarks from looking at the fits (2026-12-07)
REVIEW = {
    (7, 3): "81 keV fixed +-12 bin window and sidebands (mean rose with the window)",
    (2, 7): "81 keV: sideband bkg not linear",
    (1, 11): "81 keV: sideband bkg not linear; broad 31 keV",
    (7, 2): "81 keV weak (3.5-5 sigma); mean stable to 0.1% under sideband/window changes",
    (8, 2): "81 keV weak (3.3-7 sigma); mean stable to 0.4% under sideband/window changes",
    (12, 7): "81 keV weak and broad; fixed +-12 bin window and sidebands",
    (3, 9): "81 keV broad; fixed +-12 bin window and sidebands",
    (12, 2): "81 keV broad; fixed +-12 bin window and sidebands",
}


def read_csv(path):
    with open(path) as f:
        return list(csv.DictReader(f))


def par_err(froot, name, ipar):
    f = froot.Get(name)
    return f.GetParError(ipar) if f else float("nan")


def main():
    defaults = ["output/fit_legacy_0p25us", "output/fit_invisible81", "output/peak_fit_final.csv"]
    leg_dir, inv_dir, out = sys.argv[1:4] + defaults[len(sys.argv[1:4]):]
    leg = read_csv(os.path.join(leg_dir, "peak_fit_legacy.csv"))
    inv = {(int(r["col"]), int(r["row"])): r for r in read_csv(os.path.join(inv_dir, "fit_invisible81.csv"))}
    fleg = ROOT.TFile.Open(os.path.join(leg_dir, "peak_fit_legacy.root"))
    finv = ROOT.TFile.Open(os.path.join(inv_dir, "fit_invisible81.root"))
    L = {(r["source"], r["peak_keV"], int(r["col"]), int(r["row"])): r for r in leg}

    # detail columns: per peak the 4 calibration values first, then the fit information
    def block(p, extra=()):
        return [f"{p}_{q}" for q in ("mean_us", "mean_err_us", "sigma_us", "sigma_err_us", "amp", "amp_err",
                                      "chi2", "ndf", "chi2_ndf", "status", "fit_lo_us", "fit_hi_us")] + list(extra)
    cols = (["pixel"] + block("am59") + block("ba31", ["ba31_source"])
            + block("ba81", ["ba81_method", "ba81_win_lo_bins", "ba81_win_hi_bins", "ba81_amp_signif",
                             "ba81_win_spread_pct", "ba81_unstable", "ba81_bkg_model",
                             "ba81_bkg_at_fit_lo", "ba81_bkg_at_fit_hi",
                             "ba81_sb_left_lo_us", "ba81_sb_left_hi_us", "ba81_sb_right_lo_us", "ba81_sb_right_hi_us"])
            + ["note"])

    def fill_legacy(row, p, x, fname):
        for q in ("mean_us", "mean_err_us", "sigma_us", "sigma_err_us", "chi2", "ndf", "chi2_ndf", "fit_lo_us", "fit_hi_us"):
            row[f"{p}_{q}"] = x[q]
        row[f"{p}_status"], row[f"{p}_amp"] = x["fit_status"], x["amplitude"]
        ea = par_err(fleg, fname, 0)
        row[f"{p}_amp_err"] = f"{ea:.6g}" if ea == ea else ""

    rows, count = [], {}
    for c in range(NCOL):
        for r in range(NROW):
            row = {k: "" for k in cols}
            row["pixel"], row["col"], row["row"] = f"c{c}r{r}", c, r
            notes = []
            a = L.get(("am241", "59.5", c, r))
            b31 = L.get(("ba133", "31", c, r))
            b81 = L.get(("ba133", "81", c, r))
            iv = inv.get((c, r))
            if a:
                fill_legacy(row, "am59", a, f"fit59_c{c}r{r}")
            if b31:
                fill_legacy(row, "ba31", b31, f"fit31_c{c}r{r}")
                row["ba31_source"] = "legacy"
            elif iv:
                row["ba31_mean_us"], row["ba31_mean_err_us"] = iv["mean31_us"], iv["mean31_err_us"]
                row["ba31_sigma_us"], row["ba31_sigma_err_us"] = iv["sigma31_us"], iv["sigma31_err_us"]
                row["ba31_chi2"], row["ba31_ndf"] = iv["chi2_31"], iv["ndf_31"]
                n31 = float(iv["ndf_31"])
                row["ba31_chi2_ndf"] = f"{float(iv['chi2_31']) / n31:.6g}" if n31 > 0 else "-1"
                row["ba31_status"], row["ba31_source"] = iv["status31"], "invisible"
            if iv:
                for q in ("mean_us", "mean_err_us", "sigma_us", "sigma_err_us", "chi2", "ndf", "chi2_ndf", "fit_lo_us", "fit_hi_us"):
                    row[f"ba81_{q}"] = iv[q]
                row["ba81_amp"], row["ba81_amp_err"] = iv["amplitude"], iv["amplitude_err"]
                row["ba81_status"], row["ba81_method"] = iv["fit_status"], "sideband_bkg_sub"
                row["ba81_win_lo_bins"] = row["ba81_win_hi_bins"] = iv["win_bins"]
                row["ba81_amp_signif"] = f"{float(iv['amplitude']) / float(iv['amplitude_err']):.2f}"
                row["ba81_win_spread_pct"], row["ba81_unstable"] = iv["win_mean_spread_pct"], iv["unstable81"]
                row["ba81_bkg_model"] = "pol1 fitted on sidebands then subtracted"
                p0, p1 = float(iv["bkg_p0"]), float(iv["bkg_p1"])
                row["ba81_bkg_at_fit_lo"] = f"{p0 + p1 * float(iv['fit_lo_us']):.6g}"
                row["ba81_bkg_at_fit_hi"] = f"{p0 + p1 * float(iv['fit_hi_us']):.6g}"
                for k, q in (("sb_left_lo_us", "sb_left_lo_us"), ("sb_left_hi_us", "sb_left_hi_us"),
                             ("sb_right_lo_us", "sb_right_lo_us"), ("sb_right_hi_us", "sb_right_hi_us")):
                    row["ba81_" + k] = iv[q]
            elif b81:
                fill_legacy(row, "ba81", b81, f"fit81_c{c}r{r}")
                # manual window: single window, no spread; scan with < 2 valid windows has unstable81 = 2
                manual = float(b81["win_mean_spread_pct"]) < 0 and b81["unstable81"] == "0"
                row["ba81_method"] = "manual_window" if manual else "window_scan"
                row["ba81_win_lo_bins"], row["ba81_win_hi_bins"] = b81["win_lo_bins"], b81["win_hi_bins"]
                ea = float(row["ba81_amp_err"]) if row["ba81_amp_err"] else -1
                row["ba81_amp_signif"] = f"{float(b81['amplitude']) / ea:.2f}" if ea > 0 else ""
                row["ba81_win_spread_pct"], row["ba81_unstable"] = b81["win_mean_spread_pct"], b81["unstable81"]
                row["ba81_bkg_model"] = "gaus + linear fitted together (>= 0 at the window edges)"
                fn = fleg.Get(f"fit81_c{c}r{r}")
                if fn:
                    row["ba81_bkg_at_fit_lo"], row["ba81_bkg_at_fit_hi"] = f"{fn.GetParameter(3):.6g}", f"{fn.GetParameter(4):.6g}"
            if not a and not (b31 or iv):
                notes.append("no data")
            elif not a:
                notes.append("no Am-241 fit")
            elif not (b31 or iv):
                notes.append("no Ba-133 entries" if not iv else "no Ba-133 fit")
            if row["ba81_unstable"] == "1":
                notes.append(f"81 keV unstable (window spread {float(row['ba81_win_spread_pct']):.1f}%)")
            elif row["ba81_unstable"] == "2":
                notes.append("81 keV < 2 valid windows")
            if (c, r) in ORIG_SKIP:
                notes.append("originally skipped (81 keV not visible in ba133_pixel_fit_indiv.C)")
            if (c, r) in REVIEW:
                notes.append(REVIEW[(c, r)])
            row["note"] = "; ".join(notes)
            count[row["ba81_method"] or "none"] = count.get(row["ba81_method"] or "none", 0) + 1
            rows.append(row)

    os.makedirs(os.path.dirname(out) or ".", exist_ok=True)
    detail = out[:-4] + "_detail.csv" if out.endswith(".csv") else out + "_detail.csv"
    with open(detail, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    # compact table
    METHOD_NOTE = {"manual_window": "ba133 81keV: manual window", "sideband_bkg_sub": "ba133 81keV: invisible-sideband"}
    qty = ("mean_us", "mean_err_us", "sigma_us", "sigma_err_us")
    ccols = ["pixel"] + [f"{p}_{q}" for p in ("am59", "ba31", "ba81") for q in qty] + ["note"]
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=ccols, lineterminator="\n")
        w.writeheader()
        for x in rows:
            y = {"pixel": x["pixel"]}
            for p in ("am59", "ba31", "ba81"):
                for q in qty:
                    y[f"{p}_{q}"] = x[f"{p}_{q}"]
            n = [METHOD_NOTE[x["ba81_method"]]] if x["ba81_method"] in METHOD_NOTE else []
            y["note"] = "; ".join(n + ([x["note"]] if x["note"] else []))
            w.writerow(y)
    n59 = sum(1 for x in rows if x["am59_mean_us"])
    n31 = sum(1 for x in rows if x["ba31_mean_us"])
    n81 = sum(1 for x in rows if x["ba81_mean_us"])
    n3 = sum(1 for x in rows if x["am59_mean_us"] and x["ba31_mean_us"] and x["ba81_mean_us"])
    print(f"{len(rows)} pixels -> {out} (compact), {detail} (all columns)")
    print(f"  59.5 keV {n59} | 31 keV {n31} | 81 keV {n81} ({', '.join(f'{k} {v}' for k, v in sorted(count.items()))}) | all three {n3}")
    for x in rows:
        if x["note"]:
            print(f"  {x['pixel']}: {x['note']}")


if __name__ == "__main__":
    main()
