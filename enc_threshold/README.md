# AstroPix v4 ENC and Effective Threshold

[한국어 README](README_ko.md)

Per-pixel ENC (equivalent noise charge) from two threshold scans:

| Scan | Data | Gives |
|---|---|---|
| Threshold scan **without injection** (dark noise count) | `v4/thresholdscan/...` → `../thresholdscan/thresholdscan_analysis.C` | pedestal `T50_noise` and noise width `σ_noise` [mV] (`noise_fit_results.csv`) |
| Threshold scan **with fixed charge injection** (0.15 V) | `v4/injectS-curve_test/csvfiles/` | signal `T50_inj` [mV] |

ENC is computed per pixel as

```
ΔThr   = T50_inj − T50_noise                    [mV]
dQ/dThr = Q_inj / ΔThr,  Q_inj = 7 fF × 0.15 V ≈ 6554 e⁻   [e⁻/mV]
ENC    = σ_noise × dQ/dThr                      [e⁻]
```

## Files

| File | Role | Origin |
|---|---|---|
| `enc_analysis.C` | Main macro: injection CSV → S-curve → erf fit → ENC → plots | New. Replaces `thresholdscan.C`, `fit_erf2.C`, `cal_enc.C`, `overlay_norm_erf.C`, `enc_minmax2.C` |
| `drawmap.C` | ENC / threshold maps and threshold histograms | Modified copy of `v4/injectS-curve_test/drawmap.C` |
| `threshold_minmax.C` | Per-pixel threshold [keV] distribution, min/max pixel | Modified copy |
| `drawmaskmap.C` | Map of pixels without an ENC result | Modified copy |
| `effectivethreshold_global140mV.py` | Effective threshold [keV] at a global threshold of 140 mV | Modified copy |

The copies only differ from the originals in input/output: they read `enc_results.csv` (col,row first) instead of `enc_results.txt`, and write into an output directory given as an argument. Calculations and plot styles are unchanged. The original files in `v4/` are not modified.

## Requirements
- ROOT 6 (tested with 6.36.04), with PyROOT for the Python script
- `noise_fit_results.csv` from `../thresholdscan/thresholdscan_analysis.C` (run it first)

## Usage

Run from this directory, in this order:

```bash
cd enc_threshold

# 1) ENC (injection CSV dir, dark-count noise fit result, output dir)
root -l -b -q 'enc_analysis.C+("/path/to/v4/injectS-curve_test/csvfiles", "../thresholdscan/test_output/noise_fit_results.csv", "test_output")' | tee test_output.log

# 2) maps   3) threshold distribution   4) mask map   5) effective threshold
root -l -b -q 'drawmap.C("test_output/enc_results.csv", "test_output")'
root -l -b -q 'threshold_minmax.C("test_output/threshold_map_values.csv", "test_output")'
root -l -b -q 'drawmaskmap.C("test_output/enc_results.csv", "test_output")'
python3 effectivethreshold_global140mV.py test_output/enc_results.csv test_output
```

Injection file name format: `th<thr>r<row>c<col>_<V>VInj__<YYYYMMDD-HHMMSS>.csv`

## `enc_analysis.C` steps

| Step | Description |
|---|---|
| [1] CSV counting | Only `_0.15VInj_` files are used (fixed injection charge); other voltages are skipped and counted. Number of hits = number of rows in each CSV. |
| | **v4 col/row check:** each hit's `col`/`row` is compared with the pixel in the file name; mismatches are counted in `n_badpix`. |
| | **Duplicates:** for the same pixel and threshold, only the file with the latest timestamp is used. |
| [2] erf fit | Each pixel's S-curve is normalized by its maximum count (Poisson errors √N) and fitted with `0.5·(1 − Erf((x−T50)/(√2·σ)))` over the measured threshold range. This is the same as the original fit with Floor = 0 and Amplitude = 1 fixed. Initial values: T50 = threshold where the curve is closest to 0.5, σ = 20 mV. |
| [3] ENC | Uses the formulas above. Pixels are skipped if either fit failed, the noise result is missing, or ΔThr ≤ 0. ENC mean, RMS and min/max pixel are printed. |
| [4] Plots | All-pixel normalized S-curve overlay (140–400 mV), raw T50_inj, ΔThr and ENC distributions |

Settings (injection voltage, capacitance, fit initial values, overlay range, font sizes) are in `namespace cfg` at the top of the macro.

## Outputs (in the output directory)

**`enc_analysis.C`**
```
injscan_summary.csv            one row per 0.15 V file: col,row,threshold,vinj_V,n_hits,n_badpix,timestamp,used
col_row_mismatch.csv           rows = pixel (cXrY), columns = threshold; cell = "wrong col/row hits/all hits (%)"
erf_fit_results.csv            col,row,t50_mV,t50_err_mV,sigma_mV,sigma_err_mV,chi2,ndf,chi2_ndf,fit_xmin,fit_xmax,fit_status
enc_results.csv                col,row,signal_t50_mV,signal_t50_err_mV,pedestal_mV,pedestal_err_mV,noise_sigma_mV,
                               noise_sigma_err_mV,delta_thr_mV,delta_thr_err_mV,dqdthr_e_per_mV,dqdthr_err_e_per_mV,enc_e,enc_err_e
enc_analysis_results.root      gCount_c*r*, gNorm_c*r*, fErf_c*r*, hT50Inj, 12 distributions (hSignalT50, hPedestal, hNoiseSigma,
                               hDeltaThr, hdQdThr, hENC and their errors), canvas_normalized_erf_overlay_150mVinj
png/erf_fit/erf_fit_c*r*.png   per-pixel normalized S-curve + erf fit
normalized_erf_overlay_150mVinj.png/.pdf  all pixels: S-curves (points) + fits (red), x = threshold at 150 mV injection
raw_t50_inj_distribution.png/.pdf  raw T50_inj distribution (all pixels with a successful erf fit, no noise result needed)
delta_threshold.png/.pdf       ΔThr = T50_inj − T50_noise distribution
enc_distribution.png/.pdf      ENC distribution
```

**`drawmap.C`**
```
noise_map(.png/.pdf), noise_map_with_values     ENC map [e⁻]
threshold_map(.png/.pdf), threshold_map_with_values   threshold map [e⁻]
threshold_energy_map(.png/.pdf)                 threshold map [keV]
threshold_histogram(.png/.pdf), threshold_energy_histogram(.png/.pdf)
threshold_map_values.csv     col,row,pedestal_mV,dqdthr_e_per_mV,enc_e,pedestal_threshold_e,three_enc_e,threshold_e,threshold_keV
noise_threshold_maps.root
```

**`threshold_minmax.C`**: `threshold_distribution.png/.pdf/.root` (per-pixel threshold [keV]); prints mean, min and max pixel.

**`drawmaskmap.C`**: `masked_pixel_map.png/.pdf/.root`

**`effectivethreshold_global140mV.py`**: `effective_threshold_map_140mV.png/.pdf`, `effective_threshold_hist_140mV.png/.pdf`, `effective_threshold_140mV.root`. Effective threshold = (140 mV − T50_noise) × dQ/dThr × 3.62 eV.

## Notes
- Pixel names are `cXrY` (column first) and CSV columns are `col,row` in all outputs, even though injection file names use `rXcY`.
- The 0.2 V injection files (48) are never used. In the original analysis they were also never selected, because every 0.2 V (threshold, pixel) also has a newer 0.15 V file.
- Inherited from the original scripts, to be checked:
  1. `drawmap.C` defines threshold = **5 × ENC** (the comment says 3 × ENC; the column `three_enc_e` is 3 × ENC and `threshold_e` is 5 × ENC).
  2. Energy per electron–hole pair: 3.6 eV in `drawmap.C`, 3.62 eV in `effectivethreshold_global140mV.py`.
  3. `drawmaskmap.C` marks pixels **missing from `enc_results.csv`** (masked pixels and pixels with failed fits), not the list in `mask.txt`.
