# AstroPix v4 Threshold Scan Analysis

`thresholdscan_analysis.C` is a single ROOT macro that runs the full threshold (noise) scan analysis:

1. CSV counting: count and rate per pixel and threshold, plus a col/row check
2. S-curve correction
3. erfc fit
4. Distributions and all-pixel overlay
5. Data corruption rate

It replaces `sum.py` → `draw_noise2.C` → `fit_noise.C` → `draw_t50.C` / `draw_all_fit_overlay3.C`.

## Requirements
- ROOT 6 (tested with 6.36.04)

## Usage

```bash
cd thresholdscan

# Full run: read the CSV files and run steps [1]-[5]
root -l -b -q 'thresholdscan_analysis.C+("/path/to/csv_dir", "test_output")' | tee test_output.log

# Quick re-run: skip CSV reading and run steps [2]-[5] from test_output/noise_summary.csv
root -l -b -q 'thresholdscan_analysis.C+("", "test_output", false)'
```

| Argument | Meaning |
|---|---|
| 1st `csvDir` | Directory containing the scan CSV files |
| 2nd `outDir` | Output directory (created if it does not exist) |
| 3rd `readCsv` | `true` (default): read the CSV files / `false`: reuse the existing `noise_summary.csv` |

- Running with `C+` compiles the macro and creates build files (`*_C.so`, `*_C.d`, `*_ACLiC_dict_rdict.pcm`) next to it. These are excluded by `.gitignore`.
- Input file name format: `testv4_noise_c<col>r<row>_<T>s_th<thr>_<YYYYMMDD-HHMMSS>[_offline].csv`

## Analysis steps

| Step | Description |
|---|---|
| [1] CSV counting | For each file, count = number of rows with `dec_order==0`, and rate = `count / 3 s`. Only files with a 3 s measurement time are used. |
| | **v4 col/row check:** each hit's `col`/`row` in the CSV is compared with the pixel in the file name. Hits that differ are counted in `n_badpix` (data corruption). |
| | **Duplicate measurements:** if a pixel/threshold has several files, only the one with the latest timestamp in its file name is used (`used=1`). |
| [2] S-curve correction | A count of 501 is set to 500. Missing 0/10/20 mV points are filled with 500. Points before the first stable plateau (3 consecutive points in 490–501) are set to 500. Isolated dips or spikes (deviation ≥ 10) are replaced by interpolation of their neighbors. Thresholds above the last measured point, up to 130 mV, are filled with 0. |
| [3] erfc fit | The normalized S-curve is fitted with `0.5·Erfc((x−T50)/(√2·σ))`. The fit range is the 95%–5% crossing points ± 5 mV. σ starts at 3 and is limited to 0.1–30. |
| [4] Distributions | T50 distribution with a Gaussian fit (1 mV and 2 mV bins), sigma distribution, and an overlay of all pixels' S-curves with their fit curves |
| [5] Data corruption rate | For each pixel, `100 × (hits with wrong col/row) / (all hits)` vs threshold. All pixels are overlaid in one plot. |

Settings (measurement time, maximum count, correction thresholds, fit range, font sizes, etc.) can be changed in `namespace cfg` at the top of the macro.

## Output: folders and files

```
<outDir>/
├── noise_summary.csv                    [1] count / rate / col-row check per file
├── col_row_mismatch.csv                 [1] data corruption table, pixel × threshold
├── noise_fit_results.csv                [3] fit results per pixel
├── thresholdscan_results.root           all graphs, fit functions, and histograms
├── png/
│   ├── noise_count/noise_count_c*r*.png                  [2] S-curve after correction (per pixel)
│   ├── noise_count_raw/noise_count_raw_c*r*.png          [2] S-curve before correction (per pixel)
│   ├── noise_count_overlay/noise_count_overlay_c*r*.png  [2] before (blue, open) / after (red, filled) overlay
│   └── noise_fit/noise_fit_c*r*.png                      [3] erfc fit (per pixel)
├── t50_distribution.png / .pdf          [4] T50 distribution, 1 mV bins, Gaussian fit
├── t50_distribution_rebin2.png / .pdf   [4] T50 distribution, 2 mV bins, Gaussian fit
├── sigma_distribution.png / .pdf        [4] sigma distribution
├── all_pixel_scurve_fit_overlay.png / .pdf  [4] all pixels' S-curves (points) + fit curves (red)
└── data_corruption_vs_threshold.png / .pdf  [5] data corruption [%] vs threshold, per pixel, overlaid
```

### CSV columns

**`noise_summary.csv`**: one row per CSV file (duplicates included)

| Column | Meaning |
|---|---|
| `col`, `row`, `threshold` | Pixel and threshold [mV] from the file name |
| `count` | Number of rows with `dec_order==0` (raw, before correction) |
| `rate` | count / 3 s [Hz] |
| `n_hits` | Total number of rows (hits) in the CSV |
| `n_badpix` | Hits whose col/row differs from the file name (data corruption) |
| `timestamp` | Measurement time from the file name |
| `used` | 1 = used in the analysis (latest of duplicates) / 0 = not used |

**`col_row_mismatch.csv`**: rows are pixels (`cXrY`), columns are thresholds (`th0`, `th1`, …). Each cell is `wrong-col/row hits/all hits (percent%)`. Thresholds that were not measured are left empty. Only files with `used=1` are included.

**`noise_fit_results.csv`**: one row per pixel

| Column | Meaning |
|---|---|
| `t50_mV`, `t50_err_mV` | 50% point of the S-curve and its error [mV] |
| `sigma_mV`, `sigma_err_mV` | erfc width (noise) and its error [mV] |
| `chi2`, `ndf`, `chi2_ndf` | Fit χ² |
| `fit_xmin`, `fit_xmax` | Fit range [mV] |
| `fit_status` | 0 = success, -100 = too few points in the fit range |

### Objects in `thresholdscan_results.root`

| Name | Content |
|---|---|
| `gCount_c*r*`, `gNorm_c*r*`, `ghz_c*r*` | Corrected S-curve: count / normalized (÷500) / rate [Hz] |
| `gCountRaw_c*r*` | S-curve before correction (count) |
| `gNormFit_c*r*`, `fScurve_c*r*` | Graph used for the fit and the erfc fit function |
| `hT50`, `hT50_rebin2`, `hSigma` | T50 (1 mV / 2 mV bins) and sigma distributions |
| `canvas_all_pixel_scurve_fit_overlay` | Canvas of the all-pixel overlay |
| `gDataCorruption_c*r*` | Data corruption rate vs threshold, per pixel |

## Console output
Only a short summary per step is printed. ROOT Info messages are hidden; warnings and errors are still shown.

```
[1] CSV files read: ... (skipped ... files with measurement time != 3 s)
[1] duplicate measurements (older, not used): ...
[1] col/row mismatch: ... files have hits with wrong col/row -> .../col_row_mismatch.csv
[1] pixels: ...
[2] inserted missing 0/10/20 mV points: ... | no stable plateau: ...
[3] pixels fitted OK: ... / ...
[4] T50 mean = ... mV, RMS = ... | sigma mean = ... mV, RMS = ...
[5] data corruption vs threshold (... pixels overlaid) -> ...
```

## Notes
- The 5 masked v4 pixels (c1r2, c6r1, c8r6, c8r8, c9r2) have no scan data, so results include 203 of the 208 pixels.
- Plot style: 800×600 canvas, axis title size = 1.1 × axis label size, stat box text = axis label size, stat box attached to the top-right corner of the plot frame. Only per-pixel plots have a title.
