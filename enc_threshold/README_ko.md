# AstroPix v4 ENC와 Effective Threshold

[English README](README.md)

두 가지 threshold scan 결과로 픽셀별 ENC(equivalent noise charge)를 계산합니다.

| 스캔 | 데이터 | 얻는 값 |
|---|---|---|
| **주입 없는** threshold scan (dark noise count) | `v4/thresholdscan/...` → `../thresholdscan/thresholdscan_analysis.C` | pedestal `T50_noise`와 노이즈 폭 `σ_noise` [mV] (`noise_fit_results.csv`) |
| **고정 전하 주입** threshold scan (0.15 V) | `v4/injectS-curve_test/csvfiles/` | 신호 `T50_inj` [mV] |

픽셀마다 아래 식으로 ENC를 계산합니다.

```
ΔThr    = T50_inj − T50_noise                    [mV]
dQ/dThr = Q_inj / ΔThr,  Q_inj = 7 fF × 0.15 V ≈ 6554 e⁻   [e⁻/mV]
ENC     = σ_noise × dQ/dThr                      [e⁻]
```

## 파일

| 파일 | 역할 | 출처 |
|---|---|---|
| `enc_analysis.C` | 주 매크로: 주입 CSV → S커브 → erf 피팅 → ENC → 그림 | 새로 작성. `thresholdscan.C`, `fit_erf2.C`, `cal_enc.C`, `overlay_norm_erf.C`, `enc_minmax2.C`를 대체 |
| `drawmap.C` | ENC / threshold 맵과 threshold 히스토그램 | `v4/injectS-curve_test/drawmap.C`를 복사해서 수정 |
| `threshold_minmax.C` | 픽셀별 threshold [keV] 분포, 최솟값·최댓값 픽셀 | 복사해서 수정 |
| `drawmaskmap.C` | ENC 결과가 없는 픽셀 맵 | 복사해서 수정 |
| `effectivethreshold_global140mV.py` | 전체 threshold 140 mV일 때의 effective threshold [keV] | 복사해서 수정 |

복사본은 원본과 입출력만 다릅니다.
- `enc_results.txt` 대신 `enc_results.csv`(col, row 순서)를 읽습니다.
- 결과를 인자로 받은 출력 폴더에 저장합니다.

계산 방식과 그림 스타일은 그대로이고, `v4/`의 원본 파일은 수정하지 않았습니다.

## 필요 환경
- ROOT 6 (테스트 버전 6.36.04). Python 스크립트에는 PyROOT가 필요합니다.
- `../thresholdscan/thresholdscan_analysis.C`가 만든 `noise_fit_results.csv`. 이 매크로를 먼저 실행해야 합니다.

## 실행 방법

이 폴더에서 아래 순서대로 실행합니다.

```bash
cd enc_threshold

# 1) ENC 계산 (주입 CSV 폴더, dark count 노이즈 피팅 결과, 출력 폴더)
root -l -b -q 'enc_analysis.C+("/path/to/v4/injectS-curve_test/csvfiles", "../thresholdscan/test_output/noise_fit_results.csv", "test_output")' | tee test_output.log

# 2) 맵   3) threshold 분포   4) 마스크 맵   5) effective threshold
root -l -b -q 'drawmap.C("test_output/enc_results.csv", "test_output")'
root -l -b -q 'threshold_minmax.C("test_output/threshold_map_values.csv", "test_output")'
root -l -b -q 'drawmaskmap.C("test_output/enc_results.csv", "test_output")'
python3 effectivethreshold_global140mV.py test_output/enc_results.csv test_output
```

주입 파일 이름 형식: `th<thr>r<row>c<col>_<V>VInj__<YYYYMMDD-HHMMSS>.csv`

## `enc_analysis.C` 단계

| 단계 | 내용 |
|---|---|
| [1] CSV 집계 | `_0.15VInj_` 파일만 씁니다(고정 주입 전하). 다른 전압 파일은 건너뛰고 개수만 출력합니다. hit 수는 CSV의 행 수입니다. |
| | **v4 col/row 확인:** hit마다 `col`/`row`가 파일명의 픽셀과 같은지 확인하고, 다르면 `n_badpix`에 셉니다. |
| | **중복 측정:** 같은 픽셀·threshold 중 파일명 타임스탬프가 가장 최근인 파일만 씁니다. |
| [2] erf 피팅 | 픽셀 S커브를 최대 count로 정규화하고(Poisson 오차 √N), 측정한 threshold 범위에서 `0.5·(1 − Erf((x−T50)/(√2·σ)))`로 피팅합니다. 기존 피팅에서 Floor = 0, Amplitude = 1로 고정한 것과 같습니다. 초기값은 T50 = 곡선이 0.5에 가장 가까운 threshold, σ = 20 mV입니다. |
| [3] ENC | 위 식으로 계산합니다. 피팅 실패, 노이즈 결과 없음, ΔThr ≤ 0 중 하나라도 해당하는 픽셀은 뺍니다. ENC 평균, RMS, 최솟값·최댓값 픽셀을 출력합니다. |
| [4] 그림 | 전체 픽셀 정규화 S커브 겹친 그림(140~400 mV), T50_inj 원래 값 분포, ΔThr 분포, ENC 분포 |

설정값(주입 전압, 정전용량, 피팅 초기값, 겹친 그림 범위, 글자 크기)은 매크로 위쪽 `namespace cfg`에서 바꿀 수 있습니다.

## 출력 (출력 폴더 안)

**`enc_analysis.C`**
```
injscan_summary.csv            0.15 V 파일 하나당 한 줄: col,row,threshold,vinj_V,n_hits,n_badpix,timestamp,used
col_row_mismatch.csv           행 = 픽셀(cXrY), 열 = threshold, 칸 = "틀린 col/row hit/전체 hit (%)"
erf_fit_results.csv            col,row,t50_mV,t50_err_mV,sigma_mV,sigma_err_mV,chi2,ndf,chi2_ndf,fit_xmin,fit_xmax,fit_status
enc_results.csv                col,row,signal_t50_mV,signal_t50_err_mV,pedestal_mV,pedestal_err_mV,noise_sigma_mV,
                               noise_sigma_err_mV,delta_thr_mV,delta_thr_err_mV,dqdthr_e_per_mV,dqdthr_err_e_per_mV,enc_e,enc_err_e
enc_analysis_results.root      gCount_c*r*, gNorm_c*r*, fErf_c*r*, hT50Inj, 분포 히스토그램 12개 (hSignalT50, hPedestal, hNoiseSigma,
                               hDeltaThr, hdQdThr, hENC와 각각의 오차), canvas_normalized_erf_overlay_150mVinj
png/erf_fit/erf_fit_c*r*.png   픽셀별 정규화 S커브 + erf 피팅
normalized_erf_overlay_150mVinj.png/.pdf  전체 픽셀 S커브(점) + 피팅 곡선(빨강), x축 = 150 mV 주입 시 threshold
raw_t50_inj_distribution.png/.pdf  T50_inj 원래 값 분포 (erf 피팅이 성공한 모든 픽셀, 노이즈 결과와 무관)
delta_threshold.png/.pdf       ΔThr = T50_inj − T50_noise 분포
enc_distribution.png/.pdf      ENC 분포
```

**`drawmap.C`**
```
noise_map(.png/.pdf), noise_map_with_values     ENC 맵 [e⁻]
threshold_map(.png/.pdf), threshold_map_with_values   threshold 맵 [e⁻]
threshold_energy_map(.png/.pdf)                 threshold 맵 [keV]
threshold_histogram(.png/.pdf), threshold_energy_histogram(.png/.pdf)
threshold_map_values.csv     col,row,pedestal_mV,dqdthr_e_per_mV,enc_e,pedestal_threshold_e,three_enc_e,threshold_e,threshold_keV
noise_threshold_maps.root
```

**`threshold_minmax.C`**: `threshold_distribution.png/.pdf/.root` (픽셀별 threshold [keV]). 평균과 최솟값·최댓값 픽셀을 출력합니다.

**`drawmaskmap.C`**: `masked_pixel_map.png/.pdf/.root`

**`effectivethreshold_global140mV.py`**: `effective_threshold_map_140mV.png/.pdf`, `effective_threshold_hist_140mV.png/.pdf`, `effective_threshold_140mV.root`. Effective threshold = (140 mV − T50_noise) × dQ/dThr × 3.62 eV.

## 참고
- 주입 파일명은 `rXcY` 형식이지만, 모든 출력에서 픽셀 이름은 `cXrY`(column 먼저), CSV 열은 `col,row` 순서입니다.
- 0.2 V 주입 파일(48개)은 쓰지 않습니다. 기존 분석에서도 실제로 선택된 적이 없습니다. 0.2 V로 잰 (threshold, 픽셀) 조합마다 더 나중에 잰 0.15 V 파일이 있기 때문입니다.
- 원본 스크립트에서 물려받은 확인이 필요한 점:
  1. `drawmap.C`는 threshold를 **5 × ENC**로 정의합니다. 주석은 3 × ENC이고, `three_enc_e` 열은 3 × ENC, `threshold_e` 열은 5 × ENC입니다.
  2. 전자-정공 쌍 하나당 에너지가 다릅니다. `drawmap.C`는 3.6 eV, `effectivethreshold_global140mV.py`는 3.62 eV를 씁니다.
  3. `drawmaskmap.C`는 `mask.txt`의 목록이 아니라 **`enc_results.csv`에 없는 픽셀**(마스크 픽셀과 피팅 실패 픽셀)을 표시합니다.
