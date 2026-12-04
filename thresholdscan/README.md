# AstroPix v4 Threshold Scan Analysis

`thresholdscan_analysis.C`: threshold(노이즈) 스캔 데이터를 분석하는 ROOT 매크로 하나로, 다음 과정을 한 번에 처리합니다.

1. CSV 집계: 픽셀·threshold마다 count와 rate를 계산하고 col/row를 확인
2. S커브 보정
3. erfc 피팅
4. 분포와 전체 픽셀 겹친 그림
5. 데이터 손상률 그림

기존 `sum.py` → `draw_noise2.C` → `fit_noise.C` → `draw_t50.C` / `draw_all_fit_overlay3.C` 를 대체합니다.

## 필요 환경
- ROOT 6 (테스트 버전: 6.36.04)

## 실행 방법

```bash
cd thresholdscan

# 전체 실행: CSV를 읽고 [1]~[5] 모두 수행
root -l -b -q 'thresholdscan_analysis.C+("/path/to/csv_dir", "test_output")' | tee test_output.log

# 빠른 재실행: CSV를 다시 읽지 않고, test_output/noise_summary.csv 로 [2]~[5]만 수행
root -l -b -q 'thresholdscan_analysis.C+("", "test_output", false)'
```

| 인자 | 의미 |
|---|---|
| 1번째 `csvDir` | 스캔 CSV 파일이 있는 폴더 |
| 2번째 `outDir` | 결과를 저장할 폴더 (없으면 생성) |
| 3번째 `readCsv` | `true`(기본값): CSV를 읽음 / `false`: 기존 `noise_summary.csv` 사용 |

- `C+`로 실행하면 컴파일된 파일(`*_C.so`, `*_C.d`, `*_ACLiC_dict_rdict.pcm`)이 매크로 옆에 생깁니다. `.gitignore`로 제외되어 있습니다.
- 입력 파일 이름 형식: `testv4_noise_c<col>r<row>_<T>s_th<thr>_<YYYYMMDD-HHMMSS>[_offline].csv`

## 분석 단계

| 단계 | 내용 |
|---|---|
| [1] CSV 집계 | 파일마다 `dec_order==0`인 행 수를 count, `count / 3 s`를 rate로 계산합니다. 측정시간이 3초인 파일만 사용합니다. |
| | **v4 col/row 확인:** hit마다 csv의 `col`/`row`가 파일명의 픽셀과 같은지 확인하고, 다르면 `n_badpix`에 셉니다(데이터 손상). |
| | **중복 측정:** 같은 픽셀·threshold에 파일이 여러 개면 파일명 타임스탬프가 가장 최근인 파일만 사용합니다(`used=1`). |
| [2] S커브 보정 | count 501은 500으로 바꿉니다. 0/10/20 mV 점이 없으면 500으로 채웁니다. 처음으로 3점 연속 490~501인 plateau 앞쪽은 500으로 맞춥니다. 홀로 튀거나 꺼진 점(차이 10 이상)은 양옆 점으로 보간합니다. 마지막 측정 threshold부터 130 mV까지는 0으로 채웁니다. |
| [3] erfc 피팅 | 정규화한 S커브를 `0.5·Erfc((x−T50)/(√2·σ))`로 피팅합니다. 피팅 범위는 95%와 5% 지점에 ±5 mV를 더해 정합니다. σ의 초기값은 3, 제한은 0.1~30입니다. |
| [4] 분포 | T50 분포(가우스 피팅, 1 mV bin과 2 mV bin), sigma 분포, 전체 픽셀 S커브와 피팅 곡선을 겹친 그림 |
| [5] 데이터 손상률 | 픽셀마다 `100 × (col/row가 틀린 hit) / (전체 hit)`를 threshold에 대해 그리고, 모든 픽셀을 한 그림에 겹칩니다. |

설정값(측정시간, 최대 count, 보정 기준, 피팅 범위, 글자 크기 등)은 매크로 위쪽 `namespace cfg`에서 바꿀 수 있습니다.

## 실행 결과: 생기는 폴더와 파일

```
<outDir>/
├── noise_summary.csv                    [1] 파일별 count / rate / col·row 확인 결과
├── col_row_mismatch.csv                 [1] 픽셀 × threshold 데이터 손상 표
├── noise_fit_results.csv                [3] 픽셀별 피팅 결과
├── thresholdscan_results.root           모든 그래프·피팅 함수·히스토그램
├── png/
│   ├── noise_count/noise_count_c*r*.png                  [2] 보정 후 S커브 (픽셀별)
│   ├── noise_count_raw/noise_count_raw_c*r*.png          [2] 보정 전 S커브 (픽셀별)
│   ├── noise_count_overlay/noise_count_overlay_c*r*.png  [2] 보정 전(파랑, 빈 원) / 후(빨강, 채운 원) 겹친 그림
│   └── noise_fit/noise_fit_c*r*.png                      [3] erfc 피팅 결과 (픽셀별)
├── t50_distribution.png / .pdf          [4] T50 분포, 1 mV bin, 가우스 피팅
├── t50_distribution_rebin2.png / .pdf   [4] T50 분포, 2 mV bin, 가우스 피팅
├── sigma_distribution.png / .pdf        [4] sigma 분포
├── all_pixel_scurve_fit_overlay.png / .pdf  [4] 전체 픽셀 S커브(점) + 피팅 곡선(빨강) 겹친 그림
└── data_corruption_vs_threshold.png / .pdf  [5] 픽셀별 데이터 손상률(%)과 threshold, 겹친 그림
```

### CSV 파일의 열

**`noise_summary.csv`**: CSV 파일 하나당 한 줄 (중복 측정 포함)

| 열 | 의미 |
|---|---|
| `col`, `row`, `threshold` | 파일명에서 읽은 픽셀과 threshold [mV] |
| `count` | `dec_order==0`인 행 수 (보정 전 원본 값) |
| `rate` | count / 3 s [Hz] |
| `n_hits` | CSV의 전체 행(hit) 수 |
| `n_badpix` | col/row가 파일명과 다른 hit 수 (데이터 손상) |
| `timestamp` | 파일명의 측정 시각 |
| `used` | 1 = 분석에 사용 (중복 중 최신) / 0 = 사용 안 함 |

**`col_row_mismatch.csv`**: 행은 픽셀(`cXrY`), 열은 threshold(`th0`, `th1`, …)입니다. 칸에는 `틀린 hit 수/전체 hit 수 (비율%)`가 들어가고, 측정하지 않은 threshold는 빈칸입니다. `used=1`인 파일만 넣습니다.

**`noise_fit_results.csv`**: 픽셀당 한 줄

| 열 | 의미 |
|---|---|
| `t50_mV`, `t50_err_mV` | S커브 50% 지점과 오차 [mV] |
| `sigma_mV`, `sigma_err_mV` | erfc의 폭(노이즈)과 오차 [mV] |
| `chi2`, `ndf`, `chi2_ndf` | 피팅 χ² |
| `fit_xmin`, `fit_xmax` | 피팅 범위 [mV] |
| `fit_status` | 0 = 성공, -100 = 피팅 범위 안의 점 부족 |

### `thresholdscan_results.root`의 객체

| 이름 | 내용 |
|---|---|
| `gCount_c*r*`, `gNorm_c*r*`, `ghz_c*r*` | 보정 후 S커브: count / 정규화(÷500) / rate [Hz] |
| `gCountRaw_c*r*` | 보정 전 S커브 (count) |
| `gNormFit_c*r*`, `fScurve_c*r*` | 피팅에 쓴 그래프와 erfc 피팅 함수 |
| `hT50`, `hT50_rebin2`, `hSigma` | T50 (1 mV / 2 mV bin)과 sigma 분포 |
| `canvas_all_pixel_scurve_fit_overlay` | 전체 픽셀 겹친 그림 캔버스 |
| `gDataCorruption_c*r*` | 픽셀별 데이터 손상률과 threshold |

## 실행 중 화면 출력
단계별 요약만 출력합니다. ROOT의 Info 메시지는 숨기고, 경고와 에러는 보입니다.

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

## 참고
- v4의 마스크 픽셀 5개(c1r2, c6r1, c8r6, c8r8, c9r2)는 스캔 데이터가 없어서 결과에 나오지 않습니다. 그래서 208개 중 203개 픽셀이 나옵니다.
- 그림 스타일: 캔버스 800×600, 축 제목 크기 = 눈금 숫자 × 1.1, stat box 글자 = 눈금 숫자 크기, stat box는 그림 영역 오른쪽 위에 붙습니다. 픽셀별 그림 외에는 제목이 없습니다.
