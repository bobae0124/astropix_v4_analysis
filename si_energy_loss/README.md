# Most probable energy loss in thin silicon

Reference calculation of the expected Landau MPV, for comparison with the 3 GeV electron beam MPVs (`../beamtest`).

`Si-dE.ipynb` is an unmodified copy of
[mariakzurek/astropix/Si-dE.ipynb](https://github.com/mariakzurek/astropix/blob/main/Si-dE.ipynb)
(downloaded 2026-12-15).

## What the notebook computes

| Cell | Method | Example (120 GeV proton, 160 µm Si) |
|---|---|---|
| 1 | PDG Eq. 34.12 (Landau–Vavilov MPV), Si constants from the PDG atomic/nuclear properties (Z/A, ρ = 2.329 g/cm³, I = 173 eV), high-energy density correction | 43.13 keV |
| 2 | Bichsel parametrization, Rev. Mod. Phys. 60, 663 (1988) Table V, valid for βγ > 100: 13–110 µm: Δp = t (100.6 + 35.35 ln t) eV; 110–3000 µm: Δp = t (190 + 16.3 ln t) eV (t in µm) | 43.64 keV |
| 3 | Both MPVs vs thickness, 25–500 µm | plot |

## Files

| File | Content |
|---|---|
| `Si-dE.ipynb` | original notebook (unmodified) |
| `Si-dE_electron.ipynb` | same calculations with the particle mass as an argument (`M_P`, `M_E`): 120 GeV proton and 3 GeV electron (βγ ≈ 5870) MPVs, plot with the measured v4 MPV band, depletion thickness from the measured MPV |
| `depletion_from_mpv.py` | depletion thickness from `mpv_gaussian_<method>.csv` (default s3): `python3 depletion_from_mpv.py [csv]` |

Result (s3 MPV 34.93 ± 1.43 keV, Gaussian mean ± pixel sigma): PDG (electron) 131.3 +5.0/−5.1 µm, Bichsel 129.7 ± 5.0 µm.
At βγ of a few thousand the PDG MPV is on the Fermi plateau (the density correction cancels the βγ dependence),
so a 3 GeV electron and a 120 GeV proton give the same MPV (43.13 keV in 160 µm).

## Notes

- The PDG function takes βγ from the proton mass. For 3 GeV electrons (βγ ≈ 5900) use the electron mass for βγ;
  the Bichsel parametrization (βγ > 100) depends only on the thickness and applies as it is.
- In the Bichsel function the out-of-range message prints the global `thickness` instead of `thickness_um`
  (message only, no effect on the result).
- The plot label "PDG Bichsel" is the PDG Eq. 34.12 curve (cell 1).
