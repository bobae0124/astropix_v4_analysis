#!/usr/bin/env python3
# depletion_from_mpv.py : depletion thickness of AstroPix v4 from the measured 3 GeV electron Landau MPV (2026-12-15)
#
# Inverts MPV(t) = MPV_measured with the two calculations of Si-dE.ipynb (functions copied unchanged):
#   - PDG Eq. 34.12 (most_probable_energy_loss), with beta*gamma of a 3 GeV electron (electron mass instead of proton)
#   - Bichsel parametrization, Rev. Mod. Phys. 60, 663 Table V (most_probable_energy_loss_bichsel), beta*gamma > 100
# Measured MPV: Gaussian fit of the per-pixel s3 MPV distribution (../beamtest/output/mpv_distribution/mpv_gaussian_s3.csv)
#   mean +- error of the mean, and the pixel-to-pixel sigma (1 sigma band: mean - sigma, mean + sigma).
#
# Usage: python3 depletion_from_mpv.py [mpv_gaussian_s3.csv]
import csv
import sys
import numpy as np

E_BEAM_GEV = 3.0
M_E = 0.511  # MeV


# ---- PDG Eq. 34.12, as most_probable_energy_loss of Si-dE.ipynb, particle mass as an argument (proton -> electron)
def mpv_pdg(energy_GeV, thickness_um, mass_MeV=M_E):
    K = 0.307075; Z = 14; A = 28.0855; rho = 2.329; I_MeV = 0.173e-3; z = 1; m_e = 0.511
    thickness_cm = thickness_um * 1e-4
    gamma = energy_GeV * 1e3 / mass_MeV
    beta_squared = 1 - 1 / gamma**2
    beta = np.sqrt(beta_squared)
    xi = (K / 2) * (Z / A) * z**2 * (thickness_cm * rho / beta_squared)
    homega = np.sqrt(rho * Z / A) * 0.028816
    delta = 2 * (np.log(homega / (I_MeV * 1e3)) + np.log(beta * gamma) - 0.5)
    term = (2 * m_e * beta_squared * gamma**2 * xi) / I_MeV**2
    return xi * (np.log(term) + 0.2 - beta_squared - delta) * 1e3   # keV


# ---- Bichsel parametrization, as most_probable_energy_loss_bichsel of Si-dE.ipynb (independent of the particle)
def mpv_bichsel(thickness_um):
    if 110 < thickness_um < 3000:
        return thickness_um * (190 + 16.3 * np.log(thickness_um)) / 1000
    if 13 < thickness_um <= 110:
        return thickness_um * (100.6 + 35.35 * np.log(thickness_um)) / 1000
    return np.nan


def invert(f, target_keV, lo=13.01, hi=2999.0):
    """thickness [um] with f(t) = target (bisection; f increases with t)"""
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if f(mid) < target_keV: lo = mid
        else: hi = mid
    return 0.5 * (lo + hi)


def main():
    path = sys.argv[1] if len(sys.argv) > 1 else "../beamtest/output/mpv_distribution/mpv_gaussian_s3.csv"
    with open(path) as fh:
        r = next(csv.DictReader(fh))
    mean, mean_err, sigma = float(r["mean_keV"]), float(r["mean_err_keV"]), float(r["sigma_keV"])
    gam = E_BEAM_GEV * 1e3 / M_E
    print(f"3 GeV electron: gamma = {gam:.0f}, beta*gamma = {np.sqrt(gam**2 - 1):.0f}")
    print(f"measured s3 MPV: mean {mean:.3f} +- {mean_err:.3f} keV (fit), pixel sigma {sigma:.3f} keV  [{path}]\n")

    methods = [("PDG Eq. 34.12 (electron)", lambda t: mpv_pdg(E_BEAM_GEV, t)),
               ("Bichsel parametrization", mpv_bichsel)]
    print(f"{'method':26s} {'t(mean)':>9s} {'+-err(mean)':>12s} {'t(mean-1sig)':>13s} {'t(mean+1sig)':>13s}   [um]")
    for name, f in methods:
        t0 = invert(f, mean)
        te = 0.5 * (invert(f, mean + mean_err) - invert(f, mean - mean_err))
        tlo, thi = invert(f, mean - sigma), invert(f, mean + sigma)
        print(f"{name:26s} {t0:9.2f} {te:12.2f} {tlo:13.2f} {thi:13.2f}"
              f"   -> {t0:.1f} +{thi - t0:.1f} / -{t0 - tlo:.1f} um (1 sigma)")


if __name__ == "__main__":
    main()
