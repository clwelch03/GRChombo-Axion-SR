"""Validate IMRPhenomXPHM_Scalar (higher-mode + precessing) grafting.

The model = full IMRPhenomXPHM baseline (all higher modes + precession) with the
(2,2) inspiral dephasing grafted on. Checks:
  (1) rho=0 reproduces the standard IMRPhenomXPHM baseline exactly.
  (2) the scalar dephasing is present and matches the dominant-mode (2,2) graft.
  (3) the XPHM baseline genuinely carries higher modes (differs from XP) for an
      asymmetric, inclined binary -- i.e. the higher modes are really included.
  (4) precession is active: in-plane spins change the waveform.
  (5) stable + fast under repeated calls (PE-safe; no heap corruption).

Run with gwenv:
  /global/.../envs/gwenv/bin/python validate_stage2b.py
"""

import time
import numpy as np
from scalar_waveform import (scalar_fd_polarizations, scalar_fd_polarizations_hm,
                             baseline_fd_polarizations)

DF, FMIN, FMAX = 0.1, 20.0, 512.0
RHO, ALPHA = 3.0e6, 0.43


def dephasing(hp_s, hp_b, band):
    ph = np.unwrap(np.angle(hp_s[band])) - np.unwrap(np.angle(hp_b[band]))
    return ph - ph[-1]


def main():
    out = []

    # (1) rho=0 == standard IMRPhenomXPHM baseline -----------------------------
    fb, hpb, hcb = baseline_fd_polarizations(
        40, 20, deltaF=DF, f_min=FMIN, f_max=FMAX, inclination=1.0,
        approximant="IMRPhenomXPHM")
    f0, hp0, hc0, _ = scalar_fd_polarizations_hm(
        40, 20, rho_cgs=0.0, alpha=ALPHA, deltaF=DF, f_min=FMIN, f_max=FMAX,
        inclination=1.0, approximant="IMRPhenomXPHM")
    d0 = max(np.max(np.abs(hp0 - hpb)), np.max(np.abs(hc0 - hcb)))
    out.append(f"(1) rho=0 vs IMRPhenomXPHM baseline: max|diff| = {d0:.2e} "
               f"({'PASS' if d0 == 0 else 'FAIL'})")

    # (2) dephasing present & == dominant-mode (2,2) graft ---------------------
    fs, hps, hcs, info = scalar_fd_polarizations_hm(
        40, 20, rho_cgs=RHO, alpha=ALPHA, deltaF=DF, f_min=FMIN, f_max=FMAX,
        inclination=1.0, approximant="IMRPhenomXPHM")
    f_taper = info["f_taper"]
    eff = np.max(np.abs(hps - hp0))
    # dominant-mode model on the same system
    fa, hpa_b, _, _ = scalar_fd_polarizations(
        40, 20, rho_cgs=0.0, alpha=ALPHA, deltaF=DF, f_min=FMIN, f_max=FMAX,
        inclination=1.0, approximant="IMRPhenomXP")
    fa, hpa_s, _, _ = scalar_fd_polarizations(
        40, 20, rho_cgs=RHO, alpha=ALPHA, deltaF=DF, f_min=FMIN, f_max=FMAX,
        inclination=1.0, approximant="IMRPhenomXP")
    band = (fs >= FMIN) & (fs <= 0.9 * f_taper) & (np.abs(hp0) > 0) & (np.abs(hpa_b) > 0)
    dd = np.max(np.abs(dephasing(hps, hp0, band) - dephasing(hpa_s, hpa_b, band)))
    out.append(f"(2) dephasing present (max|dh|={eff:.1e}) and matches dominant-"
               f"mode (2,2) graft to {dd:.2e} rad "
               f"({'PASS' if eff > 0 and dd < 1e-3 else 'CHECK'})")

    # (3) XPHM baseline carries higher modes (differs from XP) ------------------
    _, hpxp, _ = baseline_fd_polarizations(
        40, 20, deltaF=DF, f_min=FMIN, f_max=FMAX, inclination=1.0,
        approximant="IMRPhenomXP")
    n = min(len(hpb), len(hpxp))
    hm_content = np.max(np.abs(hpb[:n] - hpxp[:n])) / np.max(np.abs(hpb[:n]))
    out.append(f"(3) higher-mode content (|XPHM - XP|/|XPHM|)_max = {hm_content:.3f} "
               f"({'PASS (HM present)' if hm_content > 1e-2 else 'FAIL'})")

    # (4) precession active: in-plane spin changes the waveform -----------------
    _, hp_aligned, _, _ = scalar_fd_polarizations_hm(
        40, 20, rho_cgs=RHO, alpha=ALPHA, chi1=(0, 0, 0.4), chi2=(0, 0, 0),
        deltaF=DF, f_min=FMIN, f_max=FMAX, inclination=1.0)
    _, hp_prec, _, _ = scalar_fd_polarizations_hm(
        40, 20, rho_cgs=RHO, alpha=ALPHA, chi1=(0.4, 0, 0.0), chi2=(0, 0, 0),
        deltaF=DF, f_min=FMIN, f_max=FMAX, inclination=1.0)
    np2 = min(len(hp_aligned), len(hp_prec))
    prec = np.max(np.abs(hp_aligned[:np2] - hp_prec[:np2])) / np.max(np.abs(hp_aligned[:np2]))
    out.append(f"(4) precession active (in-plane vs aligned spin diff) = {prec:.3f} "
               f"({'PASS' if prec > 1e-2 else 'CHECK'})")

    # (5) stability + speed -----------------------------------------------------
    t0 = time.perf_counter()
    for _ in range(30):
        scalar_fd_polarizations_hm(40, 20, rho_cgs=RHO, alpha=ALPHA, deltaF=DF,
                                   f_min=FMIN, f_max=FMAX, inclination=1.0,
                                   chi1=(0.1, 0.0, 0.3))
    out.append(f"(5) 30 repeated calls OK (no crash); "
               f"{1e3*(time.perf_counter()-t0)/30:.0f} ms/call")

    print("\n".join(out))


if __name__ == "__main__":
    main()
