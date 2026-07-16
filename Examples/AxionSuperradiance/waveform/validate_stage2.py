"""Validate IMRPhenomX_Scalar (dominant mode) against the Stage-1 dynamics.

Checks:
  (1) rho=0 reproduces the baseline polarizations bit-for-bit.
  (2) the FD phase difference (scalar - baseline) matches the analytic
      -Delta Psi_22 used to build it (grafting consistency).
  (3) the implied t(f) = (1/2pi) dPsi/df shows an *accelerated* chirp, matching
      the independent Stage-1 time-domain evolution (correct physical sign).

Run with gwenv:
  /global/.../envs/gwenv/bin/python validate_stage2.py
"""

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from scalar_waveform import (baseline_fd_polarizations, scalar_fd_polarizations,
                             _inspiral_window)
from scalar_phase import dephasing_22_perturbative as dephasing_22
from scalar_inspiral import evolve_inspiral

# NR-validation config (equal mass, non-precessing), as in Fig. 1.
M1 = M2 = 30.0
ALPHA = 0.43
RHO = 8.6e5
F_MIN = 26.0
DF = 0.05
APPROX = "IMRPhenomXAS"


def main():
    Msol, q = M1 + M2, 1.0

    # (1) rho=0 == baseline ----------------------------------------------------
    f0, hp_b, hc_b = baseline_fd_polarizations(M1, M2, deltaF=DF, f_min=F_MIN,
                                               approximant=APPROX)
    _, hp_z, hc_z, _ = scalar_fd_polarizations(M1, M2, rho_cgs=0.0, alpha=ALPHA,
                                               deltaF=DF, f_min=F_MIN,
                                               approximant=APPROX)
    d0 = max(np.max(np.abs(hp_z - hp_b)), np.max(np.abs(hc_z - hc_b)))
    print(f"(1) rho=0 vs baseline: max|diff| = {d0:.2e} "
          f"({'PASS' if d0 == 0 else 'NONZERO'})")

    # scalar waveform ----------------------------------------------------------
    fs, hp_s, hc_s, info = scalar_fd_polarizations(
        M1, M2, rho_cgs=RHO, alpha=ALPHA, deltaF=DF, f_min=F_MIN,
        approximant=APPROX)
    f_taper = info["f_taper"]
    print(f"    f_isco = {info['f_isco']:.1f} Hz, f_taper = {f_taper:.1f} Hz")

    band = (f0 >= F_MIN) & (f0 <= f_taper) & (np.abs(hp_b) > 0)
    fb = f0[band]

    # (2) FD phase difference vs analytic -W*Delta Psi_22 (windowed) -----------
    phi_b = np.unwrap(np.angle(hp_b[band]))
    phi_s = np.unwrap(np.angle(hp_s[band]))
    dphi_fd = (phi_s - phi_b)
    dphi_fd -= dphi_fd[-1]                      # align at handover

    fg, dPsi22 = dephasing_22(Msol, q, rho_cgs=RHO, alpha=ALPHA, f_start=F_MIN,
                              f_ref=f_taper, f_lo=F_MIN, f_hi=f_taper)
    dPsi_band = np.interp(fb, fg, dPsi22)
    win = _inspiral_window(fb, f_taper)        # same window the graft applied
    resid = np.max(np.abs(dphi_fd - (-win * dPsi_band)))
    print(f"(2) max|FD phase diff - (-W*Delta Psi_22)| = {resid:.2e} rad "
          f"({'PASS' if resid < 1e-2 else 'CHECK'})")
    n_cyc = -dPsi_band[0] / (2 * np.pi)         # cycles removed over the band
    print(f"    accumulated dephasing = {-dPsi_band[0]:.2f} rad "
          f"= {n_cyc:.3f} GW cycles removed ({F_MIN:.0f}->{f_taper:.0f} Hz)")

    # (3) t(f) = (1/2pi) dPsi/df, Psi = -angle(h) ------------------------------
    Psi_b = -np.unwrap(np.angle(hp_b[band]))
    Psi_s = -np.unwrap(np.angle(hp_s[band]))
    t_b = np.gradient(Psi_b, fb) / (2 * np.pi)
    t_s = np.gradient(Psi_s, fb) / (2 * np.pi)
    dur_b, dur_s = t_b[0] - t_b[-1], t_s[0] - t_s[-1]
    print(f"(3) inspiral {F_MIN:.0f}->{f_taper:.0f} Hz: vac {dur_b*1e3:.1f} ms, "
          f"scalar {dur_s*1e3:.1f} ms "
          f"({'accelerated PASS' if dur_s < dur_b else 'CHECK'})")

    vac1 = evolve_inspiral(Msol, q, rho_cgs=0.0, alpha=ALPHA, f_start=F_MIN)
    env1 = evolve_inspiral(Msol, q, rho_cgs=RHO, alpha=ALPHA, f_start=F_MIN)

    # ---- plots ----
    fig, (axA, axB) = plt.subplots(1, 2, figsize=(12, 4.5))
    axA.plot(fb, -dPsi_band, "k-", lw=2.5, label=r"analytic $-\Delta\Psi_{22}$")
    axA.plot(fb, dphi_fd, "r--", lw=1.5, label="FD phase diff (grafted)")
    axA.set_xlabel("f [Hz]"); axA.set_ylabel("phase [rad]")
    axA.set_title("Stage-2 grafting consistency")
    axA.legend(); axA.grid(alpha=0.3)

    axB.plot(fb, (t_b - t_b[-1]) * 1e3, "k-", lw=2, label="XAS vacuum")
    axB.plot(fb, (t_s - t_s[-1]) * 1e3, "C3-", lw=2, label="XAS_Scalar")
    m1 = (vac1["f"] >= F_MIN) & (vac1["f"] <= f_taper)
    m2 = (env1["f"] >= F_MIN) & (env1["f"] <= f_taper)
    axB.plot(vac1["f"][m1], (vac1["t"][m1] - vac1["t"][m1][-1]) * 1e3, "k:",
             lw=2, label="Stage-1 vac")
    axB.plot(env1["f"][m2], (env1["t"][m2] - env1["t"][m2][-1]) * 1e3, "C0:",
             lw=2, label="Stage-1 scalar")
    axB.set_xlabel("f [Hz]"); axB.set_ylabel("t(f) - t(f_taper) [ms]")
    axB.set_title(r"$t(f)$: accelerated chirp")
    axB.legend(fontsize=8); axB.grid(alpha=0.3)

    fig.tight_layout()
    out = "validate_stage2.png"
    fig.savefig(out, dpi=130)
    print(f"[plot] wrote {out}")


if __name__ == "__main__":
    main()
