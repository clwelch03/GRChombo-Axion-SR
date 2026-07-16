"""Demo + sanity checks for the scalar-environment inspiral model.

Reproduces the qualitative result of Fig. 1 (bottom panel) of arXiv:2510.17967:
a scalar environment accelerates the frequency chirp relative to vacuum.

Run with the grviz env python:
  /global/scratch/projects/pc_heptheory/clwelch/software/envs/grviz/bin/python \
      waveform/demo_chirp.py
"""

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from scalar_inspiral import evolve_inspiral, ionization_I, MSUN_S


def check_beta_scaling():
    """Paper: beta ~ 0.04 (alpha/0.06)^2 [(100Hz/f)(20Msun/M)]^(2/3).
    We use beta = (alpha/v)^2 with v = (pi M f)^(1/3); check the reference point."""
    alpha, f, M_solar = 0.06, 100.0, 20.0
    M = M_solar * MSUN_S
    v = (np.pi * M * f) ** (1.0 / 3.0)
    beta = (alpha / v) ** 2
    print(f"[check] beta(alpha=0.06, f=100Hz, M=20Msun) = {beta:.4f}  "
          f"(paper quotes ~0.04)")


def main():
    check_beta_scaling()

    # Equal-mass M=60 Msun binary, alpha=0.43, as in the NR run of Fig. 1.
    # Integrate the leading-order inspiral up toward coalescence (f_end ~ 270 Hz)
    # so the near-vertical chirp is visible, matching the axes of paper Fig. 1.
    # NB: past ISCO (~69 Hz) the leading-order PN ODE and the ionization model
    # are no longer physical -- the paper uses full IMRPhenomXP through merger.
    M_solar, q, alpha, f_start, f_end = 60.0, 1.0, 0.43, 26.0, 270.0

    vac = evolve_inspiral(M_solar, q, rho_cgs=0.0, alpha=alpha,
                          f_start=f_start, f_end=f_end)

    densities = [3e5, 8.6e5, 3e6]  # g/cm^3; 8.6e5 ~ asymptotic value in Fig. 1
    runs = [evolve_inspiral(M_solar, q, rho_cgs=rho, alpha=alpha,
                            f_start=f_start, f_end=f_end) for rho in densities]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 4.5))

    ax1.plot(vac["t"], vac["f"], "k-", lw=2, label="vacuum")
    for rho, r in zip(densities, runs):
        ax1.plot(r["t"], r["f"], lw=1.8,
                 label=rf"$\rho_\phi={rho:.1e}$ g/cm$^3$")
    ax1.set_xlabel("t [s]")
    ax1.set_ylabel("f(t) [Hz]")
    ax1.set_ylim(25, 270)
    ax1.set_title(rf"$M={M_solar:.0f}\,M_\odot$, $q={q}$, $\alpha={alpha}$")
    ax1.legend(fontsize=8)
    ax1.grid(alpha=0.3)

    # Dephasing of the dominant-mode GW phase vs frequency, aligned at f_start.
    for rho, r in zip(densities, runs):
        f_grid = np.linspace(f_start, 0.95 * min(vac["f"][-1], r["f"][-1]), 500)
        phi_vac = np.interp(f_grid, vac["f"], vac["phi_gw"])
        phi_env = np.interp(f_grid, r["f"], r["phi_gw"])
        dphi = (phi_env - phi_vac) - (phi_env[0] - phi_vac[0])
        ax2.plot(f_grid, dphi, lw=1.8, label=rf"$\rho_\phi={rho:.1e}$")
    ax2.set_xlabel("f [Hz]")
    ax2.set_ylabel(r"$\Delta\Phi_{22}$ [rad]")
    ax2.set_title("GW phase dephasing vs vacuum")
    ax2.legend(fontsize=8)
    ax2.grid(alpha=0.3)

    fig.tight_layout()
    out = "waveform/chirp_dephasing.png"
    fig.savefig(out, dpi=130)
    print(f"[plot] wrote {out}")

    # Print a few numbers for sanity.
    for rho, r in zip(densities, runs):
        ncyc_v = vac["phi_gw"][-1] / (2 * np.pi)
        ncyc_e = r["phi_gw"][-1] / (2 * np.pi)
        print(f"  rho={rho:.2e} g/cm^3: T_insp = {r['t'][-1]*1e3:.1f} ms "
              f"(vac {vac['t'][-1]*1e3:.1f} ms), "
              f"N_cycles = {ncyc_e:.1f} (vac {ncyc_v:.1f})")

    # Show I(v) magnitude across the band.
    v0 = (np.pi * (M_solar*MSUN_S) * f_start) ** (1.0/3.0)
    print(f"  I(v_start={v0:.3f}, alpha={alpha}, q={q}) = "
          f"{float(ionization_I(v0, alpha, q)):.4e}")


if __name__ == "__main__":
    main()
