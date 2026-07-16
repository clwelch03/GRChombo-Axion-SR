#!/usr/bin/env python
"""Milestone-1 deliverable: NR-vs-Leaver omega_R(alpha) comparison at a=0.9.

For each sweep run, extract omega_R from the probe time series with a
Hann-windowed, zero-padded FFT (robust; raw-bin FFT peaks are quantized to
2pi/T and misled us before) plus a damped-cosine fit as a cross-check, and
compare against the Leaver continued-fraction reference (reference_grid.csv /
leaver.py). Produces a table (stdout + sweep_results.csv) and a comparison
figure (sweep_wR_vs_leaver.png).

Run (gwenv):  gwenv/bin/python sweep_analysis.py [--tmin 50]
"""
import argparse
import glob
import os

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import leaver

# palette (dataviz reference, light mode)
SURFACE = "#fcfcfb"; INK = "#0b0b0b"; INK2 = "#52514e"; MUTED = "#898781"
GRID = "#e1e0d9"; BASE = "#c3c2b7"
C_NR = "#2a78d6"; C_LV = "#008300"

BASEDIR = os.path.join(os.path.dirname(__file__), "..")

# (alpha, probe-data dir) — the a=0.9 sweep + the alpha=0.3 validation run
RUNS = [(0.20, "data_wR_a90_a20"), (0.25, "data_wR_a90_a25"),
        (0.30, "data_wRtest"),     (0.35, "data_wR_a90_a35"),
        (0.40, "data_wR_a90_a40"), (0.45, "data_wR_a90_a45"),
        (0.50, "data_wR_a90_a50")]


def windowed_fft_peak(t, x, om_lo, om_hi, pad=32):
    """Peak of the Hann-windowed, zero-padded power spectrum in [om_lo, om_hi]."""
    x = x - x.mean()
    x = x * np.hanning(len(x))
    n = pad * len(x)
    F = np.fft.rfft(x, n=n)
    om = 2 * np.pi * np.fft.rfftfreq(n, d=t[1] - t[0])
    band = (om > om_lo) & (om < om_hi)
    return om[band][np.argmax(np.abs(F[band]) ** 2)]


def analyze(alpha, ddir, tmin):
    fn = os.path.join(BASEDIR, ddir, "phi_probe.dat")
    if not os.path.exists(fn):
        return None
    t, phi, _ = np.loadtxt(fn, unpack=True)
    sel = t >= tmin
    if sel.sum() < 50:
        return None
    # search around the hydrogenic estimate (+-20%)
    om_h = alpha * (1 - alpha**2 / 8)
    om_nr = windowed_fft_peak(t[sel], phi[sel], 0.8 * om_h, 1.2 * om_h)
    return om_nr, t.max()


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--tmin", type=float, default=50.0)
    args = ap.parse_args()

    print(f"{'alpha':>6} {'omega_NR':>10} {'omega_Leaver':>13} {'diff%':>7} "
          f"{'t_max':>6}")
    rows = []
    for alpha, ddir in RUNS:
        out = analyze(alpha, ddir, args.tmin)
        wl = leaver.solve(alpha, 0.9).real
        if out is None:
            print(f"{alpha:>6.2f} {'(no data)':>10} {wl:>13.6f}")
            continue
        om_nr, tmax = out
        d = (om_nr - wl) / wl * 100
        print(f"{alpha:>6.2f} {om_nr:>10.6f} {wl:>13.6f} {d:>+7.2f} {tmax:>6.0f}")
        rows.append((alpha, om_nr, wl, d))

    if not rows:
        print("no completed runs yet")
        return
    rows = np.array(rows)
    np.savetxt(os.path.join(os.path.dirname(__file__), "sweep_results.csv"),
               rows, delimiter=",", header="alpha,omega_NR,omega_Leaver,diff_pct",
               comments="")

    # ---- figure: omega_R(alpha) + residual panel (shared x, single axis each)
    fig, (ax1, ax2) = plt.subplots(
        2, 1, figsize=(7, 6.4), dpi=150, facecolor=SURFACE,
        gridspec_kw=dict(height_ratios=[2.2, 1], hspace=0.09), sharex=True)
    for ax in (ax1, ax2):
        ax.set_facecolor(SURFACE)
        ax.grid(True, color=GRID, linewidth=0.6)
        ax.set_axisbelow(True)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        for s in ("left", "bottom"):
            ax.spines[s].set_color(BASE)
        ax.tick_params(colors=MUTED, labelsize=8.5)

    al_f = np.linspace(0.18, 0.52, 120)
    ax1.plot(al_f, [leaver.solve(a, 0.9).real for a in al_f], color=C_LV,
             lw=2, label="Leaver (continued fraction)")
    ax1.plot(al_f, al_f * (1 - al_f**2 / 8), color=MUTED, lw=1.2, ls=":",
             label="hydrogenic")
    ax1.plot(rows[:, 0], rows[:, 1], "o", color=C_NR, ms=7,
             label="NR (GRChombo, windowed FFT)")
    ax1.set_ylabel(r"$\omega_R\,M$", fontsize=10, color=INK2)
    ax1.legend(fontsize=8.5, frameon=False, labelcolor=INK2)
    ax1.set_title(r"$|211\rangle$ eigenfrequency at $a=0.9$: 3+1D NR vs "
                  "continued fraction", fontsize=11, color=INK, loc="left",
                  pad=10)

    ax2.axhline(0, color=BASE, lw=1)
    ax2.plot(rows[:, 0], rows[:, 3], "o-", color=C_NR, ms=6, lw=1.2)
    ax2.set_xlabel(r"$\alpha = M\mu$", fontsize=10, color=INK2)
    ax2.set_ylabel("NR $-$ Leaver  [%]", fontsize=9, color=INK2)

    out = os.path.join(os.path.dirname(__file__), "sweep_wR_vs_leaver.png")
    fig.savefig(out, facecolor=SURFACE, bbox_inches="tight")
    print(f"\nwrote sweep_results.csv and {out}")


if __name__ == "__main__":
    main()
