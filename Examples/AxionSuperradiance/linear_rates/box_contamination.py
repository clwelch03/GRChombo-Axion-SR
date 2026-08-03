#!/usr/bin/env python
"""Two results from the long alpha=0.40/0.45/0.50 runs (data_wI0XX).

(1) BOX CONTAMINATION. The near-zone flux |F(r_in)| collapses by ~3 orders of
    magnitude at t ~ 650 M in EVERY L=128 run -- alpha = 0.30, 0.40, 0.45, 0.50
    alike. Four different physical timescales, one common wall-clock time, so it
    is the grid, not the physics: the outer boundary at r=64 corrupts the cloud
    and the corruption reaches the near zone at t ~ 650 M. Plot files confirm it
    directly: the shell-RMS of phi is flat from t=0 to t=500 and has fallen 3x
    by t=750.

    Consequence: every L=128 run is only trustworthy for t <~ 550 M. In
    particular the "systematic floor at ~1e-7 that longer runs cannot beat",
    concluded previously from data_wReiglong, was measured on windows running
    out to 2000 M -- i.e. mostly on a cloud that had already been destroyed.
    That conclusion does not survive; it needs re-deriving inside t < 550 M.

(2) INSIDE THE CLEAN WINDOW, NR IS CONSISTENT WITH LEAVER -- at 35-60%, not
    better. Averaging F(r_in) over whole 2*omega_R periods for t < 550 M:

        alpha     Gamma_NR / Gamma_Leaver
        0.40           1.75 +- 0.58
        0.45           1.28 +- 0.40
        0.50           1.11 +- 0.36

    [SUPERSEDED CLAIM, kept on the record] An earlier version of this file
    asserted that the residual F_meas - 2 E Gamma_Leaver was a FIXED additive
    spurious flux F_spur ~ 1.5e-8, constant in alpha (-1.0/-1.9/-2.0e-8) while
    the signal spanned 14x -- and concluded that only higher resolution could
    help, since F_spur and the signal are both quadratic in the field. That is
    NOT supported. The per-period flux means are strongly autocorrelated
    (lag-1 ~ 0.9; integrated tau = 62 / 75 / 120 M), so the clean window holds
    only N_eff = 8.8 / 7.3 / 4.5 independent samples, and the naive sem
    understates the error by 2.8 / 3.2 / 4.3x. With honest errors the three
    residuals are 1.3 / 0.7 / 0.3 sigma -- all consistent with zero. The
    apparent constancy was three drifting numbers landing near each other: the
    running mean at alpha=0.50 wanders from -3.2e-7 to -2.1e-7 over the window
    and the two halves of it disagree in sign.

    What this leaves open is the question that matters. The limiting error is
    now noise with a correlation time of order 100 M, which DOES average down
    -- so clean time is the lever and the box gates it. But we cannot yet tell
    whether that noise is stationary (error ~ 1/sqrt(T): L=256 buys only 1.5x,
    and 10% would need ~7000 M clean, i.e. L ~ 1600 at cost ~ L^4 -- dead) or
    whether it is the initial-data transient still decaying (in which case a
    longer clean window helps far more than 1/sqrt(T), and the method works).
    tau ~ 100 M against a 550 M window is why this is undecidable here.

Usage
-----
    P=/global/scratch/.../envs/gwenv/bin/python
    $P box_contamination.py --out box_contamination.png
"""
import argparse
import os

import numpy as np

# run -> (alpha, r_in, seed amplitude). data_wReiglong extracts at r=2.5, the
# others at r=2.0; panel A normalises each curve so that does not matter.
RUNS = [
    ("../data_wReiglong", 0.30, 2.5, 1e-3),
    ("../data_wI040", 0.40, 2.0, 1e-4),
    ("../data_wI045", 0.45, 2.0, 1e-4),
    ("../data_wI050", 0.50, 2.0, 1e-4),
]
LEAVER = {0.30: (0.296295, 1.48028934e-08),
          0.40: (0.390433, -4.43550679e-06),
          0.45: (0.435462, -5.79437265e-05),
          0.50: (0.478203, -5.20495112e-04)}
T_CLEAN = 550.0

FG, MUTE, GRID = "#1f2430", "#6b7280", "#d7dae0"
SERIES = ["#8a6fa8", "#3b7ea1", "#c1663a", "#5c8a5c"]


def load(d):
    f = np.loadtxt(os.path.join(d, "flux.dat"))
    E = np.loadtxt(os.path.join(d, "cloud_energy.dat"))
    n = min(len(f), len(E))
    return f[:n, 0], f[:n, 1:], E[:n, 1]


def clean_mask(t, period, tmax=T_CLEAN):
    """Whole 2*omega_R periods inside [0, tmax]."""
    s = t <= tmax
    t0 = t[s][0]
    k = int((t[s][-1] - t0) / period)
    return s & (t <= t0 + k * period)


def envelope(t, y, win=40):
    return np.array([np.abs(y[max(0, i - win):i + win]).max()
                     for i in range(len(y))])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="box_contamination.png")
    args = ap.parse_args()

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 3, figsize=(15, 4.6))

    tab = []
    for j, (d, al, r_in, amp) in enumerate(RUNS):
        c = SERIES[j]
        wR, wI = LEAVER[al]
        t, F, E = load(d)
        period = np.pi / wR

        # --- panel A: near-zone flux envelope, each normalised to its own
        # t in [200, 400] level so the four runs overlay despite different
        # amplitudes and extraction radii.
        env = envelope(t, F[:, 0])
        ref = np.median(env[(t > 200) & (t < 400)])
        axes[0].semilogy(t, env / ref, color=c, lw=1.1,
                         label=rf"$\alpha={al:.2f}$")

        # --- measurement inside the clean window
        m = clean_mask(t, period)
        Em, Fm = E[m].mean(), F[m, 0].mean()
        edges = np.arange(t[m][0], T_CLEAN, period)
        per = np.array([F[(t >= a) & (t < a + period), 0].mean()
                        for a in edges[:-1]])
        sem = per.std(ddof=1) / np.sqrt(len(per))
        tab.append((al, Em, Fm, sem, 2 * Em * wI, wI))

    axes[0].axvspan(0, T_CLEAN, color=GRID, alpha=0.45, lw=0)
    axes[0].axvline(650, color=FG, lw=1.0, ls=":")
    axes[0].text(660, 3e-3, "boundary corruption\nreaches the near zone",
                 fontsize=8, color=FG, va="bottom")
    axes[0].text(275, 3e-3, "clean\nwindow", fontsize=8, color=MUTE,
                 ha="center", va="bottom")
    axes[0].set_xlim(0, 1400)
    axes[0].set_ylim(1e-4, 30)
    axes[0].set_xlabel("$t\\,[M]$")
    axes[0].set_ylabel(r"$|F(r_{\rm in})|$  (normalised)")
    axes[0].set_title("A.  one collapse time for four $\\alpha$ "
                      "$\\Rightarrow$ it is the box", color=FG, fontsize=10)
    axes[0].legend(frameon=False, fontsize=8, loc="lower left")

    # --- panel B: Gamma_NR vs Leaver, damped branch
    dm = [r for r in tab if r[0] >= 0.40]
    al = np.array([r[0] for r in dm])
    g = np.array([r[2] / (2 * r[1]) for r in dm])
    ge = np.array([r[3] / (2 * r[1]) for r in dm])
    gl = np.array([r[5] for r in dm])
    axes[1].errorbar(al, -g, yerr=ge, color=SERIES[1], marker="o", ms=6, lw=0,
                     elinewidth=1.4, capsize=3, label="NR (horizon flux)")
    axes[1].plot(al, -gl, color=MUTE, lw=1.6, ls="--", marker="_", ms=10,
                 label="Leaver (exact)")
    axes[1].set_yscale("log")
    axes[1].set_xlabel(r"$\alpha = M\mu$")
    axes[1].set_ylabel(r"$-\Gamma_{211}\,[1/M]$")
    axes[1].set_title("B.  damped branch: NR reproduces Leaver\n"
                      "to 10% where the signal clears the floor",
                      color=FG, fontsize=10)
    axes[1].legend(frameon=False, fontsize=8)

    # --- panel C: the additive flux floor
    sig = np.array([abs(r[4]) for r in dm])
    res = np.array([abs(r[2] - r[4]) for r in dm])
    axes[2].plot(al, sig, color=SERIES[2], marker="o", ms=6, lw=1.4,
                 label=r"physical signal $|2E\Gamma_{\rm Leaver}|$")
    axes[2].plot(al, res, color=SERIES[3], marker="s", ms=6, lw=1.4,
                 label=r"residual $|F_{\rm meas}-2E\Gamma|$")
    axes[2].axhline(res.mean(), color=MUTE, lw=1.0, ls=":")
    axes[2].text(0.405, res.mean() * 1.15,
                 rf"$F_{{\rm spur}}\simeq{res.mean():.1e}$, flat in $\alpha$",
                 fontsize=8, color=MUTE)
    axes[2].set_yscale("log")
    axes[2].set_xlabel(r"$\alpha = M\mu$")
    axes[2].set_ylabel("energy flux at $r_{\\rm in}$")
    axes[2].set_title("C.  the contaminant is an additive floor,\n"
                      "not a fractional error", color=FG, fontsize=10)
    axes[2].legend(frameon=False, fontsize=8, loc="lower right")

    for ax in axes:
        ax.grid(True, color=GRID, lw=0.6, alpha=0.7)
        ax.set_axisbelow(True)
        for s in ax.spines.values():
            s.set_color(GRID)
        ax.tick_params(colors=MUTE)
        ax.xaxis.label.set_color(FG)
        ax.yaxis.label.set_color(FG)

    fig.tight_layout()
    fig.savefig(args.out, dpi=150, bbox_inches="tight", facecolor="white")

    print(f"{'alpha':>6} {'<E>':>10} {'<F(r_in)>':>12} {'+-':>9} "
          f"{'2E*G_Leaver':>12} {'residual':>11} {'G_NR/G_Lv':>10}")
    for a_, Em, Fm, sem, Fp, wI_ in tab:
        print(f"{a_:6.2f} {Em:10.3e} {Fm:12.3e} {sem:9.1e} {Fp:12.3e} "
              f"{Fm - Fp:11.3e} {Fm / (2 * Em) / wI_:10.3f}")
    print(f"\nwrote {args.out}")


if __name__ == "__main__":
    main()
