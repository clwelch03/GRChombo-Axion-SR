#!/usr/bin/env python
"""4th vs 6th order stencils at alpha=0.50: which numerical error is which?

The pair data_disp_o4 / data_disp_o6 is identical in every parameter EXCEPT
max_spatial_derivative_order (both carry num_ghosts=4, so the extra ghost layer
is not a variable). data_disp_o4 reproduces the earlier data_wI050 to 3 digits,
so it is a valid control.

RESULT 1 -- the pathology that ENDS the clean window is truncation error.
    |F(r_in)| falls below half its plateau at t = 429 M at 4th order and
    t = 676 M at 6th: a 1.6x delay from the stencil alone. So the t ~ 650 M
    cloud decoherence seen in every earlier L=128 run is a discretisation
    effect, not the outer boundary, and it converges away.

RESULT 2 -- the BIAS in Gamma is a DIFFERENT error, and stencil order does
    nothing for it. Measured on the SAME window [0, 400] M:

        4th order   Gamma_NR/Gamma_Leaver = 1.42 +- 0.16
        6th order                           1.46 +- 0.19

    identical within errors. The shed transient is identical too: cumulative
    energy through r=60 agrees to ~1-2% and the two shell-energy histories
    agree to 1.65% over the whole window.

    That is a useful negative. Whatever biases Gamma high by ~40% is not bulk
    dispersion. Two candidates remain, and they are distinguishable:

    (i)  NEAR-HORIZON RESOLUTION. The absorption that Gamma measures happens
         between the horizon (r_+ = 1.436 in BL at a=0.9) and the extraction
         sphere at r=2 -- a shell only a few cells wide at the current
         refinement. Test: add a level (ml=6) and re-measure.
    (ii) THE SEED IS A CONTINUUM EIGENFUNCTION. use_eigenmode_seed loads the
         Leaver R(r), which is not an exact eigenvector of ANY of our discrete
         operators -- so it mismatches identically at 4th and 6th order, which
         is exactly what the identical shedding shows. Test: solve for the
         eigenmode of the finite-difference operator instead (handoff lever b).

    If (i) is the cause, ml=6 moves Gamma. If Gamma stays at ~1.4x, it is (ii).

Usage
-----
    P=/global/scratch/.../envs/gwenv/bin/python
    $P dispersion_test.py --out dispersion_test.png
"""
import argparse

import numpy as np

WR, GLV = 0.478203, -5.20495112e-04   # alpha=0.50, a=0.9, Leaver
PER = np.pi / WR
FG, MUTE, GRID = "#1f2430", "#6b7280", "#d7dae0"
C4, C6 = "#c1663a", "#3b7ea1"


def load(d):
    f = np.loadtxt(f"../{d}/flux.dat")
    E = np.loadtxt(f"../{d}/cloud_energy.dat")
    n = min(len(f), len(E))
    return f[:n, 0], f[:n, 1], f[:n, 5], E[:n, 1]


def envelope(y, w=30):
    return np.array([np.abs(y[max(0, i - w):i + w]).max() for i in range(len(y))])


def onset(t, env, frac=0.5):
    ref = np.median(env[(t > 100) & (t < 350)])
    i = np.where((t > 350) & (env < frac * ref))[0]
    return (t[i[0]] if len(i) else np.nan), ref


def gamma(t, F, Ev, tmax):
    """Per-period means of F(r_in)/(2E), with a Sokal-windowed autocorrelation
    correction -- the per-period values are strongly correlated, so the naive
    sem understates the error several-fold."""
    edges = np.arange(t[0], tmax, PER)
    g = np.array([F[(t >= a) & (t < a + PER)].mean()
                  / (2 * Ev[(t >= a) & (t < a + PER)].mean()) for a in edges[:-1]])
    N = len(g)
    x = g - g.mean()
    ac = np.correlate(x, x, "full")[N - 1:] / (x @ x)
    tau = 1.0
    for W in range(1, N // 3):
        tau = 1 + 2 * ac[1:W + 1].sum()
        if W >= 5 * tau:
            break
    tau = max(tau, 1.0)
    return g.mean(), g.std(ddof=1) / np.sqrt(N / tau), N, tau


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="dispersion_test.png")
    args = ap.parse_args()
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    d4 = load("data_disp_o4")
    d6 = load("data_disp_o6")
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.4))

    for (t, F, _, _), c, lbl in [(d4, C4, "4th order"), (d6, C6, "6th order")]:
        env = envelope(F)
        t0, ref = onset(t, env)
        axes[0].semilogy(t, env / ref, color=c, lw=1.2, label=f"{lbl}")
        axes[0].axvline(t0, color=c, lw=1.0, ls=":")
        axes[0].annotate(f"{t0:.0f} M", (t0, 2.2), color=c, fontsize=8,
                         ha="center")
    axes[0].axhline(0.5, color=MUTE, lw=0.9, ls="--")
    axes[0].text(30, 0.53, "half plateau", fontsize=8, color=MUTE)
    axes[0].set_xlabel("$t\\,[M]$")
    axes[0].set_ylabel(r"$|F(r_{\rm in})|$ envelope (normalised)")
    axes[0].set_ylim(2e-2, 4)
    axes[0].set_title("the clean window ends later at 6th order\n"
                      "$\\Rightarrow$ truncation error, and it converges",
                      color=FG, fontsize=10)
    axes[0].legend(frameon=False, fontsize=8, loc="lower left")

    pts = [("4th\n[0,400]", d4, 400, C4), ("6th\n[0,400]", d6, 400, C6),
           ("6th\n[0,650]", d6, 650, C6)]
    for i, (lbl, (t, F, _, Ev), tmax, c) in enumerate(pts):
        g, e, N, tau = gamma(t, F, Ev, tmax)
        axes[1].errorbar([i], [g / GLV], yerr=[e / abs(GLV)], color=c,
                         marker="o", ms=7, lw=0, elinewidth=1.6, capsize=4)
        axes[1].annotate(f"{g/GLV:.2f}", (i, g / GLV), textcoords="offset points",
                         xytext=(11, -3), fontsize=8, color=c)
    axes[1].axhline(1.0, color=MUTE, lw=1.4, ls="--")
    axes[1].text(2.35, 1.02, "Leaver", fontsize=8, color=MUTE)
    axes[1].set_xticks(range(len(pts)))
    axes[1].set_xticklabels([p[0] for p in pts], fontsize=8)
    axes[1].set_xlim(-0.5, 2.8)
    axes[1].set_ylabel(r"$\Gamma_{\rm NR}/\Gamma_{\rm Leaver}$")
    axes[1].set_title("but the bias in $\\Gamma$ is unchanged\n"
                      "$\\Rightarrow$ a different error entirely",
                      color=FG, fontsize=10)

    for ax in axes:
        ax.grid(True, color=GRID, lw=0.6, alpha=0.7)
        ax.set_axisbelow(True)
        for s in ax.spines.values():
            s.set_color(GRID)
        ax.tick_params(colors=MUTE)
        ax.xaxis.label.set_color(FG)
        ax.yaxis.label.set_color(FG)
    fig.suptitle(r"4th vs 6th order stencils, $\alpha=0.50$, $a=0.9$ "
                 "(identical in every other parameter)", color=FG, fontsize=11)
    fig.tight_layout()
    fig.savefig(args.out, dpi=150, bbox_inches="tight", facecolor="white")
    print(f"wrote {args.out}")


if __name__ == "__main__":
    main()
