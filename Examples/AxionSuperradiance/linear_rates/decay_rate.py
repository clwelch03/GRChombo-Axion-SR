#!/usr/bin/env python
"""Gamma_nlm from the horizon flux, on the DAMPED side of the superradiance band.

Why this script exists. The superradiant target at alpha=0.25-0.30, a=0.9 is
Gamma ~ 1e-8, and `transient_decay.py` established that the horizon-flux method
has a systematic floor near 1e-7 -- so the method is unusable there. It is
usable wherever |Gamma| >~ 1e-6. At a=0.9 the band edge is alpha ~ 0.30, so
alpha = 0.40 / 0.45 / 0.50 have |Gamma_Leaver| = 4.4e-6 / 5.8e-5 / 5.2e-4:
1.5, 20 and 180 sigma above the floor. Those modes DECAY rather than grow, but
the horizon physics and the entire measurement chain are identical, so
reproducing Leaver there validates the machinery quantitatively.

Two rates, which are not the same number
----------------------------------------
E_cloud is a SHELL integral over [r_in, r_out] = [2, 60], so it is drained from
both ends:

    dE/dt = F(r_in) - F(r_out)                        (exact on this shell)

  * F(r_in)  is horizon absorption -- this is what Gamma_nlm measures.
  * F(r_out) is radiation leaving through r=60. For the bound eigenmode this is
    exponentially small, but the initial data is not an exact eigenmode of the
    DISCRETE operator, so the junk it sheds streams out through r=60 and drains
    the shell fast and early.

Hence the naive 0.5 dlnE/dt is NOT Gamma: it is contaminated by transient
shedding and (once the mode is gone) it flattens onto whatever residual sits in
the shell. The clean estimator is horizon-only,

    Gamma = <F(r_in)> / (2 <E>),

time-averaged over a whole number of 2*omega_R periods (the flux oscillates at
2*omega_R with an amplitude far larger than its DC part -- see flux_analysis.py).
This script reports both, so the gap between them is visible rather than hidden.

Usage
-----
    P=/global/scratch/.../envs/gwenv/bin/python
    $P decay_rate.py ../data_wI050 --alpha 0.50 --a 0.9 --out gamma_wI050.png
    $P decay_rate.py ../data_wI040 ../data_wI045 ../data_wI050 \
        --alpha 0.40 0.45 0.50 --a 0.9 --out gamma_damped.png
"""
import argparse
import os
import sys

import numpy as np

RADII = [2.0, 2.5, 3.5, 5.0, 60.0]


def leaver_ref(alpha, a, l=1, m=1, n=2):
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import leaver

    om = leaver.solve(alpha, a, l=l, m=m, n=n)
    return float(om.real), float(om.imag)


def load(datadir):
    f = np.loadtxt(os.path.join(datadir, "flux.dat"), comments="#")
    E = np.loadtxt(os.path.join(datadir, "cloud_energy.dat"), comments="#")
    n = min(len(f), len(E))
    f, E = f[:n], E[:n]
    if not np.allclose(f[:, 0], E[:, 0]):
        raise SystemExit("flux.dat and cloud_energy.dat have different times")
    return f[:, 0], f[:, 1:], E[:, 1]


def whole_periods(t, period, tmin, tmax=np.inf):
    """Mask selecting [t0, t0 + k*period], the largest whole number of periods
    of the 2*omega_R flux oscillation that fits in [tmin, tmax]. Averaging over
    a partial period leaves a residue of the (large) oscillatory part in the
    mean, which is exactly the DC level we are trying to measure.

    tmax matters as much as tmin here: in an L=128 box the outer boundary
    corrupts the cloud from t ~ 600 M onward (see BOX CONTAMINATION below), so
    averages that run past it are averaging over a destroyed cloud."""
    sel = (t >= tmin) & (t <= tmax)
    if sel.sum() < 4:
        return sel
    t0, t1 = t[sel][0], t[sel][-1]
    k = int(np.floor((t1 - t0) / period))
    if k < 1:
        return sel
    return sel & (t <= t0 + k * period)


def gamma_horizon(t, F, E, period, tmin, tmax=np.inf, ir=0):
    """<F(r_in)> / (2<E>) over whole periods after tmin, with a jackknife error
    over the individual periods (the residual is systematic, so this is a floor
    on the uncertainty, not a full error budget)."""
    m = whole_periods(t, period, tmin, tmax)
    tt, ff, ee = t[m], F[m, ir], E[m]
    if len(tt) < 4:
        return np.nan, np.nan, 0
    npd = max(1, int(round((tt[-1] - tt[0]) / period)))
    edges = np.linspace(tt[0], tt[-1], npd + 1)
    per = []
    for a, b in zip(edges[:-1], edges[1:]):
        s = (tt >= a) & (tt <= b)
        if s.sum() > 2:
            per.append(np.mean(ff[s]) / (2.0 * np.mean(ee[s])))
    g = np.mean(ff) / (2.0 * np.mean(ee))
    err = np.std(per, ddof=1) / np.sqrt(len(per)) if len(per) > 1 else np.nan
    return g, err, len(per)


def gamma_shell(t, E, period, tmin, tmax=np.inf):
    """0.5 * dlnE/dt from a least-squares fit over whole periods after tmin --
    the CONTAMINATED rate, including the loss through r_out."""
    m = whole_periods(t, period, tmin, tmax)
    if m.sum() < 4:
        return np.nan
    p = np.polyfit(t[m], np.log(E[m]), 1)
    return 0.5 * p[0]


def balance(t, F, E):
    """Check dE/dt = F(r_in) - F(r_out) -- validates that flux and energy are
    the same quantity measured two ways. Returns (corr, variance share of the
    inner sphere). A high corr driven entirely by the OUTER sphere says nothing
    about F(r_in), which is the one Gamma depends on: read the share too."""
    dEdt = np.gradient(E, t)
    net = F[:, 0] - F[:, -1]
    corr = np.corrcoef(dEdt, net)[0, 1]
    share = np.var(F[:, 0]) / (np.var(F[:, 0]) + np.var(F[:, -1]))
    return corr, share


def analyse(datadir, alpha, a, tmin, args):
    t, F, E = load(datadir)
    wR, wI = leaver_ref(alpha, a)
    period = np.pi / wR  # flux oscillates at 2*omega_R
    corr, share = balance(t, F, E)

    print(f"\n=== {datadir}  alpha={alpha}  a={a}  t=[{t[0]:.1f}, {t[-1]:.1f}]")
    print(f"  Leaver: E_nlm={wR:.6f}  Gamma_nlm={wI:+.4e}  "
          f"(E e-fold {abs(0.5/wI):.0f} M, run is {t[-1]*2*abs(wI):.2f} e-folds)")
    print(f"  balance dE/dt = F_in - F_out: corr={corr:.4f}  "
          f"inner variance share={share:.3f}")

    rows = []
    for tm in args.tmin_scan:
        g, err, npd = gamma_horizon(t, F, E, period, tm, args.tmax)
        gs = gamma_shell(t, E, period, tm, args.tmax)
        rows.append((tm, g, err, npd, gs))
    print(f"  {'tmin':>7} {'n_per':>6} {'Gamma_horizon':>14} {'+-':>10} "
          f"{'/Leaver':>8} {'0.5dlnE/dt':>12} {'/Leaver':>8}")
    for tm, g, err, npd, gs in rows:
        print(f"  {tm:7.0f} {npd:6d} {g:+14.4e} {err:10.1e} "
              f"{g/wI:8.3f} {gs:+12.4e} {gs/wI:8.3f}")
    return dict(dir=datadir, alpha=alpha, t=t, F=F, E=E, wR=wR, wI=wI,
                period=period, rows=rows)


# ---------------------------------------------------------------- plotting
FG, MUTE, GRID = "#1f2430", "#6b7280", "#d7dae0"
SERIES = ["#3b7ea1", "#c1663a", "#5c8a5c"]


def make_plot(res, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    n = len(res)
    fig, axes = plt.subplots(2, n, figsize=(4.6 * n, 7.2), squeeze=False)
    for j, r in enumerate(res):
        c = SERIES[j % len(SERIES)]
        t, E, F, wI = r["t"], r["E"], r["F"], r["wI"]

        ax = axes[0][j]
        ax.semilogy(t, E / E[0], color=c, lw=1.2, label="shell energy $E/E_0$")
        ax.semilogy(t, np.exp(2 * wI * t), color=MUTE, lw=1.4, ls="--",
                    label=r"Leaver $e^{2\Gamma t}$")
        ax.set_title(rf"$\alpha={r['alpha']:.2f}$", color=FG)
        ax.set_xlabel("$t\\,[M]$", color=FG)
        ax.set_ylabel("$E/E_0$" if j == 0 else "")
        ax.legend(frameon=False, fontsize=8)

        ax = axes[1][j]
        tm = np.array([x[0] for x in r["rows"]])
        g = np.array([x[1] for x in r["rows"]])
        er = np.array([x[2] for x in r["rows"]])
        ax.errorbar(tm, g / wI, yerr=np.abs(er / wI), color=c, marker="o",
                    ms=4, lw=1.2, capsize=3)
        ax.axhline(1.0, color=MUTE, lw=1.4, ls="--")
        ax.axhline(0.0, color=GRID, lw=0.8)
        ax.set_xlabel("discard time $t_{\\min}\\,[M]$", color=FG)
        ax.set_ylabel(r"$\Gamma_{\rm NR}/\Gamma_{\rm Leaver}$" if j == 0 else "")
        ax.set_ylim(-0.5, 2.5)

    for row in axes:
        for ax in row:
            ax.grid(True, color=GRID, lw=0.6, alpha=0.7)
            ax.set_axisbelow(True)
            for s in ax.spines.values():
                s.set_color(GRID)
            ax.tick_params(colors=MUTE)
    fig.suptitle("Horizon-flux $\\Gamma_{n\\ell m}$ on the damped side "
                 "($a=0.9$, $|2,1,1\\rangle$)", color=FG)
    fig.tight_layout()
    fig.savefig(path, dpi=150, bbox_inches="tight", facecolor="white")
    print(f"\nwrote {path}")


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("datadirs", nargs="+")
    ap.add_argument("--alpha", type=float, nargs="+", required=True)
    ap.add_argument("--a", type=float, default=0.9)
    ap.add_argument("--tmin-scan", type=float, nargs="+",
                    default=[0, 50, 100, 150, 200, 250, 300, 350])
    ap.add_argument("--tmax", type=float, default=np.inf,
                    help="hard cutoff: discard everything after this time. In an "
                         "L=128 box the boundary wrecks the cloud from t ~ 600 M.")
    ap.add_argument("--out")
    args = ap.parse_args()
    if len(args.alpha) != len(args.datadirs):
        raise SystemExit("need one --alpha per data directory")
    res = [analyse(d, al, args.a, 0, args)
           for d, al in zip(args.datadirs, args.alpha)]
    if args.out:
        make_plot(res, args.out)


if __name__ == "__main__":
    main()
