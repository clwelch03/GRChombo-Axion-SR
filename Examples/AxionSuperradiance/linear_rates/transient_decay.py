#!/usr/bin/env python
"""Show the initial-data transient decaying away, and the horizon-flux estimate
of omega_I converging toward the Leaver value as it does.

Why this plot exists. The 250 M diagnostic run (data_wIfix025) showed a flux
oscillation whose amplitude GREW through the run, which looked like a runaway
and was read as a secular contaminant that time-averaging could never remove.
The 2000 M run tells a different story: that growth is the rising edge of a
TRANSIENT which peaks near t ~ 300-500 M and then decays. The seed is not an
exact eigenmode of the discrete operator, so it radiates; that radiation sloshes
through the near zone and dies. Discard it and the flux estimate falls toward
the superradiant target by ~2 orders of magnitude.

The last panel shows omega_I estimated from all data after a discard time t_min,
plotted against t_min.

WHAT THIS DOES AND DOES NOT SHOW (measured on data_wReiglong, 2000 M):
  * Discarding the transient buys ~2 orders of magnitude: from ~70x off at
    t_min=50 to consistent-with-Leaver-within-errors past t_min~400.
  * It then STALLS at a residual floor of ~1e-7, roughly 7x the target. The
    per-window contamination factor is NOT monotone -- it bottoms out near
    t~900 and wanders back up to ~10x. Do not read a trend into hand-picked
    windows.
  * The floor is SYSTEMATIC, not statistical, so longer runs do not fix it:
      - raw flux scatter is 74x the signal (1.56e-6 vs 2.1e-8);
      - it is broadband, not a coherent tone -- harmonic regression at
        2 omega_R removes only 5% of the variance;
      - worst, the fitted DC level FLIPS SIGN (+9.3e-8 -> -9.5e-8) depending on
        whether a slow polynomial trend is included. A constant superradiant
        flux and a slowly-varying residual transient are degenerate.
    Treating it as statistical, closing the remaining 6x would need ~80,000 M
    and a 10% measurement ~6e6 M.

CONCLUSION: omega_I ~ 1e-8 is not reachable by horizon flux this way. The floor
is ~1e-7, so this method is usable only where |omega_I| >~ 1e-6, i.e. alpha
>~ 0.4 at a=0.9 (where the modes decay rather than grow, but the horizon
physics and the machinery are identical).

Usage
-----
    P=/global/scratch/.../envs/gwenv/bin/python
    $P transient_decay.py ../data_wReiglong --alpha 0.3 --a 0.9 \
        --radii 2.5 60.0 --out transient_decay.png
"""
import argparse
import os
import sys

import numpy as np


def leaver_ref(alpha, a, l=1, m=1, n=2):
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import leaver
    om = leaver.solve(alpha, a, l=l, m=m, n=n)
    return float(om.real), float(om.imag)


def bandpass_envelope(t, y, w0, width):
    """|analytic signal| of y band-passed about w0 -- the oscillation envelope."""
    dt = np.median(np.diff(t))
    n = len(y)
    w = 2 * np.pi * np.fft.fftfreq(n, d=dt)
    Y = np.fft.fft(y - y.mean())
    d = np.abs(w - w0)
    mask = np.zeros(n)
    mask[d <= width] = 1.0
    edge = (d > width) & (d <= 2 * width)
    mask[edge] = 0.5 * (1 + np.cos(np.pi * (d[edge] - width) / width))
    mask[w <= 0] = 0.0
    return np.abs(np.fft.ifft(Y * mask))


def omega_I_from(t, F, E, tmin, period):
    """Estimate omega_I = <F>/(2<E>) using all data after tmin, with an error
    bar from the number of independent flux periods in that span."""
    k = t >= tmin
    if k.sum() < 20:
        return np.nan, np.nan
    neff = max(1.0, (t[k][-1] - t[k][0]) / period)
    m = F[k].mean() / (2 * E[k].mean())
    err = F[k].std() / np.sqrt(neff) / (2 * E[k].mean())
    return m, err


def main():
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("datadir")
    ap.add_argument("--radii", type=float, nargs="+", required=True)
    ap.add_argument("--alpha", type=float, required=True)
    ap.add_argument("--a", type=float, default=0.9)
    ap.add_argument("--icol", type=int, default=0,
                    help="index of the inner extraction sphere (default 0)")
    ap.add_argument("--short-run-end", type=float, default=250.0,
                    help="mark how far the short diagnostic run reached")
    ap.add_argument("--out", default="transient_decay.png")
    args = ap.parse_args()

    F = np.loadtxt(os.path.join(args.datadir, "flux.dat"), comments="#")
    E = np.loadtxt(os.path.join(args.datadir, "cloud_energy.dat"),
                   comments="#")[:, 1]
    t, Fin = F[:, 0], F[:, 1 + args.icol]
    wR, wI = leaver_ref(args.alpha, args.a)
    period = np.pi / wR                      # flux oscillates at 2 omega_R
    r_in = args.radii[args.icol]

    print(f"# {args.datadir}: t = {t[0]:.0f}..{t[-1]:.0f} M, inner sphere r = {r_in}")
    print(f"# Leaver omega_I = {wI:+.4e}")

    # --- convergence vs discard time ---
    tmins = np.arange(50, t[-1] - 400, 25.0)
    est = np.array([omega_I_from(t, Fin, E, tm, period) for tm in tmins])
    mu, err = est[:, 0], est[:, 1]

    print(f"\n# omega_I estimate vs discard time")
    print(f"  {'t_min':>7} {'omega_I':>12} {'+/-':>10} {'ratio to Leaver':>16}")
    for tm in (50, 200, 400, 600, 1000, 1400):
        i = np.argmin(np.abs(tmins - tm))
        print(f"  {tmins[i]:7.0f} {mu[i]:12.3e} {err[i]:10.2e} "
              f"{mu[i]/wI:16.1f}")

    # --- disjoint windows ---
    edges = np.arange(0, t[-1] + 1, 200.0)
    wc, wv = [], []
    for a0, b0 in zip(edges[:-1], edges[1:]):
        k = (t >= a0) & (t < b0)
        if k.sum() > 20:
            wc.append(0.5 * (a0 + b0))
            wv.append(Fin[k].mean() / (2 * E[k].mean()))
    wc, wv = np.array(wc), np.array(wv)

    env = bandpass_envelope(t, Fin, 2 * wR, 0.08)

    # ------------------------------------------------------------------ plot
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(4, 1, figsize=(10, 13))
    SHORT = args.short_run_end

    def mark_short(a, label=False):
        a.axvspan(0, SHORT, color="orange", alpha=0.15,
                  label="extent of the 250 M run" if label else None)

    # (a) raw inner flux
    ax[0].plot(t, Fin, "k-", lw=0.5)
    ax[0].axhline(2 * wI * E.mean(), color="r", ls="--", lw=1.5,
                  label=f"target $2\\omega_I E$")
    ax[0].axhline(0, color="0.5", lw=0.5)
    ax[0].set_yscale("symlog", linthresh=1e-7)
    mark_short(ax[0], True)
    ax[0].set_ylabel(f"$F(r={r_in})$")
    ax[0].set_title("(a) raw horizon flux — the huge early excursion is transient")
    ax[0].legend(fontsize=8)

    # (b) envelope of the 2 omega_R oscillation
    ax[1].semilogy(t, env, "C0-", lw=1.0)
    mark_short(ax[1])
    ipk = np.argmax(env[(t > 100)]) + np.argmax(t > 100)
    ax[1].axvline(t[ipk], color="C3", ls=":", lw=1.5,
                  label=f"peak at t≈{t[ipk]:.0f} M")
    ax[1].set_ylabel("envelope of $2\\omega_R$ oscillation")
    ax[1].set_title("(b) the transient RISES, peaks, then DECAYS "
                    "— the 250 M run saw only the rise")
    ax[1].legend(fontsize=8)

    # (c) disjoint-window estimate relative to Leaver
    ratio = np.abs(wv / wI)
    ax[2].semilogy(wc, ratio, "o-", color="C0", ms=4)
    ax[2].axhline(1.0, color="r", ls="--", lw=1.5, label="= Leaver value")
    mark_short(ax[2])
    ax[2].set_ylabel("$|\\omega_I^{meas}| / |\\omega_I^{Leaver}|$")
    ax[2].set_title("(c) contamination factor per 200 M window: "
                    f"{ratio[0]:.0f}× → {ratio[-1]:.0f}×")
    ax[2].legend(fontsize=8)

    # (d) the decisive panel: estimate vs discard time
    ax[3].plot(tmins, mu, "C0-", lw=1.5, label="$\\omega_I$ from data after $t_{min}$")
    ax[3].fill_between(tmins, mu - err, mu + err, color="C0", alpha=0.25,
                       label="$\\pm1\\sigma$")
    ax[3].axhline(wI, color="r", ls="--", lw=1.5,
                  label=f"Leaver {wI:+.2e}")
    ax[3].axhline(0, color="0.5", lw=0.5)
    ax[3].set_yscale("symlog", linthresh=1e-8)
    mark_short(ax[3])
    ax[3].set_ylabel("$\\omega_I$ estimate")
    ax[3].set_title("(d) discarding the transient bounds $|\\omega_I|\\lesssim10^{-7}$ "
                    "— consistent with Leaver, but NOT a measurement")
    ax[3].legend(fontsize=8)

    for a in ax:
        a.set_xlabel("t  (M)")
        a.set_xlim(0, t[-1])
    fig.tight_layout()
    fig.savefig(args.out, dpi=110)
    print(f"\nwrote {args.out}")


if __name__ == "__main__":
    main()
