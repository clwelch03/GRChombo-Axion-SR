#!/usr/bin/env python
"""Horizon-flux extraction of omega_I, with the diagnostics that decide whether
the number means anything.

The method. For an already-grown quasi-bound state the growth rate is the
instantaneous energy flux through a sphere just outside the horizon, divided by
twice the cloud energy:

    omega_I = F(r_in) / (2 E_cloud)

F(r) is the OUTWARD energy flux (so F(r_in) > 0 means energy leaving the black
hole and entering the cloud -- the superradiance test is the sign itself), and
E_cloud is the energy in the shell [r_in, r_out] over which the code zeroes
c_rhoE. Unlike amplitude growth this is instantaneous, so it does not need the
e-folding time (~1e8 M) to be simulated.

Why this script exists rather than a two-line ratio. The raw ratio is currently
contaminated at the ~1000x level, and the standard checks can give false
comfort. Three traps, each of which this script tests for explicitly:

  1. THE BALANCE CHECK CAN BE VACUOUS. On a frozen background d/dt is exactly
     Killing, so dE/dt = F(r_in) - F(r_out) must hold, and a high correlation
     looks like validation. But if the outer sphere is much noisier than the
     inner one it supplies nearly all the variance, and the correlation then
     only tests the OUTER flux -- while omega_I comes entirely from the inner
     one. Always read `balance_variance_share`.

  2. LOUD OSCILLATION vs QUIET MEAN. Both sides split into a large oscillatory
     part (at 2 omega_R) and a small DC part. omega_I lives ENTIRELY in the DC
     part. Agreement between the oscillatory parts at the few-percent level can
     still be orders of magnitude larger than the signal, so it proves little.

  3. SPECTRA CANNOT SEE BELOW 2 pi / T. A slow trend -- oscillatory or secular
     -- dumps its power into the lowest resolvable bin either way. Concluding
     "the contaminant is secular, so averaging cannot remove it" from a peak
     near 2 pi / T is not supported by the data. The script prints how many
     cycles of any claimed low-frequency feature the run actually covers.

The decisive question for whether a longer run helps is not spectral, it is:
does the running mean of F(r_in) PLATEAU? `--out` plots it so you can see.

Usage
-----
    P=/global/scratch/.../envs/gwenv/bin/python
    $P flux_analysis.py ../data_wIfix025 --radii 2.0 2.5 3.5 5.0 60.0 \
        --alpha 0.25 --a 0.9 --tmin 50 --out flux_wIfix025.png
"""
import argparse
import os
import sys

import numpy as np


def load(datadir):
    """Read flux.dat and cloud_energy.dat from a run's data directory."""
    F = np.loadtxt(os.path.join(datadir, "flux.dat"), comments="#")
    E = np.loadtxt(os.path.join(datadir, "cloud_energy.dat"), comments="#")
    t, f, Ev = F[:, 0], F[:, 1:], E[:, 1]
    if not np.allclose(t, E[:, 0]):
        raise SystemExit("flux.dat and cloud_energy.dat have different time grids")
    return t, f, Ev


def leaver_target(alpha, a, l=1, m=1, n=2):
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    try:
        import leaver
    except Exception as e:
        print(f"# (leaver.py unavailable: {e})")
        return None
    om = leaver.solve(alpha, a, l=l, m=m, n=n)
    return float(om.real), float(om.imag)


def n_independent(t, tau_corr):
    """Effective independent samples given a correlation time."""
    return max(1.0, (t[-1] - t[0]) / tau_corr)


def analyse(t, f, Ev, radii, tmin, ref=None, nwin=4):
    m = t >= tmin
    out = {}
    dEdt = np.gradient(Ev, t)
    F_in, F_out = f[:, 0], f[:, -1]
    bal = F_in - F_out

    # --- trap 1: which sphere supplies the variance of the balance check? ---
    v_in, v_out = F_in[m].var(), F_out[m].var()
    out["balance_variance_share"] = v_out / (v_in + v_out)
    out["corr_full"] = np.corrcoef(dEdt[m], bal[m])[0, 1]
    out["corr_outer_only"] = np.corrcoef(dEdt[m], -F_out[m])[0, 1]
    out["corr_inner_only"] = np.corrcoef(dEdt[m], F_in[m])[0, 1]

    # --- trap 2: oscillatory vs DC agreement, separately ---
    out["rms_dEdt"], out["rms_bal"] = dEdt[m].std(), bal[m].std()
    out["mean_dEdt"], out["mean_bal"] = dEdt[m].mean(), bal[m].mean()

    # --- the omega_I estimate itself, per radius, on DISJOINT windows ---
    # (cumulative averages share data, so a trend in them can be an artefact)
    edges = np.linspace(tmin, t[-1], nwin + 1)
    win = []
    for a0, b0 in zip(edges[:-1], edges[1:]):
        i = (t >= a0) & (t < b0)
        if i.sum() > 5:
            win.append((a0, b0, [f[i, k].mean() for k in range(f.shape[1])],
                        Ev[i].mean()))
    out["windows"] = win

    # error bar: rms / sqrt(independent samples), correlation time = one 2*wR
    # period (the flux oscillates at twice the field frequency)
    tau = np.pi / ref[0] if ref else 10.0
    out["tau_corr"] = tau
    neff = n_independent(t[m], tau)
    out["neff"] = neff
    out["F_in_mean"] = F_in[m].mean()
    out["F_in_err"] = F_in[m].std() / np.sqrt(neff)
    out["E_mean"] = Ev[m].mean()
    out["omega_I"] = out["F_in_mean"] / (2 * out["E_mean"])
    out["omega_I_err"] = out["F_in_err"] / (2 * out["E_mean"])

    # --- does the running mean plateau? the real 'do longer runs help' test ---
    dt = np.median(np.diff(t))
    n = int(tau * 8 / dt)
    if n < m.sum() // 3:
        rm = np.convolve(F_in[m], np.ones(n) / n, mode="valid")
        out["runmean_t"], out["runmean"] = t[m][n - 1:], rm
        # compare first and last third of the running mean
        k = len(rm) // 3
        out["runmean_drift"] = (rm[-k:].mean() - rm[:k].mean())
    else:
        out["runmean_t"] = out["runmean"] = None
        out["runmean_drift"] = np.nan

    # --- trap 3: spectral resolution ---
    out["resolution"] = 2 * np.pi / (t[m][-1] - t[m][0])
    return out


def report(out, radii, T, ref):
    print("=" * 74)
    print("HORIZON-FLUX omega_I")
    print("=" * 74)
    if ref:
        tgt = 2 * ref[1] * out["E_mean"]
        print(f"  Leaver omega_I = {ref[1]:+.4e}   =>  target flux "
              f"2 omega_I E = {tgt:+.3e}")
        print(f"  ({'SUPERRADIANT: expect F(r_in) > 0' if ref[1] > 0 else 'decaying: expect F(r_in) < 0'})")

    print(f"\n  F(r_in) = {out['F_in_mean']:+.4e} +/- {out['F_in_err']:.2e}"
          f"   (N_eff = {out['neff']:.0f} independent samples)")
    print(f"  E_cloud = {out['E_mean']:.5f}")
    print(f"  omega_I = F/(2E) = {out['omega_I']:+.4e} +/- "
          f"{out['omega_I_err']:.2e}")
    if ref:
        print(f"           vs Leaver {ref[1]:+.4e}   "
              f"ratio {out['omega_I']/ref[1]:+.0f}x")
        print(f"  => contaminant is {abs(out['omega_I']/ref[1]):.0f}x the "
              f"signal; this is NOT yet a measurement of omega_I.")

    print("\n" + "-" * 74)
    print("TRAP 1: is the balance check actually testing the INNER sphere?")
    print("-" * 74)
    print(f"  corr(dE/dt, F_in - F_out) = {out['corr_full']:.4f}   "
          "<- the headline number")
    print(f"  corr(dE/dt, -F_out) alone = {out['corr_outer_only']:.4f}")
    print(f"  corr(dE/dt,  F_in ) alone = {out['corr_inner_only']:.4f}")
    print(f"  outer sphere supplies {100*out['balance_variance_share']:.1f}% "
          f"of the variance")
    if out["balance_variance_share"] > 0.9:
        print("  VERDICT: the balance check is dominated by the OUTER sphere.")
        print("           It validates the derivation and F(r_out), but it does")
        print("           NOT validate the near-horizon flux that omega_I needs.")

    print("\n" + "-" * 74)
    print("TRAP 2: oscillatory agreement vs the DC part omega_I lives in")
    print("-" * 74)
    print(f"  rms : dE/dt {out['rms_dEdt']:.3e}  vs  F_in-F_out "
          f"{out['rms_bal']:.3e}   ratio {out['rms_dEdt']/out['rms_bal']:.3f}")
    print(f"  mean: dE/dt {out['mean_dEdt']:+.3e}  vs  F_in-F_out "
          f"{out['mean_bal']:+.3e}   ratio "
          f"{out['mean_dEdt']/out['mean_bal']:.2f}")
    if ref:
        frac = abs(out["rms_bal"] - out["rms_dEdt"]) / max(abs(2*ref[1]*out["E_mean"]), 1e-30)
        print(f"  the rms MISMATCH alone is {frac:.0f}x the target signal")

    print("\n" + "-" * 74)
    print("DISJOINT-window mean flux (independent windows, not cumulative)")
    print("-" * 74)
    print(f"  {'window':>16}" + "".join(f"{'r='+str(r):>12}" for r in radii))
    for a0, b0, means, _ in out["windows"]:
        print(f"  {f'{a0:.0f}..{b0:.0f}':>16}"
              + "".join(f"{v:12.3e}" for v in means))
    print("\n  A settled measurement would show these CONSTANT across windows")
    print("  and constant across radii (a stationary mode has r-independent F).")

    print("\n" + "-" * 74)
    print("DOES A LONGER RUN HELP? (the running-mean plateau test)")
    print("-" * 74)
    if out["runmean"] is None:
        print("  Run too short to form a running mean over 8 flux periods.")
    else:
        print(f"  running mean drifts by {out['runmean_drift']:+.3e} between "
              f"its first and last third")
        if abs(out["runmean_drift"]) > abs(out["F_in_err"]):
            print("  -> NO PLATEAU. The mean has not converged; the run is too")
            print("     short to say whether it ever would. Extend before")
            print("     concluding anything about whether averaging works.")
        else:
            print("  -> plateau reached; averaging is converging.")

    print("\n" + "-" * 74)
    print("TRAP 3: spectral resolution")
    print("-" * 74)
    print(f"  2 pi / T = {out['resolution']:.4f}. The spectrum carries NO")
    print(f"  information below this. Any claim of a 'secular drift' or of an")
    print(f"  oscillation based on a peak near this value is unsupported --")
    print(f"  both produce power in the lowest bin. Check the running mean")
    print(f"  in the time domain instead.")


def make_plot(path, t, f, Ev, radii, out, ref, tmin):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    tgt = 2 * ref[1] * out["E_mean"] if ref else None
    fig, ax = plt.subplots(4, 1, figsize=(10, 12))

    ax[0].plot(t, Ev, "k-", lw=1.2)
    ax[0].set_ylabel("$E_{cloud}$")
    ax[0].set_title("shell energy: transient, then what?")

    for i, r in enumerate(radii[:-1]):
        ax[1].plot(t, f[:, i], lw=0.8, label=f"r={r}")
    if tgt is not None:
        ax[1].axhline(tgt, color="r", ls="--", lw=1.5,
                      label=f"target $2\\omega_I E$={tgt:+.1e}")
    ax[1].set_ylabel("F(r)")
    ax[1].legend(fontsize=7, ncol=3)
    ax[1].set_title("near-horizon flux (raw): is the oscillation stationary?")

    ax[2].plot(t, f[:, 0], "0.8", lw=0.5, label="raw $F(r_{in})$")
    if out["runmean"] is not None:
        ax[2].plot(out["runmean_t"], out["runmean"], "C0", lw=2,
                   label="running mean (8 flux periods)")
    if tgt is not None:
        ax[2].axhline(tgt, color="r", ls="--", lw=1.5, label="target")
    ax[2].axhline(0, color="k", lw=0.5)
    ax[2].set_ylabel("$F(r_{in})$")
    ax[2].legend(fontsize=7)
    ax[2].set_title("THE decisive panel: does the running mean plateau?")

    m = t >= tmin
    y = f[m, 0] - f[m, 0].mean()
    n = len(y)
    dt = np.median(np.diff(t))
    w = 2 * np.pi * np.fft.rfftfreq(32 * n, d=dt)
    s = np.abs(np.fft.rfft(y * np.hanning(n), n=32 * n))
    ax[3].semilogy(w, s, "k-", lw=0.8)
    ax[3].axvline(out["resolution"], ls=":", color="r", lw=1.5,
                  label=f"resolution $2\\pi/T$={out['resolution']:.3f}")
    if ref:
        ax[3].axvline(2 * ref[0], ls="--", color="C2", lw=1.2,
                      label="$2\\omega_R$")
    ax[3].axvspan(0, out["resolution"], color="r", alpha=0.12)
    ax[3].set_xlim(0, 3 * (ref[0] if ref else 0.25))
    ax[3].set_xlabel("$\\omega$")
    ax[3].legend(fontsize=7)
    ax[3].set_title("spectrum of $F(r_{in})$ — shaded band carries NO information")

    for a in ax[:3]:
        a.set_xlabel("t  (M)")
    d = os.path.dirname(path)
    if d:
        os.makedirs(d, exist_ok=True)
    fig.tight_layout()
    fig.savefig(path, dpi=110)


def main():
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("datadir", help="run data directory (flux.dat, cloud_energy.dat)")
    ap.add_argument("--radii", type=float, nargs="+", required=True,
                    help="extraction radii, in the order written to flux.dat")
    ap.add_argument("--alpha", type=float, help="M mu, for the Leaver target")
    ap.add_argument("--a", type=float, default=0.9)
    ap.add_argument("--tmin", type=float, default=50.0,
                    help="skip the initial transient")
    ap.add_argument("--nwin", type=int, default=4)
    ap.add_argument("--out", default=None)
    args = ap.parse_args()

    t, f, Ev = load(args.datadir)
    if f.shape[1] != len(args.radii):
        raise SystemExit(f"flux.dat has {f.shape[1]} flux columns but "
                         f"{len(args.radii)} radii were given")
    ref = leaver_target(args.alpha, args.a) if args.alpha else None
    out = analyse(t, f, Ev, args.radii, args.tmin, ref, args.nwin)
    print(f"# {args.datadir}: t = {t[0]:.1f}..{t[-1]:.1f} M, "
          f"{len(t)} samples, analysing t > {args.tmin}")
    report(out, args.radii, t[-1] - t[0], ref)
    if args.out:
        make_plot(args.out, t, f, Ev, args.radii, out, ref, args.tmin)
        print(f"\nwrote {args.out}")


if __name__ == "__main__":
    main()
