#!/usr/bin/env python
"""Frequency-domain extraction of omega_I from a time-domain run (Dolan 2013).

The idea. A quasi-bound state contributes phi ~ e^{-i omega t} with
omega = omega_R + i omega_I, so the amplitude goes like e^{omega_I t}. Reading
omega_I off the *envelope* of a raw probe series fails here for two reasons:
the seed excites radial overtones that beat against the fundamental (the beat
period is comparable to the whole run, so it does not average out), and the
initial data relaxes. Both contaminate an envelope fit.

Instead work in the frequency domain. Each quasi-bound state is a separate peak,
and the frequency resolution grows with run length, so a run far shorter than the
growth time tau = 1/omega_I still resolves the peaks. Then:

  1. FFT, locate the fundamental peak (compare against the Leaver tower),
  2. band-pass to that single peak and inverse-transform, which kills the
     overtones and the secular drift by construction,
  3. regress log|z(t)| of the reconstructed analytic signal -> omega_I.

Dolan (arXiv:1212.1477) used exactly this in 1+1D to recover continued-fraction
rates from runs of ~1e5 M << tau. This module is the 3+1D port.

Two honest caveats the code enforces rather than hides:

  * The band-pass has an impulse response of duration ~2 pi / W (W = filter
    half-width), so a guard band of that length at each end of the series is
    filter ringing, not physics. W must be smaller than the splitting to the
    nearest overtone to reject it, which sets a *minimum run length*
    T >> 4 pi / delta_omega. --guard controls the trim; the tool refuses to fit
    if nothing usable is left.
  * The peak-width ("crude") estimate of omega_I is only meaningful when the
    Lorentzian HWHM exceeds the resolution 2 pi / T. For our superradiant
    targets it does not, by many orders; the tool reports the ratio so the
    number is never mistaken for a measurement.

Sign convention: phi ~ e^{-i omega_R t} e^{+omega_I t}, so the fitted slope of
log|z| IS omega_I (positive = growing = superradiant).

Usage
-----
    P=/global/scratch/.../envs/gwenv/bin/python

    # self-test on synthetic data with a known answer (run this first)
    $P freq_filter.py --selftest

    # a real run: probe series, alpha=0.25 a=0.9, skip the gauge transient
    $P freq_filter.py ../data_wIfix025/phi_probe.dat --alpha 0.25 --a 0.9 \
        --tmin 50 --out ff_wIfix025.png

    # a complex mode-projection series (cols: t, Re c, Im c)
    $P freq_filter.py cproj.dat --complex --alpha 0.3 --a 0.9
"""
import argparse
import os
import sys

import numpy as np

# ---------------------------------------------------------------- loading


def load_series(path, is_complex=False, col=1):
    """Read a time series. Returns (t, y) with y real or complex.

    Handles the SmallDataIO layout used by ScalarFieldProbe ("# time phi Pi")
    and the (t, Re, Im) layout written by the mode projection.
    """
    d = np.loadtxt(path, comments="#")
    t = d[:, 0]
    if is_complex:
        y = d[:, col] + 1j * d[:, col + 1]
    else:
        y = d[:, col].astype(float)
    # SmallDataIO can duplicate the last row across restarts; enforce monotone t
    keep = np.concatenate(([True], np.diff(t) > 0))
    return t[keep], y[keep]


def require_uniform(t, tol=1e-6):
    """The FFT assumes uniform sampling; verify it and return dt."""
    dt = np.diff(t)
    dt0 = np.median(dt)
    if np.max(np.abs(dt - dt0)) > tol * dt0:
        raise SystemExit(
            f"non-uniform sampling: dt spans {dt.min():.4g}..{dt.max():.4g}. "
            "Resample before filtering (the FFT step assumes uniform t)."
        )
    return float(dt0)


# ---------------------------------------------------------------- spectrum


def spectrum(t, y, pad=32):
    """Hann-windowed, zero-padded spectrum, for LOCATING peaks only.

    The window is deliberately NOT used in the filtering pass: it multiplies the
    envelope and would bias the log-amplitude slope. Zero-padding interpolates
    the peak, which matters because raw bins are 2 pi / T wide (a coarse bin
    once produced a spurious +0.45% omega_R in this project).
    """
    dt = require_uniform(t)
    n = len(y)
    yw = (y - y.mean()) * np.hanning(n)
    nfft = pad * n
    if np.iscomplexobj(y):
        w = 2 * np.pi * np.fft.fftfreq(nfft, d=dt)
        s = np.abs(np.fft.fft(yw, n=nfft))
        o = np.argsort(w)
        return w[o], s[o]
    w = 2 * np.pi * np.fft.rfftfreq(nfft, d=dt)
    return w, np.abs(np.fft.rfft(yw, n=nfft))


def find_peak(w, s, w_guess=None, search=0.15):
    """Peak of the spectrum, optionally restricted to near w_guess.

    search is a fractional half-window about w_guess.
    """
    lo, hi = 0.0, np.inf
    if w_guess is not None:
        lo, hi = w_guess * (1 - search), w_guess * (1 + search)
    m = (w >= lo) & (w <= hi) & (w > 0)
    if not m.any():
        raise SystemExit(f"no spectrum samples in [{lo:.4g},{hi:.4g}]")
    i = np.argmax(s * m)
    return w[i], s[i]


def lorentzian_hwhm(w, s, w0):
    """Half-width at half-maximum of the peak at w0 -> the crude |omega_I|.

    A quasi-bound state gives a Lorentzian of HWHM |omega_I|. Measured by
    bracketing the half-power points, which is more robust on a padded,
    leakage-contaminated spectrum than a nonlinear Lorentzian fit.
    """
    i0 = np.argmin(np.abs(w - w0))
    half = s[i0] / 2.0
    lo = i0
    while lo > 0 and s[lo] > half:
        lo -= 1
    hi = i0
    while hi < len(s) - 1 and s[hi] > half:
        hi += 1
    if lo == 0 or hi == len(s) - 1:
        return np.nan
    return 0.5 * (w[hi] - w[lo])


# ---------------------------------------------------------------- filtering


def bandpass_analytic(t, y, w0, width, taper=1.0):
    """Band-pass to the single peak at w0 and return the analytic signal z(t).

    Keeps only POSITIVE frequencies, so for a real input the result is the
    complex analytic signal: |z| is the envelope and arg z the phase. This is
    the step that removes the overtones (different w) and the secular relaxation
    drift (which sits near w ~ 0, far from w0).

    The mask is flat over |w - w0| < width and tapers to zero with a raised
    cosine over a further `taper * width`. A hard edge would ring badly; the
    taper trades a slightly wider effective band for a much shorter impulse
    response.
    """
    dt = require_uniform(t)
    n = len(y)
    yc = y - y.mean()
    w = 2 * np.pi * np.fft.fftfreq(n, d=dt)
    Y = np.fft.fft(yc)

    d = np.abs(w - w0)
    mask = np.zeros(n)
    mask[d <= width] = 1.0
    edge = (d > width) & (d <= width * (1 + taper))
    x = (d[edge] - width) / (width * taper)
    mask[edge] = 0.5 * (1 + np.cos(np.pi * x))
    mask[w <= 0] = 0.0  # analytic signal: discard negative frequencies

    return np.fft.ifft(Y * mask)


def fit_logamp(t, z, guard, nblocks=6):
    """Regress log|z| on t over the guard-trimmed interior. Returns a dict.

    The error bar is the scatter of independent block fits, not the OLS
    standard error: the residuals are strongly autocorrelated (leftover
    in-band contamination is smooth), so the OLS error is far too optimistic.
    """
    m = (t >= t[0] + guard) & (t <= t[-1] - guard)
    if m.sum() < 20:
        raise SystemExit(
            f"guard band {guard:.1f} M leaves only {m.sum()} samples of "
            f"{len(t)} (T={t[-1]-t[0]:.0f} M). Need a longer run or a wider "
            "filter (--width)."
        )
    tt, a = t[m], np.log(np.abs(z[m]))
    slope, intercept = np.polyfit(tt, a, 1)

    # block scatter -> honest uncertainty
    slopes = []
    for b in np.array_split(np.arange(len(tt)), nblocks):
        if len(b) > 10:
            slopes.append(np.polyfit(tt[b], a[b], 1)[0])
    slopes = np.array(slopes)
    err = slopes.std(ddof=1) / np.sqrt(len(slopes)) if len(slopes) > 1 else np.nan

    resid = a - (slope * tt + intercept)
    return dict(
        omega_I=slope, err=err, block_slopes=slopes, t=tt, logamp=a,
        intercept=intercept, resid_rms=float(resid.std()), nsamp=int(m.sum()),
        window=(float(tt[0]), float(tt[-1])),
    )


def slope_vs_window(t, z, guard, nseg=4):
    """Fit the slope in consecutive sub-windows.

    Diagnostic that decides whether longer runs help. A constant slope means a
    genuine exponential (numerical dissipation at a fixed rate); a slope whose
    magnitude decays segment to segment means a SATURATING transient, in which
    case the contaminant dies off and a longer run does buy signal.
    """
    m = (t >= t[0] + guard) & (t <= t[-1] - guard)
    tt, a = t[m], np.log(np.abs(z[m]))
    out = []
    for b in np.array_split(np.arange(len(tt)), nseg):
        if len(b) > 10:
            out.append((tt[b][0], tt[b][-1], np.polyfit(tt[b], a[b], 1)[0]))
    return out


# ---------------------------------------------------------------- reference


def leaver_reference(alpha, a, l=1, m=1, n=2):
    """(omega_R, omega_I) from the continued-fraction solver, or None."""
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    try:
        import leaver
    except Exception as e:  # pragma: no cover
        print(f"# (leaver.py unavailable: {e})")
        return None
    om = leaver.solve(alpha, a, l=l, m=m, n=n)
    return float(om.real), float(om.imag)


def overtone_splitting(alpha, a, l=1, m=1, n=2):
    """|omega_R(n) - omega_R(n+1)|: the nearest contaminant, which caps the
    usable filter width."""
    r0 = leaver_reference(alpha, a, l, m, n)
    r1 = leaver_reference(alpha, a, l, m, n + 1)
    if r0 is None or r1 is None:
        return None
    return abs(r1[0] - r0[0])


# ---------------------------------------------------------------- selftest


def selftest(plot_path=None):
    """Recover known omega_I from synthetic data before trusting any NR number.

    Three cases, each an honest test of a different failure mode:
      A  clean single mode                       -> is the estimator unbiased?
      B  fundamental + overtone + secular drift  -> does the band-pass reject
                                                    the contaminants that
                                                    defeat an envelope fit?
      C  contaminants only (omega_I = 0 truth)   -> null test: does the method
                                                    invent a rate that is not
                                                    there?
    """
    rng = np.random.default_rng(7)
    dt, T = 0.5, 40000.0
    t = np.arange(0, T, dt)
    wR, wI = 0.2479, -3.0e-6          # a loud-rung-like decay rate
    dsplit = 0.0032                   # overtone splitting at alpha~0.3

    print("=" * 72)
    print("SELF-TEST: recovering a known omega_I from synthetic series")
    print(f"  T = {T:.0f} M, dt = {dt} M, truth omega_I = {wI:+.3e}")
    print("=" * 72)

    width = dsplit / 3.0
    guard = 2 * np.pi / width
    print(f"  filter half-width W = {width:.5f}  (overtone split {dsplit})")
    print(f"  guard band 2 pi / W = {guard:.0f} M per end "
          f"-> usable {T - 2*guard:.0f} M\n")

    ok = True

    def components(tt, wI_true, seed=None):
        """The four ingredients of the synthetic probe signal, separately.

        Amplitudes are taken from what this project actually measured, not
        invented:
          fundamental  the |211> mode we are trying to measure, amplitude 1
          overtone     0.10 -- PROGRESS.md: |<hyd|true>|^2 = 0.990, i.e. ~1% in
                       norm ~ 10% in amplitude; splitting 0.0032 is the measured
                       value from the alpha=0.3 long run
          drift        0.30 e^{-t/900} -- a STAND-IN for the secular relaxation
                       (the report puts its spectrum near omega ~ 0.03, i.e.
                       near-DC compared with omega_R = 0.25). Loosely motivated:
                       the shape is a guess, only its being slow matters.
          noise        0.02 white -- arbitrary, stands for everything else
        """
        r = rng if seed is None else np.random.default_rng(seed)
        return dict(
            fundamental=np.real(np.exp(-1j * wR * tt + wI_true * tt)),
            overtone=0.10 * np.real(np.exp(-1j * (wR + dsplit) * tt - 2e-4 * tt)),
            drift=0.30 * np.exp(-tt / 900.0),
            noise=0.02 * r.standard_normal(len(tt)),
        )

    def synth(tt, wI_true, contaminated=True, seed=None):
        """fundamental (+ overtone + secular relaxation + white noise)."""
        c = components(tt, wI_true, seed)
        if not contaminated:
            return c["fundamental"]
        return c["fundamental"] + c["overtone"] + c["drift"] + c["noise"]

    cases = []

    def run(name, y, truth, scale=None):
        """Fit and grade. `scale` is the quantity the test claims to measure;
        the error bar must be SMALL compared to it, else the test is
        uninformative however close the central value lands. Grading only on
        |dev| < k*err would pass any result with a big enough error bar."""
        nonlocal ok
        z = bandpass_analytic(t, y, wR, width)
        f = fit_logamp(t, z, guard)
        cases.append(dict(name=name, y=y, z=z, fit=f, truth=truth))
        dev = f["omega_I"] - truth
        scale = abs(truth) if scale is None else abs(scale)
        accurate = abs(dev) < max(0.05 * scale, 3 * f["err"])
        # informative = the error bar resolves the thing being claimed
        informative = f["err"] < 0.5 * scale if scale > 0 else True
        good = accurate and informative
        ok = ok and good
        verdict = ("PASS" if good else
                   "UNINFORMATIVE (err >> signal)" if accurate else "FAIL")
        print(f"  {name}")
        print(f"    omega_I = {f['omega_I']:+.4e} +/- {f['err']:.1e}   "
              f"truth {truth:+.4e}   dev {dev:+.2e}   [{verdict}]")
        return f

    # A: clean single mode -- is the estimator unbiased at all?
    run("A  clean single mode", synth(t, wI, contaminated=False), wI)

    # B: the realistic case -- overtone + secular relaxation + noise
    yB = synth(t, wI)
    fB = run("B  + overtone + secular drift + noise", yB, wI)

    # Contrast with the naive envelope fit (no narrow filter, no guard trim).
    # NB over the FULL 40000 M the injected overtone has damped by e^{-8} and
    # the drift by e^{-44}, so the naive fit does fine -- the contaminants are
    # only dangerous EARLY. The honest comparison is therefore over a window
    # the length of a real 3+1D run, where they are still alive.
    env = np.abs(bandpass_analytic(t, yB, wR, 0.5 * wR, taper=0.0))
    naive_full = np.polyfit(t, np.log(env), 1)[0]
    e = t <= 2000.0
    naive_early = np.polyfit(t[e], np.log(env[e]), 1)[0]
    print(f"    naive envelope fit, full {t[-1]:.0f} M : {naive_full:+.3e} "
          f"({abs(naive_full - wI)/abs(wI):.1%} off) -- contaminants long dead")
    print(f"    naive envelope fit, first 2000 M  : {naive_early:+.3e} "
          f"({abs(naive_early - wI)/abs(wI):.0f}x off) -- contaminants alive")
    print("    -> the contaminants bite on SHORT runs, which is the regime we "
          "are in.")

    # C: null test -- contaminants but omega_I = 0 exactly. The most important
    # case: does the method invent a rate out of the contaminants alone?
    run("C  null test (truth omega_I = 0)", synth(t, 0.0), 0.0, scale=abs(wI))

    # D: the limitation the band-pass CANNOT fix, and the way around it.
    # Numerical dissipation damps the fundamental itself, at the fundamental's
    # own frequency. No linear filter can separate it from omega_I -- they are
    # exactly degenerate. It cancels only in a DIFFERENCE of two runs sharing a
    # grid, seed shape and resolution but with different true omega_I.
    print("\n  D  dissipation degeneracy, and the differential cure")
    G = -3.0e-4                        # numerical dissipation, our floor today
    wI_sr, wI_ctrl = +7.55e-9, -7.44e-7   # a=0.9 vs a=0 at alpha=0.25 (Leaver)
    f1 = fit_logamp(t, bandpass_analytic(t, synth(t, wI_sr + G), wR, width),
                    guard)
    f2 = fit_logamp(t, bandpass_analytic(t, synth(t, wI_ctrl + G), wR, width),
                    guard)
    print(f"    run 1 (a=0.9, truth {wI_sr:+.2e}): measured "
          f"{f1['omega_I']:+.4e}  -> dissipation-dominated, useless alone")
    print(f"    run 2 (a=0.0, truth {wI_ctrl:+.2e}): measured "
          f"{f2['omega_I']:+.4e}  -> likewise")
    diff, truth_diff = f1["omega_I"] - f2["omega_I"], wI_sr - wI_ctrl
    derr = np.hypot(f1["err"], f2["err"])
    print(f"    DIFFERENCE  = {diff:+.4e} +/- {derr:.1e}   truth "
          f"{truth_diff:+.4e}")
    print(f"    -> error bar is {derr/abs(truth_diff):.0f}x the target: this "
          f"synthetic does NOT demonstrate the differential works.")
    print("    Reason: each synthetic run gets independent noise, so the "
          "dissipation cannot cancel.")
    print("    In the code two runs on the same grid are DETERMINISTIC, so the "
          "common mode")
    print("    cancels far better than modelled here -- but by how much "
          "depends on how the")
    print("    dissipation shifts when the spin changes. That is an EMPIRICAL "
          "question;")
    print("    it must be settled with a real run pair, not a synthetic. "
          "(OPEN)")
    # deliberately NOT folded into `ok`: this case measures nothing yet.

    # --- how long must a run be? the practical planning question -------------
    print("\n" + "-" * 72)
    print("  RUN-LENGTH REQUIREMENT (case B, same contaminants)")
    print(f"  filter must satisfy W < overtone splitting {dsplit}; "
          f"guard = 2 pi / W each end")
    print("-" * 72)
    print(f"  {'T (M)':>8} {'usable (M)':>11} {'omega_I':>12} {'err':>10} "
          f"{'|dev|/truth':>12}")
    for Ts in (2000.0, 5000.0, 1e4, 2e4, 4e4, 1e5):
        ts = np.arange(0, Ts, dt)
        if Ts - 2 * guard <= 200:
            print(f"  {Ts:8.0f} {Ts - 2*guard:11.0f}   "
                  f"unusable (guard {2*guard:.0f} M exceeds run)")
            continue
        zs = bandpass_analytic(ts, synth(ts, wI), wR, width)
        fs = fit_logamp(ts, zs, guard)
        print(f"  {Ts:8.0f} {Ts - 2*guard:11.0f} {fs['omega_I']:12.3e} "
              f"{fs['err']:10.1e} {abs(fs['omega_I']-wI)/abs(wI):12.1%}")

    print(f"\n  spectral resolution 2 pi / T = {2*np.pi/T:.2e}")
    print(f"  -> peak-WIDTH estimates below this are meaningless; the "
          f"log-amplitude regression is not so limited (it reached "
          f"{fB['err']:.1e}).")

    if plot_path:
        plot_selftest(plot_path, t, components(t, wI, seed=1), cases,
                      wR, dsplit, width, guard)
        print(f"\n  wrote {plot_path}")

    print("\n" + ("SELF-TEST PASSED" if ok else "SELF-TEST FAILED"))
    return 0 if ok else 1


def plot_selftest(path, t, comp, cases, wR, dsplit, width, guard):
    """Show the synthetic signals, their spectra, and the reconstruction.

    Row 0 makes the inputs auditable: what each contaminant looks like, and how
    each decays. Rows 1-3 show, per case, the series fed in, where the band-pass
    sits relative to the fundamental and the overtone, and the log-amplitude
    regression the answer comes from.
    """
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    nrow = 1 + len(cases)
    fig, ax = plt.subplots(nrow, 3, figsize=(15, 3.1 * nrow))
    zoom = t <= 200.0
    dec = max(1, len(t) // 4000)          # decimate for file size

    # ---- row 0: what the synthetic signal is made of --------------------
    a = ax[0, 0]
    for k, c, lw in (("fundamental", "C0", 1.2), ("overtone", "C1", 1.0),
                     ("drift", "C2", 1.4), ("noise", "0.7", 0.6)):
        a.plot(t[zoom], comp[k][zoom], color=c, lw=lw, label=k)
    a.set_title("ingredients (first 200 M)")
    a.set_xlabel("t  (M)")
    a.legend(fontsize=7, ncol=2)

    a = ax[0, 1]
    a.semilogy(t[::dec], np.abs(comp["fundamental"][::dec]) + 1e-12, ",",
               color="C0", label="fundamental")
    a.semilogy(t[::dec], np.abs(comp["overtone"][::dec]) + 1e-12, ",",
               color="C1", label="overtone")
    a.semilogy(t[::dec], comp["drift"][::dec], "-", color="C2", lw=1.5,
               label="drift")
    a.axvspan(t[0], t[0] + guard, color="k", alpha=0.10)
    a.axvspan(t[-1] - guard, t[-1], color="k", alpha=0.10, label="guard")
    a.set_ylim(1e-8, 3)
    a.set_title("decay of each ingredient (full run)")
    a.set_xlabel("t  (M)")
    a.legend(fontsize=7)

    a = ax[0, 2]
    tot = sum(comp.values())
    a.plot(t[zoom], tot[zoom], "k-", lw=0.8)
    a.set_title("sum = the case-B signal (first 200 M)")
    a.set_xlabel("t  (M)")

    # ---- one row per case ------------------------------------------------
    for i, cs in enumerate(cases, start=1):
        y, z, f = cs["y"], cs["z"], cs["fit"]
        short = cs["name"].split()[0]

        a = ax[i, 0]
        a.plot(t[zoom], np.real(y)[zoom], "k-", lw=0.7)
        a.set_ylabel(f"case {short}", fontsize=11, fontweight="bold")
        a.set_xlabel("t  (M)")
        if i == 1:
            a.set_title("input series (first 200 M)")

        a = ax[i, 1]
        w, s = spectrum(t, y, pad=4)
        a.semilogy(w, s, "k-", lw=0.7)
        a.axvspan(wR - width, wR + width, color="C2", alpha=0.3,
                  label="band-pass")
        a.axvline(wR, color="C0", ls="--", lw=1, label="fundamental")
        a.axvline(wR + dsplit, color="C1", ls=":", lw=1, label="overtone")
        a.set_xlim(wR - 8 * dsplit, wR + 8 * dsplit)
        a.set_xlabel("$\\omega$")
        if i == 1:
            a.set_title("spectrum and retained band")
            a.legend(fontsize=7)

        a = ax[i, 2]
        a.plot(t[::dec], np.log(np.abs(z[::dec])), color="0.7", lw=0.5)
        a.plot(f["t"][::dec], f["logamp"][::dec], color="C0", lw=0.8)
        a.plot(f["t"], f["omega_I"] * f["t"] + f["intercept"], "r-", lw=1.6)
        a.axvspan(t[0], t[0] + guard, color="k", alpha=0.10)
        a.axvspan(t[-1] - guard, t[-1], color="k", alpha=0.10)
        a.set_xlabel("t  (M)")
        a.set_ylabel("log |z|")
        a.set_title(f"$\\omega_I$ = {f['omega_I']:+.3e} $\\pm$ {f['err']:.0e}"
                    f"   (truth {cs['truth']:+.3e})", fontsize=9)
        if i == 1:
            a.text(0.02, 0.05, "grey = guard (filter ringing)", fontsize=7,
                   transform=a.transAxes)

    d = os.path.dirname(path)
    if d:
        os.makedirs(d, exist_ok=True)
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


# ---------------------------------------------------------------- driver


def main():
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("series", nargs="?", help="time-series file (t, y[, ...])")
    ap.add_argument("--complex", dest="is_complex", action="store_true",
                    help="input cols are (t, Re, Im), e.g. a mode projection")
    ap.add_argument("--col", type=int, default=1, help="data column (default 1)")
    ap.add_argument("--alpha", type=float, help="M mu, for the Leaver reference")
    ap.add_argument("--a", type=float, default=0.9, help="spin")
    ap.add_argument("--n", type=int, default=2, help="overtone index")
    ap.add_argument("--tmin", type=float, default=0.0,
                    help="drop data before this (gauge transient)")
    ap.add_argument("--tmax", type=float, default=np.inf)
    ap.add_argument("--width", type=float, default=None,
                    help="filter half-width; default = overtone splitting / 3")
    ap.add_argument("--guard", type=float, default=1.0,
                    help="guard band in units of 2 pi / width (default 1)")
    ap.add_argument("--nblocks", type=int, default=6)
    ap.add_argument("--out", default=None, help="diagnostic plot path")
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args()

    if args.selftest:
        return selftest(args.out)
    if not args.series:
        ap.error("give a series file, or --selftest")

    t, y = load_series(args.series, args.is_complex, args.col)
    m = (t >= args.tmin) & (t <= args.tmax)
    t, y = t[m], y[m]
    dt = require_uniform(t)
    T = t[-1] - t[0]

    print(f"# {args.series}")
    print(f"# {len(t)} samples, t = {t[0]:.1f}..{t[-1]:.1f} M "
          f"(T = {T:.0f} M), dt = {dt:g} M")

    ref = leaver_reference(args.alpha, args.a, n=args.n) if args.alpha else None
    if ref:
        print(f"# Leaver: omega_R = {ref[0]:.6f}  omega_I = {ref[1]:+.4e}  "
              f"(tau = {abs(1/ref[1]):.2e} M, run is T/tau = "
              f"{T*abs(ref[1]):.1e} e-folds)")

    # --- locate the fundamental
    w, s = spectrum(t, y)
    w0, _ = find_peak(w, s, ref[0] if ref else None)
    print(f"\n# peak omega_R = {w0:.6f}", end="")
    if ref:
        print(f"   vs Leaver {100*(w0-ref[0])/ref[0]:+.2f}%")
    else:
        print()

    # --- crude width estimate, with its resolution floor
    hwhm = lorentzian_hwhm(w, s, w0)
    res = 2 * np.pi / T
    print(f"# peak HWHM = {hwhm:.3e}  (spectral resolution 2 pi/T = {res:.3e})")
    if np.isfinite(hwhm):
        if hwhm < 3 * res:
            print("#   -> peak is RESOLUTION-LIMITED; the width carries no "
                  "omega_I information.")
        else:
            print(f"#   -> width-based |omega_I| ~ {hwhm:.3e} "
                  "(crude; leakage broadens peaks)")

    # --- filter width from the overtone splitting
    width = args.width
    if width is None:
        d = overtone_splitting(args.alpha, args.a, n=args.n) if args.alpha else None
        if d is None:
            width = 10 * res
            print(f"\n# no Leaver splitting available; width = 10 bins = {width:.3e}")
        else:
            width = d / 3.0
            print(f"\n# overtone splitting (n={args.n}->{args.n+1}) = {d:.4e}"
                  f"  ->  filter half-width W = {width:.4e}")
    guard = args.guard * 2 * np.pi / width
    print(f"# guard band = {guard:.0f} M per end; usable window = "
          f"{T - 2*guard:.0f} M of {T:.0f} M")
    if T - 2 * guard <= 0:
        print("#\n# RUN TOO SHORT for this filter. Need T >> 4 pi / W = "
              f"{4*np.pi/width:.0f} M to reject the overtone. Options: longer "
              "run, or --width larger (accepting overtone leakage).")
        return 1

    # --- filter, reconstruct, regress
    z = bandpass_analytic(t, y, w0, width)
    fit = fit_logamp(t, z, guard, args.nblocks)

    print(f"\n# --- log-amplitude regression on the reconstructed mode ---")
    print(f"# window {fit['window'][0]:.0f}..{fit['window'][1]:.0f} M "
          f"({fit['nsamp']} samples)")
    print(f"omega_I = {fit['omega_I']:+.4e} +/- {fit['err']:.1e} /M")
    if ref:
        print(f"          Leaver {ref[1]:+.4e}   "
              f"ratio measured/true = {fit['omega_I']/ref[1]:+.1f}")
        snr = abs(ref[1]) / max(abs(fit["omega_I"] - ref[1]), fit["err"])
        print(f"# signal-to-contaminant: |omega_I(Leaver)| / |deviation| = "
              f"{snr:.2g}")
        if snr < 1:
            print(f"#   -> the measurement is dominated by numerical "
                  f"dissipation, not by superradiance. Floor to beat: "
                  f"{abs(fit['omega_I'] - ref[1]):.2e} /M")

    print(f"\n# slope stability (is the contaminant secular or saturating?)")
    for (a0, a1, sl) in slope_vs_window(t, z, guard):
        print(f"#   t = {a0:6.0f}..{a1:6.0f}   d log|z|/dt = {sl:+.3e}")
    print("#   constant slope => steady dissipation (longer runs do NOT help)")
    print("#   |slope| falling => saturating transient (longer runs DO help)")

    if args.out:
        make_plot(args.out, t, y, w, s, w0, z, fit, guard, ref, width)
        print(f"\nwrote {args.out}")
    return 0


def make_plot(path, t, y, w, s, w0, z, fit, guard, ref, width):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(3, 1, figsize=(9, 10))

    ax[0].plot(t, np.real(y), lw=0.5)
    ax[0].set_xlabel("t  (M)")
    ax[0].set_ylabel("probe signal")
    ax[0].set_title("raw time series")

    ax[1].semilogy(w, s, lw=0.8)
    ax[1].axvspan(w0 - width, w0 + width, color="C2", alpha=0.25,
                  label="band-pass")
    if ref:
        ax[1].axvline(ref[0], color="r", ls="--", lw=1, label="Leaver $\\omega_R$")
    ax[1].set_xlim(max(0, w0 - 20 * width), w0 + 20 * width)
    ax[1].set_xlabel("$\\omega$")
    ax[1].set_ylabel("|FFT|")
    ax[1].set_title("spectrum and the retained band")
    ax[1].legend()

    ax[2].plot(t, np.log(np.abs(z)), lw=0.6, color="0.6",
               label="reconstructed log|z| (full)")
    ax[2].plot(fit["t"], fit["logamp"], lw=0.8, color="C0", label="fit window")
    ax[2].plot(fit["t"], fit["omega_I"] * fit["t"] + fit["intercept"], "r-",
               lw=1.5, label=f"fit: $\\omega_I$={fit['omega_I']:+.2e}")
    ax[2].axvspan(t[0], t[0] + guard, color="k", alpha=0.10)
    ax[2].axvspan(t[-1] - guard, t[-1], color="k", alpha=0.10,
                  label="guard (filter ringing)")
    ax[2].set_xlabel("t  (M)")
    ax[2].set_ylabel("log |z|")
    ax[2].set_title("band-passed mode amplitude and the $\\omega_I$ regression")
    ax[2].legend(fontsize=8)

    d = os.path.dirname(path)
    if d:
        os.makedirs(d, exist_ok=True)
    fig.tight_layout()
    fig.savefig(path, dpi=120)


if __name__ == "__main__":
    raise SystemExit(main())
