#!/usr/bin/env python
"""Extract the cloud oscillation frequency omega_R (and a rough omega_I) from a
ScalarFieldProbe time series (data/phi_probe.dat).

Fits phi(t) = A exp(omega_I t) cos(omega_R t + delta) + c and cross-checks
omega_R against an FFT peak and the hydrogenic prediction mu (1 - alpha^2/8).

Usage (in the grviz env):
    grviz/bin/python viz/extract_frequency.py data/phi_probe.dat --mu 0.4 --M 1.0
"""
import argparse
import os

import numpy as np


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("probe_file")
    ap.add_argument("--mu", type=float, default=0.4, help="axion mass mu")
    ap.add_argument("--M", type=float, default=1.0, help="BH mass M")
    ap.add_argument("--tmin", type=float, default=0.0,
                    help="ignore data before this time (skip initial transient)")
    ap.add_argument("--tmax", type=float, default=np.inf,
                    help="ignore data after this time (skip late-time junk)")
    ap.add_argument("--out", default="plots/frequency_fit.png")
    args = ap.parse_args()

    data = np.loadtxt(args.probe_file, comments="#")
    t, phi = data[:, 0], data[:, 1]
    mask = (t >= args.tmin) & (t <= args.tmax)
    t, phi = t[mask], phi[mask]

    # --- FFT estimate of omega_R (robust, used as fit seed) ---
    # Zero-pad heavily: without padding the peak is quantized to the raw bin
    # grid 2*pi/T (~0.03 for a 200 M run), which once misled a validation by
    # landing a bin fortuitously close to the reference value.
    dt = np.median(np.diff(t))
    phi_dm = phi - phi.mean()
    npad = 32 * len(phi_dm)
    freqs = 2 * np.pi * np.fft.rfftfreq(npad, d=dt)  # angular frequency
    spectrum = np.abs(np.fft.rfft(phi_dm * np.hanning(len(phi_dm)), n=npad))
    omega_fft = freqs[np.argmax(spectrum)]

    # --- nonlinear fit to a growing/decaying sinusoid ---
    from scipy.optimize import curve_fit

    def model(tt, A, omega_R, omega_I, delta, c):
        return A * np.exp(omega_I * tt) * np.cos(omega_R * tt + delta) + c

    p0 = [np.ptp(phi) / 2.0, omega_fft, 0.0, 0.0, phi.mean()]
    popt, pcov = curve_fit(model, t, phi, p0=p0, maxfev=40000)
    perr = np.sqrt(np.diag(pcov))
    A, omega_R, omega_I, delta, c = popt
    omega_R = abs(omega_R)  # sign/phase degeneracy

    alpha = args.M * args.mu
    omega_hydro = args.mu * (1.0 - alpha**2 / 8.0)

    print(f"alpha = M mu              = {alpha:.4f}")
    print(f"omega_R  (fit)            = {omega_R:.5f} +/- {perr[1]:.5f}")
    print(f"omega_R  (FFT peak)       = {omega_fft:.5f}")
    print(f"omega_R  (hydrogenic)     = {omega_hydro:.5f}   [mu(1 - alpha^2/8)]")
    print(f"  -> fit vs hydro         = "
          f"{100*(omega_R - omega_hydro)/omega_hydro:+.2f}%")
    print(f"omega_I  (fit)            = {omega_I:.3e} +/- {perr[2]:.1e}  "
          f"({'growing' if omega_I > 0 else 'decaying'})")

    # --- plot: time series + fit, and spectrum ---
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(2, 1, figsize=(8, 7))
    ax[0].plot(t, phi, ".", ms=3, label="probe data")
    tt = np.linspace(t.min(), t.max(), 2000)
    ax[0].plot(tt, model(tt, *popt), "-", lw=1, label="fit")
    ax[0].set_xlabel("time  (M)")
    ax[0].set_ylabel("phi at probe")
    ax[0].legend()
    ax[0].set_title(f"omega_R: fit={omega_R:.4f}, hydrogenic={omega_hydro:.4f}")

    ax[1].plot(freqs, spectrum)
    ax[1].axvline(omega_hydro, color="r", ls="--", label="hydrogenic")
    ax[1].set_xlim(0, 3 * args.mu)
    ax[1].set_xlabel("angular frequency")
    ax[1].set_ylabel("|FFT(phi)|")
    ax[1].legend()

    os.makedirs(os.path.dirname(args.out), exist_ok=True)
    fig.tight_layout()
    fig.savefig(args.out, dpi=120)
    print("wrote", args.out)


if __name__ == "__main__":
    main()
