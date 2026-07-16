"""Extract the GW chirp f(t) from a GRChombo Weyl4 (2,2) extraction file.

The BinaryBHScalar NR run (Examples/BinaryBHScalar) writes the (2,2) Newman-
Penrose scalar psi4 on extraction spheres to data_insp/Weyl4_mode_22.dat. The
instantaneous (2,2) GW frequency is the rate of change of the psi4 phase,

    f_GW(t) = (1 / 2pi) d/dt arg(psi4_22(t)) ,

which for an inspiral rises with time -- the chirp. This is the NR analogue of
the model f(t) tracks in fig1_chirp.py, and eventually goes into the same
injection-recovery comparison (arXiv:2510.17967 Fig. 1).

Conventions: geometric code units (total mass M = 1). To convert to physical
units we scale by the detector-frame total mass M_phys (default 60 Msun, the
paper's Fig. 1 value): 1 code time unit = G M_phys / c^3 seconds.

Early data (retarded time t - r <~ 0) is contaminated by initial-data "junk"
radiation and gauge transients; the clean chirp only appears after the junk
leaves the extraction sphere (t >~ r). We mark that on the plot.

Run with the grviz env python:
  /global/.../envs/grviz/bin/python nr_chirp.py \
      --file ../../BinaryBHScalar/data_insp/Weyl4_mode_22.dat
"""

from __future__ import annotations

import argparse
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

MSUN_S = 4.925490947e-6  # G Msun / c^3 in seconds


def load_mode(path, radius_index=1):
    """Load a GRChombo Weyl4 mode file.

    Two header lines; then columns: time, then (Re, Im) for each extraction
    radius. radius_index selects which radius (0 = first, 1 = second, ...).
    Returns (t, psi4_complex, radius).
    """
    # parse the "r = ..." header line to recover the radii
    radii = []
    with open(path) as f:
        f.readline()  # "# time  integral Re  integral Im ..."
        hdr = f.readline()  # "# r =  50.0  50.0  70.0  70.0 ..."
    toks = [tok for tok in hdr.replace("#", "").split() if tok not in ("r", "=")]
    vals = [float(x) for x in toks]
    radii = vals[::2]  # Re/Im repeat the radius, take every other

    data = np.loadtxt(path, comments="#")
    t = data[:, 0]
    re = data[:, 1 + 2 * radius_index]
    im = data[:, 2 + 2 * radius_index]
    return t, re + 1j * im, radii[radius_index]


def bandpass_psi4(t, psi4, f_lo, f_hi):
    """Band-pass the complex (2,2) psi4 around its dominant chirp band and return
    the cleaned complex signal. The (2,2) mode rotates at a single sign of
    frequency (negative in the numpy FFT convention here); we keep only the band
    [f_lo, f_hi] on that dominant side, zeroing the low-frequency leakage and the
    high-frequency numerical noise. f_lo, f_hi in cycles/M.
    """
    dt = np.median(np.diff(t))
    freq = np.fft.fftfreq(len(psi4), dt)
    P = np.fft.fft(psi4)
    # dominant rotation sense = sign of the largest spectral peak
    sign = np.sign(freq[np.argmax(np.abs(P))])
    keep = (np.sign(freq) == sign) & (np.abs(freq) >= f_lo) & (np.abs(freq) <= f_hi)
    return np.fft.ifft(np.where(keep, P, 0.0))


def chirp_from_psi4(t, psi4, f_lo, f_hi, smooth=15):
    """Instantaneous (2,2) GW frequency f(t) [cycles/M] from the band-passed
    psi4 phase, plus the (band-limited) amplitude envelope."""
    z = bandpass_psi4(t, psi4, f_lo, f_hi)
    phase = np.unwrap(np.angle(z))
    f = np.abs(np.gradient(phase, t) / (2.0 * np.pi))
    if smooth > 2 and len(f) > smooth:
        k = np.ones(smooth) / smooth
        f = np.convolve(f, k, mode="same")
    return f, np.abs(z)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--file", default="../../BinaryBHScalar/data_insp/Weyl4_mode_22.dat")
    ap.add_argument("--radius-index", type=int, default=1, help="0=inner, 1=outer")
    ap.add_argument("--mass", type=float, default=60.0, help="M_phys [Msun]")
    ap.add_argument("--band-hz", type=float, nargs=2, default=[18.0, 80.0],
                    help="band-pass window [f_lo f_hi] in Hz around the chirp")
    ap.add_argument("--edge", type=float, default=40.0,
                    help="M to trim from each end (filter edge artifacts)")
    ap.add_argument("--amp-frac", type=float, default=0.3,
                    help="mask f(t) where |h22| below this fraction of its max")
    ap.add_argument("--out", default="nr_chirp.png")
    args = ap.parse_args()

    sec_per_M = args.mass * MSUN_S
    t, psi4, r = load_mode(args.file, args.radius_index)

    # work on the post-junk segment only (t > r); a Tukey window tames FFT edges
    seg = t > r
    ts, ps = t[seg], psi4[seg]
    from scipy.signal import windows
    ps = ps * windows.tukey(len(ps), alpha=0.15)

    f_lo, f_hi = (args.band_hz[0] * sec_per_M, args.band_hz[1] * sec_per_M)
    f_code, amp = chirp_from_psi4(ts, ps, f_lo, f_hi)
    f_hz = f_code / sec_per_M
    t_ret = ts - r

    # trim filter edge artifacts, and mask where the amplitude is too low for the
    # phase (hence f) to be meaningful -- the weak early-inspiral / junk-tail dip
    good = (t_ret > t_ret[0] + args.edge) & (t_ret < t_ret[-1] - args.edge)
    reliable = good & (amp > args.amp_frac * amp[good].max())
    print(f"[nr_chirp] file={args.file}  extraction r={r:.0f} M  rows={len(t)}")
    print(f"  clean+trimmed retarded-time span: "
          f"[{t_ret[good][0]:.0f}, {t_ret[good][-1]:.0f}] M")
    print(f"  f_GW (amplitude-reliable) start: {f_hz[reliable][0]:.1f} Hz   "
          f"end: {f_hz[reliable][-1]:.1f} Hz   "
          f"({'RISING chirp' if f_hz[reliable][-1] > f_hz[reliable][0] else 'not rising'})")

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(8, 5), sharex=True,
                                   gridspec_kw=dict(height_ratios=[2, 1]))
    f_masked = np.where(reliable, f_hz, np.nan)
    ax1.plot(t_ret[good], np.where(good, f_hz, np.nan)[good], color="0.8", lw=1.0,
             label="amplitude-starved (unreliable)")
    ax1.plot(t_ret[good], f_masked[good], color="crimson", lw=2.0,
             label="reliable chirp")
    ax1.axhline(26.0, color="k", ls=":", lw=1, alpha=0.6, label="26 Hz (paper start)")
    ax1.set_ylabel(r"$f_{\rm GW}(t)$ [Hz]")
    ax1.set_ylim(0, 40)
    ax1.set_title(rf"NR (2,2) chirp (vacuum) — $r={r:.0f}\,M$, $M={args.mass:.0f}\,M_\odot$, "
                  rf"max_level=7")
    ax1.legend(fontsize=8, loc="upper left")
    ax1.grid(alpha=0.3)

    ax2.plot(t_ret[good], amp[good], color="navy", lw=1.5)
    ax2.set_xlabel(r"retarded time $t - r$  [M]")
    ax2.set_ylabel(r"$|h_{22}|$")
    ax2.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(args.out, dpi=140)
    print(f"[plot] wrote {args.out}")


if __name__ == "__main__":
    main()
