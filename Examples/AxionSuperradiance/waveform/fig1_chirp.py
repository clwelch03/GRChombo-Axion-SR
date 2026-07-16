"""Faithful reproduction of Fig. 1 of arXiv:2510.17967 -- the f(t) chirp track.

Unlike `demo_chirp.py` (which integrates only the leading-order PN inspiral ODE
and stops at ISCO), this builds the *full* IMRPhenomX waveform through merger and
ringdown for the vacuum baseline, then applies the physical time shift the scalar
cloud induces, so the accelerated chirp is shown all the way to merger.

Method
------
1. Vacuum f(t) track from the full IMR waveform, via the stationary-phase
   time-frequency relation  t(f) = (1/2pi) dPsi(f)/df ,  with
   Psi(f) = -unwrap(arg h_+(f)).  This gives the correct merger-ringdown shape.

2. The scalar cloud advances the inspiral. Its SPA time shift is
       Delta t(f) = (1/2pi) d(Delta Psi_22)/df ,
   where Delta Psi_22 is the inspiral dephasing, gauge-pinned at the *start*
   frequency (value + slope = 0 there) so the two chirps coincide early and the
   cloud pulls the merger to earlier t -- exactly the Fig. 1 picture. Above ISCO
   the inspiral model no longer applies, so Delta t is frozen at its ISCO value:
   the merger-ringdown is rigidly time-shifted by the accumulated advance.

3. Scalar track:  t_scalar(f) = t_vac(f) + Delta t(f).

Note this is a *different gauge choice* from the PE waveform model in
`scalar_waveform.py`, which pins the correction at ISCO and windows it off (so
merger-ringdown stays put and the net time shift is absorbed into the marginalized
t_c). Both describe the same physics; this one is the right visualization for the
f(t) chirp, that one is the right model for parameter estimation.

Curves plotted (mirrors paper Fig. 1, minus the NR run we don't have yet):
    IMRPhenomXP          -- vacuum baseline               (blue, solid)
    IMRPhenomXP_Scalar   -- baseline + scalar dephasing   (red, dashed)

Run with the gwenv interpreter (needs LALSuite), from inside waveform/:
  /global/scratch/projects/pc_heptheory/clwelch/software/envs/gwenv/bin/python \
      fig1_chirp.py
"""

from __future__ import annotations

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.signal import savgol_filter

from scalar_inspiral import MSUN_S
from scalar_waveform import baseline_fd_polarizations
from scalar_phase import dephasing_22_perturbative


def vacuum_freq_track(freqs, hp, *, f_lo, f_hi, amp_frac=1e-2, smooth=201):
    """Instantaneous time-frequency track t(f) from an FD polarization h_+(f).

    t(f) = (1/2pi) dPsi/df with Psi = -unwrap(arg h_+), restricted to the band
    [f_lo, f_hi] where the amplitude is above amp_frac * max.
    """
    amp = np.abs(hp)
    Psi = -np.unwrap(np.angle(hp))
    win = min(smooth, (len(Psi) // 2) * 2 - 1)
    if win >= 5:
        Psi = savgol_filter(Psi, win, 3)
    df = freqs[1] - freqs[0]
    t = np.gradient(Psi, df) / (2.0 * np.pi)
    keep = (freqs >= f_lo) & (freqs <= f_hi) & (amp > amp_frac * amp.max())
    return freqs[keep], t[keep]


def scalar_time_shift(f_grid, M_solar, q, *, rho_cgs, alpha, f_start):
    """Delta t(f) [s] the scalar cloud adds, on the vacuum-track frequencies.

    Delta t = (1/2pi) d(Delta Psi_22)/df, with Delta Psi_22 pinned at f_start and
    frozen (held constant) above ISCO. Delta t(f_start) = 0.
    """
    M = M_solar * MSUN_S
    f_isco = (1.0 / np.sqrt(6.0)) ** 3 / (np.pi * M)
    fg, dPsi = dephasing_22_perturbative(
        M_solar, q, rho_cgs=rho_cgs, alpha=alpha, f_ref=f_start,
        f_lo=f_start, f_hi=0.999 * f_isco, n_grid=1500)
    dt_insp = np.gradient(dPsi, fg) / (2.0 * np.pi)   # SPA time shift on [f_start, f_isco]

    dt = np.interp(f_grid, fg, dt_insp,
                   left=0.0, right=dt_insp[-1])        # freeze above ISCO
    dt[f_grid < f_start] = 0.0
    return dt, f_isco


def main():
    # Paper Fig. 1 NR config: equal-mass M=60 Msun, alpha=0.43.
    m1, m2, alpha = 30.0, 30.0, 0.43
    f_min, f_start, f_top = 20.0, 26.0, 280.0
    deltaF = 0.02
    M_solar, q = m1 + m2, 1.0

    # The ionization torque samples the LOCAL density at the binary. The paper's
    # 8.6e5 g/cm^3 is the *asymptotic* value at the box boundary; a "monopole
    # overdense structure" forms around the binary, so the effective near-binary
    # density is several times larger. Feeding the boundary value under-drives
    # the torque (~11 ms advance); the near-binary density (~5e6) reproduces the
    # ~60 ms advance seen in Fig. 1.
    scalar_runs = [
        (8.6e5, dict(color="orange", ls=":", lw=1.8),
         r"$\rho_\phi=8.6\times10^5$ (asymptotic / box boundary)"),
        (5.0e6, dict(color="red", ls="--", lw=2.0),
         r"$\rho_\phi=5\times10^6$ (effective, near binary)"),
    ]

    freqs, hp_v, _ = baseline_fd_polarizations(
        m1, m2, deltaF=deltaF, f_min=f_min, f_max=512.0,
        approximant="IMRPhenomXAS")

    f_v, t_v = vacuum_freq_track(freqs, hp_v, f_lo=f_start, f_hi=f_top)
    t_v = t_v - np.interp(f_start, f_v, t_v)           # align t=0 at f_start

    fig, ax = plt.subplots(figsize=(8, 3.2))
    ax.plot(t_v, f_v, color="blue", lw=2.0, label="IMRPhenomXP (vacuum)")
    t_merge_v = t_v[np.argmax(f_v)]
    print(f"  vacuum merger: {t_merge_v*1e3:.1f} ms")

    for rho, style, lab in scalar_runs:
        dt, f_isco = scalar_time_shift(
            f_v, M_solar, q, rho_cgs=rho, alpha=alpha, f_start=f_start)
        t_s = t_v + dt
        ax.plot(t_s, f_v, label="IMRPhenomXP_Scalar, " + lab, **style)
        adv = (t_merge_v - t_s[np.argmax(f_v)]) * 1e3
        print(f"  rho={rho:.1e}: merger advance {adv:.1f} ms")

    ax.set_xlabel("t [s]")
    ax.set_ylabel("f(t) [Hz]")
    ax.set_ylim(25, 270)
    ax.set_xlim(left=0)
    ax.set_title(rf"$M={M_solar:.0f}\,M_\odot$, $q=1$, $\alpha={alpha}$   "
                 rf"(f_ISCO $\approx${f_isco:.0f} Hz)")
    ax.legend(fontsize=8, loc="upper left")
    ax.grid(alpha=0.3)
    fig.tight_layout()

    out = "fig1_chirp.png"
    fig.savefig(out, dpi=140)
    print(f"[plot] wrote {out}")


if __name__ == "__main__":
    main()
