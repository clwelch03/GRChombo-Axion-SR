#!/usr/bin/env python
"""Visualize the omega_R validation (alpha=0.3, a=0.9): HOW each side computes
its number and that they meet.

  (A) NR pipeline: the raw GRChombo probe time series phi(t) at the cloud peak.
  (B) NR measurement: FFT power spectrum of (A) -> peak = omega_R(NR).
  (C) Leaver calculation: |continued-fraction residual f(omega)| on the real
      axis -> the bound state is the root where |f| dips; NR peak overlaid.

Run:  <gwenv>/bin/python validation_viz.py
"""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import mpmath as mp
import leaver

# ---------------------------------------------------------------- parameters
ALPHA, SPIN = 0.3, 0.9
PROBE = "../data_wRtest/phi_probe.dat"
TMIN = 50.0            # skip the initial gauge/seed transient
OUT = "validation_wR_a030.png"

# validated light-mode palette (dataviz reference instance)
SURFACE = "#fcfcfb"; INK = "#0b0b0b"; INK2 = "#52514e"; MUTED = "#898781"
GRID = "#e1e0d9"; BASE = "#c3c2b7"
C_NR = "#2a78d6"     # series 1 (blue):  NR / GRChombo
C_LV = "#008300"     # series 2 (green): Leaver continued fraction

# ------------------------------------------------------------------ NR side
t, phi, Pi = np.loadtxt(PROBE, unpack=True)
sel = t >= TMIN
ts, ps = t[sel], phi[sel]
dt = ts[1] - ts[0]

# Hann-windowed, zero-padded FFT -> omega = 2 pi f
w = ps - ps.mean()
w = w * np.hanning(len(w))
NPAD = 16 * len(w)
F = np.fft.rfft(w, n=NPAD)
om = 2 * np.pi * np.fft.rfftfreq(NPAD, d=dt)
P = np.abs(F) ** 2
band = (om > 0.15) & (om < 0.45)
om_peak = om[band][np.argmax(P[band])]

# --------------------------------------------------------------- Leaver side
w_leaver = leaver.solve(ALPHA, SPIN)          # the actual reference root
om_hyd = ALPHA * (1 - ALPHA**2 / 8)           # hydrogenic estimate

mp.mp.dps = 16                                 # speed: scan only needs doubles
scan = np.linspace(0.27, 0.32, 400)
res = np.array([abs(complex(leaver._cf_residual(mp.mpc(x), ALPHA, SPIN, 1, 1,
                                                2, 500))) for x in scan])
# mask ONLY the branch point at omega = mu, where q = sqrt(mu^2-omega^2) -> 0
# and |f| diverges (c4 ~ 1/q^2). Keep it narrow: the n=3,4,... overtone roots
# (0.2985, 0.29916, ...) crowd just below mu and are real spectrum, not noise.
res[np.abs(scan - ALPHA) < 0.0008] = np.nan
om_n = [ALPHA * (1 - ALPHA**2 / (2 * n * n)) for n in (3, 4)]  # overtone guides

# ------------------------------------------------------------------- figure
fig = plt.figure(figsize=(10.5, 7.2), dpi=150, facecolor=SURFACE)
gs = fig.add_gridspec(2, 2, height_ratios=[1, 1.25], hspace=0.42, wspace=0.28,
                      left=0.09, right=0.97, top=0.86, bottom=0.155)
axA = fig.add_subplot(gs[0, :])
axB = fig.add_subplot(gs[1, 0])
axC = fig.add_subplot(gs[1, 1])

def style(ax):
    ax.set_facecolor(SURFACE)
    ax.grid(True, color=GRID, linewidth=0.6)
    ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(BASE)
    ax.tick_params(colors=MUTED, labelsize=8.5)
    for lbl in ax.get_xticklabels() + ax.get_yticklabels():
        lbl.set_color(INK2)

# (A) probe time series
style(axA)
axA.plot(t, phi, color=C_NR, lw=1.4)
axA.axvspan(0, TMIN, color=GRID, alpha=0.45, zorder=0)
axA.text(TMIN / 2, axA.get_ylim()[1] * 0.0 + phi.max() * 0.86, "transient\n(skipped)",
         ha="center", fontsize=8, color=MUTED)
axA.set_xlim(0, t.max())
axA.set_xlabel("t / M", fontsize=9, color=INK2)
axA.set_ylabel(r"$\phi$ at probe", fontsize=9, color=INK2)
axA.set_title("A · NR (GRChombo): scalar field at the cloud peak — "
              r"$\phi(t)$ oscillates at $\omega_R$",
              fontsize=10, color=INK, loc="left", pad=8)

# (B) FFT spectrum
style(axB)
axB.plot(om[band], P[band] / P[band].max(), color=C_NR, lw=1.8)
axB.axvline(w_leaver.real, color=C_LV, lw=1.6, ls="--")
axB.axvline(om_hyd, color=MUTED, lw=1.2, ls=":")
axB.annotate(f"NR peak\n{om_peak:.5f}", xy=(om_peak, 1.0),
             xytext=(om_peak - 0.075, 0.85), fontsize=8.5, color=INK,
             arrowprops=dict(arrowstyle="-", color=BASE, lw=0.8))
axB.text(w_leaver.real + 0.004, 0.55, f"Leaver\n{w_leaver.real:.5f}",
         fontsize=8.5, color=C_LV)
axB.text(om_hyd + 0.004, 0.24, f"hydrogenic\n{om_hyd:.5f}", fontsize=8,
         color=MUTED)
axB.set_xlim(0.2, 0.4)
axB.set_xlabel(r"$\omega\,M$", fontsize=9, color=INK2)
axB.set_ylabel("FFT power (norm.)", fontsize=9, color=INK2)
axB.set_title("B · NR measurement: FFT of (A)", fontsize=10, color=INK,
              loc="left", pad=8)

# (C) Leaver residual
style(axC)
axC.semilogy(scan, res, color=C_LV, lw=1.8)
axC.axvline(om_peak, color=C_NR, lw=1.6, ls="--")
axC.annotate(f"root = bound state\n{w_leaver.real:.5f}",
             xy=(w_leaver.real, np.nanmin(res) * 1.4),
             xytext=(0.2715, np.nanmin(res) * 12), fontsize=8.5, color=C_LV,
             arrowprops=dict(arrowstyle="-", color=BASE, lw=0.8))
axC.text(om_peak + 0.0015, np.nanmax(res) * 0.25, f"NR peak\n{om_peak:.5f}",
         fontsize=8.5, color=C_NR)
axC.text(0.3035, np.nanmax(res) * 0.5,
         "dips just below $\\omega=\\mu$:\novertone roots $n=3,4,\\ldots$\n"
         "($|f|$ diverges at $\\omega=\\mu$)", fontsize=7.5, color=INK2,
         va="top")
axC.set_xlim(scan[0], scan[-1])
axC.set_xlabel(r"$\omega\,M$ (real axis)", fontsize=9, color=INK2)
axC.set_ylabel(r"$|f(\omega)|$  (boundary-condition residual)", fontsize=9,
               color=INK2)
axC.set_title(r"C · Leaver: $|f(\omega)|$ — bound state = root", fontsize=10,
              color=INK, loc="left", pad=8)
fig.text(0.09, 0.035,
         "Leaver method (panel C): solve Klein-Gordon on Kerr semi-analytically — expand the radial solution as a series about the horizon (Dolan 2007);\n"
         "the coefficients obey a 3-term recurrence "
         r"$\alpha_n a_{n+1}+\beta_n a_n+\gamma_n a_{n-1}=0$, and the residual "
         r"$f(\omega)=\beta_0-\alpha_0\gamma_1/(\beta_1-\alpha_1\gamma_2/(\beta_2-\ldots))$ "
         "vanishes\nonly where the ingoing-at-horizon and decaying-at-infinity boundary conditions are simultaneously satisfiable — i.e. at the eigenfrequencies. "
         "The green curve is $|f|$ scanned along real $\\omega$; each sharp dip is a bound state.",
         fontsize=8, color=INK2, va="bottom")

dpc = (om_peak - w_leaver.real) / w_leaver.real * 100
fig.suptitle(r"$\omega_R$ validation, $|211\rangle$ cloud on Kerr "
             f"(α={ALPHA}, a={SPIN}):  NR {om_peak:.5f} vs Leaver "
             f"{w_leaver.real:.5f}  ({dpc:+.2f}%)",
             fontsize=12, color=INK, x=0.09, ha="left")
fig.text(0.09, 0.905, "Two independent calculations of the same eigenfrequency: "
         "a 3+1D GRChombo evolution (blue) and the Dolan continued-fraction "
         "method (green).", fontsize=9, color=INK2)

fig.savefig(OUT, facecolor=SURFACE)
print(f"wrote {OUT};  NR peak={om_peak:.6f}, Leaver={w_leaver.real:.6f}, "
      f"diff={dpc:+.3f}%")
