#!/usr/bin/env python
"""Reconstruct the TRUE bound-state radial profile R(r) from the Leaver series
and compare it to the hydrogenic seed used in InitialAxionData.

At the eigenfrequency omega (from leaver.solve), the radial solution is
    R(r) = (r-r+)^{-i sigma} (r-r-)^{i sigma + chi - 1} e^{qr}
           * sum_n a_n [(r-r+)/(r-r-)]^n                    (Dolan 2007, eq 33)
with the coefficient ratios given stably by the continued fraction
    a_{n+1}/a_n = -gamma_{n+1} / (beta_{n+1} - alpha_{n+1} gamma_{n+2}/(...)).
(Forward recurrence would admix the dominant solution; the CF ratio is the
minimal-solution ratio by construction.)

Outputs:
  * eigenfunction_a030.png — |R|, Re R vs the hydrogenic profile r e^{-r/2a0}
  * the normalized overlap |<R_hyd|R>|^2: (1 - overlap) estimates the
    contamination fraction the hydrogenic seed injects — the source of the
    beat wobble seen in the E_nlm analysis and the cloud movie.

Notes/caveats (prototype): r is the Boyer-Lindquist radius and the phase
factor (r-r+)^{-i sigma} encodes the ingoing near-horizon behaviour in BL
slicing; mapping to the code's quasi-isotropic puncture slice matters near the
horizon but not for the bulk profile that dominates the overlap.

Run (gwenv): gwenv/bin/python leaver_eigenfunction.py [--alpha 0.3] [--a 0.9]
"""
import argparse

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import mpmath as mp

import leaver

SURFACE = "#fcfcfb"; INK = "#0b0b0b"; INK2 = "#52514e"; MUTED = "#898781"
GRID = "#e1e0d9"; BASE = "#c3c2b7"
C_TRUE = "#008300"; C_HYD = "#2a78d6"


def series_coeffs(omega, alpha, a, l, m, Nmax):
    """a_0..a_Nmax via the stable CF ratios (minimal solution)."""
    Lam = l * (l + 1)
    c0, c1, c2, c3, c4 = leaver._coeffs(omega, alpha, a, m, l, Lam)
    A = lambda n: n * n + (c0 + 1) * n + c0
    B = lambda n: -2 * n * n + (c1 + 2) * n + c3
    G = lambda n: n * n + (c2 - 3) * n + c4
    # tail ratios r_n = a_{n+1}/a_n, backward from a deep start
    deep = 4 * Nmax
    r = mp.mpf(0)
    ratios = {}
    for n in range(deep, 0, -1):
        r = -G(n) / (B(n) + A(n) * r)
        if n <= Nmax:
            ratios[n - 1] = r          # a_n/a_{n-1} stored at index n-1
    coeffs = [mp.mpf(1)]
    for n in range(Nmax):
        coeffs.append(coeffs[-1] * ratios[n])
    return coeffs


def R_of_r(rr, omega, alpha, a, coeffs, m=1):
    """Evaluate the Leaver ansatz at BL radius rr (mpmath complex).

    ``m`` is explicit because the horizon frequency in the radial prefactor is
    mode-dependent.  The default preserves the historical m=1 callers.
    """
    mu = alpha
    b = mp.sqrt(1 - a * a)
    rp, rm = 1 + b, 1 - b
    wc = a * m / (2 * rp)
    q = mp.sqrt(mu * mu - omega * omega)
    if mp.re(q) > 0:
        q = -q
    sigma = 2 * rp * (omega - wc) / (rp - rm)
    chi = (mu * mu - 2 * omega * omega) / q
    u = (rr - rp) / (rr - rm)
    s = mp.mpf(0)
    un = mp.mpf(1)
    for c in coeffs:
        s += c * un
        un *= u
    I = mp.mpc(0, 1)
    pref = (rr - rp) ** (-I * sigma) * (rr - rm) ** (I * sigma + chi - 1) \
        * mp.e ** (q * rr)
    return pref * s


def ingoing_phase(rr, omega, a, m=1):
    """Phase that maps the Boyer-Lindquist radial function R_BL(r) to the
    ingoing Kerr-Schild (horizon-penetrating) one, R_in = exp(i w r_* - i m Phi) R_BL.

    From psi = e^{-i w t} R_BL = e^{-i w v} [e^{i w r_*} R_BL] with the ingoing
    time v = t + r_*, and phi_KS = phi + Phi with Phi = int a/Delta dr:
        r_* = r + (2 r+/(r+ - r-)) ln(r-r+) - (2 r-/(r+ - r-)) ln(r-r-)
        Phi =        (a /(r+ - r-)) [ ln(r-r+) - ln(r-r-) ]
    (M=1, Delta=(r-r+)(r-r-)). The (r-r+) parts of r_* and Phi exactly cancel
    the BL near-horizon factor (r-r+)^{-i sigma}, so R_in is finite at r+.
    NB w is COMPLEX, so this rescales |R| by exp(-Im(w) r_*) as well as rotating
    the phase -- the physical difference between the BL and ingoing profiles."""
    b = mp.sqrt(1 - a * a)
    rp, rm = 1 + b, 1 - b
    I = mp.mpc(0, 1)
    rstar = rr + (2 * rp / (rp - rm)) * mp.log(rr - rp) \
        - (2 * rm / (rp - rm)) * mp.log(rr - rm)
    Phi = a / (rp - rm) * (mp.log(rr - rp) - mp.log(rr - rm))
    return mp.e ** (I * omega * rstar - I * m * Phi)


def dump_table(alpha, a, omega, coeffs, r0, rmax, ngrid, path,
               kerr_schild=False):
    """Write a uniform-in-r_BL table of the (energy-normalized) complex radial
    eigenfunction R(r) for the C++ initial-data seed.

    Normalization: the shape is scaled to A=1 so that its radial energy
        int |R|^2 r^2 dr   (over the tabulated range)
    equals that of the hydrogenic seed R_hyd = r e^{-r/2a0} at unit amplitude,
    i.e. int r^4 e^{-r/a0} dr. The C++ side multiplies by the run's
    scalar_amplitude, so the eigenmode and hydrogenic A/B runs carry the SAME
    cloud energy (=> comparable E_cloud and flux magnitudes). Frequency and
    growth RATE are amplitude-independent, so this choice only fixes overall
    scale / linear-regime headroom.

    File format (whitespace-delimited, '#' lines are comments the reader skips):
        # human-readable provenance
        N  r0  dr  E_nlm  Gamma_nlm  alpha  a
        ReR[0] ImR[0]
        ...            (N rows, R at r_BL = r0 + i*dr, energy-normalized, A=1)
    """
    rs = np.linspace(r0, rmax, ngrid)
    dr = rs[1] - rs[0]
    R = np.array([complex(R_of_r(mp.mpf(x), omega, alpha, a, coeffs))
                  for x in rs])

    # horizon-penetrating (ingoing Kerr-Schild) seed: multiply by the ingoing
    # phase so R is regular at r+. Applied BEFORE normalization so the seeded
    # cloud energy is controlled (the phase rescales |R| for a complex omega).
    if kerr_schild:
        ph = np.array([complex(ingoing_phase(mp.mpf(x), omega, a)) for x in rs])
        R = R * ph

    # energy normalization (measure r^2 dr), matched to the hydrogenic seed
    a0 = 1.0 / alpha**2
    wgt = rs**2
    E_true = np.trapezoid(np.abs(R) ** 2 * wgt, rs)          # int |R_raw|^2 r^2 dr
    E_hyd = np.trapezoid(rs**4 * np.exp(-rs / a0), rs)       # int r^4 e^{-r/a0} dr
    s0 = np.sqrt(E_hyd / E_true)
    R = R * s0

    slice_name = "ingoing Kerr-Schild R_in(r), regular at r+" if kerr_schild \
        else "Boyer-Lindquist R(r_BL)"
    with open(path, "w") as f:
        f.write(f"# Leaver |211> radial eigenfunction, {slice_name}, "
                f"energy-normalized to hydrogenic seed at A=1\n")
        f.write(f"# alpha={alpha} a={a} E_nlm={omega.real:.10f} "
                f"Gamma_nlm={omega.imag:.6e} r0={r0} rmax={rmax} N={ngrid}\n")
        f.write(f"# columns: Re_R  Im_R   (uniform grid r_BL = r0 + i*dr)\n")
        f.write(f"{ngrid} {r0:.10f} {dr:.12f} {omega.real:.10f} "
                f"{omega.imag:.6e} {alpha:.10f} {a:.10f}\n")
        for z in R:
            f.write(f"{z.real:.10e} {z.imag:.10e}\n")
    print(f"wrote {path}: {ngrid} rows, r_BL in [{r0}, {rmax}], "
          f"dr={dr:.4f}, norm scale s0={s0:.4e}")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--alpha", type=float, default=0.3)
    ap.add_argument("--a", type=float, default=0.9)
    ap.add_argument("--N", type=int, default=800, help="series terms")
    ap.add_argument("--rmax", type=float, default=90.0)
    ap.add_argument("--dump-table", metavar="PATH", default=None,
                    help="also write a uniform-r_BL (Re R, Im R) table for the "
                         "C++ eigenmode seed")
    ap.add_argument("--table-r0", type=float, default=None,
                    help="inner r_BL of the table (default: r_plus)")
    ap.add_argument("--table-rmax", type=float, default=140.0,
                    help="outer r_BL of the table (should exceed box corner)")
    ap.add_argument("--table-N", type=int, default=2000,
                    help="number of grid points in the table")
    ap.add_argument("--kerr-schild", action="store_true",
                    help="dump the ingoing Kerr-Schild (horizon-penetrating) "
                         "radial function R_in(r), regular at r+, instead of "
                         "the Boyer-Lindquist one")
    args = ap.parse_args()

    mp.mp.dps = 25
    alpha, a = args.alpha, args.a
    w = leaver.solve(alpha, a)
    print(f"eigenfrequency: omega = {w.real:.6f} + {w.imag:.2e} i")
    wm = mp.mpc(w.real, w.imag)

    coeffs = series_coeffs(wm, alpha, a, 1, 1, args.N)
    # truncation check: last term's relative size at the largest u
    b = np.sqrt(1 - a * a); rp, rmn = 1 + b, 1 - b
    umax = (args.rmax - rp) / (args.rmax - rmn)
    tail = abs(complex(coeffs[-1])) * umax ** args.N
    print(f"series tail estimate at r={args.rmax}: {tail:.2e} (want <<1)")

    if args.dump_table is not None:
        # For KS, start just OUTSIDE r+ so the ingoing phase (log(r-r+)) is
        # finite; the region r<r0 is clamped by the C++ reader and lies inside
        # the horizon (causally disconnected from the exterior flux measurement).
        default_r0 = float(rp) + (0.02 if args.kerr_schild else 0.0)
        table_r0 = args.table_r0 if args.table_r0 is not None else default_r0
        # convergence guard at the OUTER table radius (u closest to 1 there)
        u_end = (args.table_rmax - float(rp)) / (args.table_rmax - float(rmn))
        tail_end = abs(complex(coeffs[-1])) * u_end ** args.N
        print(f"series tail estimate at table rmax={args.table_rmax}: "
              f"{tail_end:.2e} (want <<1)")
        dump_table(alpha, a, wm, coeffs, table_r0, args.table_rmax,
                   args.table_N, args.dump_table, kerr_schild=args.kerr_schild)

    rs = np.linspace(rp + 0.15, args.rmax, 260)
    R = np.array([complex(R_of_r(mp.mpf(x), wm, alpha, a, coeffs)) for x in rs])

    # hydrogenic seed profile (n=2, l=1): r e^{-r/(2 a0)}
    a0 = 1.0 / alpha**2
    H = rs * np.exp(-rs / (2 * a0))

    # normalize both to unit L2 norm with measure r^2 dr, compare
    wgt = rs**2
    nrm = lambda f: f / np.sqrt(np.trapezoid(np.abs(f) ** 2 * wgt, rs))
    Rn, Hn = nrm(R), nrm(H)
    # optimal global phase for overlap
    ov = np.trapezoid(np.conj(Hn) * Rn * wgt, rs)
    overlap = np.abs(ov) ** 2
    print(f"|<hydrogenic|true>|^2 = {overlap:.4f}  "
          f"-> contamination fraction ~ {1-overlap:.3%}")

    # ---- figure
    fig, ax = plt.subplots(figsize=(7.2, 4.6), dpi=150, facecolor=SURFACE)
    ax.set_facecolor(SURFACE)
    ax.grid(True, color=GRID, linewidth=0.6); ax.set_axisbelow(True)
    for s_ in ("top", "right"):
        ax.spines[s_].set_visible(False)
    for s_ in ("left", "bottom"):
        ax.spines[s_].set_color(BASE)
    ax.tick_params(colors=MUTED, labelsize=8.5)

    phase = np.exp(-1j * np.angle(ov))       # align R's global phase to H
    ax.plot(rs, np.abs(Rn), color=C_TRUE, lw=2, label=r"true $|R(r)|$ (Leaver series)")
    ax.plot(rs, np.real(Rn * phase), color=C_TRUE, lw=1.1, ls="--",
            label=r"true $\mathrm{Re}\,R$ (phase-aligned)")
    ax.plot(rs, Hn, color=C_HYD, lw=2, ls=":",
            label=r"hydrogenic seed $\propto r\,e^{-r/2a_0}$")
    ax.axvline(2 * a0, color=MUTED, lw=1, ls=":")
    ax.text(2 * a0 + 1, ax.get_ylim()[1] * 0.05, r"$2a_0$", fontsize=8,
            color=MUTED)
    ax.set_xlabel(r"$r_{\rm BL}\,/\,M$", fontsize=10, color=INK2)
    ax.set_ylabel("radial profile (unit norm)", fontsize=10, color=INK2)
    ax.legend(fontsize=8.5, frameon=False, labelcolor=INK2)
    ax.set_title(rf"$|211\rangle$ radial profile, $\alpha={alpha}$, $a={a}$: "
                 rf"overlap$^2$ = {overlap:.3f} "
                 rf"(contamination $\approx$ {(1-overlap)*100:.1f}%)",
                 fontsize=10.5, color=INK, loc="left", pad=10)
    out = f"eigenfunction_a{int(alpha*100):03d}.png"
    fig.savefig(out, facecolor=SURFACE, bbox_inches="tight")
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
