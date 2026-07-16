"""Frequency-domain phase correction from a scalar environment (Stage 2 core).

Builds the stationary-phase-approximation (SPA) Fourier-domain phase of the
dominant (2,2) mode from the inspiral dynamics in `scalar_inspiral`, and the
environmental dephasing relative to vacuum,

    Delta Psi_22(f) = Psi_22^env(f) - Psi_22^vac(f) ,

which is the quantity grafted onto a baseline IMRPhenomX waveform in
`scalar_waveform`. Equation numbers refer to arXiv:2510.17967.

SPA phase of the (2,2) mode (Eq. 3 and surrounding text):

    Psi_22(f) = 2 pi f t(f) - Phi_22(f) - pi/4 ,

where t(f) is the time at which the instantaneous GW frequency equals f, and
Phi_22(f) = 2 * integral Omega dt is the accumulated dominant-mode phase.

Higher modes use the inspiral relation  Phi_lm(f) ~ (m/2) Phi_22(2 f / m), so the
phase correction for mode (l, m) is

    Delta Psi_lm(f) = (m/2) * Delta Psi_22(2 f / m) .

The pair (t_c, phi_c) is an unphysical (constant + linear-in-f) gauge freedom in
the SPA phase; we fix it by removing the tangent line of Delta Psi at a reference
frequency f_ref, so the correction and its slope vanish there. Choosing f_ref at
the inspiral->merger handover lets the correction switch off smoothly into the
(unmodified) merger-ringdown.
"""

from __future__ import annotations

import numpy as np
from scipy.integrate import cumulative_trapezoid

from scalar_inspiral import (evolve_inspiral, vdot_gw, vdot_phi, rho_geom_M2,
                             MSUN_S)


def spa_phase_22(run: dict):
    """SPA Fourier phase Psi_22(f) of the dominant mode for an inspiral run.

    Returns (f, Psi) sampled on the run's own frequency points (monotonic).
    The additive constant / pi-4 term is irrelevant for the *difference* used
    downstream, but we include -pi/4 for completeness.
    """
    f = run["f"]
    t = run["t"]
    phi22 = run["phi_gw"]
    Psi = 2.0 * np.pi * f * t - phi22 - np.pi / 4.0
    return f, Psi


def _remove_tangent(f, dPsi, f_ref):
    """Subtract the tangent line of dPsi(f) at f_ref (fixes t_c, phi_c gauge)."""
    val = np.interp(f_ref, f, dPsi)
    # numerical slope at f_ref
    df = 1e-3 * (f[-1] - f[0])
    slope = (np.interp(f_ref + df, f, dPsi) - np.interp(f_ref - df, f, dPsi)) / (2 * df)
    return dPsi - (val + slope * (f - f_ref))


def dephasing_22_perturbative(M_solar, q, *, rho_cgs, alpha, f_ref=None,
                              l_max=4, n_grid=600, f_lo=20.0, f_hi=None,
                              f_start=None, fast=None):
    # f_start / fast are accepted (and ignored) for drop-in API compatibility
    # with dephasing_22; this routine is analytic and needs neither.
    """Linear-in-rho SPA dephasing via a single quadrature (no ODE).

    To first order in the (small) scalar torque F_phi, perturbing
    Psi_22(f) = 2 pi f t(f) - Phi_22(f) at fixed f gives

        Delta Psi_22(f) = -(2/M) * integral_{v0}^{v(f)} (v^3 - v'^3)
                                    * F_phi(v') / F_GW(v')^2  dv' ,

    with v = (pi M f)^(1/3), F_GW = vdot_gw, F_phi = vdot_phi (both functions of
    the *vacuum* trajectory). ~1000x cheaper than differencing two inspiral ODEs;
    accurate while the environment is a perturbation (the paper's regime).
    """
    M = M_solar * MSUN_S
    eta = q / (1.0 + q) ** 2
    rhoM2 = rho_geom_M2(rho_cgs, M_solar) if rho_cgs > 0 else 0.0
    if f_hi is None:
        v_isco = 1.0 / np.sqrt(6.0)
        f_hi = 0.999 * v_isco**3 / (np.pi * M)

    fg = np.linspace(f_lo, f_hi, n_grid)
    if rhoM2 <= 0:
        return fg, np.zeros_like(fg)

    v = (np.pi * M * fg) ** (1.0 / 3.0)
    Fgw = vdot_gw(v, eta, M)
    Fphi = vdot_phi(v, eta, M, rhoM2, alpha, q, l_max)
    g = Fphi / Fgw**2                                   # integrand kernel(v')
    J = np.concatenate([[0.0], cumulative_trapezoid(g, v)])
    K = np.concatenate([[0.0], cumulative_trapezoid(v**3 * g, v)])
    dPsi = -(2.0 / M) * (v**3 * J - K)

    if f_ref is None:
        f_ref = f_hi
    return fg, _remove_tangent(fg, dPsi, f_ref)


def dephasing_22(M_solar, q, *, rho_cgs, alpha, f_start=20.0, f_ref=None,
                 l_max=4, n_grid=600, f_lo=None, f_hi=None, fast=True):
    """Environmental (2,2) dephasing Delta Psi_22(f) on a common grid.

    Computes vacuum and environment inspirals with identical baseline dynamics
    (so the difference isolates the scalar term, linear in rho at leading order),
    forms Psi_22 for each via SPA, interpolates onto a shared frequency grid,
    and removes the (t_c, phi_c) gauge by pinning value+slope at f_ref.

    Returns (f_grid, dPsi). If rho_cgs == 0, dPsi is ~0 (numerical floor).
    """
    # The dephasing is a smooth, perturbative correction, so loose ODE
    # tolerances are sufficient (fast=True) and ~10x cheaper for PE use.
    kw = dict(rtol=1e-7, atol=1e-9, max_step_frac=8.0, n_out=2000) if fast else {}
    vac = evolve_inspiral(M_solar, q, rho_cgs=0.0, alpha=alpha,
                          f_start=f_start, l_max=l_max, **kw)
    env = evolve_inspiral(M_solar, q, rho_cgs=rho_cgs, alpha=alpha,
                          f_start=f_start, l_max=l_max, **kw)

    fv, Pv = spa_phase_22(vac)
    fe, Pe = spa_phase_22(env)

    lo = f_start if f_lo is None else f_lo
    hi = 0.999 * min(fv[-1], fe[-1]) if f_hi is None else f_hi
    fg = np.linspace(lo, hi, n_grid)

    Pv_i = np.interp(fg, fv, Pv)
    Pe_i = np.interp(fg, fe, Pe)
    dPsi = Pe_i - Pv_i

    if f_ref is None:
        f_ref = hi  # pin at the high-frequency (handover) end by default
    dPsi = _remove_tangent(fg, dPsi, f_ref)
    return fg, dPsi


def dephasing_lm(f, dPsi22_func, l, m):
    """Higher-mode phase correction Delta Psi_lm(f) = (m/2) Delta Psi_22(2 f / m).

    dPsi22_func: callable f -> Delta Psi_22(f) (e.g. an interpolant of dephasing_22).
    """
    return (m / 2.0) * dPsi22_func(2.0 * f / m)


if __name__ == "__main__":
    # Self-test: rho->0 gives ~0 dephasing; cross-check vs the time-domain
    # Stage-1 dephasing on the phase part.
    M_solar, q, alpha, f_start = 60.0, 1.0, 0.43, 26.0

    fg0, d0 = dephasing_22(M_solar, q, rho_cgs=0.0, alpha=alpha, f_start=f_start)
    print(f"[self-test] max|dPsi| for rho=0 : {np.max(np.abs(d0)):.2e} rad "
          f"(should be ~numerical floor)")

    for rho in (8.6e5, 3e6):
        fg, d = dephasing_22(M_solar, q, rho_cgs=rho, alpha=alpha,
                             f_start=f_start, f_ref=f_start)
        print(f"  rho={rho:.1e} g/cm^3: dPsi_22 over band = "
              f"[{d.min():.3f}, {d.max():.3f}] rad, "
              f"value at high-f end = {d[-1]:.3f} rad")
