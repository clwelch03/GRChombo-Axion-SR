"""Semi-analytic inspiral waveform model for compact binaries in scalar
(ultralight-boson) environments.

Reproduces the core of the model in Roy, Vicente, Aurrekoetxea, Clough &
Ferreira, "Scalar fields around black hole binaries in LIGO-Virgo-KAGRA"
(arXiv:2510.17967). Equation numbers below refer to that paper.

Physics
-------
A scalar "gravitational molecule" with average density rho_phi sits around the
binary. During the late inspiral it is *ionized* by the binary's time-dependent
multipoles, extracting angular momentum from the orbit. This adds to the GW
radiation-reaction torque, accelerating the inspiral and dephasing the waveform
relative to vacuum.

The angular-momentum exchange (Eq. 2) is

    Ldot_phi / M = -4 pi rho_phi M^2 * I(v, alpha, q) / v^4 ,

with the ionization coefficient (Eq. 6)

    I(v,alpha,q) = sum_{l, m>0} pi^2 beta^{1/4 + l/2}
                   * [2(1+q2)/m]^{1/2 - l}
                   * [1 + (-1)^l q2^{l-1}]^2
                   * [ Y_lm(pi/2, 0) / Gamma(l + 3/2) ]^2 ,

where beta = R/r_phi = (alpha/v)^2 for a circular Newtonian orbit, q2 = q/(1+q),
and the sum runs to l_max = 4.

Conventions: geometric units G = c = 1, total binary mass M as the scale.
  v       = (Omega M)^(1/3)      PN velocity (Omega = orbital ang. frequency)
  R       = M / v^2              orbital separation
  r_phi   = M / alpha^2          scalar "Bohr" radius
  f       = Omega / pi           GW frequency of the dominant (2,2) mode
  alpha   = m_phi M              gravitational fine-structure constant
  q       = m2 / m1 <= 1         mass ratio
  eta     = m1 m2 / M^2          symmetric mass ratio
"""

from __future__ import annotations

import numpy as np
from scipy.special import gamma as gamma_fn
from scipy.special import sph_harm_y
from scipy.integrate import solve_ivp, cumulative_trapezoid

# ---------------------------------------------------------------------------
# Physical constants (geometric units: mass/length/time all in seconds, G=c=1)
# ---------------------------------------------------------------------------
MSUN_S = 4.925490947e-6          # solar mass in seconds (G Msun / c^3)
G_SI = 6.67430e-11               # m^3 kg^-1 s^-2
C_SI = 2.99792458e8              # m s^-1
MSUN_KG = 1.988409870698051e30   # kg


def rho_geom_M2(rho_cgs: float, M_solar: float) -> float:
    """Return the dimensionless combination rho_phi * M^2 (geometric units).

    rho_cgs   : scalar density in g / cm^3
    M_solar   : total binary mass in solar masses
    """
    rho_si = rho_cgs * 1.0e3                     # g/cm^3 -> kg/m^3
    rho_geo = rho_si * G_SI / C_SI**2            # kg/m^3 -> m^-2  (geometric)
    M_m = G_SI * (M_solar * MSUN_KG) / C_SI**2   # geometric length of M, metres
    return rho_geo * M_m**2


# ---------------------------------------------------------------------------
# Ionization coefficient I(v, alpha, q)  --  Eq. (6)
# ---------------------------------------------------------------------------
def _ylm_eq(l: int, m: int) -> float:
    """Real value of the spherical harmonic Y_lm(theta=pi/2, phi=0)."""
    return float(np.real(sph_harm_y(l, m, np.pi / 2.0, 0.0)))


# Precompute the v-independent part of each (l, m) term in Eq. (6).
def _ionization_terms(q: float, l_max: int = 4):
    q2 = q / (1.0 + q)
    terms = []  # list of (l, prefactor) where the term = prefactor * beta^(1/4 + l/2)
    for l in range(1, l_max + 1):
        for m in range(1, l + 1):
            ylm = _ylm_eq(l, m)
            if ylm == 0.0:
                continue  # vanishes for odd (l+m) at the equator
            pref = (
                np.pi**2
                * (2.0 * (1.0 + q2) / m) ** (0.5 - l)
                * (1.0 + (-1.0) ** l * q2 ** (l - 1)) ** 2
                * (ylm / gamma_fn(l + 1.5)) ** 2
            )
            terms.append((l, pref))
    return terms


def ionization_I(v, alpha: float, q: float, l_max: int = 4):
    """Ionization coefficient I(v, alpha, q), Eq. (6). Accepts array v."""
    v = np.asarray(v, dtype=float)
    beta = (alpha / v) ** 2          # beta = R / r_phi for circular orbits
    out = np.zeros_like(v)
    for l, pref in _ionization_terms(q, l_max):
        out = out + pref * beta ** (0.25 + 0.5 * l)
    return out


# ---------------------------------------------------------------------------
# Inspiral evolution:  vdot = vdot_GW + vdot_phi
# ---------------------------------------------------------------------------
def vdot_gw(v, eta: float, M: float):
    """Leading-order (quadrupole) GW radiation-reaction: dv/dt."""
    return (32.0 / 5.0) * (eta / M) * v**9


def vdot_phi(v, eta: float, M: float, rhoM2: float, alpha: float, q: float,
             l_max: int = 4):
    """Scalar-environment contribution to dv/dt from the ionization torque.

    Derived from L = eta M^2 / v and dL/dt = -(Ldot_GW + |Ldot_phi|):
        vdot_phi = 4 pi rho_phi M / eta * I(v,alpha,q) / v^2 .
    rhoM2 = rho_phi * M^2 (dimensionless, from rho_geom_M2).
    """
    I = ionization_I(v, alpha, q, l_max)
    return 4.0 * np.pi * rhoM2 / (eta * M) * I / v**2


def evolve_inspiral(M_solar: float, q: float, *, rho_cgs: float = 0.0,
                    alpha: float = 0.2, f_start: float = 20.0,
                    f_end: float | None = None, l_max: int = 4,
                    n_out: int = 4000, rtol: float = 1e-10,
                    atol: float = 1e-12, max_step_frac: float = 50.0):
    """Integrate the inspiral from f_start to (near) the ISCO / f_end.

    Returns a dict with arrays t, f, v, phi_gw (accumulated (2,2) GW phase),
    plus scalar metadata. Set rho_cgs=0 for the vacuum baseline.
    """
    M = M_solar * MSUN_S
    eta = q / (1.0 + q) ** 2
    rhoM2 = rho_geom_M2(rho_cgs, M_solar) if rho_cgs > 0 else 0.0

    v_start = (np.pi * M * f_start) ** (1.0 / 3.0)
    v_isco = 1.0 / np.sqrt(6.0)                    # Schwarzschild ISCO
    if f_end is not None:
        v_end = (np.pi * M * f_end) ** (1.0 / 3.0)
    else:
        v_end = 0.98 * v_isco                      # stop just below ISCO

    def rhs(t, y):
        v = y[0]
        dv = vdot_gw(v, eta, M)
        if rhoM2 > 0:
            dv = dv + vdot_phi(v, eta, M, rhoM2, alpha, q, l_max)
        return [dv]

    def reached_end(t, y):
        return y[0] - v_end
    reached_end.terminal = True
    reached_end.direction = 1

    # integrate in time; cap t generously (vacuum chirp time as upper bound)
    t_chirp = 5.0 / 256.0 * M / (eta * v_start**8)
    sol = solve_ivp(rhs, [0.0, 10.0 * t_chirp], [v_start], events=reached_end,
                    rtol=rtol, atol=atol, dense_output=True,
                    max_step=t_chirp / max_step_frac)

    t_end = sol.t_events[0][0] if sol.t_events[0].size else sol.t[-1]
    t = np.linspace(0.0, t_end, n_out)
    v = sol.sol(t)[0]
    f = v**3 / (np.pi * M)
    Omega = v**3 / M
    # accumulated dominant-mode GW phase: Phi_22 = 2 * integral Omega dt
    phi_gw = 2.0 * np.concatenate([[0.0], cumulative_trapezoid(Omega, t)])

    return dict(t=t, f=f, v=v, phi_gw=phi_gw, M=M, eta=eta, q=q,
                alpha=alpha, rho_cgs=rho_cgs, rhoM2=rhoM2,
                M_solar=M_solar, f_start=f_start, v_isco=v_isco)
