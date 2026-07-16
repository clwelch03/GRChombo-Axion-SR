"""IMRPhenomX_Scalar: graft the scalar-environment dephasing onto an
IMRPhenomX baseline (Stage 2 of arXiv:2510.17967).

The scalar environment adds an inspiral phase correction Delta Psi_22(f)
(`scalar_phase.dephasing_22`). For the dominant-mode, non-precessing model used
in the paper's NR validation (IMRPhenomXP -> here IMRPhenomXAS / aligned-spin
IMRPhenomXP), the positive-frequency phase of the polarizations *is* Psi_22, so

    h_{+,x}^scalar(f>0) = h_{+,x}^base(f) * exp(-i * W(f) * Delta Psi_22(f)) ,

with W(f) a smooth window restricting the correction to the inspiral band (the
model leaves merger-ringdown untouched). The negative-frequency content gets the
conjugate phase. rho_cgs = 0 reproduces the baseline exactly.

Higher modes + precession (IMRPhenomXPHM_Scalar) -- `scalar_fd_polarizations_hm`
-- use the full IMRPhenomXPHM baseline (all higher modes + precession, via the
standard ChooseFDWaveform) and graft the (2,2) inspiral dephasing onto the
polarizations. This keeps the higher modes' full contribution to the baseline
(where they matter most for parameter estimation) while approximating their
dephasing by the dominant (2,2) correction -- a second-order error on already
subdominant modes. The exact per-mode graft (|m|/2) Delta Psi_22(2f/|m|) needs
LAL's SphHarmFrequencySeries mode interface, which is not stable enough for a PE
likelihood (heap double-frees on repeated use); see the function docstring.

Requires the gwenv interpreter:
  /global/scratch/projects/pc_heptheory/clwelch/software/envs/gwenv/bin/python
"""

from __future__ import annotations

import numpy as np
import lal
import lalsimulation as ls
from scipy.interpolate import interp1d

from scalar_inspiral import MSUN_S
from scalar_phase import dephasing_22_perturbative

MSUN_SI = lal.MSUN_SI
MPC_SI = lal.PC_SI * 1e6


# ---------------------------------------------------------------------------
# Baseline IMRPhenomX polarizations
# ---------------------------------------------------------------------------
def baseline_fd_polarizations(m1_solar, m2_solar, *, chi1z=0.0, chi2z=0.0,
                              deltaF=0.125, f_min=20.0, f_max=1024.0,
                              f_ref=None, phiRef=0.0, inclination=0.0,
                              distance_mpc=400.0, approximant="IMRPhenomXAS"):
    """Return (freqs, hplus, hcross) for an aligned-spin IMRPhenomX waveform."""
    if f_ref is None:
        f_ref = f_min
    pars = lal.CreateDict()
    approx = ls.GetApproximantFromString(approximant)
    hp, hc = ls.SimInspiralChooseFDWaveform(
        m1_solar * MSUN_SI, m2_solar * MSUN_SI,
        0.0, 0.0, chi1z, 0.0, 0.0, chi2z,
        distance_mpc * MPC_SI, inclination, phiRef, 0.0, 0.0, 0.0,
        deltaF, f_min, f_max, f_ref, pars, approx,
    )
    freqs = hp.f0 + np.arange(hp.data.length) * hp.deltaF
    return freqs, np.array(hp.data.data, complex), np.array(hc.data.data, complex)


# ---------------------------------------------------------------------------
# Scalar dephasing
# ---------------------------------------------------------------------------
def _inspiral_window(freqs, f_taper, width_frac=0.25):
    """1 below the taper band, smoothly ->0 across [(1-w)f_taper, f_taper]."""
    f_lo = (1.0 - width_frac) * f_taper
    w = np.ones_like(freqs)
    band = (freqs > f_lo) & (freqs < f_taper)
    x = (freqs[band] - f_lo) / (f_taper - f_lo)
    w[band] = 0.5 * (1.0 + np.cos(np.pi * x))
    w[freqs >= f_taper] = 0.0
    return w


def scalar_phase_factor(freqs, M_solar, q, *, rho_cgs, alpha, f_min,
                        f_max=1024.0, l_max_iz=4, f_taper_frac=1.0):
    """exp(-i W Delta Psi_22) on the positive-frequency grid; 1 where f<=0.

    Returns (phase_factor, info). The factor is conjugated for f<0 by the caller.
    """
    M = M_solar * MSUN_S
    v_isco = 1.0 / np.sqrt(6.0)
    f_isco = v_isco**3 / (np.pi * M)
    f_taper = f_taper_frac * f_isco
    info = dict(f_isco=f_isco, f_taper=f_taper)

    fpos = np.abs(freqs)
    factor = np.ones_like(freqs, dtype=complex)
    if rho_cgs <= 0:
        return factor, info

    fg, dPsi22 = dephasing_22_perturbative(
        M_solar, q, rho_cgs=rho_cgs, alpha=alpha, f_ref=f_taper,
        l_max=l_max_iz, f_lo=f_min, f_hi=min(f_taper, 0.999 * f_max))
    dPsi = interp1d(fg, dPsi22, bounds_error=False,
                    fill_value=(dPsi22[0], dPsi22[-1]))(fpos)
    win = _inspiral_window(fpos, f_taper)
    dphi = win * dPsi
    # h ~ e^{-i Psi}: add Delta Psi via exp(-i Delta Psi) on positive freqs,
    # conjugate on negative freqs to keep the time series real.
    sign_f = np.where(freqs >= 0, 1.0, -1.0)
    factor[fpos >= f_min] = np.exp(-1j * sign_f * dphi)[fpos >= f_min]
    return factor, info


def scalar_fd_polarizations(m1_solar, m2_solar, *, rho_cgs, alpha,
                            chi1z=0.0, chi2z=0.0, deltaF=0.125, f_min=20.0,
                            f_max=1024.0, f_ref=None, phiRef=0.0,
                            inclination=0.0, distance_mpc=400.0,
                            approximant="IMRPhenomXAS", l_max_iz=4,
                            f_taper_frac=1.0):
    """IMRPhenomX_Scalar polarizations. rho_cgs=0 reproduces the baseline."""
    freqs, hp, hc = baseline_fd_polarizations(
        m1_solar, m2_solar, chi1z=chi1z, chi2z=chi2z, deltaF=deltaF,
        f_min=f_min, f_max=f_max, f_ref=f_ref, phiRef=phiRef,
        inclination=inclination, distance_mpc=distance_mpc,
        approximant=approximant)

    M_solar = m1_solar + m2_solar
    q = min(m1_solar, m2_solar) / max(m1_solar, m2_solar)
    factor, info = scalar_phase_factor(
        freqs, M_solar, q, rho_cgs=rho_cgs, alpha=alpha, f_min=f_min,
        f_max=f_max, l_max_iz=l_max_iz, f_taper_frac=f_taper_frac)
    info.update(M_solar=M_solar, q=q, rho_cgs=rho_cgs, alpha=alpha)
    return freqs, hp * factor, hc * factor, info



# ---------------------------------------------------------------------------
# Higher-mode + precessing scalar waveform: IMRPhenomXPHM_Scalar
# ---------------------------------------------------------------------------
def scalar_fd_polarizations_hm(m1_solar, m2_solar, *, rho_cgs, alpha,
                               chi1=(0.0, 0.0, 0.0), chi2=(0.0, 0.0, 0.0),
                               deltaF=0.125, f_min=20.0, f_max=1024.0,
                               f_ref=None, phiRef=0.0, inclination=0.0,
                               distance_mpc=400.0, approximant="IMRPhenomXPHM",
                               l_max_iz=4, f_taper_frac=1.0):
    """IMRPhenomXPHM_Scalar: higher-mode + precessing scalar waveform.

    Uses the *full* IMRPhenomXPHM baseline (all higher modes + precession, via the
    standard ChooseFDWaveform) and applies the (2,2) inspiral dephasing to the
    polarizations. `chi1`,`chi2` are the dimensionless spin vectors (Sx,Sy,Sz).
    rho_cgs=0 reproduces the baseline exactly.

    APPROXIMATION: the scalar dephasing is grafted as the (2,2) correction
    exp(-i W Delta Psi_22(f)) applied to the whole waveform, rather than the
    exact per-mode (|m|/2) Delta Psi_22(2f/|m|). The (2,2) mode dominates the
    signal, and higher modes are subdominant, so the error is second order (a
    small correction on already-small modes). The higher modes still contribute
    their full weight to the *baseline*, which is where they matter most for
    parameter estimation. The exact per-mode graft needs LAL's SphHarmFrequency-
    Series interface, which is not stable enough for a PE likelihood (heap
    double-frees on repeated use).
    """
    if f_ref is None:
        f_ref = f_min
    approx = ls.GetApproximantFromString(approximant)
    s1x, s1y, s1z = chi1
    s2x, s2y, s2z = chi2

    hp0s, hc0s = ls.SimInspiralChooseFDWaveform(
        m1_solar * MSUN_SI, m2_solar * MSUN_SI, s1x, s1y, s1z, s2x, s2y, s2z,
        distance_mpc * MPC_SI, inclination, phiRef, 0.0, 0.0, 0.0,
        deltaF, f_min, f_max, f_ref, lal.CreateDict(), approx)
    freqs = hp0s.f0 + np.arange(hp0s.data.length) * hp0s.deltaF
    hp0 = np.array(hp0s.data.data, complex)
    hc0 = np.array(hc0s.data.data, complex)

    M_solar = m1_solar + m2_solar
    q = min(m1_solar, m2_solar) / max(m1_solar, m2_solar)
    factor, info = scalar_phase_factor(
        freqs, M_solar, q, rho_cgs=rho_cgs, alpha=alpha, f_min=f_min,
        f_max=f_max, l_max_iz=l_max_iz, f_taper_frac=f_taper_frac)
    info.update(M_solar=M_solar, q=q, rho_cgs=rho_cgs, alpha=alpha)
    return freqs, hp0 * factor, hc0 * factor, info
