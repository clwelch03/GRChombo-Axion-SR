"""Bilby frequency-domain source models for IMRPhenomX with a scalar environment.

`scalar_binary_black_hole` wraps Bilby's standard `lal_binary_black_hole` source
and multiplies in the inspiral phase factor exp(-i W Delta Psi_22) from
`scalar_waveform.scalar_phase_factor`. With rho_phi = 0 it is identical to the
vacuum Bilby waveform, so the same function serves both the environment and
vacuum analyses (sample / fix rho_phi accordingly).

Extra (beyond standard CBC) parameters:
    rho_phi : average scalar density [g/cm^3]
    alpha   : gravitational fine-structure constant m_phi M
"""

from __future__ import annotations

import numpy as np
import bilby

from scalar_waveform import scalar_phase_factor


def scalar_binary_black_hole(frequency_array, mass_1, mass_2, luminosity_distance,
                             a_1, tilt_1, phi_12, a_2, tilt_2, phi_jl, theta_jn,
                             phase, rho_phi=0.0, alpha=0.2, **kwargs):
    """IMRPhenomX(P) waveform with the scalar-environment inspiral dephasing."""
    base = bilby.gw.source.lal_binary_black_hole(
        frequency_array, mass_1, mass_2, luminosity_distance, a_1, tilt_1,
        phi_12, a_2, tilt_2, phi_jl, theta_jn, phase, **kwargs)
    if base is None or rho_phi <= 0.0:
        return base

    M_solar = mass_1 + mass_2
    q = min(mass_1, mass_2) / max(mass_1, mass_2)
    f_min = kwargs.get("minimum_frequency", 20.0)
    f_max = frequency_array[-1]
    factor, _ = scalar_phase_factor(
        frequency_array, M_solar, q, rho_cgs=rho_phi, alpha=alpha,
        f_min=f_min, f_max=f_max)
    return {"plus": base["plus"] * factor, "cross": base["cross"] * factor}


if __name__ == "__main__":
    import time
    from scalar_phase import dephasing_22_perturbative

    # Benchmark the (perturbative) dephasing cost used by the source model.
    t0 = time.perf_counter()
    N = 200
    for _ in range(N):
        dephasing_22_perturbative(60.0, 1.0, rho_cgs=8.6e5, alpha=0.43,
                                  f_ref=73.0, f_lo=20.0, f_hi=73.0)
    dt = (time.perf_counter() - t0) / N
    print(f"dephasing_22_perturbative: {dt*1e3:.2f} ms/call")

    # Source-model smoke test on a Bilby-style grid.
    duration, fs = 8.0, 2048.0
    farr = np.linspace(0, fs / 2, int(duration * fs / 2) + 1)
    pars = dict(mass_1=32.0, mass_2=28.0, luminosity_distance=500.0,
                a_1=0.0, tilt_1=0.0, phi_12=0.0, a_2=0.0, tilt_2=0.0, phi_jl=0.0,
                theta_jn=0.4, phase=1.2)
    wfargs = dict(waveform_approximant="IMRPhenomXP", reference_frequency=20.0,
                  minimum_frequency=20.0)
    vac = scalar_binary_black_hole(farr, rho_phi=0.0, **pars, **wfargs)
    env = scalar_binary_black_hole(farr, rho_phi=8.6e5, alpha=0.43, **pars, **wfargs)
    diff = np.max(np.abs(env["plus"] - vac["plus"]))
    print(f"source-model smoke: max|env-vac| plus = {diff:.3e} "
          f"(nonzero -> scalar effect present)")
    print(f"  vac==base when rho=0: "
          f"{'OK' if np.array_equal(vac['plus'], bilby.gw.source.lal_binary_black_hole(farr, **pars, **wfargs)['plus']) else 'DIFF'}")
