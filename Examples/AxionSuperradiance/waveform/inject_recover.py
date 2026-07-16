"""Mock injection-recovery: reproduce the mechanism of Fig. 2 of arXiv:2510.17967.

Inject an IMRPhenomXP_Scalar signal (binary in a scalar environment, known
density) into a zero-noise H1/L1 network, then recover with two models:

  * vacuum    : IMRPhenomXP            (rho_phi fixed to 0)
  * scalar    : IMRPhenomXP_Scalar     (rho_phi sampled)

Expected outcome (paper's Fig. 2): the vacuum model is biased -- chirp mass
pushed high and effective spin pushed positive, compensating for the accelerated
inspiral -- while the scalar model recovers the true chirp mass and a non-zero
density, with a positive log Bayes factor ln B^env_vac.

This validates the inference pipeline and the bias mechanism end-to-end. It is a
self-injection (model recovers model), so it tests the analysis, not the NR
physics; the latter needs a BBH-in-scalar GRChombo run (Stage 3 proper).

Run with gwenv (long; use a background run for production settings):
  /global/.../envs/gwenv/bin/python inject_recover.py --nlive 500
"""

from __future__ import annotations

import argparse
import numpy as np
import bilby

from bilby_source import scalar_binary_black_hole

# ---- injected (true) source: equal-mass M=60 Msun, in a scalar environment ----
INJ = dict(
    chirp_mass=26.117,        # m1=m2=30 Msun
    mass_ratio=1.0,
    a_1=0.0, a_2=0.0, tilt_1=0.0, tilt_2=0.0, phi_12=0.0, phi_jl=0.0,
    theta_jn=0.4, psi=1.1, phase=1.3,
    luminosity_distance=700.0,
    ra=1.375, dec=-1.2108, geocent_time=1126259642.413,
    rho_phi=3.0e6, alpha=0.43,    # ~1.3 GW cycles of dephasing over the band
)
ALPHA_FIXED = 0.43   # recover with alpha fixed (cleanest density measurement)
F_MIN, F_REF, DURATION, FS = 20.0, 20.0, 8.0, 2048.0
APPROX = "IMRPhenomXP"


def make_ifos(injection_parameters, wfg):
    ifos = bilby.gw.detector.InterferometerList(["H1", "L1"])
    ifos.set_strain_data_from_zero_noise(
        sampling_frequency=FS, duration=DURATION,
        start_time=injection_parameters["geocent_time"] - DURATION + 2.0)
    ifos.inject_signal(waveform_generator=wfg,
                       parameters=injection_parameters)
    snr = np.sqrt(sum(ifo.meta_data["matched_filter_SNR"].real ** 2
                      for ifo in ifos))
    return ifos, snr


def make_priors(scalar: bool):
    # Plain PriorDict (no component-mass Constraints): chirp_mass & mass_ratio
    # are directly bounded, so all samples are physical.
    U = bilby.core.prior.Uniform
    pri = bilby.core.prior.PriorDict()
    pri["chirp_mass"] = U(22, 32, "chirp_mass", latex_label=r"$\mathcal{M}$")
    pri["mass_ratio"] = U(0.125, 1.0, "mass_ratio", latex_label=r"$q$")
    # aligned spins (tilt fixed 0); injected spin is zero, prior allows >=0
    pri["a_1"] = U(0.0, 0.8, "a_1", latex_label=r"$a_1$")
    pri["a_2"] = U(0.0, 0.8, "a_2", latex_label=r"$a_2$")
    for k in ["tilt_1", "tilt_2", "phi_12", "phi_jl"]:
        pri[k] = 0.0
    pri["luminosity_distance"] = U(100, 2000, "luminosity_distance",
                                   latex_label=r"$d_L$")
    pri["phase"] = U(0, 2 * np.pi, "phase", boundary="periodic")
    # fix sky position, polarization, inclination, time to injected values
    for k in ["ra", "dec", "psi", "theta_jn", "geocent_time"]:
        pri[k] = INJ[k]

    if scalar:
        # broad uniform priors (paper: uniform in rho_phi and alpha); sampling
        # alpha makes the scalar model pay an Occam penalty -> smaller ln B.
        pri["rho_phi"] = U(0.0, 2.0e7, "rho_phi", latex_label=r"$\bar\rho_\phi$")
        pri["alpha"] = U(0.05, 0.5, "alpha", latex_label=r"$\alpha$")
    else:
        pri["rho_phi"] = 0.0
        pri["alpha"] = ALPHA_FIXED
    return pri


def run(label, scalar, ifos, outdir, nlive, naccept=20, npool=1, dlogz=0.5):
    wfg = bilby.gw.WaveformGenerator(
        duration=DURATION, sampling_frequency=FS,
        frequency_domain_source_model=scalar_binary_black_hole,
        parameter_conversion=bilby.gw.conversion.convert_to_lal_binary_black_hole_parameters,
        waveform_arguments=dict(waveform_approximant=APPROX,
                                reference_frequency=F_REF, minimum_frequency=F_MIN))
    priors = make_priors(scalar)   # one object: the likelihood pops marginalized
    likelihood = bilby.gw.GravitationalWaveTransient(
        interferometers=ifos, waveform_generator=wfg,
        phase_marginalization=True, distance_marginalization=True,
        time_marginalization=False,
        priors=priors)
    result = bilby.run_sampler(
        likelihood=likelihood, priors=priors, sampler="dynesty",
        nlive=nlive, sample="acceptance-walk", naccept=naccept, dlogz=dlogz,
        npool=npool,
        outdir=outdir, label=label, plot=False, clean=False, resume=True,
        injection_parameters={**INJ, "alpha": ALPHA_FIXED})
    return result


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--nlive", type=int, default=400)
    ap.add_argument("--naccept", type=int, default=20)
    ap.add_argument("--npool", type=int, default=1)
    ap.add_argument("--dlogz", type=float, default=0.5)
    ap.add_argument("--outdir", default="pe_out")
    ap.add_argument("--only", choices=["vacuum", "scalar"], default=None)
    args = ap.parse_args()

    bilby.core.utils.setup_logger(log_level="WARNING")

    # injection uses the scalar source model with the true rho_phi
    inj_wfg = bilby.gw.WaveformGenerator(
        duration=DURATION, sampling_frequency=FS,
        frequency_domain_source_model=scalar_binary_black_hole,
        parameter_conversion=bilby.gw.conversion.convert_to_lal_binary_black_hole_parameters,
        waveform_arguments=dict(waveform_approximant=APPROX,
                                reference_frequency=F_REF, minimum_frequency=F_MIN))
    ifos, snr = make_ifos(INJ, inj_wfg)
    print(f"[inject] network SNR = {snr:.1f}  (rho_phi={INJ['rho_phi']:.1e} g/cm^3, "
          f"alpha={INJ['alpha']})")

    results = {}
    for label, scalar in [("vacuum", False), ("scalar", True)]:
        if args.only and label != args.only:
            continue
        print(f"[run] {label} ...")
        results[label] = run(label, scalar, ifos, args.outdir, args.nlive,
                             args.naccept, args.npool, args.dlogz)

    if "vacuum" in results and "scalar" in results:
        lnB = results["scalar"].log_evidence - results["vacuum"].log_evidence
        print(f"\n=== ln B^env_vac = {lnB:.2f} ===")
        for label in ("vacuum", "scalar"):
            mc = results[label].posterior["chirp_mass"]
            print(f"  {label:7s}: Mc = {mc.median():.2f} "
                  f"[{mc.quantile(0.05):.2f}, {mc.quantile(0.95):.2f}] "
                  f"(injected {INJ['chirp_mass']:.2f})")
        if "rho_phi" in results["scalar"].posterior:
            r = results["scalar"].posterior["rho_phi"]
            print(f"  scalar : rho_phi = {r.median():.2e} "
                  f"[{r.quantile(0.05):.2e}, {r.quantile(0.95):.2e}] "
                  f"(injected {INJ['rho_phi']:.2e})")


if __name__ == "__main__":
    main()
