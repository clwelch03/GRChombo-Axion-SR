# Scalar-environment waveform model

Python implementation of the semi-analytic waveform model from
Roy, Vicente, Aurrekoetxea, Clough & Ferreira,
*"Scalar fields around black hole binaries in LIGO-Virgo-KAGRA"*
([arXiv:2510.17967](https://arxiv.org/abs/2510.17967)).

A scalar "gravitational molecule" around a binary is *ionized* during the late
inspiral, draining orbital angular momentum and accelerating the chirp. This
imprints a measurable dephasing on the gravitational wave relative to vacuum.

## Files

**Stage 1 — dynamics (NumPy/SciPy only):**
- `scalar_inspiral.py` — core model:
  - `ionization_I(v, alpha, q)` — ionization coefficient **I(v,α,q)**, Eq. (6),
    summed to ℓ_max = 4 with β = (α/v)².
  - `vdot_phi(...)` — scalar torque contribution to dv/dt from Eq. (2).
  - `evolve_inspiral(...)` — integrates GW + scalar reaction to give f(t), v(t),
    and the accumulated (2,2) GW phase.
  - `rho_geom_M2(...)` — converts ρ_φ [g/cm³] to the dimensionless ρ_φ M².
- `demo_chirp.py` — reproduces the Fig.-1-style accelerated chirp and the
  phase dephasing vs vacuum; includes the β-scaling sanity check.

**Stage 2 — waveform (needs LALSuite):**
- `scalar_phase.py` — SPA Fourier-domain phase Ψ₂₂(f) and the environmental
  dephasing **ΔΨ₂₂(f)** (Eq. 3 + surrounding text). Two routines: the exact
  `dephasing_22` (differences two inspiral ODEs) and the fast, analytic
  `dephasing_22_perturbative` (single linear-in-ρ quadrature; ~0.3 ms vs ~20 ms,
  agrees with the ODE to <0.1% in the perturbative regime). The waveform and PE
  use the perturbative one.
- `scalar_waveform.py` — `IMRPhenomX_Scalar`: grafts ΔΨ₂₂ onto an IMRPhenomX
  baseline (`scalar_fd_polarizations(...)`), windowed to the inspiral.
- `validate_stage2.py` — checks ρ=0 ≡ baseline (exact), grafting consistency
  (≈1e-8 rad), and accelerated chirp vs Stage 1.

**Stage 3 — mock injection-recovery PE (needs Bilby):**
- `bilby_source.py` — Bilby FD source model = IMRPhenomXP × scalar dephasing.
- `inject_recover.py` — inject a scalar signal, recover with vacuum vs scalar
  models (Dynesty), print ln B and the chirp-mass bias.
- `plot_pe.py` — overlay posteriors (paper Fig. 2 style) + ρ_φ recovery.

## Run

```bash
GRVIZ=/global/scratch/projects/pc_heptheory/clwelch/software/envs/grviz/bin/python
GW=/global/scratch/projects/pc_heptheory/clwelch/software/envs/gwenv/bin/python
cd Examples/AxionSuperradiance/waveform

$GRVIZ demo_chirp.py        # Stage 1: writes chirp_dephasing.png
$GW    validate_stage2.py   # Stage 2: writes validate_stage2.png
$GW    inject_recover.py --nlive 400 --naccept 20 --outdir pe_out  # Stage 3
$GW    plot_pe.py --outdir pe_out                                  # Stage 3 plots
```

- Stage 1 needs only NumPy/SciPy/Matplotlib (the `grviz` env).
- Stages 2-3 need LALSuite + Bilby: use the `gwenv` venv at
  `/global/scratch/projects/pc_heptheory/clwelch/software/envs/gwenv`
  (layered on grviz via `--system-site-packages`, with
  `pip install lalsuite bilby dynesty`).

## Conventions

Geometric units G = c = 1, total mass M as scale.
`v=(ΩM)^(1/3)`, `R=M/v²`, `r_φ=M/α²`, `f=Ω/π` (dominant mode), `α=m_φ M`,
`q=m₂/m₁≤1`, `η=m₁m₂/M²`.

## Status / roadmap to full reproduction

- [x] **Stage 1 — semi-analytic core.** Torque + angular-momentum balance + SPA
      chirp/dephasing. Self-contained (NumPy/SciPy). Verified: β scaling matches
      the paper; chirp accelerates with density.
- [x] **Stage 2 — faithful waveform (dominant mode).** `IMRPhenomXAS/XP_Scalar`:
      ΔΨ₂₂ grafted onto IMRPhenomX, windowed to the inspiral. Verified: ρ=0 is
      bit-exact baseline; grafting consistent to ~1e-15 rad; accelerated chirp.
      For M=60 M⊙, α=0.43, ρ_φ=8.6e5 g/cm³: ~0.43 GW cycles removed (26→73 Hz).
  - [x] **2b — higher modes + precession** (`IMRPhenomXPHM_Scalar`):
        `scalar_fd_polarizations_hm` = full IMRPhenomXPHM baseline (all higher
        modes + precession) with the (2,2) dephasing grafted on. Verified: ρ=0
        exact, HM present (13% content), precession active, 8 ms/call, no crashes.
        Also available in PE just by setting `waveform_approximant="IMRPhenomXPHM"`.
        APPROXIMATION: uses the (2,2) dephasing rather than the exact per-mode
        (|m|/2)ΔΨ₂₂(2f/|m|) — a 2nd-order error on subdominant modes. The exact
        per-mode graft needs LAL's SphHarmFrequencySeries interface, which heap-
        corrupts under repeated PE use.
- [~] **Stage 3 — validation.** The repo's NR run is single-BH superradiance,
      not the BBH-in-scalar merger the paper validates against. As an interim
      step we do a **mock injection-recovery** (`inject_recover.py`): inject an
      IMRPhenomXP_Scalar signal, recover with vacuum vs scalar models, and show
      the vacuum chirp-mass bias + scalar ρ_φ recovery + ln B>0 (Fig. 2 logic).
      This validates the inference pipeline, not the NR physics — the faithful
      Stage 3 still needs a BBH-in-scalar GRChombo run (binary punctures + scalar
      cloud + CTTK + ψ₄ extraction).
- [ ] **Stage 4 — Bayesian PE on real data.** Bilby + Dynesty on GWTC-3 events
      (paper's Figs. 3, 5–8; the GW190728 result). Builds directly on Stage 3.
      Also needs Stage 2b (`IMRPhenomXPHM_Scalar`, higher modes).
```
