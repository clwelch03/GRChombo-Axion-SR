# Reproducing arXiv:2510.17967 — Project Progress

**Paper:** Roy, Vicente, Aurrekoetxea, Clough & Ferreira,
*"Scalar fields around black hole binaries in LIGO-Virgo-KAGRA"*
([arXiv:2510.17967](https://arxiv.org/abs/2510.17967)).

**Physics in one line:** a light scalar field (dark-matter candidate) forms a
dense cloud around a black-hole binary; during inspiral the binary *ionizes* the
cloud, draining orbital angular momentum, accelerating the chirp, and leaving a
measurable **dephasing** in the gravitational wave. The paper builds a waveform
model for this, validates it against numerical relativity, and searches the LVK
catalog — finding tentative evidence in GW190728.

**Goal:** reproduce that result, end to end.

---

## The four layers of the paper

| # | Layer | Status |
|---|-------|--------|
| 1 | Semi-analytic ionization torque (Eqs. 2, 6) | ✅ done |
| 2 | Waveform model = IMRPhenomX baseline + inspiral dephasing | ✅ done (dominant mode **and** higher modes) |
| 3 | Validation | ✅ done via **mock injection-recovery** (real NR needs a new sim) |
| 4 | Bayesian PE on real GWTC-3 data → GW190728 result | 🔄 in progress (real-data setup) |

---

## What we've built

All code lives in `Examples/AxionSuperradiance/waveform/`.

### Stage 1 — the physics (NumPy/SciPy only)
- **`scalar_inspiral.py`** — ionization coefficient `I(v,α,q)` (Eq. 6, ℓ≤4,
  β=(α/v)²), scalar torque `vdot_phi` (Eq. 2), and the inspiral integrator.
- **`demo_chirp.py`** — reproduces the Fig.-1 accelerated chirp; the β-scaling
  matches the paper (0.0365 vs quoted ~0.04).

### Stage 2 — the waveform (needs LALSuite)
- **`scalar_phase.py`** — SPA Fourier-domain dephasing **ΔΨ₂₂(f)** (Eq. 3).
  Two routines: exact `dephasing_22` (differences two ODEs) and the fast
  analytic **`dephasing_22_perturbative`** (linear-in-ρ quadrature, ~0.3 ms,
  agrees with the ODE to <0.1% — this is what makes PE tractable).
- **`scalar_waveform.py`** — the models:
  - `scalar_fd_polarizations` → **`IMRPhenomXP_Scalar`** (dominant mode).
  - `scalar_fd_polarizations_hm` → **`IMRPhenomXPHM_Scalar`** (higher modes +
    precession; Stage 2b).
- **`validate_stage2.py` / `validate_stage2b.py`** — verify ρ=0 ≡ baseline
  (exact), grafting consistency (~1e-14 rad), accelerated chirp, higher-mode
  content, precession, and PE-safety (no crashes, ~8 ms/call).

### Stage 3 — inference pipeline (needs Bilby)
- **`bilby_source.py`** — Bilby FD source model = IMRPhenomX(P/PHM) × scalar
  dephasing. Set `waveform_approximant` to pick dominant vs higher-mode.
- **`inject_recover.py`** — inject a scalar signal, recover with vacuum vs
  scalar models (Dynesty), report ln B and the parameter bias.
- **`plot_pe.py`** — posterior overlay (Fig. 2 style) + ρ_φ recovery.

---

## Key results so far

### Stage 3 mock injection-recovery (the paper's Fig. 2 mechanism)
Injected an `IMRPhenomXP_Scalar` signal (equal-mass 60 M⊙, α=0.43,
ρ_φ=3×10⁶ g/cm³, SNR 38) into an H1/L1 zero-noise network; recovered with both
models:

| | vacuum | scalar | injected |
|---|---|---|---|
| chirp mass | 22.9 ❌ | **26.11** ✅ | 26.12 |
| mass ratio | 0.44 ❌ | ~1.0 ✅ | 1.0 |
| ρ_φ [g/cm³] | — | **~3×10⁶** ✅ | 3×10⁶ |
| **ln B^env_vac** | | **~471** | |

The vacuum model is biased (wrong chirp mass, wrong mass ratio, spurious spin);
the scalar model recovers the truth and is hugely favored. Clean reproduction of
the Fig. 2 logic.

**Physics finding — the α–ρ_φ degeneracy:** when both α and ρ_φ are sampled,
they are individually poorly constrained (degenerate), while their *combination*
+ the chirp mass are recovered — exactly matching the paper's note that "α is not
well measurable." (With α fixed, ρ_φ is recovered to ~1%.)

---

## Practical lessons banked (for Stage 4)

- **Perturbative dephasing** (linear in ρ) is essential — cut the waveform cost
  from ~24 ms to ~6 ms, making PE feasible.
- **The α–ρ_φ degeneracy tanks sampling efficiency** to ~0.3%; a single scalar
  run took hours. `npool` barely helps (acceptance-walk's MCMC sub-walk is
  sequential). → Stage 4 must run as a proper multi-core Slurm job.
- **dynesty checkpoints** (`resume=True`, `clean=False`); a near-converged run
  can be finalized quickly by loosening `--dlogz`.
- **LAL's per-mode interface heap-corrupts** under repeated use → not usable in a
  PE likelihood. Hence the higher-mode model uses the full XPHM baseline + (2,2)
  dephasing (a well-justified approximation for subdominant modes).
- Environment quirk: foreground `sleep` is blocked; launch long jobs via the
  background mechanism and poll with quick commands.

---

## Environments (on Lawrencium)

- **`grviz`** (`.../software/envs/grviz`) — NumPy/SciPy/Matplotlib (Stage 1).
- **`gwenv`** (`.../software/envs/gwenv`) — layered on grviz via
  `venv --system-site-packages`, with `pip install lalsuite bilby dynesty`
  (Stages 2–4). Run Stage-2+ scripts from inside `waveform/`.

---

## Where we're going — Stage 4 (real GW190728)

**Immediate task: real-data setup.**
1. **Download strain** for GW190728_064510 from GWOSC (needs `gwpy`/`gwosc` +
   internet on the node — currently being verified).
2. **PSD estimation** from off-source data (or the published PSDs).
3. **Priors** matched to the LVK analysis (full 15-D precessing), plus the
   scalar parameters ρ_φ and α (broad/agnostic first).
4. **Run `IMRPhenomXPHM_Scalar`** as a **Slurm job** (compute-heavy due to the
   degeneracy).

**Then, for the headline result:**
5. **Superradiance priors** — the τ_SR ≤ τ_d ≤ τ_ann constraints (Eqs. 9–10)
   mapping onto α and ρ_φ; this is what yields the paper's ln B ≈ 3.5 and
   m_φ ~ 10⁻¹² eV.

### Known caveats / gaps vs a fully faithful reproduction
- Higher-mode dephasing is approximated by the (2,2) correction (subdominant-mode
  error). Fine for GW190728 (q ≈ 0.6).
- The NR validation (paper Fig. 1–2) used a **BBH-in-scalar GRChombo** run; the
  repo currently only has single-BH superradiance, so we used a mock injection.
  A faithful NR validation would need a new (expensive) simulation.

---

## How to run each stage

```bash
GRVIZ=/global/scratch/projects/pc_heptheory/clwelch/software/envs/grviz/bin/python
GW=/global/scratch/projects/pc_heptheory/clwelch/software/envs/gwenv/bin/python
cd Examples/AxionSuperradiance/waveform

$GRVIZ demo_chirp.py                    # Stage 1
$GW    validate_stage2.py               # Stage 2  (dominant mode)
$GW    validate_stage2b.py              # Stage 2b (higher modes + precession)
$GW    inject_recover.py --nlive 400 --naccept 20 --npool 32 --outdir pe_out
$GW    plot_pe.py --outdir pe_out       # Stage 3 plots
```
