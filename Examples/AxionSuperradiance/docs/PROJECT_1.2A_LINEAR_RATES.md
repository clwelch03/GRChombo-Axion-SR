# Scoping: Project 1.2-A — single-BH linear superradiant rates (E_nlm, Gamma_nlm)

> **Status: EXPLORATORY** (Project 1.2, side-strand — see `PROJECT_1.2_SCOPING.md`).
> Primary focus remains reproducing arXiv:2510.17967. Advisor suggested starting
> with a single BH for simplicity; this is the concrete plan. It reuses the
> existing `AxionSuperradiance` example almost wholesale.

> **UPDATE 2026-07-28 — this plan is largely executed. Read
> `linear_rates/SESSION_HANDOFF_2.md`, `linear_rates/PROGRESS.md`, and
> `linear_rates/linear_rates_report.pdf` for the current state.**
> Milestone 1 (E_nlm) is DONE: NR agrees with Leaver to **-0.04%** at
> alpha=0.3, and to a flat **~+0.2%** across alpha=0.25-0.50 (siding with Leaver
> over hydrogenic at high alpha). The big surprise: a ~-2.5% deficit that resisted
> every fix turned out to be **cloud BACKREACTION** -- at the old A=1e-3 the cloud
> is a few-to-~15% of M, not a test field; A~3e-4 fixes it (and matches the
> physical saturated amplitude M_cloud/M ~ alpha*Delta_a/m). New tools:
> **mode-projection** E_nlm estimator (beat-free) and a **fixed-background**
> mode (`evolve_metric=0`). Gamma_nlm (Milestone 2) is the remaining blocker: the
> flux machinery is VERIFIED (energy balance holds to 0.999 on a stationary slice)
> but the superradiant signal is buried ~1000x under a secular
> discretization-relaxation flux. Stale specifics below are corrected in place.

## Goal / deliverable

Extract the **linear superradiant frequencies** of the fastest-growing scalar
bound state (n=2, l=m=1) around a single Kerr BH, in full 3+1D, and benchmark
them against the continued-fraction (Leaver/Dolan) values across (α, a):

- **E_nlm** — real oscillation frequency (mostly done; refine + sweep).
- **Gamma_nlm** — superradiant growth rate (the hard part; via horizon flux).

This is Project 1.2's deliverable #1. **State of the art:** full-3+1D scalar
growth rates have never been extracted (only vector, East 2017, or reduced-
dimensional scalar, Dolan 2013), so this is genuinely novel and it validates the
Project 1.1 solver's linear input in the regime (large α) where perturbative
formulas are least reliable.

## Why single-BH is the right first step

- **Exact ID:** `KerrBH` is analytic; the cloud is superposed on it (already
  done in `initialData()`) — no TwoPunctures, no constraint-solve.
- **Cheap:** single-BH runs are ~1 node, minutes–hours (vs ~10⁴ core-hr BBH).
- **Already runs:** [AxionSuperradianceLevel.cpp](AxionSuperradianceLevel.cpp)
  evolves the cloud on Kerr, seeds the l=m=1 eigenmode
  ([InitialAxionData.hpp](InitialAxionData.hpp)), records φ(t) at a probe
  ([ScalarFieldProbe.hpp](ScalarFieldProbe.hpp)), and has AHFinder hooks.

## The Gamma_nlm subtlety (this drives the whole design)

You **cannot** get Gamma_nlm from amplitude growth: even at the large-α peak,
Gamma_nlm ~ 1.5×10⁻⁷/M for l=m=1, so one e-fold is ~7×10⁶ M — utterly infeasible to
evolve (M3 did 800 M in 14 h). Instead measure the **instantaneous horizon
energy flux** of an already-grown cloud (East–Pretorius method):

    Gamma_nlm = F_H / (2 E_cloud)

- **E_cloud** = ∫ ρ dV — volume integral of the scalar energy density.
- **F_H** = energy flux of the scalar field through a sphere just outside the
  horizon = ∮ (−T^r_ν ξ^ν) √γ dΩ, ξ = ∂_t (Kerr timelike Killing vector).
  For a *growing* (superradiant) mode energy flows **out** of the BH into the
  cloud (F_H > 0 in the cloud's favour); the sign is the superradiance check
  (E_nlm < m Ω_H).

Both are local/instantaneous quantities measurable over a few hundred M even
though the e-fold time is enormous — that is what makes the window tractable.
Cross-checks: (i) dE_cloud/dt over the run should equal 2 Gamma_nlm E_cloud;
(ii) apparent-horizon mass/spin drift (AHFinder) should match −F_H (noisier).

## Background: two options

1. **(START HERE) Full CCZ4 on Kerr** — keep the existing
   `MatterCCZ4RHS<ScalarField>` engine unchanged. Backreaction is negligible so
   the metric stays ≈ Kerr; there is an initial moving-puncture **gauge**
   transient (~50–100 M) to discard before measuring flux. Zero new evolution
   code — start immediately.
2. **(UPGRADE if needed) Fixed background (Cowling)** — freeze g_μν to analytic
   Kerr, evolve only Klein-Gordon. Cleaner (no gauge/metric drift near the
   horizon), but this fork's `Source/` has **no fixed-BG framework** — would need
   to port it. Do this only if the CCZ4 gauge/metric drift pollutes F_H.

Decision: measure with option 1 first; escalate to option 2 only if the flux
plateau is not clean.

## Concrete code changes (all example-local; no `Source/` edits)

Work on a copy or a new run config of `Examples/AxionSuperradiance`:

1. **Seed a single clean mode.** Set `InitialAxionData` amplitudes = {A, 0, 0}
   (l=m=1 only) so there is one frequency, not the beating "molecule". Choose A
   representative of a grown cloud (dilute enough that backreaction stays
   negligible — monitor Ham/Mom).
2. **Add Gamma_nlm flux diagnostics** — the one real new piece:
   - A diagnostic var `c_rho` (scalar energy density) via `EMTensor`, filled in
     `prePlotLevel()`/a diagnostics loop; `E_cloud = AMRReductions.sum(c_rho)·dV`.
   - A radial scalar **energy-flux current** from `EMTensor` (project T^μ_ν onto
     ξ=∂_t and the radial normal), integrated on spheres via `SurfaceExtraction`
     — one sphere just outside r₊, plus one at large r (should read ≈0 for a
     bound mode; a nonzero large-r flux = numerical leakage / not truly bound).
     Model this on the existing `WeylExtraction`/`SurfaceExtraction` usage in the
     BinaryBH example. **The T^r_t projection with the Kerr Killing vector is the
     item to implement carefully.**
   - Write E_cloud(t) and F_H(t) to `data/` each coarse step (reuse the
     `SmallDataIO` pattern from `ScalarFieldProbe`).
3. **Resolve the horizon** — replace `FixedGridsTaggingCriterion` with χ-based
   (puncture-centered) tagging, or just add levels: at a=0.9, r₊=1.436 M, so aim
   for ≥8–10 points across → dx ≲ 0.15 M (max_level 5–6 at L=128, N=64). The old
   a=0.99 run NaN'd at t~180 M from an under-resolved horizon (r₊~1.14 M at
   dx=0.25); **use a ≤ 0.9** for the stable production sweep.
4. **Refine E_nlm extraction** (optional) — project φ onto Y₁₁ on a small sphere
   (via SurfaceExtraction) instead of a single point, for a cleaner single-mode
   f(t); the existing probe + `viz/extract_frequency.py` FFT already gives E_nlm.

## Reference values: a small Leaver solver (Project 1.1 companion)

Implement Leaver's continued-fraction for the Kerr massive-scalar bound state
(E_nlm, Gamma_nlm vs α, a, l, m) — standard, ~tens of lines of Python. This *is* the
Project 1.1 linear input; the NR sweep benchmarks against it. Fallback: use
published Dolan (2007) tables while the solver is built.

## Parameter / sweep plan

Mode: l = m = 1 (n=2) throughout.

- **α sweep** at fixed a = 0.9: α ∈ {0.2, 0.3, 0.4, 0.5}. Map E_nlm(α), Gamma_nlm(α);
  Gamma_nlm peaks near α ≈ 0.42. This is the headline (α, rate) curve vs continued-fraction.
- **spin sweep** at fixed α ≈ 0.42: a ∈ {0.7, 0.9} (avoid near-extremal). Higher
  a → larger Gamma_nlm and stronger superradiance.
- Each point: seed grown l=m=1 cloud, evolve ~500 M, discard the first ~100 M
  (gauge transient), fit the F_H/(2 E_cloud) plateau for Gamma_nlm and FFT φ(t) for E_nlm.

## Milestones (de-risking order)

1. **E_nlm sweep — DONE.** NR vs Leaver to -0.04% at alpha=0.3 and ~+0.2% flat over
   alpha=0.25-0.50 (test-field A~1e-4-3e-4, mode projection); it discriminates
   Leaver from hydrogenic at large alpha. Validates the mode + resolution.
2. **Flux diagnostic + one Gamma_nlm point — IN PROGRESS (main blocker).** E_cloud &
   F_H are implemented and VERIFIED (fixed-slice energy balance dE/dt=F_in-F_out
   holds to corr 0.999). NB **alpha=0.42 is NOT superradiant at a=0.9** (band edge
   is alpha<=0.30); use alpha~0.25-0.30. The blocker is signal-to-noise: the
   superradiant flux (~4e-9) is buried ~1000x under a secular
   discretization-relaxation flux (~5e-6), because the continuum Leaver mode is
   not an exact eigenmode of the finite-difference operator. Longer runs do NOT
   help (secular, not oscillatory). Levers: higher near-horizon resolution, a
   discrete-stationary initial mode, and an apparent-horizon mass/spin
   cross-check. Make-or-break.
3. **Full (α, a) Gamma_nlm sweep** → the benchmark table + validity map vs the
   continued-fraction solver. Deliverable.

## Cost

Trivial vs the BBH run: each point ~1 node, minutes–hours at max_level 5–6,
L=128. The whole sweep is a day or two of small jobs, runnable alongside the
BBH production run.

## Open questions / risks

- **Near-horizon flux sphere** in moving-puncture coordinates: the sphere must
  sit outside r₊ where coordinates are well-behaved; if the plateau is noisy,
  either move to the fixed-BG (Cowling) option or cross-check with AH mass/spin.
- **Grown-cloud amplitude** A: **CORRECTED FINDING -- backreaction is NOT
  automatically negligible.** At A=1e-3 the cloud shifts E_nlm by ~-1.6% on its
  own (M_cloud/M a few to ~15%); this was the mysterious deficit. Use A~3e-4 or
  smaller for a test-field benchmark. Conveniently that is also near the physical
  saturated amplitude M_cloud/M ~ alpha*Delta_a/m (~0.007 at alpha=0.3, larger at
  lower alpha), so a well-chosen A is both a clean benchmark and physical.
- **E_nlm vs hydrogenic**: the continued-fraction (Leaver) value is the correct
  target, not leading hydrogenic. The old "~9% below hydrogenic" was the
  backreaction-contaminated single-point-probe measurement; with the eigenmode
  seed + mode projection at test-field amplitude, NR sits on Leaver to ~+0.2%
  across alpha, and Leaver-minus-hydrogenic is only +0.1% (alpha=0.3) to +1.3%
  (alpha=0.5) -- exactly the gap the corrected sweep now resolves in Leaver's favour.
