# Scoping: Project 1.2-A — single-BH linear superradiant rates (ω_R, ω_I)

> **Status: EXPLORATORY** (Project 1.2, side-strand — see `PROJECT_1.2_SCOPING.md`).
> Primary focus remains reproducing arXiv:2510.17967. Advisor suggested starting
> with a single BH for simplicity; this is the concrete plan. It reuses the
> existing `AxionSuperradiance` example almost wholesale.

## Goal / deliverable

Extract the **linear superradiant frequencies** of the fastest-growing scalar
bound state (n=2, l=m=1) around a single Kerr BH, in full 3+1D, and benchmark
them against the continued-fraction (Leaver/Dolan) values across (α, a):

- **ω_R** — real oscillation frequency (mostly done; refine + sweep).
- **ω_I** — superradiant growth rate (the hard part; via horizon flux).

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

## The ω_I subtlety (this drives the whole design)

You **cannot** get ω_I from amplitude growth: even at the large-α peak,
ω_I ~ 1.5×10⁻⁷/M for l=m=1, so one e-fold is ~7×10⁶ M — utterly infeasible to
evolve (M3 did 800 M in 14 h). Instead measure the **instantaneous horizon
energy flux** of an already-grown cloud (East–Pretorius method):

    ω_I = F_H / (2 E_cloud)

- **E_cloud** = ∫ ρ dV — volume integral of the scalar energy density.
- **F_H** = energy flux of the scalar field through a sphere just outside the
  horizon = ∮ (−T^r_ν ξ^ν) √γ dΩ, ξ = ∂_t (Kerr timelike Killing vector).
  For a *growing* (superradiant) mode energy flows **out** of the BH into the
  cloud (F_H > 0 in the cloud's favour); the sign is the superradiance check
  (ω_R < m Ω_H).

Both are local/instantaneous quantities measurable over a few hundred M even
though the e-fold time is enormous — that is what makes the window tractable.
Cross-checks: (i) dE_cloud/dt over the run should equal 2 ω_I E_cloud;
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
2. **Add ω_I flux diagnostics** — the one real new piece:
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
4. **Refine ω_R extraction** (optional) — project φ onto Y₁₁ on a small sphere
   (via SurfaceExtraction) instead of a single point, for a cleaner single-mode
   f(t); the existing probe + `viz/extract_frequency.py` FFT already gives ω_R.

## Reference values: a small Leaver solver (Project 1.1 companion)

Implement Leaver's continued-fraction for the Kerr massive-scalar bound state
(ω_R, ω_I vs α, a, l, m) — standard, ~tens of lines of Python. This *is* the
Project 1.1 linear input; the NR sweep benchmarks against it. Fallback: use
published Dolan (2007) tables while the solver is built.

## Parameter / sweep plan

Mode: l = m = 1 (n=2) throughout.

- **α sweep** at fixed a = 0.9: α ∈ {0.2, 0.3, 0.4, 0.5}. Map ω_R(α), ω_I(α);
  ω_I peaks near α ≈ 0.42. This is the headline (α, rate) curve vs continued-fraction.
- **spin sweep** at fixed α ≈ 0.42: a ∈ {0.7, 0.9} (avoid near-extremal). Higher
  a → larger ω_I and stronger superradiance.
- Each point: seed grown l=m=1 cloud, evolve ~500 M, discard the first ~100 M
  (gauge transient), fit the F_H/(2 E_cloud) plateau for ω_I and FFT φ(t) for ω_R.

## Milestones (de-risking order)

1. **ω_R sweep (cheap, mostly done).** Single-mode seed, α sweep at a=0.9,
   confirm ω_R vs continued-fraction. Validates the mode + resolution.
2. **Flux diagnostic + one ω_I point.** Implement E_cloud & F_H; on one
   (α=0.42, a=0.9) run confirm F_H/(2E_cloud) reaches a clean plateau, the
   large-r flux ≈ 0, and the sign is superradiant. This is the make-or-break step.
3. **Full (α, a) ω_I sweep** → the benchmark table + validity map vs the
   continued-fraction solver. Deliverable.

## Cost

Trivial vs the BBH run: each point ~1 node, minutes–hours at max_level 5–6,
L=128. The whole sweep is a day or two of small jobs, runnable alongside the
BBH production run.

## Open questions / risks

- **Near-horizon flux sphere** in moving-puncture coordinates: the sphere must
  sit outside r₊ where coordinates are well-behaved; if the plateau is noisy,
  either move to the fixed-BG (Cowling) option or cross-check with AH mass/spin.
- **Grown-cloud amplitude** A: large enough for a clean flux signal, small enough
  that backreaction stays negligible (monitor Ham/Mom; the field is linear here).
- **ω_R relativistic shift**: already saw ~9% below leading hydrogenic at α=0.4 —
  expected; the continued-fraction value is the correct target, not hydrogenic.
