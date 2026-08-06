# Project 1.2: Tier-1 Calibration — Superradiant Cloud Dynamics (Frozen Kerr)

> **Status: PRIMARY FOCUS.** This is the foundation of a multi-tier superradiance exploration program (see CLAUDE.md). Tier 1 (this project) calibrates and validates the physics on fixed backgrounds. Tier 2 (BBH validation run, `NR_BBH_SCOPING.md`) proves the code works on realistic problems. Tier 3 (exploratory) will investigate novel regimes once Tier 1–2 are complete and robust.

>
> **UPDATE 2026-07-28 (Project 1.2-A / single-BH linear rates).** The linear-rates
> strand is well underway; see `Examples/AxionSuperradiance/linear_rates/`
> (SESSION_HANDOFF_2.md, PROGRESS.md, linear_rates_report.pdf). Two claims in this
> scoping doc are now CORRECTED (in place below): (i) "backreaction is negligible
> (East 2017)" holds only if the numerical seed amplitude is chosen small enough
> -- at A=1e-3 the cloud was a few-to-~15% of M and self-gravity shifted E_nlm by
> ~2%, which was a months-long red herring; use A~3e-4; and (ii) the fixed-background
> ("Cowling") capability we "don't have yet" is now BUILT for the single-BH case
> (param `evolve_metric=0`). E_nlm is validated vs Leaver to sub-0.3%; Gamma_nlm is
> the open blocker (near-horizon flux numerics).

## Quick Summary: Tier-1 Roadmap

| Phase | What | Cost | Status | Output |
|---|---|---|---|---|
| **1A** | Linear rates at α ∈ [0.3, 0.6], measure E_nlm & Γ_nlm vs Leaver | ~1 week compute | In progress | Validated eigenmode seed |
| **1B** | Nonlinear saturation: add self-interaction, sweep amplitudes | ~1–2 weeks compute | Next (start after 1A) | 1st publishable paper |
| **1C** | Full backreaction: evolve metric, measure Γ suppression | ~2–3 weeks compute | After 1B | 2nd publishable paper |
| **1D** | Tidal disruption: superposed binary, measure ε_crit | Later | After 1C | Solver input calibration |

All phases use frozen analytic backgrounds (no CCZ4/TwoPunctures). High science output per core-hour.

---

## What Project 1.2 is

Project 1.2 numerically **calibrates the three semi-analytic inputs of the
Project 1.1 solver** against 3+1D evolutions, and maps where the hydrogenic /
linear / static-tide approximations may be trusted across the (α, f_a) plane:

1. **Linear growth rates** — benchmark the continued-fraction (Leaver/Dolan)
   values at *large α*, where perturbative expansions are least reliable.
2. **Tidal-disruption threshold** — for an *orbiting* companion at large α,
   generalizing the static, small-α, free-field picture of Cardoso 2020
   (ε_crit ∝ α⁶ makes high-ℓ clouds fragile as α decreases).
3. **Self-interaction-driven level mixing** — at finite occupation, in the
   relativistic, binary-embedded regime (never done for a bound cloud).

Deliverable: numerically-calibrated corrections + validity boundaries feeding
back into the solver. This is a *rates/corrections* product, not a waveform.

## The core strategic move (why this is cheap)

Project 1.2 **sidesteps the superradiant-timescale barrier** two ways:

- **Fixed analytic background.** Cloud backreaction is negligible for a
  *realistically-grown* cloud (East 2017) -- **but NOT automatically**: a
  numerical seed must be tuned small (M_cloud/M ~ alpha*Delta_a/m, i.e. A~3e-4;
  A=1e-3 gave M_cloud/M a few-to-~15% and a spurious ~2% E_nlm shift).
  so the scalar is evolved on a *prescribed, non-evolving* analytic metric —
  single-BH (Kerr) and superposed-binary (two boosted Schwarzschilds) — with
  **no CCZ4, no TwoPunctures constraint-solving, no moving punctures.** The
  initial-data constraint-violation risk (the *biggest* risk in
  `NR_BBH_SCOPING.md`) does not exist on a fixed background.
- **Start from an already-grown cloud, run few e-folds.** Initialize a
  representative saturated/grown configuration rather than evolving seed →
  saturation. Tidal disruption and self-interaction mixing act on
  amplitude-/environment-set timescales (not the slow superradiant time), so
  they manifest within a tractable window.

## Contrast with the paper's NR run (NR_BBH_SCOPING.md)

| | Paper reproduction (primary) | Project 1.2 (exploratory) |
|---|---|---|
| Metric | Full CCZ4 + TwoPunctures + moving punctures | Analytic, **fixed** |
| Backreaction | Self-consistent | Neglected |
| Cloud | Grown/relaxed from dilute superpose | Initialized already-grown |
| Window | 10-orbit ~1350 M to merger | Short, few-e-fold |
| Cost | ~10⁴ core-hr, production QOS | Much cheaper |
| Measures | Merger waveform / dephasing (Fig. 1) | Rates + correction factors |

## The one capability we don't have yet

`AxionSuperradianceLevel` uses `MatterCCZ4RHS` — it **evolves the metric**.
**UPDATE: the single-BH fixed-background (Cowling) capability is now BUILT** — the
param `evolve_metric=0` zeroes the RHS of all CCZ4 vars, freezing g_μν at analytic
Kerr while evolving only phi,Pi (verified: chi identical to 10 dp over a run). The
binary case (below) is still unbuilt. Original notes:

- Port GRChombo's upstream fixed-background matter framework (FixedBG* classes),
  or add a "Cowling mode" that skips the CCZ4 RHS and holds the metric vars.
- Single-BH: reuses the existing `KerrBH` analytic metric — modest change.
- Binary: needs a **new analytic superposed-binary background** with a
  *prescribed companion orbit* — genuinely new code.

## First target (chosen): Linear rates at large α

Reuses the most existing machinery:

- **Background:** existing `KerrBH` analytic metric (already used by the example).
- **Initial data:** existing `InitialAxionData` n=2,l=m=1 hydrogenic eigenmode
  seeding — but initialize an *already-grown* amplitude.
- **Diagnostics:** existing `ScalarFieldProbe` + `viz/extract_frequency.py`
  (E_nlm already validated; ~9% below leading hydrogenic at α=0.4, right direction).
- **New pieces:**
  1. Fixed-BG evolution mode (so growth isn't polluted by metric evolution /
     near-extremal horizon instability that NaN'd the a=0.99 CCZ4 run at t~180M).
  2. **Gamma_nlm extraction.** Previously "unmeasurable from amplitude" (~1e-7/M) —
     but starting from a *grown* cloud + a clean fixed BG + a few-e-fold window
     is exactly what makes Gamma_nlm tractable (measure d ln|φ|/dt, or horizon flux).
  3. Benchmark E_nlm, Gamma_nlm vs the Project 1.1 continued-fraction solver at large α
     (α ~ 0.3–0.5+), where perturbative formulas break down.

### Rough milestones (linear-rates track)

1. Add fixed-BG (Cowling) scalar evolution to a copy of the example; verify on
   Kerr that a hydrogenic eigenmode oscillates at E_nlm with no metric drift.
2. Extract Gamma_nlm from a grown cloud via amplitude-growth rate; cross-check horizon
   flux. Confirm superradiant sign (Gamma_nlm > 0) for m=1, a>0, α below the threshold.
3. Sweep α and a; build the E_nlm(α,a), Gamma_nlm(α,a) comparison table vs the
   continued-fraction values. Flag where they diverge (the deliverable).

## Tier-1 Full Roadmap (not yet all started)

### Phase 1A: Linear rates (in progress)
- Eigenmode seed validation at α ∈ [0.3, 0.6], a ∈ [0.5, 0.99]
- Benchmark E_nlm and Γ_nlm vs Leaver
- Status: linear rates extraction in progress; eigenmode seed built

### Phase 1B: Nonlinear saturation (next, ~1–2 weeks compute)
- Add self-interaction term to `Potential.hpp` (axion cosine or quartic)
- Frozen-Kerr nonlinear amplitude sweeps at same (α, a) grid
- Measure: saturation amplitude vs initial amplitude, mode-mixing onset
- Compare to nonlinear-Schrödinger predictions
- **Deliverable:** publishable paper on self-interaction saturation dynamics

### Phase 1C: Single-BH backreaction (next, ~2–3 weeks compute)
- Same (α, a) grid with `evolve_metric = 1` (full GR feedback)
- Measure backreaction suppression of Γ_nlm, horizon mass/spin accretion
- Compare frozen vs backreacting curves to quantify the effect
- Identify regimes where backreaction is negligible vs critical
- **Deliverable:** backreaction-effect map + second publishable paper

### Phase 1D (later): Tidal disruption
- Analytic superposed-binary background with prescribed orbit
- Grown cloud; measure ε_crit vs α⁶ static prediction
- Sweep orbital frequency and mass ratio
- **Deliverable:** tidal-disruption calibration for the semi-analytic solver

All Phase-1 work uses fixed analytic backgrounds (no CCZ4, no constraint-solving). High scientific output per core-hour; enables Phase 2 & 3.
