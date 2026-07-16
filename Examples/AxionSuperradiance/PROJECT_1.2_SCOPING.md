# Scoping: Project 1.2 — NR validation of superradiant cloud dynamics

> **Status: EXPLORATORY.** Primary focus remains reproducing arXiv:2510.17967
> (the BBH-in-scalar dephasing paper), including the full-GR TwoPunctures
> coalescence run scoped in `NR_BBH_SCOPING.md`, which stays on the critical
> path. This document scopes a *separate, additional* strand we are only
> beginning to explore. Nothing here supersedes the paper-reproduction plan.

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

- **Fixed analytic background.** Cloud backreaction is negligible (East 2017),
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

`AxionSuperradianceLevel` uses `MatterCCZ4RHS` — it **evolves the metric**. This
fork's `Source/` has **no fixed-background framework**. Project 1.2 needs a
fixed-BG (Cowling) scalar evolution: freeze g_μν to an analytic form, evolve only
the Klein-Gordon scalar. Options:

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
  (ω_R already validated; ~9% below leading hydrogenic at α=0.4, right direction).
- **New pieces:**
  1. Fixed-BG evolution mode (so growth isn't polluted by metric evolution /
     near-extremal horizon instability that NaN'd the a=0.99 CCZ4 run at t~180M).
  2. **ω_I extraction.** Previously "unmeasurable from amplitude" (~1e-7/M) —
     but starting from a *grown* cloud + a clean fixed BG + a few-e-fold window
     is exactly what makes ω_I tractable (measure d ln|φ|/dt, or horizon flux).
  3. Benchmark ω_R, ω_I vs the Project 1.1 continued-fraction solver at large α
     (α ~ 0.3–0.5+), where perturbative formulas break down.

### Rough milestones (linear-rates track)

1. Add fixed-BG (Cowling) scalar evolution to a copy of the example; verify on
   Kerr that a hydrogenic eigenmode oscillates at ω_R with no metric drift.
2. Extract ω_I from a grown cloud via amplitude-growth rate; cross-check horizon
   flux. Confirm superradiant sign (ω_I > 0) for m=1, a>0, α below the threshold.
3. Sweep α and a; build the ω_R(α,a), ω_I(α,a) comparison table vs the
   continued-fraction values. Flag where they diverge (the deliverable).

## Later targets (not yet scoped in detail)

- **Tidal disruption:** analytic superposed-binary BG + prescribed orbit; grown
  cloud; measure the critical tidal moment ε_crit vs the α⁶ static prediction as
  a function of orbital frequency at large α.
- **Self-interaction mixing:** requires a **new self-interaction potential**
  (`Potential.hpp` is currently ½m²φ² only — add the axion cosine / quartic);
  finite-occupation level-transfer efficiency.
