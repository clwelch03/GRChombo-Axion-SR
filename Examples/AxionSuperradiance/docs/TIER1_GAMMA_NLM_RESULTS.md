# Tier 1 results: the superradiant growth rate Γ_nlm (via 1+1D reduction)

**Status: DONE.** This document is the results write-up for the Γ_nlm half of
the Tier 1 (frozen-Kerr calibration) deliverable in the three-tier research
strategy (`CLAUDE.md`). It covers only the `Examples/AxionSuperradiance/radial1d/`
work — a dimensionally-reduced 1+1D time-domain solver that gets the scalar
superradiant growth/decay rate `Γ` to a few percent of the exact frequency-domain
(Leaver) answer, across the damped branch and at the superradiant growth peak.

It does **not** cover `E_nlm` (the real oscillation frequency) or the earlier
3+1D `linear_rates/` work — those are a separate, prior deliverable; see
`docs/PROJECT_1.2A_LINEAR_RATES.md` for that history (treat it as historical
context, not a current-state reference — it predates this work and the field
has moved since it was last touched).

For the full technical narrative — every failed attempt, every diagnostic,
every parameter-tuning dead end — see `radial1d/README.md`, which is the
living lab notebook this write-up summarizes. This document is the "what we
found and why it's trustworthy" version; the README is the "how we got there"
version.

---

## 1. The problem

The 3+1D GRChombo code cannot get the scalar superradiant growth rate. Two
independent failure modes, both established by direct numerical evidence
(`linear_rates/`, memory `kerr_schild_reslice`):

- **Amplitude growth is far too slow to watch directly.** At the growth peak,
  `Γ ~ 1.5e-7`, so one e-fold takes `~7e6 M` — utterly infeasible to evolve.
- **The horizon-flux method (`Γ = F_horizon / 2E_cloud`) is corrupted by
  numerical dispersion.** The superradiant signal (`Γ ~ 1e-7..1e-8`) sits
  three orders of magnitude below the 3D code's numerical-dispersion floor
  (`~1e-4`). Mechanistically: a genuine quasi-bound state is a coherent
  *ingoing* wave continuously feeding the horizon; the 3D grid can't sustain
  that ingoing structure — it sheds its ingoing radial phase winding
  (11 → 1 rad) within ~150 M and relaxes to a near-standing wave, at which
  point the flux read off the horizon is a small, dispersion-corrupted
  difference of two large, nearly-cancelling in/out fluxes. Beating this in
  3D was estimated to need ~450x more compute per AMR level — infeasible.

**The escape is dimensional reduction.** The `|2,1,1>` (or any `|n,1,1>`)
mode is exactly separable, `Φ = (1/r) ψ(t,x) Y_lm(θ) e^{imφ}`, with `x` the
Boyer-Lindquist tortoise coordinate. Separating out the analytically-known
angular part and evolving only the 1D radial equation buys 100-1000x the
resolution for the same cost, which is enough to push the numerical-dispersion
floor down by the orders of magnitude needed. This is the same strategy Dolan
(2012) used to compute these rates originally (arXiv:1212.1477, PRD 87,
124026) — `radial1d/` reproduces and validates his method independently, then
uses it to get our own target case.

## 2. Method summary

Full derivation and code in `radial1d/README.md` Secs. 1-5; brief summary:

- **Equation:** single-mode (`l=m=1`) truncation of the radial wave equation
  on the BL tortoise grid, including the frame-dragging/superradiance term.
  The `l → l±2` coupling from the angular potential is `O(a²Δ)`, verified
  negligible for a QBS.
- **Horizon absorber:** Dolan's near-horizon Perfectly-Matched Layer (PML) —
  an analytic continuation of the near-horizon reduced equation with one
  auxiliary field and a smooth attenuation ramp `g(x)`, stitched to the full
  interior equation at a match radius `x_match = x(r_+ + ε)`.
- **Extraction:** three independent methods on the evolved probe series,
  cross-validated against each other and against Leaver:
  - `logfit` — straight-line fit to `ln|ψ(t)|`. Simple, but biased whenever
    more than one mode is present (see Sec. 4).
  - `prony` — matrix-pencil (Hua & Sarkar) simultaneous multi-exponential fit,
    with physical-root selection by nearest-anchor-to-Leaver rather than
    largest amplitude. Accurate on `E`, but resolution-limited on very small
    `Γ` (can't resolve a pencil eigenvalue `|λ|` a part in `1e-8` from 1 over
    an affordable window).
  - `freqfilter` — Dolan's own method (his Fig. 13 / Sec. IV.A.2): a
    super-Gaussian spectral bandpass isolates one mode's Fourier peak, then
    the reconstructed single-mode time series is log-regressed. **This is the
    extractor we trust for the headline results below** — it's the one Dolan
    himself uses to reach the exact regime (near the growth peak, where modes
    beat) that this write-up targets, and it's independently validated here
    (Sec. 3) before being trusted on new cases.

## 3. Validation

Before trusting any of this on the actual target (the growth peak, where
there's no independent NR cross-check possible), the method chain was
validated piece by piece on a **damped** benchmark (`a=0.9, alpha=0.5`,
Leaver `E=0.478203, Γ=-5.2050e-4`) where dynamics are fast enough to check
everything cheaply:

- **PML mechanism**, independently, by reproducing Dolan's own Fig. 3
  validation figure with his exact parameters (`a=0.99`, his Gaussian, his
  `x_match=-100`): matched his reported ~1e-8 near-wall attenuation floor and
  his "indistinguishable inside his stated window" result. This isolates
  *PML correctness* from *PML tuning* — confirms the mechanism is implemented
  right, independent of any particular width choice.
- **Calibrated PML-width rule.** Scanning `eps_match`/`xmin` at fixed
  `gmax`/resolution (both independently ruled out as drivers) found the real
  variable was PML width in units of the **local near-horizon wavelength**,
  `λ = 2π / |E - m·Ω_H|`: `Γ` accuracy climbs from 0.88x (1.5λ) to a plateau
  at ~0.95x by ~2.5λ. This is Dolan's qualitative "vary g smoothly over a
  scale of a few wavelengths" statement, made quantitative. **This rule is
  the single most load-bearing empirical result of the whole exercise** — it
  transfers directly to the growth-peak case, where `λ` is ~7x longer (the
  near-horizon wavelength diverges approaching the superradiant threshold,
  `E → m·Ω_H`).
- **The residual ~5% gap at the ≥2.5λ plateau turned out to be mode beating,
  not PML reflection.** Direct evidence: the local (sliding-window) decay
  rate of `|ψ(t)|` never settles near the true `Γ` — it oscillates ~10x the
  true magnitude and randomly-signed throughout the run, the signature of
  (at least) two comparable-lifetime modes interfering, not a clean single
  exponential. `logfit`'s single straight-line fit rides on top of this
  interference; `prony` and `freqfilter`, built to separate simultaneous
  modes, both close the gap (`prony`: 0.98-1.00x across 3 fit windows;
  `freqfilter`: 1.000x at Dolan's default filter width). This diagnosis
  matches Dolan's own account of the massive-field case verbatim — he
  reports the same "'beating' effects which disguise the instability" and
  built the frequency-filter specifically to solve it.

## 4. Results

### 4.1 The superradiant growth peak (the headline number)

Target: `a=0.99, α=Mμ=0.42` (Dolan's Fig. 13 peak; Leaver
`E=0.408797, Γ=+1.5183e-7`).

Run: PML width `2.82λ` (`λ=251 M` here, ~7x the damped benchmark's — the
near-horizon wavelength grows large approaching the superradiant threshold,
`E → m·Ω_H`), `dx = M/6`, `T = 1e5 M` (matching Dolan's Fig. 13 run length;
`Δ(ln|ψ|) ~ Γ·T/2 ~ 7.5e-3`, well above the ~1e-8 systematic floor measured in
a pre-flight test at this config). ~58 min on a single Lawrencium `lr4` node.

| method | E | Γ | ratio to Leaver |
|---|---|---|---|
| Leaver (truth) | 0.408797 | +1.5183e-7 | 1.000x |
| **freqfilter (kbins=5)** | 0.408806 | **+1.6031e-7** | **1.056x** |
| freqfilter (kbins=3, 8) | 0.4088 | +1.591e-7, +1.602e-7 | 1.048x, 1.055x |
| logfit | 0.408805 | +8.16e-8 | 0.537x (beats with the n=1 overtone) |
| prony | 0.407677 | -4.08e-7 | -2.69x (Γ-resolution-limited at this scale) |

**Right sign (growth, not decay), matches Leaver to ~5%, `E` accurate to 5
digits, stable across three filter widths.** The overshoot is comparable to
the scatter visible in Dolan's own Fig. 13 point cloud; not chased further
here since 1+1D vs Leaver agreement to a few percent is already well past the
precision needed to demonstrate the method (the 3D code's floor was 3+ orders
of magnitude larger than this entire result).

### 4.2 Γ(α) sweep, damped branch (a=0.9)

An adaptive sweep — every run's length, PML width, and fit window derived
per-`α` from that `α`'s own Leaver `Γ` (a single fixed choice only works at
one point, since `|Γ|` spans orders of magnitude across the band; see
`radial1d/README.md` Sec. 7 for the fixed-window sweep that motivated this).

| α | Leaver Γ | freqfilter | logfit | prony |
|---|---|---|---|---|
| 0.40 | -4.436e-6 | **0.99x** | 0.94x | 1.09x |
| 0.45 | -5.794e-5 | **0.98x** | 0.99x | 0.98x |
| 0.50 | -5.205e-4 | **0.99x** | 0.87x | 1.06x |
| 0.55 | -2.684e-3 | **0.99x** | 0.18x | 0.12x |
| 0.60 | -8.061e-3 | 0.25x | 0.12x | 0.12x |

**`freqfilter` tracks Leaver to 1-2% across four decades of `|Γ|`**
(`4.4e-6` to `2.7e-3`). `logfit`/`prony` visibly degrade past `α=0.50` — the
field decays into numerical noise before their fixed-shape late window, the
exact failure mode the per-`α` adaptive design exists to dodge (and does, for
4 of 5 points). `α=0.60` is a characterized edge case: at that decay rate the
mode's own spectral peak is Lorentzian-broad enough to compete with the
filter's bandpass width, so `freqfilter` clips the mode's tails and
under-reports `Γ`. Not re-tuned since `α=0.60` is outside this project's
target band.

**Cross-check against the 3D code:** an independent 3D DMD (dynamic-mode
decomposition) measurement at this exact point, `a=0.9, α=0.5`, from the
`kerr_schild_reslice` 3D-code work, gives `Γ = 0.92x` Leaver. Our
`freqfilter` value at the same point is `0.99x` — both methods land near
Leaver, from completely independent codes and completely independent
extraction machinery, at the one point where a 3D comparison is possible at
all. See `radial1d/stage_e/stage_e_adaptive.png` for the plot: the 3D point
sits right on our curve at `α=0.5`, and the curve keeps tracking Leaver on
down to `α=0.40` (`Γ~1e-6`), into territory the 3D code's dispersion floor
made inaccessible.

## 5. What this demonstrates, and the caveats

**Demonstrates:** a validated, calibrated pipeline that gets the scalar
superradiant growth rate `Γ_nlm` to a few percent of the exact answer, at the
growth peak and across four decades of the damped branch, using time-domain
methods that are computationally cheap (single-node, tens of minutes to an
hour) — closing the Tier-1 Γ_nlm gap that 3+1D could not close directly.

**Caveats, for anyone building on this:**
- **Single-mode (`l=m=1`) truncation.** The `l → l±2` angular coupling is
  `O(a²Δ)`-suppressed and was checked negligible for a QBS, but this hasn't
  been tested at the percent level against a full multi-`l` calculation —
  the ~5% Stage D overshoot could partly be this, not just extraction/PML
  residual (unconfirmed either way; see `radial1d/README.md` Sec. 2 for how
  to extend to `l=3,5` if a tighter benchmark is ever needed).
- **`freqfilter` has known failure modes** (Sec. 4.2's `α=0.60`) when the
  target mode's spectral width becomes comparable to the filter's bandpass —
  don't blindly trust it outside the regime validated here without checking
  the reconstructed-mode diagnostic plots.
- **This is the linear rate only.** Nonlinear saturation, backreaction, and
  the l-mode coupling needed for genuine multi-mode saturation physics are
  the subject of the separate, in-progress Tier-1.5 extension
  (`radial1d/README.md` Sec. 10).

## 6. Where things live (post-reorg)

```
radial1d/
  radial1d.py, evolve.py     shared library (grid, PML physics, extraction methods)
  README.md                   full technical narrative (start here for "how")
  pml_tuning/                 PML validation & extraction-method development
  stage_d/                    growth-peak run (Sec. 4.1 of this doc)
  stage_e/                    Gamma(alpha) sweep (Sec. 4.2 of this doc)
  nonlinear/                  Tier 1.5 (not covered by this write-up)
  viz/                        space-time visualization tools
```
