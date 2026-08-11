# Tier 1.5 results: nonlinear saturation of the superradiant cloud (1+1D)

**Status: characterized (a clean, partly-negative result).** This is the
results write-up for the nonlinear-self-interaction half of the Tier-1
(frozen-Kerr calibration) deliverable — the companion to
`TIER1_GAMMA_NLM_RESULTS.md` (the linear-rate half). It covers the
`radial1d/nonlinear/` work: the RWA quartic self-interaction, the coupled
(l, m=1) angular tower, the clean eigenmode seed, and the Gamma(A, l_max)
growth-suppression sweep at the superradiant growth peak.

The headline: **in the 1+1D rotating-wave framework, saturation of the growth
rate is detuning-driven, and the multi-mode angular cascade is a weak,
off-resonant sideband (~0.1%).**

Honest scoping up front, so this is not over-read: the RWA keeps ONLY the
resonant piece of the cubic, so "detuning dominates" is largely what we built
in — the level-transition physics lives in the non-resonant terms we dropped,
and BH spindown in the backreaction we froze. This is NOT a measurement of where
some approximation fails (that would be a statement about the linear
hydrogenic/perturbative spectrum — a different question this work does not
touch). What the exercise genuinely delivers is (i) a validated, calibrated
*number* for the RWA detuning suppression `Gamma(A)` at the growth peak, and
(ii) a quantitative bound (~0.1%) showing the angular cascade is negligible.
Its main value is scoping: it makes explicit that the channels believed to
dominate physically are outside this tool by construction, which is the concrete
motivation for the backreaction step.

For the full technical narrative (derivations, every diagnostic) see
`radial1d/README.md` Sec. 10. This is the summary.

---

## 1. The question

Superradiant clouds do not grow forever. The linear rate `Gamma_nlm > 0`
(Tier-1 linear deliverable) must roll over to zero at some saturation
amplitude. The literature (Baryakhtar et al. arXiv:2011.11646; Yoshino-Kodama
arXiv:1203.5070) identifies several saturation channels; the Tier-1.5 question
is **which of them the calibrated 1+1D frozen-Kerr framework can actually
measure, and what it says quantitatively where it can.**

| channel | physics | in reach of 1+1D RWA? |
|---|---|---|
| detuning | `omega(A) -> m*Omega_H` shuts off superradiance | **yes** (the only lever here) |
| level transitions | 211+211 -> other (n,l) bound/continuum modes; Baryakhtar's dominant quartic channel | **no** — needs modes at *other frequencies* |
| BH spindown | cloud extracts J; `a` drops until `m*Omega_H -> omega` | **no** — a backreaction effect; frozen metric can't see it |
| bosenova | attractive lambda, strong coupling, radial self-focusing | partially (mostly radial) |

## 2. Method

- **RWA quartic.** The axion self-interaction `V = (1/2)mu^2 Phi^2 +
  (lambda/4!)Phi^4` contributes `-(lambda/6)Phi^3` to the EOM. Keeping the
  rotating-wave (resonant) piece gives the Gross-Pitaevskii cubic
  `(3/4)|psi|^2 psi`, which enters as an amplitude-dependent potential shift
  `Vc -> Vc + Delta*lambda_quartic*|psi|^2` (README 10.2). Signed knob
  `lambda_quartic` (<0 attractive/axion, >0 repulsive).
- **Coupled (l, m=1) tower.** `Phi = (1/r) sum_l psi_l(t,r) Y_{l1} e^{i phi}`,
  odd sector l=1,3,5,... The resonant cubic couples channels through the exact
  four-harmonic angular overlaps `Q^j_{abc}` (Gauss-Legendre quadrature,
  `angular.py`); each channel carries its own linear radial operator.
- **Clean eigenmode seed.** `radial1d.eigenmode_seed`: `psi = A*normalized(r*R)`
  from the Leaver series at the eigenfrequency, WITH the matching momentum
  `pi = -i*omega*psi` so the state is a pure `e^{-i omega t}` mode. This removes
  the shedding transient the Gaussian seed produces (Sec. 3).
- **Extraction.** Dolan `freqfilter` (the Tier-1 workhorse), **re-centered on
  the FFT spectral peak** rather than the linear Leaver E, because the amplitude
  detunes the frequency and a fixed-E filter clips the shifted mode at A>=2.
  Cross-checked against `logfit` (which agrees once the seed is clean).

## 3. Validation

- **Tower gate (`tower_test.py`): 4/4 PASS.** Four exact-answer checks, none
  fit-dependent: [1] the l_max=1 tower reproduces the single-mode solver to
  machine precision (6e-15); [2] l=3 is EXACTLY zero at lambda=0 and LINEAR in
  lambda when sourced (ratio 2.012); [3] the cubic does no net work on the
  evolved state (`|sum_j Im(psi_j* F_j)|/sum_j|psi_j* F_j|` = 3.9e-16); [4] the
  l=5 cascade is second-generation (fills after l=3; early power law t^2.11 vs
  t^0.98). Figure: `radial1d/nonlinear/tower_gate_results.png`. (Two of the four
  metrics were initially mis-designed and reworked; see the README / git log —
  the code was never wrong.)
- **Eigenmode seed (`eigenmode_seed_test.py`).** On a linear (lambda=0) damped
  run it recovers the Leaver Gamma to ~6% (logfit 0.94x, late-mean 1.05x) with
  **~400x less transient wobble** than the Gaussian (std(inst_gamma)/|Gamma| =
  0.94 vs 388); the Gaussian at the same T has not converged to the right sign.
  Figure: `radial1d/eigenmode_seed_test.png`.

## 4. Result: Gamma(A, l_max) at the growth peak

Run: the validated Stage-D growth-peak config (a=0.99, alpha=0.42, Leaver
`Gamma=+1.5183e-7`), Dolan PML at 2.82 lambda, N=6000, T=1e5 M, eigenmode seed,
freqfilter re-centered on the peak. Sweep l_max in {1,3} x A in {1,2,4} at
lambda=0.02, plus a lambda=0 baseline. (SLURM array `24920850`; l_max=5 timed
out at 10h and was dropped as predictably negligible — see Sec. 5.)

| l_max | A | lambda | E_l1 | Gamma_l1 | ratio to Leaver |
|---|---|---|---|---|---|
| 1 | 2 | 0    | 0.408806 | +1.6032e-7 | 1.056x (baseline) |
| 1 | 1 | 0.02 | 0.408862 | +1.5683e-7 | 1.033x |
| 1 | 2 | 0.02 | 0.409026 | +1.4685e-7 | 0.967x |
| 1 | 4 | 0.02 | 0.409602 | +1.1654e-7 | 0.768x |
| 3 | 1 | 0.02 | 0.408862 | +1.5683e-7 | 1.033x |
| 3 | 2 | 0.02 | 0.409025 | +1.4687e-7 | 0.967x |
| 3 | 4 | 0.02 | 0.409598 | +1.1650e-7 | 0.767x |

Figure: `radial1d/nonlinear/gamma_sweep/tower_gamma_results.png`.

**Findings:**
1. **The pipeline validates.** The lambda=0 baseline is +1.6032e-7 = 1.056x
   Leaver — reproducing the Stage-D linear headline exactly, now with the
   eigenmode-seeded tower.
2. **Growth is suppressed by amplitude, as `Delta_Gamma ~ A^2`** (1.033x ->
   0.967x -> 0.768x for A=1,2,4). The frequency simultaneously detunes UP toward
   `m*Omega_H` (E: 0.40886 -> 0.40903 -> 0.40960). Because Gamma is
   hyper-sensitive to the near-threshold gap `(m*Omega_H - E)`, a ~3% detuning
   already gives ~23% growth suppression at A=4; full shut-off (Gamma -> 0)
   still requires E -> m*Omega_H (large A).
3. **l_max=1 and l_max=3 COINCIDE to 3-4 digits.** The multi-mode angular
   cascade contributes ~0.1% of the suppression. The l=3 channel is a **forced,
   off-resonant sideband**: it sits at the l=1 frequency (E identical, not an
   l=3 eigenfrequency) and grows at 3x the l=1 rate (driven by `psi_1^3`) — it
   is not an independent mode and cannot resonantly build up, because there is
   no l=3 bound state at `omega_211` (l=3 states need n>=4).

**The physical knob is `lambda*A^2`, not A.** Rescaling `psi = A*u` makes the
cubic scale as `lambda*A^2` while the linear terms scale as 1, so A and lambda
are degenerate through their product. The sweep A in {1,2,4} at lambda=0.02 is
really `lambda*A^2` in {0.02, 0.08, 0.32} — a 16x range in the dimensionless
self-interaction strength, moderate and below the bosenova regime
(`lambda*A^2 ~ O(1)`). A is a bare code-unit amplitude (peak of the reduced
field psi), NOT yet calibrated to a physical cloud mass `M_cloud/M`.

## 5. What is genuinely measured — and what is excluded by construction

**Genuinely measured** (has actual content beyond the modeling choice):
- a validated, calibrated `Gamma(A)` for the RWA detuning suppression at the
  growth peak — 1.033x -> 0.967x -> 0.768x for A=1,2,4, `dGamma ~ A^2`, with the
  lambda=0 baseline reproducing the Stage-D linear rate to 1.056x Leaver;
- a quantitative bound that the angular cascade is negligible (~0.1%,
  l_max=1 == l_max=3), because the l=3,5 channels are forced OFF-RESONANT
  sidebands — same frequency `omega_211`, no l=3 bound state there.

**Excluded BY CONSTRUCTION, not by measurement — state this plainly so the
result is not over-read:** "detuning dominates" is close to tautological. The
RWA discards the non-resonant terms of `Phi^3`, and the dominant level-transition
channel (211+211 -> other (n,l) modes) *is* precisely those non-resonant,
different-frequency terms — we did not measure it to be small, we removed it.
Likewise BH spindown is a backreaction effect and the metric here is frozen. So
the single-mode [A] and the angular tower [B], both locked to `omega_211`, cannot
represent either dominant channel — by design, not as a discovered failure of an
approximation to nature. (Where the *linear* hydrogenic/perturbative
approximation breaks down is a separate question about the exact-vs-hydrogenic
spectrum, which this nonlinear work does not address.)

**Consequence:** do not read a `Gamma(t)` rollover here as the physical
saturation amplitude (README 10.1). The RWA gives the detuning contribution
only; the true saturation amplitude and timescale live in **backreaction
(spindown)** and **multi-frequency mode coupling**, both outside this tool. That
is the concrete motivation for the next step — backreaction — not a claim that
this work has bounded where any approximation fails.

**Caveats:**
- Probed only to `lambda*A^2 = 0.32` (moderate nonlinearity); the cascade could
  wake up nearer bosenova (`~O(1)`), but there the RWA itself breaks down (the
  even-in-lambda beyond-RWA term is already ~6.6% at amp=4 in the detuning
  calibration).
- l_max=5 not run: it is second-generation `O(lambda^2)` (sourced via
  `psi_1^2*psi_3`), ~3e-3 of l=1 even at A=4, so it back-reacts even more weakly
  than l=3's ~0.1% — negligible once l_max=3 == l_max=1. Convergence in l_max
  follows analytically; one confirmatory l_max=5 point at A=4 would suffice if a
  benchmark ever needs it.
- A is uncalibrated to `M_cloud/M`; a stress-energy integral (`E_cloud/M ~ A^2`)
  would put a physical mass-fraction axis on the sweep.

## 6. Where things live

```
radial1d/
  radial1d.py            eigenmode_seed() (clean Leaver mode + pi=-i w psi)
  evolve.py              seed="gaussian"|"eigenmode"; freqfilter/logfit/prony
  eigenmode_seed_test.py  Sec. 3 seed validation (+ .png)
  nonlinear/
    angular.py           exact Q^j_{abc} overlaps + selection rules
    evolve_tower.py      coupled (l,m=1) tower evolver
    tower_test.py        Sec. 3 gate (4/4) ; tower_gate_results.png
    tower_gate_figure.py 6-panel gate results figure
    selfint_test.py      single-mode RWA sanity (README 10.4)
    detuning_sweep.py    detuning coefficient k (README 10.6)
    gamma_sweep/         Sec. 4 growth-suppression sweep
      tower_gamma_run.py       one (l_max, A, lambda) growth-peak run
      tower_gamma_sweep.sbatch SLURM array over the grid
      tower_gamma_analyze.py   re-centered freqfilter + Gamma(A) plot
      tower_gamma_results.png
```
