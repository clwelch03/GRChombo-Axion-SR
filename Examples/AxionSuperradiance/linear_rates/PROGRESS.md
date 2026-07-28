# Project 1.2-A (single-BH linear rates) — progress

Status record of what's actually been built/run, as of 2026-07-15. The *plan*
lives in [../PROJECT_1.2A_LINEAR_RATES.md](../PROJECT_1.2A_LINEAR_RATES.md); this
file tracks what's done. Goal: extract the n=2, l=m=1 superradiant frequencies
(E_nlm, Gamma_nlm) of a scalar cloud on a single Kerr BH in full 3+1D and
benchmark against the continued-fraction (Leaver) reference. Exploratory
side-strand; primary focus is still reproducing arXiv:2510.17967.

---

## Background (for anyone new to this corner of the literature)

**The gravitational atom.** A massive scalar field of mass mu around a black hole
of mass M has a mass term that acts as a confining potential and a horizon that
acts as an absorber. In between, the field can sit in long-lived orbits — bound
states of the BH, closely analogous to the hydrogen atom. The role of the fine
structure constant is played by the dimensionless

    alpha = G M mu / (hbar c)  ->  M mu  in our units (G=c=hbar=1, M=1)

and the "Bohr radius" is a0 = 1/(M mu^2) = M/alpha^2. States carry hydrogen-like
labels |n,l,m>. We work with **|2,1,1>**: the fastest-growing superradiant mode,
whose density peaks near r ~ 2 a0. Small alpha = weakly bound, big fluffy cloud;
large alpha = tightly bound, compact cloud, and the regime where the hydrogenic
approximation stops being trustworthy (which is precisely why we want NR here).

**Quasi-bound, not bound: why the frequency is complex.** A true bound state
would oscillate forever. Here the horizon is a one-way membrane, so the state
slowly leaks through it and the frequency picks up an imaginary part. We follow
the notation of arXiv:2412.03655 (with time dependence e^{-i omega t}):

    omega_nlm = E_nlm + i Gamma_nlm,     field ~ e^{-i omega_nlm t}

- **E_nlm** — the real part: the oscillation frequency / energy level. Near mu
  for small alpha, with a binding-energy correction: E_nlm ~ mu (1 - alpha^2 /
  2n^2). (This is what earlier notes called omega_R.)
- **Gamma_nlm** — the imaginary part: the growth (>0) or decay (<0) rate. Sign is
  the whole story; Gamma>0 (growth) requires m*Omega_H > E_nlm. (Earlier: omega_I.)

**Superradiance: why Gamma_nlm can be positive.** For a co-rotating mode
(m > 0) on a spinning BH, if

    E_nlm  <  m * Omega_H,     Omega_H = a / (2 M r_+)  (horizon angular velocity)

then the energy flux through the horizon is *outward*: the mode extracts rotational
energy from the black hole and grows exponentially. This is the black-hole analogue
of the Penrose process / Zel'dovich amplification. Above that threshold the mode is
absorbed and decays instead. At a=0.9 the band is alpha <~ 0.30; the threshold
condition E_nlm = m Omega_H is exactly what our reference grid brackets.

**Why Gamma_nlm is brutally hard numerically.** The growth is astronomically slow
compared to the oscillation: at alpha=0.3, a=0.9 the true rate is
Gamma_nlm ~ 1.5e-8 / M, i.e. an e-folding time of ~1e7 M, while one oscillation
takes ~21 M. No 3+1D simulation will ever run long enough to watch the cloud
grow. That is why Gamma_nlm must be measured as a *local horizon energy flux*
(Gamma_nlm = F(r_inner) / 2 E_cloud) rather than from amplitude growth — see
Milestone 2 — and why any spurious numerical dissipation (which is ~10^4x
larger) has to be understood before the real signal is visible.

**Leaver's method — where the reference numbers come from.** Separating the
Klein-Gordon equation on Kerr gives a radial ODE which is a confluent Heun
equation: unlike the hypergeometric case there is no closed-form solution. Leaver
(1985) found the trick. Expanding the radial function in a power series about the
horizon,

    R(r) = (prefactor) * sum_n a_n [(r - r_+)/(r - r_-)]^n

turns the ODE into a **three-term recurrence relation** for the coefficients,
alpha_n a_{n+1} + beta_n a_n + gamma_n a_{n-1} = 0. A generic solution of such a
recurrence blows up at large n (the "dominant" solution); the physical boundary
conditions (purely ingoing at the horizon, exponentially decaying at infinity)
demand the rare **minimal** solution, which exists only for special complex
omega. The condition for the minimal solution to exist can be written as an
infinite **continued fraction** set to zero, and the quasi-bound-state
frequencies are precisely its roots. So: build the continued fraction, root-find
in the complex omega plane, and you get E_nlm and Gamma_nlm to arbitrary
precision. `leaver.py` does this (Dolan 2007, arXiv:0705.2880, eqs 33-46, which
specialises Leaver to the *massive* scalar case) with mpmath.

Two practical consequences that bite, both recorded below:
- The root-finder needs three tightly-clustered seeds or it wanders off to
  spurious roots.
- To reconstruct the *eigenfunction* R(r) (not just omega) you must get the a_n
  from the **continued-fraction ratio**, never by running the recurrence
  forwards: forward recurrence admixes the dominant solution and the profile is
  destroyed. See `leaver_eigenfunction.py`.

**Why we bother comparing to NR at all.** Leaver is exact but *linear*: a test
field on a fixed Kerr background, no backreaction, no self-interaction. It is the
gold-standard benchmark for the linear regime, so agreeing with it validates the
NR machinery. The interesting physics then lives where Leaver *cannot* go —
strong self-gravity of the cloud, self-interaction, tidal disruption by a
companion — which is what the NR is ultimately for. (Fittingly, the biggest
systematic we chased in this project turned out to be exactly that: our clouds
were heavy enough to backreact, so they were *not* the test field Leaver
describes. See "RESOLVED" below.)

---

## Current state — read this before the chronology

Everything from "## Done" onward is a **chronological log**, and several of its
conclusions were later overturned. The answers, as of 2026-07-28:

| question | answer |
|---|---|
| E_nlm vs Leaver | **DONE — agrees to -0.04%** at alpha=0.3, a=0.9, A=3e-4 |
| what caused the old ~-2.5% deficit | **cloud backreaction** (A=1e-3 gives M_cloud/M~0.16, so it was never a test field) |
| how to measure E_nlm properly | **mode projection** (`../viz/mode_project.py`), not a single-point probe |
| Gamma_nlm | **still open (the crux)** — machinery VERIFIED (balance 0.999) but signal buried ~1000x under a secular discretization-relaxation flux |
| the E_nlm(alpha) sweep | **REDONE** at A=1e-4 — NR tracks Leaver at ~+0.2% flat, alpha=0.25-0.50 (see "Corrected ... sweep" below); old table superseded |

Superseded along the way, each banner-marked in place below: "the deficit is
numerical dispersion / window length / gauge settling" (no), "resolution is
converged, so it's a pure measurement systematic" (that null used the
contaminated probe), "the eigenmode seed will fix both E_nlm and Gamma_nlm"
(it fixed neither headline number), and "the deficit is either global gauge or
finite box" (neither). The methodological lesson — we narrowed the candidate
list too early, repeatedly — is written up in SESSION_HANDOFF.md §4.

Sections marked **[SUPERSEDED]** are kept for the record, not as guidance.

## Done

### 1. Leaver continued-fraction solver ✅  (`leaver.py`)
Reference-value solver for Kerr massive-scalar quasi-bound states — the
Project 1.1 *linear input*. Implements Dolan 2007 (arXiv:0705.2880) eqs 33-46,
M=1 units (mu=alpha), arbitrary precision via mpmath.
- Returns complex omega_nlm = E_nlm + i*Gamma_nlm for the (n,l,m) bound state
  (default n=2, l=m=1, the fastest superradiant mode).
- Coefficients c0..c4 verified against the paper text (not just an AI extraction).
- **Implementation gotcha:** the Muller root-finder must be seeded with 3
  *tightly-clustered* points or it wanders to spurious roots; single-guess Muller
  failed. Continued-fraction depth N=500 is converged even at alpha=0.1.

**Validation (all pass):**
| test | result |
|---|---|
| E_nlm -> hydrogenic mu(1-alpha^2/8), small alpha | matches to <0.02% |
| sign of Gamma_nlm flips at superradiant threshold E_nlm=m*Omega_H | a=0 decays, a>=0.9 grows ✓ |
| small-alpha growth-rate slope | ~8 (Detweiler (mu M)^{4l+4}) ✓ |
| **peak Gamma_nlm at a=0.99** | **1.518e-7 at alpha=0.42 = Dolan's quoted 1.5e-7** ✓ |

Run: `<gwenv>/bin/python leaver.py --validate`  or
`... leaver.py --alpha 0.4 --a 0.9` for a single frequency.
(gwenv = /global/scratch/projects/pc_heptheory/clwelch/software/envs/gwenv)

### 2. Reference grid ✅  (`reference_grid.py` -> `reference_grid.csv`)
E_nlm, Gamma_nlm over a in {0.7,0.9,0.99} x alpha in {0.20..0.50}. The benchmark
targets for the NR sweep. Key facts:
- E_nlm is ~spin-independent (~alpha*(1-alpha^2/8)); e.g. E_nlm(alpha=0.3)=0.29630.
- Superradiant band (Gamma_nlm>0): a=0.7 -> alpha<=0.20; a=0.9 -> alpha<=0.30;
  a=0.99 -> alpha<=0.40.
- Cloud peak 2*a0 = 2/alpha^2 fits an L=128 box for all alpha>=0.20.

### 3. Single-BH NR setup confirmed ✅
The existing `Examples/AxionSuperradiance` example needs no code changes for the
E_nlm sweep:
- `scalar_amplitude` seeds ONLY the l=m=1 (|211>) mode; |322>,|433> default to 0
  -> already a single clean mode.
- The phi(t) probe auto-places at the cloud peak 2*a0 from alpha.
- Sweep = vary `scalar_mass` (=alpha) and `kerr_spin`; extract E_nlm by FFT of
  `data*/phi_probe.dat` (viz/extract_frequency.py).

## Chronological log (2026-07-15 .. 07-24)

*Milestones 1 and 2 were both worked in this window; the state table above is
the current summary. Read this log for how we got there, not for conclusions.*

### Milestone 1: E_nlm sweep at a=0.9  [SUPERSEDED]

> **[SUPERSEDED]** Every diagnosis of the -2.3% deficit in this section (numerical
> dispersion, short window, gauge settling, seed relaxation) is wrong. The cause
> was cloud backreaction — see "RESOLVED (2026-07-24)" below.
- **Validation point run + CORRECTED analysis (2026-07-15):** alpha=0.3, a=0.9
  (job 23989590, TIMEOUT at t~240 M — fine, ~9 usable periods after tmin=50).
  **Honest result: E_nlm(NR) = 0.2894, i.e. -2.3% below Leaver 0.29630.**
  An initial "+0.45% (0.29762)" claim from extract_frequency.py's FFT peak was a
  COARSE-BIN ARTIFACT: with a ~190 M window the raw FFT bins are 2pi/190=0.033
  wide and 0.29762 is exactly bin 9. A Hann-windowed, 16x zero-padded FFT peaks
  at 0.28936, agreeing with the damped-cosine fit (0.28893) — those two are the
  robust estimators. (extract_frequency.py's FFT should gain windowing+padding.)
  Still a big improvement over the old a=0.99 point (-10%), but -2.3% is a real
  systematic to pin down (leading suspects: numerical dispersion -> convergence
  test; short-window envelope-drift bias from the relaxing hydrogenic seed ->
  longer run; residual gauge settling -> multi-radius probes; see viz).
  NOTES: (i) the fit's "Gamma_nlm=2.4e-3 growth" is the hydrogenic seed relaxing,
  NOT superradiance (true rate 1.5e-8) — flux method still required for
  Milestone 2. (ii) Visualization of both pipelines (phi(t) -> FFT vs Leaver CF
  residual root): `validation_viz.py` -> `validation_wR_a030.png`.
- **Full sweep LAUNCHED (2026-07-15):** alpha in {0.20,0.25,0.35,0.40,0.45,0.50}
  at a=0.9, jobs 23999128/130/136/137/138/139 (1 node, 2h each). On completion:
  FFT each `data_wR_a90_a*/phi_probe.dat`, build NR-vs-Leaver E_nlm(alpha)
  table against `reference_grid.csv`. NB all sweep points carry the ~1-2%
  short-window systematic below until the discriminating runs land.
- **Discriminating runs for the -2.3% deficit LAUNCHED (2026-07-16):**
  split-window analysis of the alpha=0.3 data shows (a) +-1% non-monotonic
  wander across sub-windows = unresolved contamination beats (hydrogenic seed
  != true eigenmode; nearest contaminant n=3 at 0.2985 -> beat ~2900 M, we saw
  <10% of a cycle), (b) slow upward drift (zero-crossings 0.28822 -> 0.28955)
  = gauge still settling, (c) all bound contaminants sit ABOVE omega_2, so the
  persistent deficit is NOT explained by mode mixing alone -> resolution and/or
  settling still live. Tests: `params_wR_long.txt` (job 23999446, t=2000 M,
  ml=5, plots off, 20h) resolves the beats + settling; `params_wR_hires.txt`
  (job 23999447, ml=6, t=240, 12h) tests dispersion (4th order: deficit should
  shrink ~16x if discretization). Elegant later fix: seed the TRUE eigenmode
  radial profile from the Leaver series instead of hydrogenic.
- **Validation visualization:** `validation_viz.py` -> `validation_wR_a030.png`
  (3 panels: phi(t) probe series; windowed FFT vs Leaver/hydrogenic lines; the
  Leaver CF residual |f(omega)| with the bound-state root + overtone tower).

### While-waiting work (2026-07-16)
- `sweep_analysis.py` staged: windowed-FFT E_nlm per sweep run -> NR-vs-Leaver
  table (`sweep_results.csv`) + figure (`sweep_wR_vs_leaver.png`). One command
  when the sweep jobs land.
- `viz/extract_frequency.py` FIXED: FFT now 32x zero-padded (peak was quantized
  to 2pi/T bins — the earlier +0.45% mirage). FFT & fit now agree (0.28936/0.28893).
- BBH `params_prod_vac/cloud.txt` dropped to max_level=7 per benchmark verdict —
  relaunch-ready (sbatch still 4 nodes; 2-node test pending).
- **`leaver_eigenfunction.py`: true radial profile from the Leaver series.**
  Coefficients a_n via the stable CF-ratio formula (forward recurrence would
  admix the dominant solution). At alpha=0.3, a=0.9: series tail 1e-19 at r=90;
  true profile peaks at ~19 M (inside the hydrogenic 2a0=22.2) and is more
  compact; **|<hyd|true>|^2 = 0.990 -> the hydrogenic seed injects ~1.0% norm
  (~10% amplitude) contamination** — quantitatively consistent with the movie's
  lobe wobble and the ±1% window-to-window E_nlm wander. Plot:
  `eigenfunction_a030.png`. Upgrade path: tabulate R(r) -> feed InitialAxionData
  (mind BL->quasi-isotropic mapping near the horizon; bulk dominates).

### Milestone 1 RESULTS (2026-07-16): E_nlm(alpha) sweep at a=0.9  [SUPERSEDED]

> **[SUPERSEDED]** The table below is doubly contaminated (backreaction at
> A=1e-3 + single-point-probe beat). Detail in the WARNING block on the table.
> Milestone 1 was actually closed on 2026-07-24 at A=3e-4; see "RESOLVED" below.
All 6 sweep jobs + validation point analyzed (`sweep_analysis.py` ->
`sweep_results.csv`, `sweep_wR_vs_leaver.png`):

| alpha | E_NR | E_Leaver | diff |
|---|---|---|---|
| 0.20 | 0.17772 | 0.19896 | -10.7% |
| 0.25 | 0.23405 | 0.24792 | -5.6% |
| 0.30 | 0.28936 | 0.29630 | -2.3% |
| 0.35 | 0.34051 | 0.34389 | -1.0% |
| 0.40 | 0.38931 | 0.39043 | -0.3% |
| 0.45 | 0.43596 | 0.43546 | +0.1% |
| 0.50 | 0.48015 | 0.47820 | +0.4% |

>>> **WARNING (2026-07-24): THIS ENTIRE TABLE IS SUPERSEDED.** It was run at
>>> A=1e-3, where the cloud carries M_cloud/M ~ 0.16 and backreaction shifts
>>> E_nlm by ~-1.6% on its own; the points are also single-window
>>> single-point-probe values, so they carry the beat systematic too. Redo the
>>> sweep at A~3e-4 with mode projection. See "RESOLVED" below.

**Headline: at large alpha (0.40-0.50) NR agrees with Leaver to <=0.4% — and at
alpha=0.45-0.50 the NR points are close enough to DISCRIMINATE Leaver from
hydrogenic (which differ by 0.7-1.3% there), siding with Leaver.** (alpha=0.45:
NR is 0.1% from Leaver, 0.6% from hydrogenic.) This is exactly the "large alpha
where perturbative expansions are least reliable" regime Project 1.2 targets.

**The deficit grows smoothly toward small alpha (-10.7% at 0.20).** Two effects
scale badly there, both understood and fixable: (i) few observed periods
(T=2pi/E_nlm grows; alpha=0.2 had only ~4.3 usable periods -> spectral line
unresolved); (ii) cloud-vs-box: 2a0=2/alpha^2=50 M at alpha=0.2 vs half-box 64 M
-> mode truncated by the boundary. Small-alpha points need longer runs AND a
bigger box (L=256) to be meaningful; the alpha=0.3 long/hires runs (in flight)
will apportion window-vs-resolution.

### Discriminating-run verdict 1/2 (2026-07-16): NOT resolution  [SUPERSEDED]

> **[SUPERSEDED]** The ml=5 vs ml=6 comparison below used the
> beat-contaminated single-point probe, so a 0.09pp difference is inside the
> measurement noise and this was never a valid convergence null. (Resolution did
> turn out not to be the culprit, but for a different reason: the low-amplitude
> runs recover Leaver at the same ml=5.)
hires twin (ml=6, job 23999447, COMPLETED, same t=240 window):
E_nlm = 0.289628 (-2.25%) vs baseline ml=5 0.289357 (-2.34%). Halving dx moved
the deficit by only 0.09 pp; 4th-order discretization would have shrunk it ~16x.
**Resolution is converged at ml=5 (discretization component <~0.1%); the -2.3%
deficit is a TIME-DOMAIN systematic** (short window / contamination beats /
settling). Long run (t=2000, job 23999446) is the decisive test — prediction:
E_nlm -> 0.2963 as the window grows.

### Milestone 2 build (2026-07-16): Gamma_nlm flux machinery IMPLEMENTED
`CloudEnergyDiagnostics.hpp` (c_rhoE conserved-energy density, zeroed outside
the shell [r_in,r_out]; c_fluxE radial flux density, all metric factors inside;
derivation: E = int sqrt(gamma)(alpha rho - beta.S), -T^i_t = alpha S^i -
beta^i rho + beta^i(beta.S)/alpha - gamma^{ij}beta^k S_jk) +
`FluxExtraction.hpp` (sphere integrals via SphericalExtraction; NB
write_integrals PREPENDS data_path — pass bare filename) + wiring in
AxionSuperradianceLevel::specificPostTimeStep -> data/cloud_energy.dat,
data/flux.dat. Extraction spheres from extraction_radii (smoke: 2.5, 60;
r=2.5 needs extraction_level 4 = the level-4 box). SMOKE TEST (24 steps,
job 24001097): E_cloud ~ 1.007 (right magnitude for A=1e-3), F(r=60) < 0
growing = hydrogenic seed's fat tail falling inward (matches eigenfunction
contraction!), F(r=2.5) oscillatory +-1e-7 (superradiant signal 3e-8 needs
time-averaging). Balance dE/dt vs F_in - F_out holds only to ~1.9x at t=12 —
EXPECTED during gauge transient (xi=d/dt not Killing while gauge settles) but
not yet distinguished from a factor bug: VALIDATION RUN to t=150 in flight
(job 24001688) — balance must become exact for t >~ 50 if the derivation is
right. Commit M2 only after that passes.

### Triple verdict (2026-07-16 evening)  [SUPERSEDED]

> **[SUPERSEDED]** Item 1's "beat-limited to +-2-3%" is real but was only
> ~0.9pp of the deficit, and is now solved outright by mode projection. Item 3's
> conclusion that the eigenmode seed is REQUIRED for Gamma_nlm is wrong — the seed
> did not change the inner flux at all.
1. ~~Window-systematic prediction CONFIRMED... deficit collapses monotonically~~
   **WRONG -- corrected 2026-07-16 late (full t=2000 run):** the interim
   [50,240]->[50,660] "-2.25 -> -0.46%" rise was NOT convergence, it was one arm
   of a BEAT. Full run + sliding 400-M windows: E_nlm OSCILLATES between -2%
   and +3% vs Leaver (does not settle). Envelope FFT: **T_beat ~= 1950 M ~ the
   whole run**, so even t=2000 covers ~1 beat and no estimator averages it out.
   Full-run estimators all land HIGH: accumulated-phase +1.75%, zero-crossing
   +1.22%, full-window FFT +2.88%. Contaminant is a radial overtone split
   Delta_omega~0.0032 from the main tone. CONCLUSION: single-point-probe FFT is
   **beat-limited to ~+-2-3%** at 1% seed contamination and canNOT do better by
   running longer (T_beat scales with the run). Resolution is still converged
   (hires null holds) so this is pure measurement systematic, not physics.
   COROLLARY: the Milestone-1 sweep "<=0.4% at large alpha" claim is NOT safe --
   those were single ~200 M windows, possibly beat-phase coincidences; their
   per-alpha beat periods are unchecked. The E_nlm deliverable needs redoing
   with the eigenmode seed (below). Angular Y_lm filtering does NOT help: the
   contaminants share l=m=1 and differ only radially -> must seed the correct
   R(r). Same fix Gamma_nlm needs.
2. **M2 energy balance: NO factor bug.** Cumulative check from t0=50:
   Delta_E / int(F_in-F_out)dt = 1.06 -> 1.30 -> 1.24 -> 1.04 (t=75..148).
   The transient-era factor ~2 was the non-Killing gauge source as suspected;
   post-settling the identity holds to ~5-30% (wandering, ending 1.04),
   residuals consistent with continuing relaxation + oscillatory end effects.
3. **Gamma_nlm measurement finding: seed junk swamps the signal.** Time-averaged
   inner flux <F(r=2.5)> = -2.6 to -3.7e-6 (INWARD): the BH is absorbing the
   relaxing hydrogenic-seed junk. The superradiant signal is +3.0e-8 — 100x
   smaller and opposite sign. CONSEQUENCE: extracting Gamma_nlm requires the
   **Leaver-eigenfunction initial data** (raise mode overlap 99% -> ~99.99% so
   absorption of contamination drops below the superradiant trickle) and/or
   settling times of thousands of M. The eigenmode seed is now REQUIRED for
   Milestone 2, not just elegant — prototype exists (leaver_eigenfunction.py);
   next step is tabulating R(r) into InitialAxionData.

### Eigenmode seed IMPLEMENTED + validated (2026-07-17)  [PARTLY SUPERSEDED]

> **[SUPERSEDED]** The implementation and the negative result (the seed
> does not fix E_nlm or the flux) stand. Its closing diagnosis — that the cause
> is either (A) global gauge-settling or (B) finite-box confinement — is WRONG on
> both counts; it was backreaction. A textbook case of narrowing too early.
Built the true-Leaver-eigenfunction seed the whole handoff pointed to, and it
does NOT fix E_nlm or Gamma_nlm the way §4 predicted. Details:

**Implementation (done, verified):**
- `leaver_eigenfunction.py --dump-table` writes a uniform-r_BL table of the
  complex R(r), energy-normalized so the eigenmode and hydrogenic seeds carry
  the SAME cloud energy at a given amplitude (apples-to-apples A/B). Table:
  `eigenmode_a030_a90.tab`.
- New C++ class `../EigenmodeAxionData.hpp`: reads the table, maps
  r_code->r_BL (KerrBH semi-isotropic map, verified), linear-interpolates R,
  applies phi=(A/r)[ReR x - ImR y], Pi=(A w/r)[ImR x + ReR y]. Non-templated
  Cell<double> + disable_simd() (table lookups can't vectorize; TwoPunctures
  pattern). Guard errors if table (alpha,a) != run. Param `use_eigenmode_seed`
  in SimulationParameters; branch in AxionSuperradianceLevel::initialData.
  Hydrogenic remains the default fallback. Seed verified: t=0 probe matches the
  Python field prediction; peak |phi|~9.9e-3 == hydrogenic (energy-normed).
- The true eigenmode's phase is a near-CONSTANT -0.107 rad across the cloud
  (a 6 deg rotation of the t=0 dipole); the physically important difference from
  hydrogenic is the more-compact SHAPE (peak r_BL=18.7 vs 22.2).

**Validation run** (job 24040341, alpha=0.3, a=0.9, ml=5, TIMEOUT at t=177 M,
data_wReig/, `eigenmode_validation_a030.png`):
1. **Beat REDUCED, not eliminated.** Clean single tone; envelope wander down from
   the hydrogenic factor ~7 to ~3.3 (11% frac. std). E_cloud stable ~1.16.
2. **E_nlm UNCHANGED: -2.0 to -2.5% vs Leaver** (full-window accumulated phase
   [50,177] = 0.2903 = -2.01%). Essentially the same as the hydrogenic -2.34%.
3. **E_nlm is RADIUS-INDEPENDENT.** Fitted phi(t) at r=15,22,30,40,55 (from the
   plot files) all give -2.5%+-0.2%. Does NOT rise toward Leaver at large r ->
   **rules out local gauge (lapse<1) redshift.**
4. **Inner flux still net INWARD:** <F(r=2.5)>_{t>80} ~ -5e-6, same sign/mag as
   hydrogenic. The early-time POSITIVE flux (~+2e-6 at t~1) was a gauge
   transient. Superradiant +3e-8 not visible.

**CONCLUSION (corrects §4 of the handoff):** the 1% hydrogenic contamination was
real but is NOT the dominant cause of the -2.5% E_nlm deficit or the inward
flux. The eigenmode seed cleaned up the ENVELOPE but left the headline numbers
unchanged. The dominant systematic is radius-independent and seed-independent.
Surviving suspects (both NOT the seed):
  (A) GLOBAL gauge/slicing time-settling -- test with a LONG run (t~2000, like
      the hydrogenic wRlong) to see if E_nlm -> Leaver and to beat-average;
  (B) FINITE-BOX / boundary confinement (mode has ~10% field amplitude at the
      L=128 half-box face) -- test with a bigger box (L=256).
Multi-radius rules out only the LOCAL-lapse version of gauge, not (A).


### RESOLVED (2026-07-24): the E_nlm deficit was BACKREACTION, not seed/gauge/box
Built two new tools + ran the decisive tests. **The long-standing -2.5% E_nlm
deficit is the scalar cloud's OWN SELF-GRAVITY at our standard amplitude.**

**Tool 1 - mode projection** (`../viz/mode_project.py`): c(t)=int phi Psi* dV /
int|Psi|^2, Psi=R(r_BL)/r (x+iy) using the same Leaver R as the seed. Radial
overtones are orthogonal to the fundamental -> projection rejects them where a
single-point probe (and angular Y_lm filtering) cannot. Result on the validation
run: modal amplitude flat to 1.07-1.13x vs the probe's 3.3x beat. THE BEAT
MEASUREMENT PROBLEM IS SOLVED. Splits the old -2.5% probe number into ~0.9%
contamination + a clean, real residual.

**Tool 2 - fixed background** (`evolve_metric = 0` param): zeroes the RHS of all
CCZ4 vars so metric+gauge stay frozen at the initial analytic Kerr; only phi,Pi
evolve. VERIFIED frozen: chi(r=20)=0.9240162871 identical at t=0,100,195.

**Decisive results (alpha=0.3, a=0.9, eigenmode seed, mode-projected):**
| run | E_nlm vs Leaver | d ln|c|/dt |
|---|---|---|
| evolving background, A=1e-3 | -1.57% | -8.3e-4 |
| FIXED background,   A=1e-3 | **+0.61%** | -2.7e-4 |

**Amplitude sweep (evolving bg) - the smoking gun:**
| A | E_cloud | E_nlm vs Leaver |
|---|---|---|
| 1e-3 | 1.1 | -1.6% |
| 2e-3 | 4.5 | -8.8% |
| 4e-3 | 17.9 | -52% |
| >=8e-3 | 71-286 | mode DESTROYED (|c|->0) |

Shift scales with cloud energy, ->0 as A->0. Freezing the metric removes
backreaction by construction, which is why it recovers Leaver. The chi drift in
the evolving run (0.9240->0.9391 at r=20, +1.6%) is NOT gauge error - it is the
cloud's self-gravity; from delta-chi, **M_cloud/M ~ 0.16 at A=1e-3.**

**=> Our standard A=1e-3 cloud is NOT a test field (~16% of the BH mass).** This
explains every earlier puzzle at once: the deficit was seed-independent (same
amplitude => same cloud mass in every run), radius-independent (a global geometry
change), and immune to the eigenmode seed.

CORRECTION: an earlier claim here that "E_cloud is not physical mass because
E=285 was stable" was WRONG - that run did not stay healthy, it destroyed the
mode. E_cloud does track physical mass (~7x overestimate vs the delta-chi value).

**Still open / separate:** (i) residual **+0.6% on fixed background** = the real
remaining systematic (box/dispersion), now cleanly isolated; (ii) the inner flux
did NOT clean up on fixed background (-4.5e-6 vs -5.6e-6 evolving) -> **Gamma_nlm's
problem is genuinely separate**: near-horizon numerics, not gauge, not backreaction.

**CONFIRMED (2026-07-24): test-field limit recovers Leaver.** A->0 benchmark,
alpha=0.3, a=0.9, eigenmode seed, evolving background, mode-projected:

| A | E_cloud | E_nlm | vs Leaver | d ln|c|/dt |
|---|---|---|---|---|
| 1e-4 | 0.011 | 0.29689 | **+0.20%** | -2.8e-4 |
| 3e-4 | 0.100 | 0.29619 | **-0.04%** | -3.5e-4 |
| 1e-3 | 1.12  | 0.29163 | -1.57% | -8.3e-4 |
| 2e-3 | 4.47  | 0.27025 | -8.79% | -1.0e-2 |

**E_nlm agrees with Leaver to -0.04% at A=3e-4** (4 parts in 1e4). The deficit
scales with cloud mass and vanishes as A->0, exactly as predicted. Two
independent confirmations of the backreaction diagnosis: freezing the metric
removes it BY CONSTRUCTION (+0.61%), lowering the amplitude removes it
PHYSICALLY (-0.04%). Corroborated by a third observable: the dissipation rate
falls -8.3e-4 -> ~-3e-4 as A drops, converging on the fixed-background -2.7e-4.

**=> MILESTONE 1 (E_nlm vs Leaver) IS DONE**, validated at sub-0.1%, and this
time it is not a beat-phase coincidence (the mode projection is beat-free).

Notes: residual scatter ~+-0.2% (A=1e-4 gives +0.20%, A=3e-4 gives -0.04%) is the
measurement floor - window length, 5 M plot cadence, dispersion - not physics.
The fixed-background +0.61% is slightly FURTHER from Leaver than the low-A
evolving runs, i.e. its frozen gauge is not quite the stationary slicing; both
are sub-1% and not worth chasing.

**Next:** redo the E_nlm(alpha) sweep at A~3e-4 (see the WARNING on the
Milestone-1 table above - every point there is backreaction-contaminated).

### Milestone 2 Gamma_nlm diagnostic (2026-07-24): machinery VERIFIED, blocker = relaxation S/N
Fixed-background (`evolve_metric=0`), superradiant alpha=0.25 a=0.9, A=3e-4, five
extraction spheres r=2.0/2.5/3.5/5.0/60. `data_wIfix025/`. Two decisive results:

1. **Flux machinery is CORRECT.** On the frozen (stationary) slice d/dt is exactly
   Killing so dE/dt must equal F_in - F_out. It does: corr(dE/dt, F_in-F_out)=0.999
   over t>50, RMS matched (1.78 vs 1.82e-4). Not a diagnostic bug.
2. **But the superradiant signal is buried ~1000x.** Target 2*wI*E_cloud=+3.8e-9
   (outward). Measured <F> = -5e-6: wrong sign, 1000x too big, radius-dependent
   (-4.8e-6 @ r=2 -> -1.4e-5 @ r=60). Spectrum peaks at omega~0.03 (period ~ whole
   run) => it is a SECULAR DRIFT, not an oscillation, and E_cloud slowly grows.

**Diagnosis:** the continuum Leaver eigenfunction is NOT an exact eigenmode of the
finite-difference operator, so even on a frozen background the discrete cloud
slowly relaxes/breathes, shuttling energy at ~1e-6 -- 1000x the superradiant
trickle. NOT gauge, NOT backreaction, NOT a bug. Physically wI is the small NET of
large nearly-cancelling ingoing/outgoing horizon fluxes, so a 1e-6 contaminant
swamps the 4e-9 residual.

**Consequences:** (i) longer runs do NOT help -- the contaminant is secular, not
oscillatory, so averaging can't remove it (kills the "integrate to t~2000" idea);
(ii) the levers that DO help: higher near-horizon resolution (discretization
relaxation should converge away); a discrete-stationary initial mode (eigenmode of
the FD operator, not the continuum one); and a direct apparent-horizon mass/spin
measurement that reads the absorbed flux and sidesteps the near-zone cancellation.
Elaborated in `linear_rates_report.tex`/`.pdf`.

### Corrected E_nlm(alpha) sweep (2026-07-28): NR vs Leaver, test-field + beat-free
Redone at A=1e-4 (test field) with the eigenmode seed + mode projection, a=0.9.
This REPLACES the superseded Milestone-1 table above. Hydro = alpha(1-alpha^2/8).

| alpha | NR (proj) | Leaver | hydrogenic | NR-Leaver | hydro-Leaver |
|---|---|---|---|---|---|
| 0.25 | 0.24870 | 0.247918 | 0.248047 | **+0.32%** | +0.05% |
| 0.30 | 0.29689 | 0.296295 | 0.296625 | **+0.20%** | +0.11% |
| 0.35 | 0.34453 | 0.343892 | 0.344641 | **+0.19%** | +0.22% |
| 0.40 | 0.39118 | 0.390433 | 0.392000 | **+0.19%** | +0.40% |
| 0.45 | 0.43639 | 0.435462 | 0.438609 | **+0.21%** | +0.72% |
| 0.50 | 0.47927 | 0.478203 | 0.484375 | **+0.22%** | +1.29% |

**NR tracks Leaver at a flat ~+0.2% across the whole range** while hydrogenic
drifts to +1.29% by alpha=0.5. At alpha>=0.40 NR is much closer to Leaver than to
hydrogenic -> **NR discriminates and sides with the exact continued-fraction
value**, in the large-alpha regime where the perturbative expansion fails. The
~+0.2% residual is a same-sign systematic floor (mode-proj window / plot cadence
/ finite box / dispersion), sub-0.3%, not physical. TODO: low-alpha points
(0.15 L=256, 0.20) where NR and hydro should re-converge, to bracket the
high-alpha divergence as physical. Data: `data_sweep0XX` / `data_amp1e4`.

## Next (not started)

*E_nlm is DONE (validated to -0.04% at A=3e-4; the old -2.5% was backreaction —
resolved, not open). The remaining work:*

- **Redo the E_nlm(alpha) sweep at A~3e-4** with the eigenmode seed + mode
  projection (plots ON). The existing Milestone-1 table is superseded
  (backreaction + beat). Then extend to LOW alpha (0.15, where hydro overlap is
  0.9999 so hydro is essentially exact -> NR should match) and HIGH alpha
  (~0.5-0.6, where hydro fails on frequency). NB alpha=0.15 needs L=256 (cloud
  peak 2a0=89 M) with the amplitude rescaled for equal cloud mass.
- **Milestone 2 — Gamma_nlm via horizon flux (STILL OPEN, now the main blocker).**
  The machinery is already built (`CloudEnergyDiagnostics.hpp`,
  `FluxExtraction.hpp`, wired in `specificPostTimeStep`; Gamma_nlm = F(r_in)/2E).
  The problem is the measurement: the inner flux sits at ~-5e-6 (net INWARD)
  vs the superradiant target +1.5e-8, and it does NOT clean up on a fixed
  background, so this is near-horizon NUMERICS, not gauge or backreaction.
  Leads to try: multiple extraction radii (the r=2.5 sphere may be too close /
  under-resolved); higher near-horizon resolution; a low-amplitude
  (A~3e-4) fixed-background run where d/dt is genuinely Killing so the flux
  identity is exact; and check whether KO dissipation is feeding the horizon.
  Nail one clean point at alpha~0.42, a=0.9 (peak superradiance), then sweep.
- **Milestone 3 — full (alpha,a) Gamma_nlm sweep** -> NR-vs-Leaver benchmark table +
  validity map. Blocked on Milestone 2.

## File map (`linear_rates/`)
- `leaver.py` — the solver (+ `--validate` suite)
- `reference_grid.py`, `reference_grid.csv` — benchmark targets
- `validation_viz.py` → `validation_wR_a030.png` — NR-vs-Leaver pipeline figure
- `../viz/cloud_movie.py` → `cloud_a030[_wide].gif` + `_strip.png` — rotating
  |211> dipole animation (close-up ±40 M and wide ±60 M framings). Pattern laps
  in ~21 M = 2π/E_nlm ✓, counterclockwise = prograde m=+1 ✓; outer trailing
  spiral = wound-up junk from the hydrogenic seed (not the eigenmode).
- `cloud_movie_writeup.tex` (+ compiled `.pdf`) — standalone LaTeX doc of the
  whole movie pipeline: physics, run config, workflow, commands, file manifest.
  Compiles with `module load texlive/2024; pdflatex cloud_movie_writeup.tex`.
- `PROGRESS.md` — this file
- `../PROJECT_1.2A_LINEAR_RATES.md` — the plan/scoping
- `../params_wR_test.txt`, `../params_wR_a90_a*.txt`, `../wR_sweep_launch.sh` — NR sweep

## Aside: BBH track (separate, paper-reproduction) — benchmark this session
Not part of 1.2-A, but resolved 2026-07-15: the max_level=8 BBH production run was
~25x too slow. Fixed the extraction tagging (solid ball -> shell) and benchmarked:
**max_level=7 = 31.8 M/hr (viable), max_level=8 = 2.2 M/hr (not).** Production
decision: max_level=7. Details in the project memory.
