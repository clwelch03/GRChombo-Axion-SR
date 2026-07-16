# Project 1.2-A (single-BH linear rates) — progress

Status record of what's actually been built/run, as of 2026-07-15. The *plan*
lives in [../PROJECT_1.2A_LINEAR_RATES.md](../PROJECT_1.2A_LINEAR_RATES.md); this
file tracks what's done. Goal: extract the n=2, l=m=1 superradiant frequencies
(omega_R, omega_I) of a scalar cloud on a single Kerr BH in full 3+1D and
benchmark against the continued-fraction (Leaver) reference. Exploratory
side-strand; primary focus is still reproducing arXiv:2510.17967.

## Done

### 1. Leaver continued-fraction solver ✅  (`leaver.py`)
Reference-value solver for Kerr massive-scalar quasi-bound states — the
Project 1.1 *linear input*. Implements Dolan 2007 (arXiv:0705.2880) eqs 33-46,
M=1 units (mu=alpha), arbitrary precision via mpmath.
- Returns complex omega = omega_R + i*omega_I for the (n,l,m) bound state
  (default n=2, l=m=1, the fastest superradiant mode).
- Coefficients c0..c4 verified against the paper text (not just an AI extraction).
- **Implementation gotcha:** the Muller root-finder must be seeded with 3
  *tightly-clustered* points or it wanders to spurious roots; single-guess Muller
  failed. Continued-fraction depth N=500 is converged even at alpha=0.1.

**Validation (all pass):**
| test | result |
|---|---|
| omega_R -> hydrogenic mu(1-alpha^2/8), small alpha | matches to <0.02% |
| sign of omega_I flips at superradiant threshold omega_R=m*Omega_H | a=0 decays, a>=0.9 grows ✓ |
| small-alpha growth-rate slope | ~8 (Detweiler (mu M)^{4l+4}) ✓ |
| **peak omega_I at a=0.99** | **1.518e-7 at alpha=0.42 = Dolan's quoted 1.5e-7** ✓ |

Run: `<gwenv>/bin/python leaver.py --validate`  or
`... leaver.py --alpha 0.4 --a 0.9` for a single frequency.
(gwenv = /global/scratch/projects/pc_heptheory/clwelch/software/envs/gwenv)

### 2. Reference grid ✅  (`reference_grid.py` -> `reference_grid.csv`)
omega_R, omega_I over a in {0.7,0.9,0.99} x alpha in {0.20..0.50}. The benchmark
targets for the NR sweep. Key facts:
- omega_R is ~spin-independent (~alpha*(1-alpha^2/8)); e.g. omega_R(alpha=0.3)=0.29630.
- Superradiant band (omega_I>0): a=0.7 -> alpha<=0.20; a=0.9 -> alpha<=0.30;
  a=0.99 -> alpha<=0.40.
- Cloud peak 2*a0 = 2/alpha^2 fits an L=128 box for all alpha>=0.20.

### 3. Single-BH NR setup confirmed ✅
The existing `Examples/AxionSuperradiance` example needs no code changes for the
omega_R sweep:
- `scalar_amplitude` seeds ONLY the l=m=1 (|211>) mode; |322>,|433> default to 0
  -> already a single clean mode.
- The phi(t) probe auto-places at the cloud peak 2*a0 from alpha.
- Sweep = vary `scalar_mass` (=alpha) and `kerr_spin`; extract omega_R by FFT of
  `data*/phi_probe.dat` (viz/extract_frequency.py).

## In progress

### Milestone 1: omega_R sweep at a=0.9
- **Validation point run + CORRECTED analysis (2026-07-15):** alpha=0.3, a=0.9
  (job 23989590, TIMEOUT at t~240 M — fine, ~9 usable periods after tmin=50).
  **Honest result: omega_R(NR) = 0.2894, i.e. -2.3% below Leaver 0.29630.**
  An initial "+0.45% (0.29762)" claim from extract_frequency.py's FFT peak was a
  COARSE-BIN ARTIFACT: with a ~190 M window the raw FFT bins are 2pi/190=0.033
  wide and 0.29762 is exactly bin 9. A Hann-windowed, 16x zero-padded FFT peaks
  at 0.28936, agreeing with the damped-cosine fit (0.28893) — those two are the
  robust estimators. (extract_frequency.py's FFT should gain windowing+padding.)
  Still a big improvement over the old a=0.99 point (-10%), but -2.3% is a real
  systematic to pin down (leading suspects: numerical dispersion -> convergence
  test; short-window envelope-drift bias from the relaxing hydrogenic seed ->
  longer run; residual gauge settling -> multi-radius probes; see viz).
  NOTES: (i) the fit's "omega_I=2.4e-3 growth" is the hydrogenic seed relaxing,
  NOT superradiance (true rate 1.5e-8) — flux method still required for
  Milestone 2. (ii) Visualization of both pipelines (phi(t) -> FFT vs Leaver CF
  residual root): `validation_viz.py` -> `validation_wR_a030.png`.
- **Full sweep LAUNCHED (2026-07-15):** alpha in {0.20,0.25,0.35,0.40,0.45,0.50}
  at a=0.9, jobs 23999128/130/136/137/138/139 (1 node, 2h each). On completion:
  FFT each `data_wR_a90_a*/phi_probe.dat`, build NR-vs-Leaver omega_R(alpha)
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
- `sweep_analysis.py` staged: windowed-FFT omega_R per sweep run -> NR-vs-Leaver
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
  lobe wobble and the ±1% window-to-window omega_R wander. Plot:
  `eigenfunction_a030.png`. Upgrade path: tabulate R(r) -> feed InitialAxionData
  (mind BL->quasi-isotropic mapping near the horizon; bulk dominates).

## Next (not started)

- **Milestone 2 — omega_I via horizon flux (the hard part).** Cannot use amplitude
  growth (e-fold ~7e6 M). Add a scalar energy-density diagnostic (EMTensor ->
  AMRReductions for E_cloud) + a near-horizon energy-flux surface integral
  (SurfaceExtraction); omega_I = F_H/(2 E_cloud). Nail one clean point at
  alpha~0.42, a=0.9, then sweep. See the plan doc §"ω_I subtlety".
- **Milestone 3 — full (alpha,a) omega_I sweep** -> NR-vs-Leaver benchmark table +
  validity map.

## File map (`linear_rates/`)
- `leaver.py` — the solver (+ `--validate` suite)
- `reference_grid.py`, `reference_grid.csv` — benchmark targets
- `validation_viz.py` → `validation_wR_a030.png` — NR-vs-Leaver pipeline figure
- `../viz/cloud_movie.py` → `cloud_a030[_wide].gif` + `_strip.png` — rotating
  |211> dipole animation (close-up ±40 M and wide ±60 M framings). Pattern laps
  in ~21 M = 2π/ω_R ✓, counterclockwise = prograde m=+1 ✓; outer trailing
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
