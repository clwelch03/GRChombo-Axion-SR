# Session handoff — axion superradiance, single-BH linear rates

**Read this first, then `PROGRESS.md` for the detailed chronological log.** This is
the orientation doc for picking up the work; PROGRESS.md is the running record of
every run and result. Last updated 2026-07-24.

---

## 1. The big picture

Two-project research program (this is the user's own program, NOT the paper below):
- **Project 1.1** = a semi-analytic solver for scalar superradiance around Kerr
  (linear growth rates, tidal disruption, self-interaction level mixing).
- **Project 1.2** = validate those semi-analytic inputs against full 3+1D
  numerical relativity (GRChombo). Strategy: evolve the scalar on FIXED/analytic
  backgrounds, short runs, already-grown clouds — see `../PROJECT_1.2_SCOPING.md`.
- **Project 1.2-A** (what we're actively doing) = the single-BH linear-rate
  piece: measure omega_R and omega_I of the |211> cloud on a Kerr BH in 3+1D,
  benchmark against the continued-fraction (Leaver) reference. Plan:
  `../PROJECT_1.2A_LINEAR_RATES.md`.

Separately, there is a **paper-reproduction track** (arXiv:2510.17967, scalar
fields around BBHs in LVK) — see the project memory. It is PARKED behind 1.2-A
but production-ready (see §6). Don't conflate the two.

Cross-session memory lives in
`~/.claude/projects/-global-scratch-...-Axion-SR/memory/` (MEMORY.md index +
`reproduce_paper_2510.17967.md` has the running project notes).

---

## 2. Environment & cluster (LBNL Lawrencium) — how to do anything

```bash
# ALWAYS source the build env first (gcc 11.4, openmpi 4.1.6, hdf5, mkl, gsl):
source /global/scratch/projects/pc_heptheory/clwelch/software/GRChombo-Axion-SR/env/lawrencium.sh

# Build the single-BH example:
cd Examples/AxionSuperradiance && make all -j 8
# -> Main_AxionSuperradiance3d.Linux.64.mpicxx.gfortran.OPTHIGH.MPI.ex

# Python envs (do NOT pip into base):
#   grviz : yt 4.4.2 + matplotlib + numpy  (viz, FFT analysis)
#   gwenv : grviz + mpmath 1.4.1 + scipy    (Leaver solver, analysis)
GRVIZ=/global/scratch/projects/pc_heptheory/clwelch/software/envs/grviz/bin/python
GWENV=/global/scratch/projects/pc_heptheory/clwelch/software/envs/gwenv/bin/python
```

SLURM: account `pc_heptheory`, partition `lr6` (32-core nodes), qos `lr_debug`
(short, fast-scheduling, ~2 h wall) for single-BH runs; `lr_normal` for long/big.
Allocation is healthy (~1.3M SU remaining as of 2026-07-15). Foreground `sleep`
is blocked in this env — launch long waits as background bash `until` loops.

**Jobs are external SLURM — the harness does NOT auto-notify on completion.**
Use a background watcher script (poll `squeue`/`sacct`, print result, exit).
Examples in `<scratchpad>/watch_*.sh`.

---

## 3. What's DONE and solid

- **Leaver solver** `leaver.py` — Dolan 2007 continued fraction for Kerr
  massive-scalar bound states, mpmath. VALIDATED: peak omega_I=1.518e-7 @
  alpha=0.42,a=0.99 == Dolan's published number. GOTCHA: Muller root-finder
  needs 3 tightly-clustered seeds or it wanders. `reference_grid.csv` tabulates
  omega_R,omega_I over (alpha,a).
- **Eigenfunction prototype** `leaver_eigenfunction.py` — reconstructs the TRUE
  radial profile R(r) from the Leaver series (coefficients via stable CF-ratio,
  NOT forward recurrence). At alpha=0.3,a=0.9: overlap^2(hydrogenic|true)=0.990,
  i.e. the hydrogenic seed injects ~1% norm (~10% amplitude) contamination.
  `--dump-table` writes the table the C++ eigenmode seed reads. (At alpha=0.15
  the overlap is 0.9999 — hydro is essentially exact at low alpha.)
- **omega_I flux machinery** — `CloudEnergyDiagnostics.hpp` (conserved energy
  density c_rhoE + radial flux density c_fluxE) + `FluxExtraction.hpp` (sphere
  integrals) wired into `AxionSuperradianceLevel::specificPostTimeStep`. Writes
  `data/cloud_energy.dat`, `data/flux.dat`. VALIDATED: cumulative energy balance
  dE = int(F_in - F_out)dt holds to ~5% after gauge settling (t>50) — derivation
  correct, no factor bug. GOTCHA: `write_integrals` PREPENDS data_path — pass a
  bare filename ("flux", not data_path+"flux").
- **Movies** `viz/cloud_movie.py` (parameterized --alpha/--spin) — rotating
  |211> dipole, confirms pattern period & prograde m=+1 visually. Products in
  linear_rates/: cloud_a030*, cloud_a035_wide*, longrun_snapshots.png.
- **Movie writeup** `cloud_movie_writeup.tex` (compile-ready LaTeX).
- **Eigenmode seed** `../EigenmodeAxionData.hpp` + `leaver_eigenfunction.py
  --dump-table` (+ param `use_eigenmode_seed`, hydrogenic stays the default
  fallback). Tabulates the true complex Leaver R(r), maps r_code->r_BL with the
  KerrBH semi-isotropic formula, interpolates. Energy-normalized to the
  hydrogenic seed so A/B runs carry the same cloud energy. GOTCHA: table lookup
  cannot vectorise -> compute takes Cell<double>, MUST be looped with
  disable_simd() (TwoPunctures pattern).
- **Mode-projection estimator** `../viz/mode_project.py` — THE fix for the
  beat-limited omega_R. c(t)=int phi Psi* dV / int|Psi|^2, Psi=R(r_BL)/r (x+iy).
  Radial overtones are ORTHOGONAL to the fundamental so they drop out; a single
  point probe and angular Y_lm filtering both fail at this. Flattens the modal
  amplitude from the probe's 3.3x beat swing to ~1.1x. Needs plot files, so
  ENABLE PLOTS (sparse, every ~25 M is plenty) on any run you want to project.
- **Fixed-background mode** param `evolve_metric = 0` — zeroes the RHS of all
  CCZ4 vars, freezing metric+gauge at analytic Kerr so only phi,Pi evolve.
  Removes gauge dynamics, geometry drift AND backreaction at once. Verified
  frozen (chi identical to 10 dp over the run).
- **MILESTONE 1 (omega_R vs Leaver) DONE** — validated to **-0.04%** at
  alpha=0.3, a=0.9, A=3e-4 (see §4).

---

## 4. The HONEST findings (don't re-learn these the hard way)

**RESOLVED: the long-standing ~-2.5% omega_R deficit was CLOUD BACKREACTION.**
Not seed contamination, not gauge settling, not the box, not resolution.

1. **A=1e-3 is NOT a test field.** At alpha=0.3 the standard amplitude gives
   E_cloud~1.1 and **M_cloud/M ~ 0.16** (inferred from the chi drift at r=20,
   0.9240->0.9391). The cloud's own self-gravity shifts omega_R by ~-1.6%. That
   is why the deficit was seed-independent (same amplitude => same cloud mass in
   every run), radius-independent (a global geometry change) and immune to the
   eigenmode seed. **Use A ~ 3e-4 or smaller for any test-field benchmark.**
   Confirmed two independent ways: freezing the metric removes backreaction BY
   CONSTRUCTION (+0.61%); lowering A removes it PHYSICALLY (-0.04% at A=3e-4).
   A third observable agrees: dissipation falls -8.3e-4 -> ~-3e-4 as A drops.
2. **omega_R measurement WAS beat-limited — now solved by mode projection.** The
   ~1% seed contamination really does beat (T_beat~1950 M) and a single-point
   probe wanders +-2-3% and does NOT converge by running longer. This is real but
   was only ~0.9pp of the old -2.5%. `viz/mode_project.py` removes it outright.
   COROLLARY: **the Milestone-1 omega_R(alpha) sweep table is SUPERSEDED** — it
   was single-window probe values at A=1e-3, so it carries BOTH systematics.
   Redo it at A~3e-4 with mode projection.
3. **omega_I is a SEPARATE, still-open problem.** The inner flux did NOT clean up
   on a fixed background (-4.5e-6 vs -5.6e-6 evolving), so it is neither gauge
   nor backreaction — it is near-horizon numerics. omega_R and omega_I do NOT
   share a cause. Bulk energy change can never give omega_I (numerical
   dissipation is ~10^4x the true rate), so the local horizon-flux method stays
   mandatory.
4. **Methodological lesson: we narrowed the candidate list too early, twice.**
   First everything was blamed on seed contamination; then on local gauge
   redshift; and once "E_cloud can't be physical mass because the code didn't
   crash" (wrong — that run had destroyed the mode). Enumerate the full space
   (gauge, box, dispersion, background drift, backreaction, transient,
   conventions) and test, rather than asserting a dichotomy.

---

## 5. THE IMMEDIATE NEXT TASKS

1. **Redo the omega_R(alpha) sweep at A~3e-4** with the eigenmode seed and mode
   projection (plots ON). The existing table in PROGRESS.md is backreaction- and
   beat-contaminated and must not be quoted. This is the real Milestone-1
   deliverable. Then extend it: LOW alpha (hydrogenic overlap 0.9999 at
   alpha=0.15, so hydro is essentially exact there -> NR and hydro should agree,
   proving any high-alpha gap is real) and HIGH alpha ~0.5-0.6 (where hydro
   fails on frequency: hydro-minus-Leaver is +0.11% at 0.3, +0.40% at 0.4,
   +1.29% at 0.5). NB alpha=0.15 needs L=256 (cloud peak 2a0=89 M) and the
   amplitude rescaled for equal cloud mass.
2. **omega_I / near-horizon flux** (§4.3). Suspects: the r=2.5 extraction sphere
   is too close / under-resolved, KO dissipation feeding the horizon, or the
   large ingoing-vs-outgoing cancellation being unresolvable there. Try several
   extraction radii, higher resolution near the horizon, and a low-amplitude
   fixed-background run where d/dt is genuinely Killing.
3. Optional: the residual **+0.6% on fixed background** (its frozen gauge is not
   quite the stationary slicing) and the ~+-0.2% measurement floor (window
   length, plot cadence, dispersion). Both sub-1%; only worth chasing if the
   sweep needs better than 0.2%.

---

## 6. Parked but ready: the BBH paper-reproduction track

`Examples/BinaryBHScalar/` — BBH inspiral inside a scalar cloud (reproduce
arXiv:2510.17967 Fig 1). Benchmark verdict: run at **max_level=7** (31.8 M/hr,
viable) NOT 8 (2.2 M/hr). `params_prod_vac.txt` / `params_prod_cloud.txt` already
set to ml=7 with the shell-tagging fix (extraction refines a thin shell, not a
solid ball — `BinaryBHScalarTaggingCriterion.hpp`). Executable
`Main_BinaryBHScalar_TP...ex` is built. TODO before relaunch: test 2-node vs
4-node (128 ranks over-decomposes the N=64 coarse grid). NOT relaunched — 1.2-A
is the focus.

---

## 7. File map (`linear_rates/` unless noted)

| file | what |
|---|---|
| `SESSION_HANDOFF.md` | this file |
| `PROGRESS.md` | detailed chronological log + all results |
| `leaver.py` | Leaver continued-fraction solver (+ `--validate`) |
| `reference_grid.py/.csv` | omega_R,omega_I benchmark grid |
| `leaver_eigenfunction.py` | true R(r) from the series; contamination overlap |
| `sweep_analysis.py` | omega_R(alpha) NR-vs-Leaver (windowed FFT) |
| `sweep_results.csv`, `sweep_wR_vs_leaver.png` | Milestone-1 outputs (CAVEAT §4.1) |
| `validation_viz.py` / `validation_wR_a030.png` | how NR & Leaver each compute omega_R |
| `longrun_snapshots.png` | cloud over t=0..2000 (visualizes the beat) |
| `cloud_movie_writeup.tex` | LaTeX methods doc for the movies |
| `../CloudEnergyDiagnostics.hpp`, `../FluxExtraction.hpp` | omega_I flux machinery |
| `../EigenmodeAxionData.hpp` | true-Leaver-eigenmode seed (`use_eigenmode_seed`) |
| `eigenmode_a030_a90.tab`, `eigenmode_a015_a90.tab` | tabulated R(r) for the seed |
| `../viz/mode_project.py` | **beat-free omega_R** via eigenmode projection |
| `eigenmode_validation_a030.png` | eigenmode-seed validation figure |
| `../params_amp_*.txt` | amplitude sweep A=1e-4..1.6e-2 (backreaction) |
| `../params_wR_eigfix.txt` | fixed-background run (`evolve_metric = 0`) |
| `../InitialAxionData.hpp` | seed (hydrogenic now; EDIT THIS for eigenmode) |
| `../AxionSuperradianceLevel.cpp` | level: seeding, probe, flux diagnostics |
| `../params_wR_*.txt` | run configs (test/sweep/long/hires/movie/flux) |
| `../viz/cloud_movie.py`, `../viz/extract_frequency.py` | rendering, omega_R FFT |

Data dirs (`Examples/AxionSuperradiance/data_*`): wRtest (alpha=0.3 baseline),
wR_a90_a{20..50} (sweep), wRlong (t=2000), wRhires (ml=6), wRmov35 (movie),
fluxval (energy-balance validation, has cloud_energy.dat + flux.dat).

---

## 8. Working style notes (from the user)

- Physicist, relatively new to HPC/numerical GR — explain the physics and the
  reasoning, not just the commands. Narrate between steps when asked.
- Values scientific honesty over polish — when a claim turns out wrong (as the
  omega_R "convergence" did), correct it clearly and update the docs.
- Likes visualizations. Uses the dataviz skill palette for figures.
- Commits its own work — do NOT git commit unless asked.
