# Session handoff — axion superradiance, single-BH linear rates

**Read this first, then `PROGRESS.md` for the detailed chronological log.** This is
the orientation doc for picking up the work; PROGRESS.md is the running record of
every run and result. Last updated 2026-07-17.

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
  THIS IS THE KEY INPUT FOR THE NEXT TASK (§5).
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

---

## 4. The two HONEST findings (don't re-learn these the hard way)

1. **omega_R measurement is BEAT-LIMITED, not just window-limited.** The 1%
   contamination beats against the true mode with T_beat ~ 1950 M ~ the whole
   run. A single-point-probe FFT therefore wanders +-2-3% vs Leaver and does NOT
   converge by running longer (even t=2000 = ~1 beat). Earlier "converging to
   Leaver" claims were beat-phase coincidences — CORRECTED in PROGRESS.md.
   Resolution IS converged (ml=5 vs ml=6 hires twin agree to 0.09pp), so this is
   pure measurement systematic. COROLLARY: the Milestone-1 sweep "<=0.4% at
   large alpha" is NOT safe (single short windows, possibly beat coincidences) —
   the omega_R deliverable must be redone with the eigenmode seed.
2. **The cloud numerically dissipates ~2.6e-4/M** (bulk envelope, ~40% over
   2000 M) from KO dissipation of the marginally-resolved fat hydrogenic tail +
   contamination shedding. This is ~10^4x the superradiant rate, so omega_I can
   NEVER come from bulk energy change — the local horizon-flux method is
   mandatory (as designed). Another vote for the compact eigenmode seed.

Both findings pointed to ONE hoped-for fix: seed the true Leaver eigenfunction.

**UPDATE 2026-07-17 — that hope was only PARTLY right (see PROGRESS.md
"Eigenmode seed IMPLEMENTED + validated").** The eigenmode seed is now built and
validated. It REDUCED the envelope beat (factor ~7 -> ~3.3) but left BOTH
headline numbers essentially unchanged: omega_R still -2.5% vs Leaver, and it is
RADIUS-INDEPENDENT (measured at r=15..55 from the plot files) -> the deficit is
NOT the seed contamination and NOT local gauge redshift. Inner flux still net
inward ~-5e-6 (the early +flux was a gauge transient). So finding #1's "1%
contamination beat" is real but sub-dominant; the true wall is a
radius/seed-independent systematic. Two surviving suspects, both to be tested
next: (A) GLOBAL gauge/slicing time-settling -> a long run (t~2000); (B)
finite-box/BC confinement -> an L=256 run. THE omega_R/omega_I DELIVERABLES ARE
BLOCKED ON DISCRIMINATING (A) vs (B), not on the seed.

---

## 5. DONE — eigenmode seed (implementation complete; see PROGRESS.md for the
## validation finding). Original task spec kept below for reference.

Replace the hydrogenic radial profile in `InitialAxionData.hpp` with the true
complex Leaver R(r). Field formulas (real scalar, circular m=+1 state; current
hydrogenic code is the special case R real):
```
phi(t=0) = (1/r) [ Re R(r) * x  -  Im R(r) * y ]
Pi (t=0) = (omega/r) [ Im R(r) * x  +  Re R(r) * y ]
```

**Recommended approach: tabulate + interpolate** (porting the mpmath series to
C++ is not worth it):
1. Extend `leaver_eigenfunction.py` to dump a table `(r_BL, Re R, Im R)` over
   r_BL in ~[r+, box], normalized so max|R| matches desired amplitude A.
2. In `InitialAxionData`, read the table, and for each cell interpolate R at the
   cell's Boyer-Lindquist radius, then apply the formulas above.
3. **COORDINATE MAP (the one real subtlety).** Leaver R(r) is in Boyer-Lindquist
   radius; the code's `KerrBH` metric is in SEMI-ISOTROPIC coords (Liu-Etienne-
   Shapiro / Kerr-Schild, per Source/InitialConditions/BlackHoles/KerrBH.impl.hpp).
   The map used there (verified in that file, line ~134):
       r_BL = r_code * (1 + 0.25 * r_plus / r_code)^2 ,   r_plus = M + sqrt(M^2 - a^2)
   So in InitialAxionData compute r_code = cell radius, convert to r_BL with this
   formula, look up R(r_BL). (At the cloud, r~22M, r_BL-r_code ~ 1M ~ few % — it
   MATTERS at the precision we care about, so do not skip it.) The near-horizon
   phase factors of R are irrelevant since the cloud lives at r>>r+.
4. Keep the hydrogenic path as a fallback (param switch, e.g.
   `use_eigenmode_seed`), so we can A/B.

**Validation (single alpha=0.3, a=0.9 rerun, cheap):**
- probe amplitude envelope should be ~STEADY (no factor-7 beat) and single-tone;
- omega_R should pin to Leaver 0.29630 to <~0.3% and be window-independent;
- inner-sphere flux F(r~2.5) time-average should flip to POSITIVE ~+3e-8
  (superradiant) instead of the -3e-6 contamination absorption we saw.
If those pass, re-do the omega_R (alpha) sweep with the eigenmode seed -> the
real Milestone-1 deliverable, then move to the omega_I (alpha,a) sweep
(Milestone 3).

Reference numbers: Leaver omega_R(0.3,0.9)=0.296295; Omega_H(a=0.9)=0.3134;
superradiant band a=0.9 is alpha<=0.30. a0=1/alpha^2=11.1M, cloud peak 2a0=22M.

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
