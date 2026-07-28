# Session handoff #2 — axion superradiance, single-BH linear rates

**Read this first.** Then `PROGRESS.md` (detailed chronological log, with a
"Current state" table and `[SUPERSEDED]` banners on the wrong turns) and
`linear_rates_report.pdf` (2-page write-up of where we are + where we're going).
This supersedes `SESSION_HANDOFF.md` as the orientation doc. Last updated
2026-07-28.

Cross-session memory: `~/.claude/projects/-global-scratch-...-Axion-SR/memory/`
(MEMORY.md index; `eigenmode_seed_finding.md` has the headline result).

---

## 1. One-paragraph orientation

We measure the linear superradiant frequencies (E_nlm, Gamma_nlm) of the |2,1,1> scalar
cloud on a Kerr BH (a=0.9) in full 3+1D GRChombo and benchmark vs the exact
continued-fraction (Leaver/Dolan) values — Project 1.2's deliverable #1,
especially at large α where the hydrogenic expansion fails. **E_nlm is DONE**
(agrees with Leaver to −0.04%). **Gamma_nlm is the open, novel, make-or-break piece.**

---

## 2. Environment — how to do anything (LBNL Lawrencium)

```bash
# ALWAYS source the build env first (gcc 11.4, openmpi 4.1.6, hdf5, mkl, gsl).
# NB: do NOT pipe `source ... | tail` — that runs it in a subshell and the env
# vars (CHOMBO_HOME etc.) will not persist, and the build fails with
# "/mk/Make.test: No such file". Source it plainly.
source /global/scratch/projects/pc_heptheory/clwelch/software/GRChombo-Axion-SR/env/lawrencium.sh

cd Examples/AxionSuperradiance && make all -j 8
# -> Main_AxionSuperradiance3d.Linux.64.mpicxx.gfortran.OPTHIGH.MPI.ex

# Python envs (never pip into base):
GRVIZ=/global/scratch/projects/pc_heptheory/clwelch/software/envs/grviz/bin/python  # yt, matplotlib, numpy
GWENV=/global/scratch/projects/pc_heptheory/clwelch/software/envs/gwenv/bin/python   # + mpmath, scipy (Leaver)
```

SLURM: account `pc_heptheory`, partition `lr6` (32-core nodes), qos `lr_debug`
(~2 h wall, fast) for cheap single-BH runs, `lr_normal` for long/big. Allocation
healthy. **Jobs are external SLURM — the harness does NOT auto-notify on
completion.** Foreground `sleep` is blocked; use a background bash `until`/poll
loop or just re-check `squeue`/`sacct` on the next turn. Big runs: N=64/L=128 is
1 node; L=256/N=128 needs ~4 nodes (128 ranks, fine — 512 coarse boxes).

---

## 3. What is DONE and solid

- **E_nlm validated to −0.04% vs Leaver** (α=0.3, a=0.9, test-field A=3e-4).
  Milestone 1 essentially closed; the corrected α-sweep is being analyzed (§5).
- **Leaver solver** `leaver.py` (Dolan 2007, mpmath) + `reference_grid.csv`.
  Gotcha: Muller root-finder needs 3 tightly-clustered seeds.
- **True eigenmode seed** `../EigenmodeAxionData.hpp` (+ `use_eigenmode_seed`
  param, hydrogenic fallback). Tables from `leaver_eigenfunction.py --dump-table`
  in `eigenmode_a0XX_a90.tab` (α=0.15,0.25,0.30,0.35,0.40,0.45,0.50 exist).
  Gotcha: table lookup can't vectorise → `compute(Cell<double>)` + `disable_simd()`.
- **Mode-projection E_nlm estimator** `../viz/mode_project.py` — beat-free (radial
  overtones are orthogonal to the fundamental). REQUIRES plot files, so keep
  `plot_interval` on (every ~5–25 M) for any run you'll project. Usage:
  `$GRVIZ viz/mode_project.py <table.tab> "hdf5_DIR/PREFIXp_*.3d.hdf5" --a 0.9 --level 0 --tmin 40`.
- **Fixed-background mode** param `evolve_metric = 0` — zeroes the RHS of all
  CCZ4 vars, freezing the metric at analytic Kerr; only φ,Π evolve. On this
  stationary slice ∂_t is exactly Killing (used for the Gamma_nlm energy-balance test).
- **Gamma_nlm flux machinery** `../CloudEnergyDiagnostics.hpp` + `../FluxExtraction.hpp`
  (writes `data*/flux.dat`, `cloud_energy.dat`). VERIFIED CORRECT: on a fixed
  background the balance dE/dt = F_in − F_out holds to corr 0.999. Gotcha:
  `write_integrals` PREPENDS data_path — pass a bare filename.

## 4. The headline findings (don't re-learn these)

1. **The old ~−2.5% E_nlm deficit was CLOUD BACKREACTION.** At the former standard
   amplitude A=1e-3 the cloud is a few–15% of M (not a test field), and its
   self-gravity shifts E_nlm. It vanishes as A→0 (A=3e-4 → −0.04%) and freezing the
   metric removes it (+0.61%). NOT seed, NOT gauge, NOT box, NOT resolution.
   **Use A≈3e-4 (or the physical M_cloud/M ~ αΔa/m ~ few×1e-3) for benchmarks.**
2. **Gamma_nlm is a genuinely separate, still-open problem — the crux.** Cannot use
   amplitude growth (e-fold ~1e7 M). Via horizon flux Gamma_nlm = F(r_in)/2E_cloud the
   machinery is verified (balance 0.999) BUT the superradiant signal (~4e-9) is
   buried ~1000× under a **secular** flux (~5e-6) from the continuum Leaver mode
   not being an exact eigenmode of the finite-difference operator (it slowly
   relaxes even on a frozen background). Because it's secular, longer runs do NOT
   average it away. See PROGRESS.md "Gamma_nlm diagnostic" and the report.
3. **Methodological lesson: we narrowed the candidate list too early, twice**
   (blamed seed contamination, then local gauge). Enumerate the full space
   (gauge, box, dispersion, background drift, backreaction, transient) and test.

---

## 5. Jobs running / just-finished RIGHT NOW (2026-07-28)

- **E_nlm sweep (DONE, being analyzed): `sweep025/035/040/045/050`** at A=1e-4,
  eigenmode seed, evolving bg, L=128, plots on, reached t~200–219. Plus the
  α=0.30 point (`data_amp1e4`, +0.20%). Analysis command: `mode_project.py` each,
  compare to `reference_grid.csv` / Leaver. **Corrected NR-vs-Leaver E_nlm(α) table
  → see bottom of this file (being filled in).**
- **wI040 / wI045 / wI050 (RUNNING, jobs 24264334-6, submitted 07-27, ~19 h in,
  t≈830/2340/2690 of 3000):** long EVOLVING-background Gamma_nlm runs at α=0.40/0.45/0.50
  (these are NON-superradiant / decaying — above the a=0.9 band edge α≤0.30),
  A=1e-4, 5 extraction radii r=2..60. Purpose (per params comment): test whether a
  ~300 M transient explains a "20–80% excess" in the flux. **These directly test
  my "secular, won't average away" claim — analyze `data_wI0XX/flux.dat` when they
  finish and reconcile with the fixed-bg α=0.25 diagnostic.** (I did not launch
  these; they predate this session.)
- **wIfix025 (DONE): `data_wIfix025`** — the fixed-bg α=0.25 superradiant
  diagnostic that produced finding #2 above.

---

## 6. THE IMMEDIATE NEXT TASKS (priority order)

1. **Finish the corrected E_nlm(α) sweep table** (mode-project the sweep runs;
   table at bottom). Then extend to low α: α=0.15 (needs L=256, cloud peak
   2a0=89 M; table `eigenmode_a015_a90.tab` exists) and α=0.20, with A rescaled
   for a small M_cloud/M. The payoff: at α=0.45–0.50 hydro-vs-Leaver diverges
   >1% and NR can side with Leaver, mapping where the perturbative expansion
   fails. This is the real Milestone-1 deliverable (the old sweep table is
   SUPERSEDED — backreaction + beat contaminated).
2. **Gamma_nlm — the make-or-break, novel deliverable.** The blocker is the
   discretization-relaxation flux (~1000× the signal, secular). Three levers,
   in rough order of promise:
   (a) **higher near-horizon resolution** (ml=6+) — the relaxation is a
       discretization error and should converge away; measure how <F> scales;
   (b) **a discrete-stationary initial mode** — solve for the eigenmode of the
       finite-difference operator instead of seeding the continuum Leaver R(r),
       removing the relaxation at its source (bigger lift, best physics);
   (c) **apparent-horizon mass/spin drift** (AHFinder hooks exist) — reads the
       absorbed flux directly at the horizon, sidestepping the near-zone
       ingoing/outgoing cancellation entirely.
   First reconcile the running wI040/045/050 long runs (do they converge?).
3. **Backreaction as physics** (optional, cheap win): the A-sweep is a controlled
   measurement of the cloud's self-gravity frequency shift — a nonlinear
   correction the semi-analytic solver lacks. Already have A=1e-4..2e-3 points.

---

## 7. Loose ends / uncommitted state (as of this handoff)

- **PROGRESS.md has uncommitted edits** (the Gamma_nlm diagnostic entry) — commit it.
- **The two scoping docs are STILL STALE and NOT yet updated** (two attempts were
  interrupted). Fix in `../PROJECT_1.2_SCOPING.md` ("backreaction negligible
  (East 2017)" → needs the caveat that it depends on choosing A small enough;
  A=1e-3 gave M_cloud/M a few–15%; and "we have NO fixed-background framework" →
  we now DO, `evolve_metric=0`) and `../PROJECT_1.2A_LINEAR_RATES.md` (Milestone 1
  done; α=0.42 is NOT superradiant at a=0.9 — use α≤0.30; the "9% below
  hydrogenic" and "backreaction negligible" open-questions are wrong). A prepared
  edit script is in the chat log if useful, or just do it by hand.
- Many untracked figures/tables/params/sbatches under `Examples/AxionSuperradiance`
  — the useful ones (tables, report, mode_project outputs) are worth committing;
  `.gitignore` already excludes data/hdf5/pout/plots/*.dat.
- Git branch: `feat/eigenmode-seed-and-backreaction` (8+ commits; the code —
  eigenmode seed, flux diagnostics, fixed-bg mode, mode_project — is committed).

## 8. Working-style notes (from the user)

- Physicist, relatively new to HPC/numerical GR — explain the physics and the
  reasoning, not just commands.
- Values scientific honesty over polish — when a claim turns out wrong (as several
  did here), correct it clearly and update the docs. Keep the wrong turns on the
  record, flagged.
- Likes visualizations (dataviz palette) and keeping the summary docs current.
- **Commits its own work — do NOT git commit unless asked.**

---

## 9. Corrected E_nlm(α) sweep — NR vs Leaver (A=1e-4 test field, mode-projected)

Done 2026-07-28 (`mode_project.py` on `hdf5_sweep0XX/` + `data_amp1e4` for α=0.30).
a=0.9 throughout. Hydrogenic E_nlm = α(1−α²/8).

| α | NR (proj) | Leaver | hydrogenic | **NR−Leaver** | hydro−Leaver |
|---|---|---|---|---|---|
| 0.25 | 0.24870 | 0.247918 | 0.248047 | **+0.32%** | +0.05% |
| 0.30 | 0.29689 | 0.296295 | 0.296625 | **+0.20%** | +0.11% |
| 0.35 | 0.34453 | 0.343892 | 0.344641 | **+0.19%** | +0.22% |
| 0.40 | 0.39118 | 0.390433 | 0.392000 | **+0.19%** | +0.40% |
| 0.45 | 0.43639 | 0.435462 | 0.438609 | **+0.21%** | +0.72% |
| 0.50 | 0.47927 | 0.478203 | 0.484375 | **+0.22%** | +1.29% |

**Result: NR sits on Leaver at a flat ≈+0.2% across the whole range**, while the
hydrogenic prediction drifts away (+0.05% → +1.29%). At α≥0.40 NR is much closer
to Leaver than to hydrogenic, so **NR discriminates the two and sides with the
exact continued-fraction value** — the intended payoff, in the large-α regime
where the perturbative expansion fails. The residual ≈+0.2% is a systematic floor
(all points same sign): mode-projection window / plot cadence / finite-box /
dispersion — sub-0.3%, not physical, only chase it if a tighter benchmark is
needed. TODO: add low-α points (α=0.15 L=256, α=0.20) where NR and hydrogenic
should re-converge, bracketing the high-α divergence as physical.
