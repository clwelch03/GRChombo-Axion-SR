# GRChombo-Axion-SR

Numerical GR simulations of axion superradiance around black holes, built on GRChombo. This repo is a fork of GRTLCollaboration/GRChombo. Physics code lives in Examples/AxionSuperradiance/.

## Research Program

**Long-term goal:** Explore superradiance in novel regimes (high axion masses, nonlinear saturation, backreaction effects) and compare against semi-analytic predictions. Not focused on reproducing a single paper, but building a calibrated, validated framework for superradiance research.

**Three-tier strategy:**
1. **Tier 1 (Foundation):** Calibrate and validate on frozen-Kerr backgrounds (Project 1.2). Measure linear rates, nonlinear saturation, backreaction suppression. Quantify where hydrogenic/perturbative approximations fail.
2. **Tier 2 (Proof-of-concept):** Single BBH validation run (quasi-circular, equal-mass). Show the code works on binary scenarios; validate semi-analytic tool on a realistic BBH problem.
3. **Tier 3 (Exploration):** Once calibrated and validated, attack frontier problems: high-mass regimes, eccentric/precessing binaries, multi-mode interactions, tidal disruption, etc.

arXiv:2510.17967 (Roy et al., scalar fields around BBH binaries) is a reference point for validation methodology, not the end goal.

## Cluster: Lawrencium (LBNL)

Always load the environment before building or running anything:

```bash
source env/lawrencium.sh
```

This loads gcc/11.4.0, openmpi/4.1.6, hdf5/1.14.3, intel-oneapi-mkl/2023.2.0,
and sets CHOMBO_HOME and GRCHOMBO_SOURCE.

## Directory layout

```
GRChombo-Axion-SR/
├── env/lawrencium.sh          # module loads + env vars
├── chombo-config/
│   └── Make.defs.local        # Chombo build config (symlinked into Chombo/lib/mk/)
├── Examples/
│   └── AxionSuperradiance/    # our physics code
└── Source/                    # upstream GRChombo source (don't modify)
```

## Dependencies (already built — don't need to redo)

- **Chombo**: `/global/scratch/projects/pc_heptheory/clwelch/software/Chombo/`
  - Compiled with `make lib -j 8` from `Chombo/lib/`
  - Config symlinked from `chombo-config/Make.defs.local`
- **GRChombo fork**: this repo
  - `origin` = clwelch03/GRChombo-Axion-SR (push your work here)
  - `upstream` = GRTLCollaboration/GRChombo (pull GRChombo updates from here)

## Building an example

```bash
source env/lawrencium.sh
cd Examples/AxionSuperradiance
make all -j 8
```

## Conventions that are easy to get wrong

- **`Pi` is not `d_t phi`.** `ScalarField.impl.hpp` evolves
  `d_t phi = lapse*Pi + beta^i d_i phi`, so `Pi = (d_t phi - beta^i d_i phi)/lapse`.
  Both seeds ignored the lapse and the Kerr shift until 2026-07-30.
- **But the lapse in that formula is NOT `c_lapse`.** `Pi` is the normal
  derivative `n^mu d_mu phi`, and `n = (1/alpha_K)(d_t - beta)` is fixed by the
  true geometry, not the gauge. `KerrBH.impl.hpp:87` stores a *precollapsed*
  `sqrt(chi)`; the correct one is analytic `alpha_K = sqrt(Delta*Sigma/AA)`,
  which `:168` computes as `kerr_lapse` and then discards.
- **The Kerr slice is horizon-AVOIDING** (BL-type), despite "Kerr-Schild" in the
  KerrBH comment. `alpha_K -> 0` on the sphere `r_code = r_+/4 = 0.359`, while a
  quasi-bound state keeps `(d_t - beta^phi d_phi)psi -> -i(omega - m Omega_H)psi`
  finite there. **So the exact `Pi` diverges on a sphere inside the grid: there
  is no finite correct QBS seed on this slice**, and both seeds are ~500x too
  small at `r_code=0.36`. Near-horizon results are suspect until the initial data
  moves to horizon-penetrating coordinates. The 2026-07-30 edit to
  `EigenmodeAxionData.hpp`/`InitialAxionData.hpp` corrects the mid zone only
  (r=2: 0.67 -> 0.85 of true) and tested NULL on a frozen background -- **not a
  fix.**
- **Boundaries are asymmetric in every params file**: `lo_boundary = 0 0 0` is
  STATIC (zeroes the RHS = frozen wall) against `hi_boundary = 4 4 4` (outgoing),
  on a centred BH where all six faces are equivalent. Upstream `KerrBH` uses
  `1 1 2`. Not yet fixed; measured to matter only after t~575 M at alpha=0.50.

## Working style on this project

Prefer the cheap decisive test over the thorough survey. Before proposing a
mechanism, ask what single measurement would falsify it, and prefer tests with
an exact analytic answer (e.g. `evolve_metric = 0` makes `d/dt` Killing, so a
correct eigenmode must give a *time-independent* flux at every radius). Don't
chase secondary threads mid-task -- note them and move on.

**Naming style (the user cares about this):** use long, informative variable
names, not cryptic abbreviations. `cloud_norm` not `anorm`, `t_gamma` not `tg`,
`gamma_shift` not `dG`, `init_amplitude` not `amp`. A reader should be able to
tell what a variable is without tracing its definition. (Legacy short names in
older files -- `psi`, `pi`, `px`, `ip` -- can stay; the rule is for new code.)

**Build from-scratch reproductions incrementally, in small steps the user
follows.** When the task is to faithfully reproduce a paper's result (e.g. the
`repro/dolan-coupled-tower` branch, rebuilding Dolan 1212.1477 Sec. III from
scratch): don't write the whole thing autonomously and hand back a finished
module. Propose one piece at a time (one equation, one function, one test),
explain what it does, and let the user follow and confirm before moving to the
next piece. Don't silently reuse code lifted wholesale from elsewhere in the
repo (e.g. the existing `radial1d/` single-mode solver) without discussing it
first, even if it would be faster -- the point of a from-scratch rebuild is
that the user ends up actually understanding the numerics, not that a working
result appears quickly. This matters more than usual on this project because
the user is a physicist who is a relative novice to HPC/numerical methods and
is deliberately using the reproduction as how they learn the method.

*Hold the user's hand through the code.* One function -- often one block --
at a time, written or explained so the user feels they could have written it
themselves (better yet, let them write it). No multi-file drops, no "here's
the finished module." Explain what each piece does and why before writing the
next. If a step is getting long, stop and check in.

*Don't skip the hard part of the reproduction to get a fast result.* The last
attempt at this branch's work truncated to a single angular channel and never
added the coupled-l tower -- the whole point of the exercise -- and it caused
problems downstream. Whenever the plan defers the central difficulty
("approximate this away for now, add it later"), that deferred piece is the
next thing built after its prerequisite is verified, not an optional
extension. On this branch specifically: the l-tower goes in immediately after
the PML is validated, before any physics runs.

## Pulling upstream GRChombo updates

```bash
git fetch upstream
git merge upstream/main
```
