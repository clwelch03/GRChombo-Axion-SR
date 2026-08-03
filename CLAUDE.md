# GRChombo-Axion-SR

Numerical GR simulations of axion superradiance around black holes, built on GRChombo.
This repo is a fork of GRTLCollaboration/GRChombo. Physics code lives in Examples/AxionSuperradiance/.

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

## Pulling upstream GRChombo updates

```bash
git fetch upstream
git merge upstream/main
```
