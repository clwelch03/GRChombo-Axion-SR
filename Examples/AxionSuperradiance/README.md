# AxionSuperradiance Simulations

Numerical simulations of axion superradiance around Kerr black holes. Physics code in this directory; GRChombo framework in `../../Source/`.

## Directory Structure

### Source and Build
- `*.cpp`, `*.hpp` — Physics implementation (eigenmode seeding, KS metric, flux extraction)
- `GNUmakefile` — Build config
- `Main_AxionSuperradiance3d.*` — Compiled executable

### Simulation Runs
**`runs/`** — Organized by physics project and stage

- **`runs/active/`** — Current work (11 runs)
  - `ks050*`, `ksdmd` — Kerr-Schild simulations (horizon-penetrating coords)
  - `frozenA050`, `pifix050` — Frozen metric tests (diagnostic H1 problem)

- **`runs/paper-stage1-alpha-sweep/`** — Paper reproduction (9 runs)
  - `sweep_025` through `sweep_050` — Parameter sweep in α (coupling)
  - `sig000`, `sig010` — Sigma diagnostic runs

- **`runs/paper-stage1-frequency-studies/`** — Frequency mapping (22 runs)
  - `wR_*` — Omega_R (real frequency) studies
  - `wI_*` — Omega_I (imaginary frequency) studies
  - `wReig*` — Eigenmode frequency runs

- **`runs/diagnostics/`** — Validation & convergence (18 runs)
  - `disp_o4`, `disp_o6` — Dispersion convergence
  - `smoke`, `flux_smoke`, `flux_val` — Smoke/validation tests
  - `bl_check` — Boyer-Lindquist coordinate check
  - `amp_*` — Amplitude sweep diagnostics

Each run contains:
```
runs/active/ks050long/
├── params_ks050long.txt      # Input parameters
├── run_ks050long.sbatch      # Slurm job script
├── ks050long/                # Simulation outputs
│   ├── data/                 # Diagnostic output
│   ├── hdf5/                 # HDF5 checkpoint files
│   └── pout/                 # Console output
```

### Archive
**`_archive/`** — Old / superseded runs (14GB)
- `old-tests/` — Amplitude sweeps, older pifix tests, wR variants
- `stale-output/` — Orphaned output dirs from June (incomplete runs)

### Documentation & Analysis
- **`docs/`** — Project writeups
  - `NR_BBH_SCOPING.md` — Initial scoping notes
  - `PROJECT_1.2_SCOPING.md` — Project 1.2 scope
  - `PROJECT_1.2A_LINEAR_RATES.md` — Gamma_nlm measurement
  - `codebase_status_writeup.{tex,pdf}` — Full code review (~2026-07-28)

- **`_logs/`** — Job logs & scratch
  - `*.err`, `*.out` — Slurm job logs
  - `scratch_*.py` — Temporary analysis scripts

- **`linear_rates/`** — Gamma_nlm analysis tools
  - `dmd_analyze.py`, `frozen_dmd.py` — Damped oscillation analysis
  - `make_advisor_plots.py` — Plot generation
  - `*.png` — DMD validation plots

- **`plots/`** — Generated figures for analysis

- **`viz/`** — Visualization tools (from parent; for plotting HDF5)

- **`waveform/`** — Waveform data (from parent)

## Quick Usage

### Build
```bash
cd Examples/AxionSuperradiance
source ../../env/lawrencium.sh
make all -j 8
```

### Run active simulation
```bash
cd runs/active/ks050long
sbatch run_ks050long.sbatch
```

### Relaunch old simulation from archive
```bash
cd _archive/old-tests
# Edit params and sbatch as needed, then:
sbatch run_*.sbatch
```

## Key Physics Notes

See **`docs/codebase_status_writeup.pdf`** for full details.

- **Pi seed inconsistency**: Both eigenmode and hydro seeds set `Pi = d_t phi` without lapse/shift correction. This is ~26% error; fixed in mid-zone only (2026-07-30).
- **Horizon avoidance**: Kerr-Schild slice used is Boyer-Lindquist type (`alpha_K -> 0` near horizon). Eigenmode diverges inside grid; KS reslice moves to ingoing KS (horizon-penetrating).
- **Asymmetric BC**: `lo_boundary = 0` (static wall) vs `hi_boundary = 4` (outgoing). Upstream uses `1 1 2`; measured to matter after t~575M.

## Organization History

- **~2026-08-04**: Consolidated 50+ param/sbatch files and 160+ output dirs into structured `runs/` with paper/diagnostic/active separation.
- **Stage 1 (waveform core)**: Alpha sweep + frequency mapping → paper stage 1 done
- **Active**: KS reslice (horizon-penetrating coords) + frozen metric diagnostic → in progress
