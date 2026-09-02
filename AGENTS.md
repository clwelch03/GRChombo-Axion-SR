# Collaboration and Project Guidance

## Working with Catherine

- Catherine Welch is a physics researcher with strong domain knowledge. Use
  "Catherine Welch" as the author name on documents, not "C. Welch".
- Explain non-trivial HPC, numerical-GR, build-system, and software steps well
  enough that she can reproduce them. For commands, briefly say what they do,
  why the options were chosen, and what the output means.
- Keep explanations concise and work incrementally. For code edits, handle one
  coherent file/change at a time: explain the physics or engineering reason
  first, then pause for Catherine's approval before making a consequential edit.
- Pause after substantive findings or proposed next steps so Catherine has time
  to digest them. Ask for approval before continuing into a new calculation,
  simulation, or material change. Trivial read-only inspection does not require
  a separate confirmation.
- Bring substantive findings, interpretations, and proposed choices to Catherine
  one at a time. Explain only the current item, then stop and wait for her
  response; do not bundle several pieces of reasoning into one update or run
  follow-up calculations while she is considering the current item.
- End each incremental update by suggesting one concrete next step for Catherine
  to consider. Do not merely announce that work has stopped; make the handoff
  useful while still waiting for her approval before taking that next step.
- Do not silently batch many unrelated edits.
- When asked to commit, use conventional-commit syntax, for example
  `feat(radial1d): ...` or `fix(viz): ...`.
- Use long, informative names for new variables (`cloud_norm`, `init_amplitude`,
  `gamma_shift`), while leaving established short legacy names alone.

## Compute Discipline

- Reason from the physics, selection rules, scaling, and order of magnitude
  before spending compute.
- Prefer one cheap, decisive, falsifiable test—ideally with an exact analytic
  answer—over a broad survey.
- Stage expensive sweeps: run the minimal informative points first, inspect the
  result, and launch the remainder only if those results justify it.
- Never use production simulations to test analytically trivial selection
  rules. Estimate which channels can contribute at each order before launching.
- Lawrencium jobs are external SLURM jobs and do not auto-notify. Check current
  queue/partition state rather than relying on an old note.

## Repository Basics

- Load `source env/lawrencium.sh` before building or running GRChombo.
- Physics code is under `Examples/AxionSuperradiance/`; avoid modifying upstream
  `Source/` unless the task genuinely requires it.
- The useful Python environments are `gwenv` for NumPy/SciPy/mpmath/LALSuite work
  and `grviz` for yt/visualization. Prefer their explicit Python paths in batch
  and non-interactive commands.
- Preserve existing/user changes in the worktree. Inspect Git status and the
  active branch before edits; do not assume work happens directly on `main`.

## Research Direction

- The goal is a calibrated framework for axion superradiance in novel regimes,
  not reproduction of one paper.
- Tier 1 is frozen-Kerr calibration: linear rates, nonlinear self-interaction,
  and backreaction. Tier 2 is one BBH proof-of-concept validation. Tier 3 is
  frontier work such as high-mass/high-spin regimes, multi-mode interactions,
  eccentric/precessing binaries, and tidal disruption.
- arXiv:2510.17967 is a Tier-2 validation reference, not the overarching target.
- Treat `Examples/AxionSuperradiance/docs/PROJECT_1.2A_LINEAR_RATES.md` as old
  historical context, not an authority.

## Current Technical Ground Truth

- Read root `CLAUDE.md` and `Examples/AxionSuperradiance/radial1d/README.md`
  before substantial work. The latter is the detailed radial1d handoff.
- `Pi` is the normal derivative, not `d_t phi`. On the old horizon-avoiding
  Kerr/BL-type slice, the exact quasi-bound-state `Pi` diverges at the horizon;
  the 2026-07-30 lapse/shift seed edit was only a mid-zone improvement, not a
  fix.
- Frozen background is the Leaver/test-field benchmark. Evolving metric adds
  gauge/backreaction physics and is not the same comparison.
- The 3+1D grid cannot preserve the coherent ingoing QBS radial phase below its
  numerical-dispersion floor. The `radial1d` BL-tortoise/PML solver is the
  trusted precise linear-rate tool.
- `radial1d` linear validation stages A-E are complete. Its frequency-filter
  tracks Leaver across four decades of damping rate and recovers the
  superradiant growth peak to about 5%.
- The RWA quartic is Hermitian: it changes `Gamma` only indirectly through
  frequency detuning. It does not by itself represent all physical axion
  saturation channels.
- The coupled `(l,m=1)` tower passed its 4/4 validation gate. In the first
  `Gamma(A,l_max)` results at `a=0.99`, `alpha=0.42`, and
  `lambda_quartic=0.02`, the `l_max=1` and `l_max=3` curves coincide to 3-4
  digits; the observed suppression through `A=4` is detuning-dominated. The
  `l=5` channel is second-generation and was analytically known to be negligible
  in that regime, so its timed-out sweep was deliberately dropped.
- Be precise about radial-overtone versus hydrogenic principal-quantum-number
  conventions. An angular `l` tower does not by itself hold the principal
  quantum number fixed; inspect the radial content before labeling a generated
  channel as a particular `n` state.

## Source-of-Truth Ordering

When notes conflict, prefer in this order:

1. Current code, saved outputs, and reproducible measurements.
2. Newer dated findings in `radial1d/README.md` and Git history.
3. Root `CLAUDE.md` and focused Claude memory notes.
4. Older scoping documents and early-session hypotheses.

Several investigations deliberately overturned earlier explanations. Preserve
those corrections rather than repeating superseded claims.
