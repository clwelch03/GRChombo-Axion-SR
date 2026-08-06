# Tier 2: BBH Validation Proof-of-Concept

**Goal.** Run one quasi-circular equal-mass BBH merger in scalar-field spacetime to demonstrate:
1. The code handles full 3+1D GR+scalar dynamics on binary spacetimes
2. Results are consistent with semi-analytic predictions (ionization torque, waveform dephasing)
3. The scaling and cost are as expected (enables Tier-3 exploratory runs)

This is **not** a precision reproduction of arXiv:2510.17967 (that would be a future, separate project). Rather, it is a validation milestone: after Tier 1 (frozen-Kerr calibration) is complete and the code is trusted, a single high-fidelity BBH run confirms the tools work end-to-end on realistic physics.

**Why this matters:** Tier 1 calibrates on fixed backgrounds (cheap, isolated). But superradiance in real binary mergers involves full backreaction, tidal fields, and dynamical metric evolution. Tier 2 tests whether the frozen-Kerr calibration predictions hold when all couplings are turned on. It's a critical validation gate before Tier 3.

---

## 1. This is an integration of two existing examples

The physics engine already exists in this repo. The table maps what we keep vs.
what we borrow from `Examples/BinaryBH/`:

| Piece | Source | Status |
|---|---|---|
| Full nonlinear scalar + GR RHS (`MatterCCZ4RHS<ScalarField>`, `MovingPunctureGauge`) | `AxionSuperradianceLevel` | ✅ have it |
| Matter constraints, NaN checks, ODE cleanup | `AxionSuperradianceLevel` | ✅ have it |
| `BHAMR` (carries the puncture tracker) | already the base of `AxionSuperradianceLevel` | ✅ have it |
| **Two-puncture BBH initial data** (`TwoPuncturesInitialData` or analytic `BinaryBH` Bowen-York) | `BinaryBHLevel::initialData` | ⬅ borrow |
| **Puncture tracking + chi/puncture AMR tagging** (`PunctureTracker`, `ChiPunctureExtractionTaggingCriterion`) | `BinaryBHLevel` | ⬅ borrow |
| **Weyl4 GW extraction** (`Weyl4` + `WeylExtraction`) | `BinaryBHLevel::specificPostTimeStep` | ⬅ borrow |
| Scalar cloud initial profile | `InitialAxionData` (adapt: monopole blob, not Kerr eigenmode) | 🔧 adapt |

So the new level class = `AxionSuperradianceLevel`'s RHS/constraints **+**
`BinaryBHLevel`'s initialData / tagging / postTimeStep (Weyl4 + puncture track).

---

## 2. Concrete code changes

Create a new example `Examples/BinaryBHScalar/` (cleanest — keeps the single-BH
superradiance example intact), copying the AxionSuperradiance scaffold and:

1. **`initialData()`** — replace `KerrBH` with two-puncture data, then superpose
   the scalar cloud (see §4). Set metric via `TwoPuncturesInitialData` (needs
   `USE_TWOPUNCTURES`) or analytic `BinaryBH`; keep `InitialAxionData`-style
   scalar fill running in the same/adjacent loop (disjoint vars).
2. **`computeTaggingCriterion()`** — swap `FixedGridsTaggingCriterion` →
   `ChiPunctureExtractionTaggingCriterion` (regrid follows the orbiting
   punctures + keeps the extraction sphere resolved). Add a scalar-gradient
   tagging term so the cloud stays resolved.
3. **`specificPostTimeStep()`** — add the BinaryBH Weyl4 block (`Weyl4` +
   `WeylExtraction`) and `m_puncture_tracker.execute_tracking(...)`. Keep the
   constraint-norm diagnostic.
4. **`UserVariables.hpp` / `DiagnosticVariables.hpp`** — add `c_Weyl4_Re/Im`
   diagnostics (from BinaryBH) alongside the existing scalar + Ham/Mom vars.
5. **`SimulationParameters.hpp`** — add `bh1_params/bh2_params` (masses, offsets,
   momenta), `extraction_params`, `puncture_tracking_level`, `track_punctures`;
   drop the Kerr/probe params.
6. **`GNUmakefile`** — set `USE_TWOPUNCTURES = TRUE` if using TP initial data.

No changes to `Source/` (upstream GRChombo) — all reused as-is.

---

## 3. Physical parameters (code units, M_total = 1)

Matching the paper's Fig. 1 run:

- **Masses:** equal mass, m1 = m2 = 0.5 (M_total = 1). Physical scale M = 60 M⊙
  fixes s↔code (G M/c³ = 2.955×10⁻⁴ s, so 1 code unit of time = 0.296 ms).
- **Scalar mass:** α = M μ = 0.43 ⇒ μ = 0.43 in code units.
- **Cloud radius:** r_φ = M/α² = 5.41 M (≈ 480 km at M=60 M⊙) — the paper's
  "monopole overdense structure."
- **Cloud density:** asymptotic ρ_φ ≈ 8.6×10⁵ g/cm³ at the box edge; the cloud
  amplitude A is tuned so ρ(box edge) matches (dilute — see §4). NB the waveform
  work found the *torque-relevant near-binary* density is ~6× this (≈5×10⁶); the
  NR self-consistently produces whatever overdensity forms, which is the point.
- **Initial separation:** 26 Hz start ⇒ v = (πMf)^{1/3} ≈ 0.29 ⇒ D = M/v² ≈ 12 M.
  Quasi-circular tangential momentum p_t from the standard PN/TwoPunctures tables
  (or `TP` solver's built-in). **Confirmed against the paper: a 10-orbit
  equal-mass quasi-circular coalescence** ("evolve the binary and scalar field
  system during a 10-orbit ... coalescence"), i.e. ~19 GW cycles ≈ ~1350 M from
  D≈12 M all the way to merger — our `demo_chirp` gives ~19.3 GW cycles from
  26 Hz, consistent. So the NR covers the full 26 Hz→merger band; **no
  hybridization of the early inspiral is needed.**

---

## 4. Initial data — the main physics subtlety

Two-puncture data solves the **vacuum** constraints. Adding a scalar cloud on top
violates the Hamiltonian/momentum constraints unless handled. Two options:

- **(MVP) Superpose a dilute cloud.** Set the two-puncture metric, then add an
  approximately spherically-symmetric scalar blob of scale r_φ around the COM
  (adapt `InitialAxionData`: replace the l=m=1 Kerr eigenmode with a monopole
  profile, e.g. A·exp(−r/r_φ) with a small ρ). For a *dilute* cloud the initial
  constraint violation is O(ρ) and small; the paper notes the cloud "develops
  around the binary in just a couple of orbits," i.e. it relaxes. Start here.
- **(Faithful) Solve the coupled constraints** with a scalar source using the
  GRTresna / CTTK initial-data solver (cf. `ScalarFieldBH/GRTresna_restart_setup`).
  Higher fidelity, more setup. Do this only if the MVP's constraint violation
  proves too large.

Decision: **start with the MVP dilute superposition**, monitor the constraint
norms (we already have that diagnostic), escalate to GRTresna only if needed.

---

## 5. Numerical / grid setup

- **Box:** L ≈ 256–512 M (paper: ~451 M), N_coarse = 128–160. Big enough for a
  clean wavezone.
- **Refinement:** max_level ≈ 8–9, chi/puncture tagging, regridding on (unlike
  the single-BH run which uses fixed grids). Finest dx ≈ M/64–M/128 to resolve
  the horizons through merger.
- **Extraction:** Weyl4 on 2–3 spheres at r = 50, 80, 100 M; extrapolate to
  scri. dt_multiplier = 0.25.
- **Symmetry:** equal-mass non-spinning → can use z-reflection (lo_boundary z=2)
  to halve cost; the cloud monopole respects it.

---

## 6. Cost and Lawrencium resourcing

This is **far** heavier than the single-BH superradiance runs (L=128, 5 levels,
fixed grids, ~70 min on one 32-core node). A ~1400 M equal-mass merger with
8–9 AMR levels + a scalar field is a genuine production BBH run:

- **Rough estimate:** O(10⁴) core-hours (vacuum equal-mass BBH of this length is
  ~10⁴; the scalar field adds ~30–50% matter work).
- **Wall time:** infeasible on one node (~weeks). Needs **multi-node** (e.g.
  8–16 nodes → ~1–4 days) and a **production QOS**, not `lr_debug`.
- **Partitions available:** lr4, lr5, lr6, lr7 are all usable for this. Pick by
  cores/node and queue availability (checkpoint so the job can hop the wall-time
  limit and resume). Use a production QOS on whichever partition has capacity.
- **Action:** confirm the `pc_heptheory` allocation has the core-hours;
  checkpoint frequently (long job, will span several submissions).

---

## 7. Milestones (de-risking order)

1. **Build + smoke test** (cheap): new example compiles; short low-res vacuum BBH
   run reproduces `Examples/BinaryBH` Weyl4 (sanity that we wired ID/tracking/
   extraction correctly). ~1 node, minutes.
2. **Add cloud, check constraints:** same short run with the dilute cloud;
   confirm constraint norms stay controlled and the cloud relaxes (no blow-up).
3. **Short inspiral** (~2–3 orbits, moderate res): verify puncture tracking,
   waveform looks like a chirp, cloud produces a measurable dephasing vs a
   vacuum control run.
4. **Production run** (full 10 orbits, ~1350 M, target res): the Fig. 1 waveform. Run a
   **vacuum twin** (same setup, ρ=0) so we get the true cloud dephasing directly
   from NR — the honest version of the 0.40→0.27 s advance.
5. **Post-process:** Weyl4 → h → f(t); feed into the injection-recovery pipeline
   (inject the NR h, recover with vacuum vs `IMRPhenomXP_Scalar`, plot max-L
   f(t)) — closes the loop on the caveats.

---

## 8. Risks / open questions

- **Initial-data constraint violation** from the superposed cloud (mitigation:
  dilute MVP → GRTresna if needed). Biggest physics risk.
- **Cost/allocation** — needs a real production allocation; confirm before
  committing.
- **Cloud resolution vs box** — r_φ = 5.4 M must be resolved on a mid-level grid
  while the far wavezone stays cheap; tune the tagging.
- **Inspiral length** — RESOLVED: the paper runs the full 10 orbits from 26 Hz
  (~1350 M), so we match that; no hybridization needed. Fallback only if cost is
  prohibitive: start ~3–4 orbits out and hybridize, accepting reduced fidelity.
- **Matching the paper's exact quasi-circular params** (eccentricity removal) —
  use TwoPunctures + a PN momentum, accept small residual eccentricity for the
  MVP.
