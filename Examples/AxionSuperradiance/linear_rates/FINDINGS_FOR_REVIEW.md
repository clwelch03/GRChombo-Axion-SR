# Axion superradiance in GRChombo — findings for independent review

**Written 2026-07-30; addendum same day (marked "[UPDATE]").** For a reviewer
who has not seen the working session. Everything here is from one day's analysis
of existing + new runs. I have withdrawn a running list of claims during that day
(§5), so treat §3 as load-bearing, §4 as speculation, and §5 as a list of traps
not to fall back into.

**Headline of the addendum:** the three "in flight" tests all landed, and a new
one (§3.11) reframes Problem B. In short — Problem B (the inner-flux / `Gamma`
systematic) is **not** the seed, **not** the stencil, and **not** removable by
any finite initial condition, because the Kerr slice this code uses is
*horizon-avoiding* and the exact quasi-bound `Pi` **diverges on a sphere inside
the grid**. See §3.11. The in-flight KO (§3.10) and resolution (§4-H2) tests
both resolved consistently with this.

**Physical setup throughout:** scalar cloud in the |2,1,1> quasi-bound state on
Kerr, `a = 0.9`, `M = 1`, test-field amplitude `A = 1e-4` unless stated.
Notation `omega_nlm = E_nlm + i*Gamma_nlm`. Reference values come from a Leaver
continued-fraction solver (`leaver.py`, Dolan 2007) validated separately.
The superradiant band edge at `a=0.9` is `alpha ~ 0.30`; `alpha >= 0.35` are
**damped** modes, used as validation targets because `|Gamma|` is 2–5 orders
larger there and therefore actually measurable.

---

## 1. What the runs are

All runs: `L_full=128` (box half-width 64), `N_full=64` (coarse `dx=2`),
`max_level=5`, static grids (`regrid_interval=0`), BSSN + moving-puncture gauge,
RK4, `dt_multiplier=0.25`, extrapolating BC (`extrapolation_order=0`) on
`phi`,`Pi`. `FixedGridsTaggingCriterion` tags `|x| < L*2^-(level+2)`, so the
refinement boxes are `|x| <` 32, 16, 8, 4, 2. Metric is in **semi-isotropic**
coordinates, `r_BL = r_code (1 + r_+/4 r_code)^2`, so the horizon sits at
`r_code = r_+/4 = 0.359`.

Flux spheres at `r_code =` 2.0, 2.5, 3.5, 5.0, 60.0 on levels 4,4,4,3,0.
`E_cloud` is the shell integral over `[2, 60]`, so `dE/dt = F(2) - F(60)` exactly.

| dir | alpha | notes |
|---|---|---|
| `data_wI040/045/050` | 0.40/0.45/0.50 | 4th order, sigma=0.5, evolving metric |
| `data_wReiglong` | 0.30 | A=1e-3, 2000 M, only 2 flux radii (2.5, 60) |
| `data_disp_o4` | 0.50 | as wI050 but `num_ghosts=4`, plots every 25 M |
| `data_disp_o6` | 0.50 | **identical to disp_o4 except 6th-order stencils** |
| `data_hires_ml6` | 0.50 | identical to disp_o6 except `max_level=6` (done; §4-H2) |
| `data_sig010/000` | 0.50 | identical to disp_o4 except `sigma=0.1 / 0.0` (done; §3.10) |
| `data_wIfix025` | 0.25 | frozen bg (`evolve_metric=0`), original seed, 250 M |
| `data_pifix025` | 0.25 | as wIfix025, mid-zone-corrected seed `Pi` (§3.11d) |
| `data_pifix050` | 0.50 | as disp_o4, corrected seed `Pi`, evolving, 800 M (RUNNING) |

---

## 2. The two problems, which are separate

There are **two distinct numerical problems**, and conflating them caused most
of the confusion. The evidence that they are separate is §3.5.

- **Problem A — the clean window ends.** The cloud decoheres and unbinds at a
  fixed wall-clock time (~430–700 M), independent of alpha. Everything after
  that is garbage.
- **Problem B — Gamma is biased high** by ~40% even *inside* the clean window,
  and the bias grows with time so there is no converged value.

---

## 3. Established findings

Ordered by how confident I am. Each states what would falsify it.

### 3.1 Cloud truncation by the box (independent of A and B)

Fraction of |211> energy outside the domain, integrated from the Leaver radial
eigenfunctions (`rho ~ r^2 |R|^2`, tables run to r=140):

| alpha | a0 = 1/(M alpha^2) | outside r=64 (L=128) | outside r=128 (L=256) |
|---|---|---|---|
| 0.15 | 44.4 | **97.2%** | **72.3%** |
| 0.25 | 16.0 | **54.6%** | 2.9% |
| 0.30 | 11.1 | 23.5% | 0.3% |
| 0.35 | 8.2 | 5.7% | 0.0% |
| 0.40 | 6.2 | 0.7% | 0.0% |
| 0.45–0.50 | 4.9–4.0 | 0.0% | 0.0% |

**Consequence:** a planned `alpha=0.15` point "needs L=256" — it does not;
at L=256 it still has 72% outside. It needs `L ~ 1000`. `alpha=0.20` needs
`L ~ 512`.

**Possible relevance to an existing result:** a published-in-notes `E_nlm(alpha)`
table has a flat `+0.2%` NR-minus-Leaver residual, largest (`+0.32%`) at
alpha=0.25 where truncation is worst and smallest (`+0.19%`) at alpha=0.35–0.40.
Suggestive but **not established** — the residual is flat across the middle of
the table where truncation varies a lot. A single alpha=0.25 rerun at L=256
would test it.

*Falsified by:* an L=256 alpha=0.25 run whose E_nlm residual is still +0.32%.

### 3.2 Problem A is real, and is not the cloud's tail hitting the boundary

Near-zone `|F(r_in)|` falls ~3 orders of magnitude at t ~ 650 M in **every**
L=128 run: alpha = 0.30, 0.40, 0.45, 0.50. Four different physical timescales
(`Gamma` e-folds spanning 1.1e5 M down to 9.6e2 M), one common wall-clock time.

Direct confirmation from plot files (`wI040`, shell-RMS of `phi` on a level-1
covering grid over the whole box):

| t | r=2–4 | 6–9 | 13–18 | 24–31 | 48–58 | E(r<25)/E_tot |
|---|---|---|---|---|---|---|
| 0 | 3.07e-4 | **3.85e-4** | 3.14e-4 | 1.65e-4 | 2.86e-5 | 0.738 |
| 250 | 3.11e-4 | **3.89e-4** | 3.16e-4 | 1.64e-4 | 2.85e-5 | 0.742 |
| 500 | 3.00e-4 | **3.71e-4** | 3.04e-4 | 1.64e-4 | 2.86e-5 | 0.729 |
| 750 | 7.99e-5 | 1.11e-4 | 1.62e-4 | **1.72e-4** | 4.38e-5 | 0.442 |

Stable to three significant figures for 500 M; then the inner region drains ~4x,
the peak migrates from r~7 to r~20–30, outer shells grow, and total shell energy
falls only 19%. **The energy moves outward inside the box** — it is not absorbed
and not radiated. The mode unbinds rather than decaying.

**Not the bound tail hitting r=64:** alpha=0.50 has **0.0%** of its
eigenfunction outside r=64 (§3.1) and collapses at the same time as alpha=0.30
which has 23.5% outside.

*Falsified by:* a run at fixed alpha and grid where the onset moves by changing
only the domain size.

### 3.3 Problem A responds to the spatial finite-difference stencil order

`disp_o4` vs `disp_o6`, identical in every parameter except
`max_spatial_derivative_order` (both carry `num_ghosts=4`):

- `|F(r_in)|` first falls below half its plateau at **t = 429 M** (4th order)
  and **t = 676 M** (6th) — a 1.6x delay.
- Control: `disp_o4` reproduces the older `wI050` to 3 digits (windowed F_rms
  3.19e-7 vs 3.19e-7 at t=0–100; 8.35e-8 vs 8.50e-8 at 400–500).

**What the switch changes** (verified by reading the source, not the docs):
`MatterCCZ4RHS::compute` builds `d1`, `d2` and `advec` from the templated
`m_deriv` and passes all three to `add_matter_rhs`. So it changes the first-,
second-derivative and advection stencils for **every evolved variable — both the
BSSN metric/gauge sector and the scalar field**.

**What it does NOT change:**
- **KO dissipation.** Both `FourthOrderDerivatives` and `SixthOrderDerivatives`
  use the *identical* active 7-point stencil, weights (1,-6,15,-20,15,-6,1)/64.
  The 8th-order block in `SixthOrderDerivatives.hpp` is **commented out**
  (see §5.4 — I got this wrong once).
- Chombo `FineInterp` prolongation / coarse-fine ghost interpolation.
- RK4 time integration (`dt_multiplier` identical), boundary conditions.

**So "Problem A is truncation-limited" means specifically: the spatial FD
truncation error in the RHS of the coupled BSSN+scalar system.** Centered
stencils, so the leading error is *dispersive* (k-dependent phase-speed error),
not dissipative.

**NOT resolved: which sector.** The switch moved metric and matter stencils
together. AMR coarse-fine interpolation error is entirely untested (held fixed).

### 3.4 The disturbance enters from large r; no refinement-boundary signature

Shell-RMS `|phi|` relative to its t=250 value, `disp_o4`:

| t | 2–3 | 6–8 | 14–16 | 28–32 | 32–38 | 45–52 | 52–60 |
|---|---|---|---|---|---|---|---|
| 300 | 0.944 | 0.943 | 0.946 | 0.991 | 1.009 | **0.812** | **0.859** |
| 375 | 0.890 | 0.889 | 0.881 | 0.884 | 0.901 | **0.697** | **0.670** |
| 425 | 0.736 | 0.842 | 0.843 | 0.864 | 0.908 | 0.804 | 0.739 |
| 475 | **0.613** | 0.750 | 0.805 | 0.835 | 0.882 | 0.910 | 0.817 |

Outer shells (45–60) are disturbed first — 0.81 by t=300 while everything inside
is at 0.94 — and the inner region goes last. Inward propagation speed
`v ~ 0.45`. **No localized feature at the refinement boundaries** (r = 32, 16,
8, 4, 2); the interior decays uniformly.

### 3.5 Problem B is a *different* error from Problem A

Measured on the **same** window [0, 400] M at alpha=0.50:

| stencil | Gamma_NR / Gamma_Leaver |
|---|---|
| 4th order | 1.42 +- 0.16 |
| 6th order | 1.46 +- 0.19 |

Identical within errors, while the same change moved Problem A's onset by 1.6x.
The shed transient is identical too: cumulative energy through r=60 agrees to
1–2%, and the two shell-energy histories agree to 1.65% over the whole window.

**[UPDATE]** §3.11 now explains *why* Problem B is stencil-independent: it is a
property of the continuum slice (a divergent exact `Pi` at `Delta=0`), not of the
discretisation. The seed-independence is confirmed directly by the `pifix025`
null (§3.11d).

### 3.6 Two independent estimators of Gamma agree

On [0, 400] at alpha=0.50:

- **horizon flux** `Gamma = <F(r_in)> / 2<E>`: **1.46 +- 0.19**
- **spatial mode projection** `d ln|c|/dt`, where
  `c(t) = int phi Psi* dV / int |Psi|^2 dV` against the Leaver eigenfunction:
  **1.47**

Different machinery — one a surface flux at r=2, one a volume integral against
the eigenfunction. **This validates the flux diagnostic**
(`CloudEnergyDiagnostics.hpp` / `FluxExtraction.hpp`) and places the bias in the
simulation rather than in the extraction.

*Caveat a reviewer should weigh:* they are independent **diagnostics** applied
to the **same simulation data**. They cannot detect an error common to the
underlying evolution.

### 3.7 There is no converged Gamma at any window

Local `d ln|c|/dt` from mode projection, 150 M sliding window, alpha=0.50:

| window centre | 150 | 250 | 350 | 450 | 550 | 600 |
|---|---|---|---|---|---|---|
| Gamma_loc/Gamma_Leaver | 1.26 | 1.44 | 1.93 | 2.36 | 2.63 | 3.83 |

Monotonic, no plateau. So every window-averaged number above is an average of a
rising curve. Extrapolating to t=0 is **not defensible**: linear gives 0.43x,
quadratic 1.63x.

The most honest single statement: **the earliest measurement after the startup
transient (t~150 M) gives 1.26x Leaver, and the excess accumulates from there.**

### 3.8 Errors are strongly autocorrelated; naive error bars are 3–4x too small

Per-period means of `F(r_in)` have lag-1 autocorrelation ~0.9. Sokal-windowed
integrated autocorrelation times and effective sample counts in the clean window:

| alpha | tau_int | N_eff (of ~70–85 periods) | sem understated by |
|---|---|---|---|
| 0.40 | 62 M | 8.8 | 2.8x |
| 0.45 | 75 M | 7.3 | 3.2x |
| 0.50 | 120 M | 4.5 | 4.3x |

Damped-branch results with honest errors (from `wI0XX`, [0,550] windows):

| alpha | Gamma_NR/Gamma_Leaver |
|---|---|
| 0.40 | 1.75 +- 0.58 |
| 0.45 | 1.28 +- 0.40 |
| 0.50 | 1.11 +- 0.36 |

All consistent with Leaver; none better than ~20%.

### 3.9 Two alternative Gamma methods are quantitatively blocked

**Energy/amplitude growth.** At alpha=0.30 in the clean window the signal is
`2*Gamma*T = 1.6e-5` while `E_cloud` scatters by `4.5e-2` of E0 after fitting
out the `2*omega_R` oscillation. Fitted Gamma = `+6.2e-5 +- 4.3e-6` vs Leaver
`+1.48e-8`: **~2000x short**. At alpha=0.25 on a frozen background, ~12000x.
Note the obstruction is *not* the e-fold count (a quantity measurable to 1e-8
would make 8e-6 of an e-fold a 1000-sigma detection) — it is that the shell is
drained by the shed transient.

**Frequency-domain band-pass (the Dolan 2013 method).** Splitting between |211>
and the first radial overtone |311> sets a minimum run length `T >> 4*pi/delta`:

| alpha | 4*pi/delta needed | our clean window |
|---|---|---|
| 0.25 | 10809 M | 676 M |
| 0.30 | 6062 M | 676 M |
| 0.40 | 2341 M | 676 M |
| 0.50 | 1032 M | 676 M |

Confirmed empirically: at T=676 M the splitting is **1.3 FFT resolution bins**
and both modes land in the same bin, so the band-pass cannot separate them.

### 3.10 Kreiss–Oliger dissipation is NOT the cause of Problem A

The 7-point KO stencil acting on `exp(ikx)` gives damping rate
`lambda(k) = sigma * sin^6(k*dx/2) / dx`. On the coarse level (dx=2,
sigma=0.5), evaluated at the field's Compton wavelength `2*pi/mu`:

| alpha | pts per Compton wavelength | tau_KO | observed onset |
|---|---|---|---|
| 0.25 | 12.57 | 17443 M | — |
| 0.30 | 10.47 | 6005 M | ~650 M |
| 0.40 | 7.85 | 1147 M | ~700 M |
| 0.45 | 6.98 | 591 M | ~700 M |
| 0.50 | 6.28 | 329 M | 429 M |

`tau_KO` spans **18x** across alpha while the onset is **flat** at 430–700 M.
At alpha=0.30 KO predicts 6005 M against an observed ~650 M — 9x too early.
**KO is excluded as the primary driver**; it happens to coincide at alpha=0.50.

*Practical consequence:* GRChombo's persistent stderr warning
(`oscillations of scalar field do not appear to be resolved on coarsest level`)
is real but **benign at alpha <= 0.30**, where the coarse level carries 10–13
points per Compton wavelength. **Do not spend ~13x compute on N=128 to fix it.**

*Direct test in flight:* `sig010`/`sig000` (sigma = 0.1, 0.0 at fixed 4th
order). **Prediction on record: the onset should barely move.** If it moves a
lot, this finding is wrong.

*Caveat:* `tau_KO` is computed for an oscillatory mode at the Compton
wavelength. The bound state's radial profile is a smooth `exp(-kappa r)`
(kappa=0.146 at alpha=0.50, scale 6.8 M — comparably under-resolved), for which
the `sin^6` formula does not literally apply. Order-of-magnitude only; the
18x-vs-flat argument does not depend on the prefactor.

**[UPDATE] Prediction confirmed.** `sig000`/`sig010` finished. Onset of Problem A
(first sustained drop of `|F(r=2)|` below half plateau) vs KO strength:

| run | sigma | onset |
|---|---|---|
| disp_o4 | 0.5 | ~398 M |
| sig010 | 0.1 | ~348 M |
| sig000 | 0.0 | ~322 M |

Turning KO **fully off** moves the onset by ~20%, not the 18x `tau_KO` demands —
and in the *wrong* direction (less dissipation -> slightly earlier collapse, i.e.
KO mildly *stabilizes*). §3.10 stands, now with the direct sweep behind it.

### 3.11 [UPDATE] The seed `Pi` is wrong, and no finite QBS seed exists on this slice

This is the addendum's main result. It is established (analytic + code + a null
experiment), and it reframes Problem B (§3.5–§3.7).

**(a) Convention.** `ScalarField.impl.hpp:112` evolves
`d_t phi = lapse*Pi + beta^i d_i phi`, so `Pi = (d_t phi - beta^i d_i phi)/lapse`.
(Verified by reading the advection stencil sign, not the docstring.) Both seeds
seed `Pi = d_t phi` — ignoring the lapse and the shift. `KerrBH.impl.hpp` lays a
*precollapsed* lapse `sqrt(chi)` (not 1) and the analytic azimuthal Kerr shift
`beta^phi = -2 M a r_BL / AA` (not 0). For an `m=1` state the shift correction is
exactly the superradiance factor: `(d_t - beta^phi d_phi)psi = (omega + beta^phi)
S -> (omega - m Omega_H) S` at the horizon.

**(b) The lapse is the ANALYTIC one, not `c_lapse`.** `Pi` is the slice-normal
derivative `n^mu d_mu phi`, and `n = (1/alpha_K)(d_t - beta)` is fixed by the
*geometry*, not the gauge. The right divisor is `alpha_K = sqrt(Delta Sigma/AA)`,
which `KerrBH.impl.hpp:168` computes as `kerr_lapse` and then **discards**
(the precollapsed `sqrt(chi)` is stored instead). Seeded/true `Pi`, equatorial,
alpha=0.50:

| r_code | 0.36 | 0.5 | 1.0 | 2.0 | 10 |
|---|---|---|---|---|---|
| `alpha_K` | 0.0008 | 0.094 | 0.322 | 0.572 | 0.902 |
| seed / true | 0.002 | 0.25 | 0.53 | 0.67 | 0.91 |

**(c) The obstruction.** `alpha_K -> 0` on the sphere `r_code = r_+/4 = 0.359`
(where `Delta = 0`). This slice is **Boyer–Lindquist-type and horizon-avoiding**,
despite the "Kerr-Schild" label in the KerrBH comment. The QBS numerator
`(omega - m Omega_H) S` is finite and nonzero there. Finite over zero: **the
exact `Pi` diverges on a sphere sitting inside the computational domain.** There
is no finite, correct QBS initial condition on this slice; both seeds are ~500x
too small at `r_code = 0.36` and no reweighting fixes that.

**(d) A null experiment that turns the obstruction into a positive statement.**
`data_pifix025` reran `data_wIfix025` (alpha=0.25, `evolve_metric=0`, frozen
background) with the seed `Pi` changed by ~25% in the mid-zone (partial fix, (b)).
The two runs differ 2x for `t < 2 M`, then **converge to identical behaviour** —
inner-flux means agree to 3–4 digits, RMS ratios 0.99–1.01 at every radius over
`[50, 176] M`. So **the near-horizon flux is not set by the initial data**; the
system forgets a 25% change in `Pi` within ~50 M and relaxes to the same state.
Problem B is therefore an *attractor* of the evolution/extraction on this slice —
which is exactly why it is stencil-independent (§3.5) and seed-independent.

*Falsified by:* repeating on a horizon-penetrating slice (true Kerr-Schild),
where `alpha` stays finite, a regular ingoing QBS seed exists, and — if this
diagnosis is right — the inner-flux systematic should collapse. **Not yet run.**
This is the single most decisive next experiment.

### 3.12 [ADDENDUM 2026-08-03] The frozen-slice tests landed — and they reframe Problem B twice

The §3.11 falsifier (horizon-penetrating slice) and the H1 long frozen run
(§4-H1) both ran. Two frozen α=0.50 runs, analyzed for the first time:
`data_frozenA050` (frozen, semi-isotropic/BL, 800 M) and `data_ks050` (frozen,
**ingoing Kerr-Schild**, ~400 M). Same corrected eigenmode seed, `A=1e-4`. The
α=0.50 horizon-flux `Γ_NR/Γ_Leaver = <F(2)>/2<E>` picture:

| run | background | slice | Γ_NR/Leaver (t∈[50,400]) |
|---|---|---|---|
| pifix050 / disp_o4 / wI050 | **evolving** | BL | **≈ 1.4** |
| frozenA050 | frozen | BL | **0.002** |
| ks050 | frozen | **Kerr-Schild** | **0.05 → 0.12, still rising** |

Analysis: `flux_analysis.py`, `frozen_flux_slice_comparison.png`.

**(a) The ~1.4× "Problem B" bias is EVOLVING-METRIC ONLY.** On a frozen
background — which *is* Leaver's setup (linear test field on stationary Kerr, ∂_t
exactly Killing) — the horizon flux collapses to 0.002–0.12× Leaver. It is **not
biased high.** So the number §3.5–§3.7 measured (1.42×, stencil-independent) is a
property of the *evolving* CCZ4 sector near the horizon (gauge/constraint
dynamics; not backreaction — `M_cloud/M ~ 2e-4` at `A=1e-4`), not of the slice or
the seed. Its nearness to Leaver is a coincidence, not a measurement. **This
partially supersedes the §3.11 framing**, which correctly predicted the BL frozen
flux would be *too small* (confirmed, 0.002×) but implicitly attributed the
evolving 1.4× to the same continuum obstruction — it does not survive freezing.

**(b) Kerr-Schild works, but only partway (§3.11 falsifier: partial).** BL frozen
F(2)/2E ≈ 0.002 — the field can't reach the horizon (r_code=0.359, deep inside
the r=2 sphere) and the seed there is ~500× too small (§3.11c). KS puts the
horizon at r_code ≈ 1.4–1.7, so r=2 is genuinely just outside it; the flux climbs
30–60× to 0.12× Leaver. The horizon-penetrating slice **does** improve the
near-horizon flux, as predicted — but it does **not** recover Leaver and it
**fails the stationarity test**: F(r) is neither time- nor radius-independent
(§0's decisive criterion), so the KS seed is *not* a discrete eigenmode either.

**(c) The real blocker, now cleanly localized: an OUTWARD relaxation flux, not a
horizon problem.** The continuum Leaver seed is not an eigenmode of the FD
operator, so it relaxes by *radiating outward*. On ks050 the shell energy crashes
`3.8e-4 → 1.0e-4` by t≈140 (loses 75%) and `F(r=60)` reaches **−23× Leaver**.
This outward flux at large r dominates the shell energy budget by 100–1000× and
buries the quiet horizon signal; `d ln E/dt` is therefore useless as a Γ estimate
(it tracks F_out, not F_in). **This resurrects the discrete-stationary-seed lever
that §4-H2 declared dead** — that verdict was about the evolving 1.4× (object (a),
a different thing). The frozen-KS data shows the dominant contaminant is exactly a
continuum-seed-vs-FD-eigenmode mismatch, which a discrete seed *would* remove.

**Next (in flight):** `params_ks050long.txt`, job 24530500 — frozen KS to
**1800 M**, checkpointed. THE test: does F(2)/2E plateau once the outward
transient (peaks t≈150) decays, and where? At t=300 it is still climbing through
0.12×. *Falsified by:* a plateau well below Leaver (→ the FD-eigenmode mismatch is
irreducible on this grid and the discrete-seed lever is mandatory) or a runaway
(→ the KS frozen slice is not stationary for the discrete field).

### 3.13 [ADDENDUM 2026-08-05] DMD spectrum extraction, and a selection bug that misselected the mode in 3 of 5 runs

**Method.** `frozen_dmd.py` projects `phi` onto the `m=1` harmonic in radial shells
(`g = phi*(x-iy)/r`, summed per shell) to get a complex radial profile `P(r_k,t_j)`.
Stacking these snapshots, `dmd_analyze.py` runs a reduced (exact) DMD:
`P(r,t) = sum_n C_n e^{-i w_n t} R_n(r)`, so each DMD eigenvalue `lam_n = e^{-i w_n dt}`
gives a mode frequency `w_n` and rate `Gamma_n = ln|lam_n|/dt`, and each DMD mode
gives its radial eigenfunction `R_n(r)`. This is a **third, independent** `E_nlm`/`Gamma`
estimator, orthogonal to the flux (§3.6) and mode-projection methods.

**The bug (fixed 2026-08-05).** The old selection took the "dominant" mode as
`argmax|lam_n|` (least-damped). On a finite box a spurious near-boundary/numerical
mode can have `|lam|>1` (slowly growing) while carrying almost none of the field, so
`|lam|`-ranking locks onto that spurion. Fixed to rank by **significance**
`|b_n|*||Phi_n||` (how much of the real data mode n represents); the growing spurions
have ~30x smaller significance and are robustly rejected. **Companion requirement:
trim the initial transient** (`tmin`), else the loud decaying transient out-weighs the
long-lived QBS.

**Cross-run audit** (old `argmax|lam|` vs new significance, same trimmed data, vs
Leaver E_nlm; a=0.9, A=1e-4, the `sweep0XX` evolving-metric test-field runs at 5 M
cadence):

| run | alpha | OLD w_R (|lam|) | NEW w_R (signif) | Leaver E | verdict |
|---|---|---|---|---|---|
| sweep025 | 0.25 | 0.463 (|lam|=1.25, growing) | **0.249** (|lam|=0.99) | 0.2479 | OLD misselects spurion |
| sweep035 | 0.35 | 0.596 (|lam|=1.18, growing) | **0.344** (|lam|=1.00) | 0.3439 | OLD misselects spurion |
| sweep040 | 0.40 | 0.391 | 0.391 | 0.3904 | agree (physical was least-damped) |
| sweep045 | 0.45 | 0.435 | 0.435 | 0.4355 | agree |
| sweep050 | 0.50 | **−0.595** (|lam|=1.03, growing) | **0.480** (|lam|=1.00) | 0.4782 | OLD misselects spurion |

The new selection recovers the physical mode matching **Leaver E_nlm to 0.1–0.4% in
every DMD-suitable run**; the old selection grabbed a growing spurion (wrong by ~2x,
or even negative frequency) in 3 of 5. The two `agree` rows show the bug was
data-dependent, not universal — where the physical mode happened to be least-damped,
the old tool was fine. On sweep050 the new-selection rate `Gamma=-5.2e-4` also lands
on Leaver `-5.21e-4`, though at ~9 periods of trimmed data the Γ resolution is coarse.

**Caveat — frozenA050 is aliased for DMD.** Its 12 M plot cadence gives Nyquist
`w=pi/12=0.262 < 0.478`, so the physical mode folds to `w~-0.046`; neither selection
recovers it. The 12 M cadence was chosen for the |amplitude| envelope (mode_project),
**not** for DMD frequency ID, which needs `dt < T/2 ~ 6.5 M`. Use the 4–5 M cadence
runs (ksdmd, sweeps) for DMD.

**Windowing-noise floor** (for future time-resolved `Gamma(t)` in the nonlinear
regime), measured on frozen ksdmd with `dmd_window_scan.py`: blind least-damped
selection on short windows is catastrophic (36 M windows → 7x scatter, +1250% bias),
but that is a *mode-selection* artifact; anchoring to a tracked frequency drops the
scatter 1–2 orders of magnitude to ~1e-3 (code units), roughly flat down to ~80–120 M
windows. See `dmd_window_noise.png`.

---

## 4. Open — current leading hypotheses, NOT established

**H1 (Problem A): the metric/gauge sector.** Wanted: something alpha-independent
that responds to stencil order and originates at large r. The scalar sector
carries alpha everywhere; the **metric sector does not** — it is Kerr, a=0.9,
M=1, identical in every run. The moving-puncture gauge settles over ~100 M and
radiates outward at ~c; box round trip is 128 M, and 429 M is ~3.3 round trips.
Fits §3.2 (alpha-independent), §3.3 (responds to stencil order — the metric RHS
uses the same `d1`/`d2`), and §3.4 (enters from large r).

*Test:* `evolve_metric = 0` zeroes the CCZ4 RHS entirely. If the onset
disappears, it is the gauge sector. Bonus: on a frozen background `d/dt` is
exactly Killing so the energy balance `dE/dt = F_in - F_out` is exact. The
alpha=0.50 evolving-metric rerun (`pifix050`) is running to 800 M; the frozen
alpha=0.25 run only went to 250 M, short of Problem A's onset, so H1's decisive
long frozen run is **still not done.**

*Aside, tested and falsified:* the params files run three **frozen (STATIC) low
faces** against three outgoing high faces (`lo_boundary = 0 0 0` vs
`hi_boundary = 4 4 4`) on a centred BH — three perfectly reflecting walls. A
per-face `|phi|` RMS test (not the angle-averaged shells of §3.4, which cannot
see it) shows the six faces track to within scatter until t~575 M, then the
lo/hi ratio drops to ~0.5. So the frozen walls are a real defect but a
*consequence* of unbinding, not the driver of Problem A. Worth fixing regardless.

**H2 (Problem B): near-horizon resolution — RESOLVED as "resolution, on a
horizon-avoiding slice."** [UPDATE] Both discriminators fired the same way:

- `hires_ml6` (`max_level` 5->6, one extra level over the horizon; both 6th
  order, single variable) **moved** the flux-based inner rate on `[0,400]` by
  ~28% (`<F(2)>/2<E>` from `-7.34e-4` to `-5.29e-4` vs `disp_o6`). Per this
  section's own logic, `Gamma` moving means **resolution**, not the seed.
- The `pifix025` null (§3.11d) independently kills "the seed" — a 25% change in
  the initial `Pi` leaves the attractor untouched.

The "solve for the finite-difference eigenmode" idea is therefore **dead**: it is
not a discrete-operator mismatch (that would be stencil-dependent; §3.5 shows it
is not) and not any initial condition (§3.11d). What resolution is fighting is
the near-singular continuum `Pi` at `Delta=0` (§3.11c) — refining the ~10-cell
region around `r_code=0.359` helps but converges slowly, as a 1/`alpha_K`
singularity on the grid should. The clean fix is not more levels but a
horizon-penetrating slice (§3.11 falsifier).

---

## 5. Claims made and WITHDRAWN today (do not re-derive these)

**5.1 "The residual flux is a fixed additive floor `F_spur ~ 1.5e-8`, flat in
alpha."** Built from residuals -1.0e-8 / -1.9e-8 / -2.0e-8 at alpha=0.40/0.45/
0.50 while the signal spanned 14x. **Wrong:** once autocorrelation (§3.8) is
accounted for, those are 1.3 / 0.7 / 0.3 sigma — all consistent with zero. The
"constancy" was three drifting numbers landing near each other.

**5.2 "Only resolution can help; raising the seed amplitude cannot."** Followed
from 5.1 (both signal and F_spur quadratic in the field). Dead with it.

**5.3 "The outer boundary corrupts the cloud."** Excluded by §3.2 — alpha=0.50
has no tail out there and collapses on schedule. *Partially resurrected* by §3.4
(the disturbance does come from large r) but **not** via the bound tail.

**5.4 "The disp_o4/o6 comparison is confounded by different KO stencils."**
**Wrong** — I read a commented-out block in `SixthOrderDerivatives.hpp`. The
active stencils are identical. §3.3 stands.

**5.5 "KO on the coarse grid explains the decoherence."** Excluded by §3.10
(18x variation in tau_KO vs flat onset). Proposed and withdrawn within one hour.

**5.6 "Amplitude growth is unavailable by ~5 orders of magnitude (e-folds)."**
Right conclusion, wrong reason — see §3.9.

**5.8 [UPDATE] "Fixing `Pi` just means dividing by the stored lapse `c_lapse`."**
The convention `Pi = (d_t phi - beta^i d_i phi)/lapse` is right (§3.11a), but
`c_lapse` is the *precollapsed gauge* lapse, not the geometric `alpha_K` that
defines the slice normal (§3.11b). Dividing by `c_lapse` corrects the mid-zone
(r=2: 0.67 -> 0.85 of true) but is still wrong, and the code edit shipped to
`EigenmodeAxionData.hpp`/`InitialAxionData.hpp` uses `c_lapse` — **it is a
partial correction, not a fix, and it tested null (§3.11d).** The deeper point is
that no finite seed is correct on this slice at all, so "get the seed right" was
the wrong frame; see §3.11c.

**5.7 (from a previous session, superseded today)** *"The horizon-flux method
has a systematic floor at ~1e-7 that longer runs can never average away;
reaching 10% would need ~6e6 M."* That was measured on `data_wReiglong` over
windows extending to 2000 M — i.e. mostly on a cloud already destroyed by
Problem A. The number should be discarded.

---

## 6. What I would most like checked

0. **§3.11 (highest priority)** — the claim that the exact QBS `Pi` diverges on
   the `Delta=0` sphere because the slice is horizon-avoiding. Check that
   `alpha_K = sqrt(Delta Sigma/AA)` really is what divides `(d_t - beta) phi`
   (i.e. that `Pi` is the unit-normal derivative, not the `d_t` derivative), and
   that `KerrBH.impl.hpp` really stores `sqrt(chi)` while discarding `kerr_lapse`.
   If this holds, the whole Problem-B program should redirect to a
   horizon-penetrating slice. This is new and load-bearing.
1. **§3.10** — the `lambda = sigma sin^6(k dx/2)/dx` derivation from the
   (1,-6,15,-20,15,-6,1)/64 stencil, and whether the alpha-independence argument
   is sound. (The `sig000/sig010` sweep has since confirmed the prediction.)
2. **§3.3** — whether the o4/o6 pair really is single-variable. I got the KO
   part wrong once (§5.4); please re-read `FourthOrderDerivatives.hpp` and
   `SixthOrderDerivatives.hpp` independently. **[UPDATE] Re-verified: the active
   dissipation stencils are byte-identical `(1,-6,15,-20,15,-6,1)/64`; the
   8th-order block in the 6th-order header is inside a closed `/* */`. §3.3
   stands.**
3. **§3.8** — Sokal windowing on series of only ~70–85 points with tau_int up to
   18 periods. Is `N_eff = 4.5` even meaningful? Are the quoted error bars still
   optimistic?
4. **§3.6** — how much independence should be credited to two diagnostics on the
   same simulation data.
5. **§3.1** — extrapolating "alpha=0.15 needs L~1000" from tables that stop at
   r=140.
6. **§3.4** — is `v ~ 0.45` consistent with the group velocity of a massive
   scalar near threshold, and does that support or undercut H1 (gauge waves
   should travel at ~c, not 0.45)? **This looks like a genuine tension in H1 and
   I have not resolved it.**
7. **Anything in §2's two-problem split.** If A and B are actually one thing,
   most of the above reorganizes.

---

## 7. Reproducing

```bash
source .../GRChombo-Axion-SR/env/lawrencium.sh
P=.../envs/gwenv/bin/python      # numpy, scipy, mpmath (Leaver)
GRVIZ=.../envs/grviz/bin/python  # + yt

cd Examples/AxionSuperradiance/linear_rates
$P decay_rate.py ../data_wI040 ../data_wI045 ../data_wI050 \
     --alpha 0.40 0.45 0.50 --a 0.9 --tmax 550     # 3.8
$P box_contamination.py --out box_contamination.png # 3.1, 3.2
$P dispersion_test.py --out dispersion_test.png     # 3.3, 3.5
$GRVIZ ../viz/mode_project.py eigenmode_a050_a90.tab \
     "../hdf5_disp_o6/disp_o6p_*.3d.hdf5" --a 0.9 --level 1 --tmin 40  # 3.6, 3.7
```

**Gotcha:** `mode_project.py`'s *phase* channel is aliased at 25 M plot cadence
(the alpha=0.50 period is 13.1 M), so its `E_nlm` output is meaningless in these
runs (-95%). The `|c|` envelope is sampling-phase independent and is fine — that
is what §3.6/3.7 use. Any run wanting E_nlm needs `plot_interval <= 12`.
