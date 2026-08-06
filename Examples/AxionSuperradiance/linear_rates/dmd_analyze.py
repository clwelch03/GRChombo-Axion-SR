#!/usr/bin/env python
"""Exact DMD on the radial projection P(r_k, t_j) = C sum_n e^{-i w_n t} R_n(r).
Returns the discrete quasimodes (w_n, R_n) and selects the physical one to seed.

Selection: rank by mode SIGNIFICANCE |b_n|*||Phi_n|| (how much of the real data
mode n actually represents), NOT by |lambda_n|. Ranking by |lambda_n| picks the
"least-damped" mode, but on a finite box a spurious near-boundary/numerical mode
can have |lambda|>1 (slowly growing) while carrying almost none of the field --
so |lambda_n| ranking locks onto that spurion instead of the physical QBS. On the
transient-trimmed frozen alpha=0.50 ksdmd data the |lambda| pick was a growing
spurion (|lambda|>1, omega_R~0.58-0.65, significance ~30x below the physical mode);
the significance pick is the physical bound state at omega_R~0.480. We deliberately
do NOT weight significance by a time-integrated |lambda_n|^j power, because that
re-privileges the growing spurion -- initial-amplitude significance is the robust,
growth-agnostic discriminator.

TRIM THE TRANSIENT. Significance is measured on the first retained snapshot, so if
the initial excitation transient is still present it will out-weigh the long-lived
QBS (on ksdmd the untrimmed pick was the decaying transient at omega_R=0.506, not
the bound state at 0.480). Pass tmin (or trim upstream in frozen_dmd) to drop it;
tmin ~ 150 M was enough here.

Usage: dmd_analyze.py PROJ.npz [rank] OUT.npz [tmin] [anchor_omega_R]
  tmin (optional): drop snapshots with t < tmin before the fit (transient removal).
  anchor_omega_R (optional): if given, select the mode nearest this frequency
  instead of the most-significant one -- use when you already know the physical
  omega_R (e.g. from Leaver) and want to track exactly that branch."""
import sys, numpy as np
d = np.load(sys.argv[1]); t, P, rc = d["t"], d["P"], d["rc"]
# drop the initial transient so significance reflects the settled state
tmin = float(sys.argv[4]) if len(sys.argv) > 4 and sys.argv[4] != "-" else None
if tmin is not None:
    keep = t >= tmin; t, P = t[keep], P[keep]
# drop radial bins with any nan (near-horizon empties), keep a clean matrix
good = np.all(np.isfinite(P), axis=0); P = P[:, good]; rc = rc[good]
dt = np.median(np.diff(t))
X, Xp = P[:-1].T, P[1:].T                       # (Nr, Nt-1)
U, S, Vh = np.linalg.svd(X, full_matrices=False)
rank = int(sys.argv[2]) if len(sys.argv) > 2 else min(8, len(S))
U, S, V = U[:, :rank], S[:rank], Vh.conj().T[:, :rank]
Atil = U.conj().T @ Xp @ V @ np.diag(1/S)
lam, W = np.linalg.eig(Atil)
Phi = Xp @ V @ np.diag(1/S) @ W                  # DMD spatial modes (Nr, rank)
omega = 1j*np.log(lam)/dt                         # lam = e^{-i w dt}
Gamma = np.log(np.abs(lam))/dt                    # growth(+)/decay(-) rate
# amplitude of each mode = projection of first snapshot onto the modes
b = np.linalg.lstsq(Phi, P[0], rcond=None)[0]
# significance = L2 norm of mode n's contribution to the real data, |b_n|*||Phi_n||.
# (Phi columns are NOT unit-normalized, so |b_n| alone is not comparable across modes.)
sig = np.abs(b) * np.linalg.norm(Phi, axis=0)
order = np.argsort(-sig)                           # most-significant first
# optional frequency anchor: track a known physical omega_R instead of top-significance
anchor = float(sys.argv[5]) if len(sys.argv) > 5 else None
top = int(np.argmin(np.abs(omega.real - anchor))) if anchor is not None else int(order[0])
print(f"# dt={dt:.2f} M, rank={rank}, Nr={P.shape[1]}, Nt={len(t)}"
      + (f", tmin={tmin:.0f}" if tmin is not None else "")
      + (f", anchor omega_R={anchor}" if anchor is not None else ""))
print(f"# {'|lam|':>8} {'Gamma':>12} {'omega_R(alias)':>14} {'signif':>10} {'sel':>4}")
for i in order[:rank]:
    print(f"  {abs(lam[i]):8.5f} {Gamma[i]:+12.3e} {omega[i].real:14.4f} {sig[i]:10.3e}"
          f" {'<--' if i == top else '':>4}")
# save the selected spatial mode as R_disc(r)
Rd = Phi[:, top]*b[top]
# fix an overall phase so R_disc is ~real-positive at its peak (seed convention)
kpk = np.argmax(np.abs(Rd)); Rd = Rd*np.exp(-1j*np.angle(Rd[kpk]))
np.savez(sys.argv[3], rc=rc, R=Rd, Gamma=Gamma[top], omega_R=omega[top].real, lam=lam[top])
sel = f"anchored omega_R={anchor}" if anchor is not None else "most-significant"
print(f"# selected mode ({sel}): Gamma={Gamma[top]:+.3e}, omega_R={omega[top].real:.4f}, "
      f"|lam|={abs(lam[top]):.5f}, peak at r={rc[kpk]:.1f}; saved R_disc to {sys.argv[3]}")
# a growing selected mode on a frozen (stable) background is a red flag: usually an
# untrimmed transient or a near-boundary spurion sneaking to the top of the ranking.
if abs(lam[top]) > 1.0:
    print(f"# WARNING: selected mode is GROWING (|lam|={abs(lam[top]):.5f}>1). On a frozen "
          f"stable background this is unphysical -- check the transient is trimmed (tmin) "
          f"and that this is not a boundary spurion.")
