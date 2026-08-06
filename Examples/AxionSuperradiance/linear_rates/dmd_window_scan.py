#!/usr/bin/env python
"""Windowing-noise floor for DMD Gamma, measured on a KNOWN-GOOD frozen-Kerr
linear run (evolve_metric=0, so d_t is exactly Killing and the true mode is a
single time-independent complex frequency).

Question this answers: if nonlinear/saturation work forces us to refit DMD over
short SLIDING windows instead of the whole run, how noisy does the Gamma estimate
get as the window shrinks? We can only find out against data whose answer we
already trust, so we sub-window this frozen run.

Method: reuse the exact reduced-DMD core of dmd_analyze.py. For each window
length W (in snapshots), slide a length-W window across the clean series in
unit-snapshot steps, run DMD on each placement, and record the dominant
(least-damped) mode's Gamma. The spread of Gamma across placements at fixed W
is the windowing noise; its mean vs the full-window value is the windowing bias.
"""
import sys, numpy as np

def dmd_modes(P, dt, rank):
    """Exact/reduced DMD on snapshot block P (Nt, Nr). Returns arrays
    (Gamma, omega_R, |lam|) for every mode -- identical algebra to dmd_analyze.py."""
    X, Xp = P[:-1].T, P[1:].T                       # (Nr, W-1)
    U, S, Vh = np.linalg.svd(X, full_matrices=False)
    r = min(rank, len(S), np.sum(S > S[0]*1e-12))   # never exceed numerical rank
    U, S, V = U[:, :r], S[:r], Vh.conj().T[:, :r]
    Atil = U.conj().T @ Xp @ V @ np.diag(1/S)
    lam, W_ = np.linalg.eig(Atil)
    Gamma = np.log(np.abs(lam))/dt
    omega = (1j*np.log(lam)/dt).real
    return Gamma, omega, np.abs(lam)

def dmd_core(P, dt, rank, w_ref=None):
    """Dominant-mode Gamma. If w_ref is given, select the mode whose omega_R is
    closest to w_ref (frequency-anchored tracking); else least-damped (|lam| max)."""
    Gamma, omega, alam = dmd_modes(P, dt, rank)
    if w_ref is None:
        top = np.argmax(alam)                       # least-damped
    else:
        top = np.argmin(np.abs(omega - w_ref))      # frequency-anchored
    return Gamma[top], omega[top], alam[top]

def main():
    d = np.load(sys.argv[1]); t, P = d["t"], d["P"]
    tmin = float(sys.argv[2]) if len(sys.argv) > 2 else 0.0
    rank = int(sys.argv[3]) if len(sys.argv) > 3 else 8
    outpng = sys.argv[4] if len(sys.argv) > 4 and sys.argv[4] != "-" else None
    # anchor frequency for the [B] tracked selection; default = full-window dominant
    w_anchor = float(sys.argv[5]) if len(sys.argv) > 5 else None

    # drop transient and any radial bin that is ever nan (near-horizon empties)
    keep = t >= tmin
    t, P = t[keep], P[keep]
    good = np.all(np.isfinite(P), axis=0); P = P[:, good]
    dt = float(np.median(np.diff(t)))
    Nt = len(t)
    print(f"# clean series: Nt={Nt}, t={t[0]:.0f}..{t[-1]:.0f} M, dt={dt:.1f} M, Nr={P.shape[1]}, rank<= {rank}")

    # full-window reference (the "best" estimate we trust)
    G_full, w_full, _ = dmd_core(P, dt, rank)
    w_track = w_anchor if w_anchor is not None else w_full
    print(f"# FULL-WINDOW (W={Nt}, span={ (Nt-1)*dt:.0f} M): Gamma={G_full:+.4e}, omega_R={w_full:.4f}")
    print(f"# two selections per window: [A]=least-damped (|lam| max), [B]=freq-anchored to omega_R={w_track:.4f}")
    print(f"# {'W':>4} {'span':>6} {'nwin':>5} | {'A:Gmean':>11} {'A:Gstd':>10} {'A:std/f':>8} {'A:bias/f':>9} | {'B:Gmean':>11} {'B:Gstd':>10} {'B:std/f':>8} {'B:bias/f':>9}")

    rows = []
    # window lengths from nearly-full down to the DMD minimum (need >= rank+1 for a
    # rank-r fit; go a bit above to stay conditioned)
    Wmax = Nt
    Ws = sorted(set(int(round(x)) for x in np.linspace(rank+2, Wmax, 18)))
    ref = abs(G_full) if G_full != 0 else 1.0
    for W in Ws:
        starts = range(0, Nt - W + 1)
        GA, GB = [], []
        for s in starts:
            try:
                gA, _, _ = dmd_core(P[s:s+W], dt, rank)              # least-damped
                gB, _, _ = dmd_core(P[s:s+W], dt, rank, w_ref=w_track) # freq-anchored
                if np.isfinite(gA): GA.append(gA)
                if np.isfinite(gB): GB.append(gB)
            except np.linalg.LinAlgError:
                pass
        if not GA:
            continue
        GA, GB = np.array(GA), np.array(GB)
        span = (W-1)*dt
        mA, sA = GA.mean(), GA.std()
        mB, sB = GB.mean(), GB.std()
        rows.append((W, span, len(GA), mA, sA, sA/ref, (mA-G_full)/ref,
                                        mB, sB, sB/ref, (mB-G_full)/ref))
        print(f"  {W:4d} {span:6.0f} {len(GA):5d} | {mA:+11.3e} {sA:10.2e} {sA/ref:8.2f} {(mA-G_full)/ref:+9.2f} | {mB:+11.3e} {sB:10.2e} {sB/ref:8.2f} {(mB-G_full)/ref:+9.2f}")

    if outpng and rows:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        R = np.array(rows)
        spans = R[:,1]
        mA, sA = R[:,3], R[:,4]      # least-damped
        mB, sB = R[:,7], R[:,8]      # freq-anchored
        fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
        ax[0].errorbar(spans, mA, yerr=sA, fmt='o-', ms=4, capsize=3, lw=1, label='least-damped')
        ax[0].errorbar(spans, mB, yerr=sB, fmt='s-', ms=4, capsize=3, lw=1, label='freq-anchored')
        ax[0].axhline(G_full, ls='--', c='k', lw=1, label=f'full-window {G_full:+.2e}')
        ax[0].set_xlabel('window span [M]'); ax[0].set_ylabel(r'$\Gamma$ (dominant mode)')
        ax[0].set_title('DMD $\\Gamma$ vs window length (frozen Kerr, known-good)')
        ax[0].legend(fontsize=8)
        ax[1].loglog(spans, sA, 'o-', ms=4, lw=1, label='std, least-damped')
        ax[1].loglog(spans, sB, 's-', ms=4, lw=1, label='std, freq-anchored')
        ax[1].loglog(spans, np.abs(mB - G_full), '^--', ms=4, lw=1, label='|bias|, freq-anchored')
        ax[1].set_xlabel('window span [M]'); ax[1].set_ylabel(r'$\Gamma$ error [code units]')
        ax[1].set_title('Windowing noise & bias floor'); ax[1].legend(fontsize=8)
        fig.tight_layout(); fig.savefig(outpng, dpi=130)
        print(f"# saved {outpng}")

if __name__ == "__main__":
    main()
