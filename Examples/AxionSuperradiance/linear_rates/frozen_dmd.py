#!/usr/bin/env python
"""Extract the discrete (finite-difference) quasimode of the frozen-background
scalar evolution from plot-file snapshots.

Method. For phi = Re[ e^{-i w t} R(r) (x+iy)/r ], projecting phi onto (x-iy)/r
over a radial shell gives  P(r,t) = C e^{-i w t} R(r)  (the counter-rotating
(x-iy)^2 piece integrates to zero). Stacking P(r_k, t_j) into a matrix and
running a matrix-pencil / DMD separates the discrete modes:
    P(r, t) = C sum_n e^{-i w_n t} R_n(r).
The least-damped mode (largest |lambda_n|, lambda_n = e^{-i w_n dt}) is the
fundamental discrete eigenmode R_disc(r) -- the pure seed we want.
"""
import sys, glob, numpy as np
import yt
yt.set_log_level(50)

def radial_projection(fn, center, r_edges):
    ds = yt.load(fn); ad = ds.all_data()
    x = np.array(ad["chombo","x"])-center[0]
    y = np.array(ad["chombo","y"])-center[1]
    z = np.array(ad["chombo","z"])-center[2]
    dx = np.array(ad["chombo","dx"]); dV = dx**3
    phi = np.array(ad["chombo","phi"])
    r = np.sqrt(x*x+y*y+z*z)
    # per-cell dipole projector g = phi (x - i y)/r  ; weight dV
    g = phi*(x - 1j*y)/np.maximum(r,1e-12)
    w = (x*x+y*y)/np.maximum(r*r,1e-24)      # sin^2(theta), the normalizer
    P = np.empty(len(r_edges)-1, dtype=complex)
    for k in range(len(r_edges)-1):
        m = (r>=r_edges[k]) & (r<r_edges[k+1])
        if m.sum()==0: P[k]=np.nan; continue
        num = (g[m]*dV[m]).sum(); den = (w[m]*dV[m]).sum()
        P[k] = num/den if den>0 else np.nan
    return float(ds.current_time), P

def main():
    pat, tmin = sys.argv[1], float(sys.argv[2])
    center = np.array([64.,64.,64.])
    r_edges = np.linspace(1.5, 40.0, 40)     # radial bins for R(r)
    rc = 0.5*(r_edges[:-1]+r_edges[1:])
    fs = sorted(glob.glob(pat))
    ts, Ps = [], []
    for fn in fs:
        t,P = radial_projection(fn, center, r_edges)
        if t>=tmin: ts.append(t); Ps.append(P)
    ts = np.array(ts); Pm = np.array(Ps)          # (Nt, Nr) complex
    print(f"# {len(ts)} snapshots, t={ts[0]:.0f}..{ts[-1]:.0f}, dt~{np.median(np.diff(ts)):.1f} M, Nr={len(rc)}")
    np.savez(sys.argv[3], t=ts, P=Pm, rc=rc)
    # quick sanity: single-mode fit of the brightest bin's complex series
    kb = np.nanargmax(np.nanmean(np.abs(Pm),axis=0))
    s = Pm[:,kb]; good=np.isfinite(s)
    # decay rate from |P| (alias-immune), freq from phase slope (may alias)
    lnA = np.log(np.abs(s[good]))
    Gamma = np.polyfit(ts[good], lnA, 1)[0]
    print(f"# brightest bin r={rc[kb]:.1f}: d ln|P|/dt = {Gamma:+.3e}  (frozen-bg decay of the dominant mode)")
    print(f"# saved projection to {sys.argv[3]}")

if __name__=="__main__": main()
