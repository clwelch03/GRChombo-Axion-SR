#!/usr/bin/env python
"""Like frozen_dmd.py, but bins the m=1 dipole projection by the KS SPHEROIDAL
radius r_table (exactly as EigenmodeAxionData's lookup does), so the extracted
profile is R(r_table) directly -- ready to dump into an eigenmode seed table.

Seed lays phi = (A/r_code) R(r_table)(x+iy). Projecting phi*(x-iy) and dividing
by (x^2+y^2)/r_code^2, then binning in r_table, the r_code factors cancel within
a shell and the shell mean is A*R(r_table)."""
import sys, glob, numpy as np, yt
yt.set_log_level(50)

def r_table_of(x, y, z, a):
    a2 = a*a; rho2 = x*x + y*y + z*z
    r2 = 0.5*(rho2 - a2) + np.sqrt(0.25*(rho2 - a2)**2 + a2*z*z)
    return np.sqrt(np.maximum(r2, 1e-8))

def project(fn, center, r_edges, a):
    ds = yt.load(fn); ad = ds.all_data()
    x = np.array(ad["chombo","x"])-center[0]; y = np.array(ad["chombo","y"])-center[1]
    z = np.array(ad["chombo","z"])-center[2]; dx = np.array(ad["chombo","dx"]); dV = dx**3
    phi = np.array(ad["chombo","phi"]); r_code = np.sqrt(x*x+y*y+z*z)
    rT = r_table_of(x, y, z, a)
    g = phi*(x - 1j*y)/np.maximum(r_code,1e-12)
    w = (x*x+y*y)/np.maximum(r_code*r_code,1e-24)
    P = np.empty(len(r_edges)-1, dtype=complex)
    for k in range(len(r_edges)-1):
        m = (rT>=r_edges[k]) & (rT<r_edges[k+1])
        if m.sum()==0: P[k]=np.nan; continue
        num=(g[m]*dV[m]).sum(); den=(w[m]*dV[m]).sum(); P[k]=num/den if den>0 else np.nan
    return float(ds.current_time), P

def main():
    pat, tmin, a, out = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), sys.argv[4]
    center = np.array([64.,64.,64.]); r_edges = np.linspace(1.5, 40.0, 40)
    rc = 0.5*(r_edges[:-1]+r_edges[1:])
    ts, Ps = [], []
    for fn in sorted(glob.glob(pat)):
        t,P = project(fn, center, r_edges, a)
        if t>=tmin: ts.append(t); Ps.append(P)
    ts=np.array(ts); Pm=np.array(Ps)
    np.savez(out, t=ts, P=Pm, rc=rc)
    print(f"# {len(ts)} snaps t={ts[0]:.0f}..{ts[-1]:.0f} dt~{np.median(np.diff(ts)):.1f}, binned by r_table (a={a}); saved {out}")

if __name__=="__main__": main()
