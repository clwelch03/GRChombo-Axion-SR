#!/usr/bin/env python
"""Project phi(x,t) onto the true complex |211> Leaver eigenmode to extract a
CLEAN omega_R (and amplitude) free of the radial-overtone contamination that
beats a single-point probe.

  Psi(x) = R(r_BL)/r * (x + i y)        (same eigenfunction used to seed)
  c(t)   = int phi Psi* dV / int |Psi|^2 dV   ~  e^{-i omega t}
  -> omega_R = d/dt arg c ;  |c| = modal amplitude (dissipation)

Radial overtones share l=m=1 but have R_n(r) orthogonal to the fundamental, so
this projection removes them (angular Y_lm filtering cannot). Run in grviz.

  grviz/bin/python viz/mode_project.py <table.tab> <plotglob> [--a 0.9] [--level 0]
"""
import argparse, glob
import numpy as np, yt
yt.set_log_level(50)

def load_table(path):
    lines=[l for l in open(path) if l.strip() and not l.strip().startswith('#')]
    N,r0,dr,omR,omI,al,a=[float(x) for x in lines[0].split()]
    d=np.array([[float(x) for x in l.split()] for l in lines[1:]])
    return int(N),r0,dr,omR,al,a,d[:,0],d[:,1]

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("table"); ap.add_argument("plotglob")
    ap.add_argument("--M",type=float,default=1.0); ap.add_argument("--a",type=float,default=0.9)
    ap.add_argument("--level",type=int,default=0,help="covering-grid level")
    ap.add_argument("--tmin",type=float,default=40.0)
    args=ap.parse_args()
    N,r0,dr,omR_tab,alpha,aa,ReR,ImR=load_table(args.table)
    rplus=args.M+np.sqrt(args.M**2-args.a**2)
    def interpR(rBL):
        s=np.clip((rBL-r0)/dr,0,N-1.0001); i=s.astype(int); f=s-i
        return (1-f)*ReR[i]+f*ReR[i+1]+1j*((1-f)*ImR[i]+f*ImR[i+1])
    fns=sorted(glob.glob(args.plotglob))
    ts=[]; cs=[]
    for fn in fns:
        ds=yt.load(fn); c=0.5*(ds.domain_left_edge+ds.domain_right_edge)
        dims=ds.domain_dimensions*ds.refine_by**args.level
        cg=ds.covering_grid(args.level, ds.domain_left_edge, dims)
        phi=np.array(cg["chombo","phi"])
        # cell centres
        le=np.array(ds.domain_left_edge); dx=np.array((ds.domain_right_edge-ds.domain_left_edge))/dims
        X=le[0]+(np.arange(dims[0])+0.5)*dx[0]-float(c[0])
        Y=le[1]+(np.arange(dims[1])+0.5)*dx[1]-float(c[1])
        Z=le[2]+(np.arange(dims[2])+0.5)*dx[2]-float(c[2])
        XX,YY,ZZ=np.meshgrid(X,Y,Z,indexing='ij')
        r=np.sqrt(XX**2+YY**2+ZZ**2); r=np.maximum(r,1e-6)
        rBL=r*(1+0.25*rplus/r)**2
        Rv=interpR(rBL)
        Psi=Rv/r*(XX+1j*YY)          # eigenmode
        dV=dx[0]*dx[1]*dx[2]
        num=np.sum(phi*np.conj(Psi))*dV
        den=np.sum(np.abs(Psi)**2)*dV
        ts.append(float(ds.current_time)); cs.append(num/den)
    ts=np.array(ts); cs=np.array(cs)
    m=ts>=args.tmin
    ph=np.unwrap(np.angle(cs[m])); amp=np.abs(cs[m])
    sl=np.polyfit(ts[m],ph,1); wR=abs(sl[0])
    # amplitude growth rate
    gi=np.polyfit(ts[m],np.log(amp),1)[0]
    leaver=omR_tab
    print(f"# mode-projection on {len(fns)} frames, t={ts.min():.0f}..{ts.max():.0f}, tmin={args.tmin}")
    print(f"omega_R (projected) = {wR:.5f}   Leaver {leaver:.5f}   diff {100*(wR-leaver)/leaver:+.2f}%")
    print(f"amplitude growth rate d ln|c|/dt = {gi:+.3e} /M   (numerical dissipation if <0)")
    print(f"|c| range: {amp.min():.3e}..{amp.max():.3e}  ratio {amp.max()/amp.min():.2f} (probe beat gave ~3.3)")
    # per-frame table
    for t,c in zip(ts,cs):
        print(f"  t={t:7.1f}  |c|={abs(c):.4e}  arg={np.angle(c):+.3f}")

if __name__=="__main__": main()
