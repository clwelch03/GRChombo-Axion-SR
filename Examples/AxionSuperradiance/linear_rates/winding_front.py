import numpy as np, glob, yt, sys
yt.set_log_level(50)
SP="/tmp/claude-50026/-global-scratch-projects-pc-heptheory-clwelch-software-GRChombo-Axion-SR/bb501dca-7e38-4a7d-93b6-6b06d7816d3e/scratchpad"
AX="/global/scratch/projects/pc_heptheory/clwelch/software/GRChombo-Axion-SR/Examples/AxionSuperradiance"
sys.path.insert(0,AX+'/linear_rates'); from frozen_dmd_ks import project
# finer + wider radial bins, out to r_table=55 to include the coarse zone (r_code>32)
center=np.array([64.,64.,64.]); r_edges=np.linspace(1.5,55,74); rc=0.5*(r_edges[:-1]+r_edges[1:])
fs=sorted(glob.glob(AX+"/runs/active/ksdmd/hdf5/ksdmdp_*.3d.hdf5"))
times=np.array([float(yt.load(f).current_time) for f in fs])
# early snapshots t=0..160 every ~12 M
targets=np.arange(0,161,12); T=[]; PP=[]
for tg in targets:
    fn=fs[int(np.argmin(np.abs(times-tg)))]; t,P=project(fn,center,r_edges,0.9); T.append(t); PP.append(P)
T=np.array(T); PP=np.array(PP)
np.savez(SP+"/winding_front.npz",t=T,P=PP,rc=rc)
# local winding rate dphi/dr in radial bands (continuum ~ omega ~0.48 everywhere)
bands=[(4,8),(8,16),(16,25),(25,40),(40,52)]
print("local winding rate dphi/dr [rad/M] (continuum ~0.48); which band flattens FIRST?")
print(" t[M] " + "".join("  r%2d-%2d"%(a,b) for a,b in bands))
for i,t in enumerate(T):
    row=""
    for a,b in bands:
        m=(rc>=a)&(rc<=b)&np.isfinite(PP[i])
        if m.sum()<3: row+="    nan"; continue
        ph=np.unwrap(np.angle(PP[i][m])); slope=np.polyfit(rc[m],ph,1)[0]; row+="  %+.3f"%slope
    print(" %4.0f %s"%(t,row))
print("saved winding_front.npz")
