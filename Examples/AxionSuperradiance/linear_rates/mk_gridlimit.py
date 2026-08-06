import numpy as np, glob, yt, sys
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
yt.set_log_level(50)
SP="/tmp/claude-50026/-global-scratch-projects-pc-heptheory-clwelch-software-GRChombo-Axion-SR/bb501dca-7e38-4a7d-93b6-6b06d7816d3e/scratchpad"
AX="/global/scratch/projects/pc_heptheory/clwelch/software/GRChombo-Axion-SR/Examples/AxionSuperradiance"
sys.path.insert(0,SP); from frozen_dmd_ks import project
GL=-5.205e-4
# --- flux -> sliding-window omega_I/Leaver ---
F=np.loadtxt(AX+"/runs/active/ksdmd/data/flux.dat"); E=np.loadtxt(AX+"/runs/active/ksdmd/data/cloud_energy.dat")
tf=F[:,0]; F2=F[:,1]; Ev=E[:,1]
def oi(tc,hw=25):
    m=(tf>=tc-hw)&(tf<tc+hw); return F2[m].mean()/(2*Ev[m].mean())/GL
tc=np.arange(20,480,10); rr=np.array([oi(x) for x in tc])
# --- winding(t) ---
d=np.load(SP+"/winding_t.npz"); tw,wd=d["t"],d["wind"]
# --- phase profiles at t~28 and t~300 ---
center=np.array([64.,64.,64.]); r_edges=np.linspace(1.5,40,40); rc=0.5*(r_edges[:-1]+r_edges[1:])
fs=sorted(glob.glob(AX+"/runs/active/ksdmd/hdf5/ksdmdp_*.3d.hdf5"))
times=np.array([float(yt.load(f).current_time) for f in fs])
def prof(target):
    fn=fs[int(np.argmin(np.abs(times-target)))]
    t,P=project(fn,center,r_edges,0.9); ph=np.unwrap(np.angle(P)); ph-=ph[np.argmin(np.abs(rc-2))]; return t,rc,ph,P
t_e,rc_e,ph_e,_=prof(28); t_l,rc_l,ph_l,_=prof(300)
lines=open(AX+"/linear_rates/eigenmode_a050_a90_ks.tab").readlines(); m=lines[3].split()
r0=float(m[1]); dr=float(m[2]); dat=np.array([[float(a),float(b)] for a,b in (l.split() for l in lines[4:])])
rg=r0+dr*np.arange(len(dat)); Rc=dat[:,0]+1j*dat[:,1]; wc=np.unwrap(np.angle(Rc)); wc-=wc[np.argmin(np.abs(rg-2))]

C=dict(t="#2a9d8f",o="#e76f51",k="#22223b",g="#9a9ab0")
fig,ax=plt.subplots(1,2,figsize=(12,4.8))
# panel A: flux collapse tracks ingoing-structure loss
axb=ax[0].twinx()
l1=ax[0].plot(tc,rr,"o-",color=C["t"],ms=3,label=r"horizon flux $\omega_I/\omega_I^{Leaver}$")[0]
l2=axb.plot(tw,wd,"s--",color=C["o"],ms=3,label="ingoing phase winding [rad]")[0]
ax[0].axhline(1,ls=":",color=C["t"],lw=1); ax[0].axhline(0,ls="-",color=C["g"],lw=.6)
ax[0].set_xlabel("t [M]"); ax[0].set_ylabel(r"$\omega_I / \omega_I^{Leaver}$",color=C["t"])
axb.set_ylabel("radial phase winding [rad]",color=C["o"]); ax[0].tick_params(axis="y",colors=C["t"]); axb.tick_params(axis="y",colors=C["o"])
ax[0].set_ylim(-0.15,1.05); axb.set_ylim(-1,13)
ax[0].legend(handles=[l1,l2],fontsize=8,frameon=False,loc="upper center")
ax[0].set_title("(a) horizon flux is ~correct only while the ingoing structure lives\nboth collapse together by t~100 M; later rise = spurious drift",fontsize=9.5)
ax[0].annotate(r"t~30: flux=0.82$\times$Leaver"+"\n(structure intact)",(30,0.82),(70,0.72),fontsize=7.5,color=C["k"],arrowprops=dict(arrowstyle="->",lw=.7))
ax[0].annotate("flux collapses to ~0\n(standing wave)",(95,0.01),(150,0.2),fontsize=7.5,color=C["k"],arrowprops=dict(arrowstyle="->",lw=.7))
# panel B: phase profiles
ax[1].plot(rg,wc,"-",color=C["o"],lw=2.4,label="continuum ingoing seed")
ax[1].plot(rc_e,ph_e,"o-",color="#e9a03a",ms=3,label=f"field t~{t_e:.0f} M (winding survives)")
ax[1].plot(rc_l,ph_l,"o-",color=C["t"],ms=3,label=f"field t~{t_l:.0f} M (flat = standing)")
ax[1].set_xlim(1.5,25); ax[1].set_ylim(-2,12); ax[1].set_xlabel("r_table [M]"); ax[1].set_ylabel("arg R(r) - arg R(2) [rad]")
ax[1].set_title("(b) the grid erases the ingoing radial phase structure",fontsize=9.5); ax[1].legend(fontsize=8,frameon=False)
fig.suptitle("Horizon-flux grid limitation (frozen KS, alpha=0.50): the discrete grid cannot sustain the coherent ingoing QBS flux,\nso F(r_in)/2E is correct only transiently (t<~50 M) then collapses as the field relaxes to a standing wave",fontsize=9.5)
fig.tight_layout(rect=[0,0,1,0.94]); fig.savefig(AX+"/linear_rates/horizon_flux_gridlimit.png",dpi=130); print("wrote horizon_flux_gridlimit.png")
