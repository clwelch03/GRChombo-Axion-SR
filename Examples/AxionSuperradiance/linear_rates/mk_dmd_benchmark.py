import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
SP="/tmp/claude-50026/-global-scratch-projects-pc-heptheory-clwelch-software-GRChombo-Axion-SR/bb501dca-7e38-4a7d-93b6-6b06d7816d3e/scratchpad"
AX="/global/scratch/projects/pc_heptheory/clwelch/software/GRChombo-Axion-SR/Examples/AxionSuperradiance"
def load(fn,tmax):
    d=np.load(fn); t,P,rc=d["t"],d["P"],d["rc"]; m=t<=tmax; t,P=t[m],P[m]
    g=np.all(np.isfinite(P),axis=0); return t,P[:,g],rc[g]
def dmd(t,P,rank=8):
    dt=np.median(np.diff(t)); X,Xp=P[:-1].T,P[1:].T
    U,S,Vh=np.linalg.svd(X,full_matrices=False); U,S,V=U[:,:rank],S[:rank],Vh.conj().T[:,:rank]
    At=U.conj().T@Xp@V@np.diag(1/S); lam,W=np.linalg.eig(At); Phi=Xp@V@np.diag(1/S)@W
    b=np.linalg.pinv(Phi)@P[0]; return 1j*np.log(lam)/dt,np.log(np.abs(lam))/dt,np.abs(b),np.abs(lam)
def env(t,P):
    U,S,_=np.linalg.svd(P.T,full_matrices=False); c=P@U[:,0].conj(); return np.abs(c)
runs=[("a=0.50",SP+"/proj_ksdmd.npz",500,0.478203,-5.205e-4,"#2a9d8f"),
      ("a=0.45",SP+"/proj_ksd45.npz",560,0.435462,-5.794e-5,"#e76f51")]
fig,ax=plt.subplots(2,2,figsize=(12,9))
for lab,fn,tm,EL,GL,c in runs:
    t,P,rc=load(fn,tm); om,G,amp,l=dmd(t,P); ok=(om.real>0.30)&(om.real<0.62)&(l<1.001)
    ax[0,0].scatter(om.real[ok],-G[ok],s=260*amp[ok]/amp[ok].max()+15,color=c,alpha=.55,edgecolor="k",lw=.4,label=lab+" DMD modes")
    ax[0,0].scatter([EL],[-GL],marker="*",s=340,color=c,edgecolor="k",lw=.7,zorder=6)
ax[0,0].set_yscale("log"); ax[0,0].set_xlabel(r"$E = \mathrm{Re}\,\omega$"); ax[0,0].set_ylabel(r"$|\Gamma| = |\mathrm{Im}\,\omega|$")
ax[0,0].set_title("(a) DMD spectra vs Leaver (star)",fontsize=10); ax[0,0].legend(fontsize=8,frameon=False,loc="lower right")
ax[0,0].annotate("a=0.50 fundamental\n~ on Leaver (0.92x)",(0.478,4.81e-4),(0.40,1.3e-3),fontsize=7.5,color="#2a9d8f",arrowprops=dict(arrowstyle="->",color="#2a9d8f",lw=.8))
ax[0,0].annotate("a=0.45: nearest mode\n35x above Leaver",(0.44,2.07e-3),(0.46,7e-3),fontsize=7.5,color="#e76f51",arrowprops=dict(arrowstyle="->",color="#e76f51",lw=.8))
for lab,fn,tm,EL,GL,c in runs:
    t,P,rc=load(fn,tm); e=env(t,P); e/=e[0]
    ax[0,1].plot(t-t[0],e,"o",ms=2.5,color=c,alpha=.5,label=lab+" raw |c(t)|")
    ax[0,1].plot(t-t[0],np.exp(GL*(t-t[0])),"-",color=c,lw=2,label=lab+" Leaver decay")
ax[0,1].set_yscale("log"); ax[0,1].set_xlabel("t - t0 [M]"); ax[0,1].set_ylabel("|c(t)| (norm.)")
ax[0,1].set_title("(b) raw envelope WANDERS >> true decay (the beat)\n-> naive log-fit impossible; DMD separation needed",fontsize=9.5)
ax[0,1].legend(fontsize=7,frameon=False,ncol=2)
for tag,c in [("ksdmd","#2a9d8f"),("ksd45","#e76f51")]:
    d=np.load(SP+"/Rdisc_"+tag+"_fund.npz"); rc,R=d["rc"],d["R"]
    ax[1,0].plot(rc,np.abs(R)/np.abs(R).max(),"o-",ms=3,color=c,label=tag)
ax[1,0].set_xlim(0,40); ax[1,0].set_xlabel("r [M]"); ax[1,0].set_ylabel(r"$|R_{disc}(r)|$ (peak-norm.)")
ax[1,0].set_title("(c) DMD-extracted fundamental profiles",fontsize=10); ax[1,0].legend(fontsize=8,frameon=False)
labels=["0.50\nDMD","0.50\nflux","0.45\nDMD","0.45\nflux"]; ratios=[0.92,0.157,35.7,2.16]; cols=["#2a9d8f","#88c0bb","#e76f51","#f0a58f"]
bars=ax[1,1].bar(range(4),ratios,color=cols,edgecolor="k",lw=.5); ax[1,1].axhline(1,color="k",ls="--",lw=1.2,label="Leaver")
ax[1,1].set_yscale("log"); ax[1,1].set_xticks(range(4)); ax[1,1].set_xticklabels(labels,fontsize=8)
ax[1,1].set_ylabel(r"$\Gamma_{meas}/\Gamma_{Leaver}$"); ax[1,1].legend(fontsize=8,frameon=False)
ax[1,1].set_title("(d) Gamma vs Leaver (continuum seed, before reseed)",fontsize=10)
for b,r in zip(bars,ratios): ax[1,1].text(b.get_x()+b.get_width()/2,r*1.12,(("%.2fx"%r) if r<10 else ("%.0fx"%r)),ha="center",fontsize=8)
fig.suptitle("DMD damped benchmark (frozen KS, continuum seed): DMD isolates the a=0.50 fundamental at 0.92x Leaver despite a factor-2 envelope beat;\na=0.45's slower Gamma stays swamped - both need the discrete reseed to confirm",fontsize=9)
fig.tight_layout(rect=[0,0,1,0.95]); fig.savefig(AX+"/linear_rates/dmd_benchmark.png",dpi=130); print("wrote dmd_benchmark.png")
