import yt, numpy as np
yt.set_log_level(50)
c=np.array([64.,64.,64.])
ds=yt.load("hdf5_kscheck/kscheckp_000000.3d.hdf5")
ad=ds.all_data()
x=np.array(ad["chombo","x"]);y=np.array(ad["chombo","y"]);z=np.array(ad["chombo","z"])
dx=np.array(ad["chombo","dx"]); dV=dx**3
r=np.sqrt((x-c[0])**2+(y-c[1])**2+(z-c[2])**2)
Ham=np.array(ad["chombo","Ham"])
print("KS: L2(Ham) and max|Ham| in radial bins (r_+=1.44):")
edges=[0.0,0.2,0.4,0.6,0.8,1.0,1.2,1.44,1.6,2.0,3.0,5.0,64.0]
for a,b in zip(edges[:-1],edges[1:]):
    m=(r>=a)&(r<b)
    if m.sum()==0: continue
    w=dV[m]; l2=np.sqrt((Ham[m]**2*w).sum()/w.sum()); mx=np.abs(Ham[m]).max()
    print(f"  {a:4.2f}<=r<{b:5.2f}: L2={l2:.3e}  max={mx:.3e}  ncells={m.sum()}")
