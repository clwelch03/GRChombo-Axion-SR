import yt, numpy as np, sys
yt.set_log_level(50)
center = np.array([64.,64.,64.])

def analyze(fn, label):
    ds = yt.load(fn)
    ad = ds.all_data()
    x = np.array(ad["chombo","x"]); y=np.array(ad["chombo","y"]); z=np.array(ad["chombo","z"])
    dx = np.array(ad["chombo","dx"])
    dV = dx**3
    r = np.sqrt((x-center[0])**2+(y-center[1])**2+(z-center[2])**2)
    Ham = np.array(ad["chombo","Ham"]); Mom = np.array(ad["chombo","Mom"])
    def norms(mask, name):
        w = dV[mask]; W=w.sum()
        l2H = np.sqrt((Ham[mask]**2*w).sum()/W)
        l2M = np.sqrt((Mom[mask]**2*w).sum()/W)
        mxH = np.abs(Ham[mask]).max(); mxM=np.abs(Mom[mask]).max()
        print(f"  [{name}]  L2(Ham)={l2H:.3e}  max|Ham|={mxH:.3e}   L2(Mom)={l2M:.3e}  max|Mom|={mxM:.3e}")
    print(f"=== {label} : {fn.split('/')[-1]} ===")
    print(f"  cells={len(r)}  finest dx={dx.min():.4f}  horizon r_+ (BL/KS r) approx 1.44")
    norms(np.ones_like(r,bool), "whole domain")
    norms(r>2.0,  "r>2  (outside flux r_in)")
    norms(r>1.44, "r>r_+ (outside horizon)")
    norms((r>0.5)&(r<2.0), "0.5<r<2 (near horizon)")

analyze("hdf5_kscheck/kscheckp_000000.3d.hdf5", "Kerr-Schild (horizon-penetrating)")
print()
analyze("hdf5_blcheck/blcheckp_000000.3d.hdf5", "KerrBH (semi-isotropic BL, control)")
