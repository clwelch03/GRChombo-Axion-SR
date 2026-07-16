"""Overlay the vacuum vs scalar posteriors from inject_recover.py (paper Fig. 2).

Reads pe_out/{vacuum,scalar}_result.json and makes a corner plot of the
intrinsic parameters with the injected values marked, plus a 1D rho_phi panel.
Prints ln B^env_vac and the chirp-mass bias.

  /global/.../envs/gwenv/bin/python plot_pe.py [--outdir pe_out]
"""

import argparse
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import bilby

from inject_recover import INJ

PARAMS = ["chirp_mass", "mass_ratio", "a_1", "a_2"]
LABELS = {"chirp_mass": r"$\mathcal{M}\,[M_\odot]$", "mass_ratio": r"$q$",
          "a_1": r"$a_1$", "a_2": r"$a_2$"}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", default="pe_out")
    args = ap.parse_args()

    vac = bilby.result.read_in_result(f"{args.outdir}/vacuum_result.json")
    sca = bilby.result.read_in_result(f"{args.outdir}/scalar_result.json")

    lnB = sca.log_evidence - vac.log_evidence
    print(f"ln B^env_vac = {lnB:.2f}")
    for tag, r in [("vacuum", vac), ("scalar", sca)]:
        mc = r.posterior["chirp_mass"]
        print(f"  {tag:7s}: Mc = {mc.median():.2f} "
              f"[{mc.quantile(0.05):.2f}, {mc.quantile(0.95):.2f}] "
              f"(injected {INJ['chirp_mass']:.2f})")
    rp = sca.posterior["rho_phi"]
    print(f"  scalar : rho_phi = {rp.median():.2e} "
          f"[{rp.quantile(0.05):.2e}, {rp.quantile(0.95):.2e}] "
          f"(injected {INJ['rho_phi']:.2e})")
    if "alpha" in sca.posterior and sca.posterior["alpha"].std() > 1e-6:
        al = sca.posterior["alpha"]
        print(f"  scalar : alpha   = {al.median():.3f} "
              f"[{al.quantile(0.05):.3f}, {al.quantile(0.95):.3f}] "
              f"(injected {INJ['alpha']:.3f})")

    # corner overlay of intrinsic params -- shared axis ranges spanning BOTH
    # posteriors (they sit in different regions), so green and blue both show.
    truths = [INJ["chirp_mass"], INJ["mass_ratio"], INJ["a_1"], INJ["a_2"]]
    ranges = []
    for p, t in zip(PARAMS, truths):
        both = np.concatenate([vac.posterior[p].values, sca.posterior[p].values,
                               [t]])
        lo, hi = both.min(), both.max()
        pad = 0.08 * (hi - lo)
        ranges.append((lo - pad, hi + pad))
    ckw = dict(parameters=PARAMS, truths=truths, plot_datapoints=False,
               fill_contours=True, range=ranges, save=False)
    fig = vac.plot_corner(color="C2", labels=[LABELS[p] for p in PARAMS], **ckw)
    sca.plot_corner(color="C0", fig=fig, **ckw)
    fig.suptitle("green = vacuum (IMRPhenomXP)   blue = scalar (IMRPhenomXP_Scalar)\n"
                 f"injected: equal-mass 60 Msun in scalar env "
                 f"(rho={INJ['rho_phi']:.0e}); ln B = {lnB:.1f}",
                 fontsize=11)
    out1 = f"{args.outdir}/corner_compare.png"
    fig.savefig(out1, dpi=120, bbox_inches="tight")
    print(f"[plot] {out1}")

    # rho_phi 1D posterior
    fig2, ax = plt.subplots(figsize=(6, 4))
    ax.hist(rp / 1e6, bins=50, density=True, color="C0", alpha=0.7)
    ax.axvline(INJ["rho_phi"] / 1e6, color="r", ls="--", label="injected")
    ax.set_xlabel(r"$\bar\rho_\phi\ [10^6\,\mathrm{g/cm^3}]$")
    ax.set_ylabel("posterior density")
    ax.set_title("Scalar density recovery")
    ax.legend()
    out2 = f"{args.outdir}/rho_posterior.png"
    fig2.savefig(out2, dpi=120, bbox_inches="tight")
    print(f"[plot] {out2}")


if __name__ == "__main__":
    main()
