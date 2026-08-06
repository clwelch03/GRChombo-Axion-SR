"""
Three summary plots for the advisor update (2026-08-03):
  1. E_nlm(alpha): NR vs Leaver vs hydrogenic  (the headline result)
  2. Inner-flux |F(r=2)| windowed-RMS vs t, alpha=0.40/0.45/0.50 (Problem A: common onset)
  3. Cloud energy vs t, frozen vs evolving metric at alpha=0.50 (H1: Problem A traced to gauge sector)

Run with the grviz conda env:
  /global/scratch/projects/pc_heptheory/clwelch/software/envs/grviz/bin/python make_advisor_plots.py
Outputs PNGs into ./plots/advisor_2026-08-03/.
"""
import os
import numpy as np
import matplotlib.pyplot as plt

OUTDIR = os.path.join(os.path.dirname(__file__), "plots", "advisor_2026-08-03")
os.makedirs(OUTDIR, exist_ok=True)

plt.rcParams.update({
    "figure.facecolor": "white",
    "axes.facecolor": "white",
    "axes.edgecolor": "#52514e",
    "axes.labelcolor": "#0b0b0b",
    "text.color": "#0b0b0b",
    "xtick.color": "#0b0b0b",
    "ytick.color": "#0b0b0b",
    "axes.grid": True,
    "grid.color": "#e5e4df",
    "grid.linewidth": 0.6,
    "font.size": 12,
    "axes.titlesize": 13,
    "axes.labelsize": 12,
    "legend.frameon": False,
})

BLUE, ORANGE, AQUA = "#2a78d6", "#eb6834", "#1baf7a"

DATA_DIR = os.path.join(os.path.dirname(__file__), "..")  # Examples/AxionSuperradiance


def windowed_rms(fname, col=1, window=15.0, tmax=None):
    d = np.loadtxt(fname)
    t, F = d[:, 0], d[:, col]
    if tmax:
        m = t <= tmax
        t, F = t[m], F[m]
    tbins = np.arange(t[0], t[-1], window)
    out_t, out_F = [], []
    for tb in tbins:
        m = (t >= tb) & (t < tb + window)
        if m.sum() > 2:
            out_t.append(tb + window / 2)
            out_F.append(np.sqrt(np.mean(F[m] ** 2)))
    return np.array(out_t), np.array(out_F)


# ---------------------------------------------------------------------------
# Plot 1: E_nlm(alpha) -- NR vs Leaver vs hydrogenic
# ---------------------------------------------------------------------------
def plot1():
    alpha = np.array([0.25, 0.30, 0.35, 0.40, 0.45, 0.50])
    nr = np.array([0.24870, 0.29689, 0.34453, 0.39118, 0.43639, 0.47927])
    leaver = np.array([0.247918, 0.296295, 0.343892, 0.390433, 0.435462, 0.478203])
    hydro = alpha * (1 - alpha**2 / 8)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.5))

    ax1.plot(alpha, leaver, "-", color="#52514e", lw=1.5, zorder=1, label="Leaver (exact)")
    ax1.plot(alpha, hydro, "--", color=ORANGE, lw=2, marker="o", ms=6, label="Hydrogenic")
    ax1.plot(alpha, nr, "-", color=BLUE, lw=2, marker="o", ms=6, label="NR (GRChombo)")
    ax1.set_xlabel(r"$\alpha = M\mu$")
    ax1.set_ylabel(r"$E_{211}$")
    ax1.set_title("Real frequency: NR vs Leaver vs hydrogenic")
    ax1.legend(loc="upper left")

    ax2.axhline(0, color="#52514e", lw=1, zorder=1)
    ax2.plot(alpha, 100 * (nr - leaver) / leaver, "-o", color=BLUE, lw=2, ms=6,
             label="NR - Leaver")
    ax2.plot(alpha, 100 * (hydro - leaver) / leaver, "--o", color=ORANGE, lw=2, ms=6,
             label="Hydrogenic - Leaver")
    ax2.set_xlabel(r"$\alpha = M\mu$")
    ax2.set_ylabel("Residual vs Leaver (%)")
    ax2.set_title("NR tracks the exact value; hydrogenic drifts away")
    ax2.legend(loc="upper left")

    fig.suptitle(r"$E_{nlm}(\alpha)$ for the $|2,1,1\rangle$ cloud, $a=0.9$"
                 " (test field, GRChombo mode-projected)", y=1.02)
    fig.tight_layout()
    fig.savefig(os.path.join(OUTDIR, "1_Enlm_vs_alpha.png"), dpi=200, bbox_inches="tight")
    plt.close(fig)


# ---------------------------------------------------------------------------
# Plot 2: inner-flux RMS vs t for alpha = 0.40, 0.45, 0.50 -- common onset
# ---------------------------------------------------------------------------
def plot2():
    runs = [
        ("data_wI040", 0.40, 1012, BLUE),
        ("data_wI045", 0.45, 1200, ORANGE),
        ("data_wI050", 0.50, 1200, AQUA),
    ]
    fig, ax = plt.subplots(figsize=(7.5, 5))
    for d, a, tmax, color in runs:
        t, F = windowed_rms(os.path.join(DATA_DIR, d, "flux.dat"), col=1,
                             window=15.0, tmax=tmax)
        ax.semilogy(t, F, "-", color=color, lw=2, label=rf"$\alpha={a:.2f}$")
    ax.set_xlabel("t / M")
    ax.set_ylabel(r"RMS $|F(r{=}2)|$ (15 M windows)")
    ax.set_title("Inner flux collapses at the same wall-clock time\n"
                  "regardless of the physical decay rate (\"Problem A\")")
    ax.legend()
    fig.tight_layout()
    fig.savefig(os.path.join(OUTDIR, "2_problemA_common_onset.png"), dpi=200,
                bbox_inches="tight")
    plt.close(fig)


# ---------------------------------------------------------------------------
# Plot 3: cloud energy, frozen vs evolving metric, alpha=0.50 -- H1 confirmed
# ---------------------------------------------------------------------------
def plot3():
    frozen = np.loadtxt(os.path.join(DATA_DIR, "data_frozenA050", "cloud_energy.dat"))
    evolv = np.loadtxt(os.path.join(DATA_DIR, "data_pifix050", "cloud_energy.dat"))

    fig, ax = plt.subplots(figsize=(7.5, 5))
    ax.semilogy(evolv[:, 0], evolv[:, 1], "-", color=ORANGE, lw=2,
                label=r"Evolving metric (pifix050)")
    ax.semilogy(frozen[:, 0], frozen[:, 1], "-", color=BLUE, lw=2,
                label=r"Frozen metric (evolve_metric=0)")
    ax.set_xlabel("t / M")
    ax.set_ylabel(r"$E_{\rm cloud}$")
    ax.set_title(r"$\alpha=0.50$: freezing the metric removes Problem A entirely" "\n"
                 "(H1: the unbinding is driven by the evolving gauge/metric sector)")
    ax.legend(loc="lower left")
    fig.tight_layout()
    fig.savefig(os.path.join(OUTDIR, "3_H1_frozen_vs_evolving.png"), dpi=200,
                bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    plot1()
    plot2()
    plot3()
    print(f"Wrote plots to {OUTDIR}")
