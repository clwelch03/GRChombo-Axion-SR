#!/usr/bin/env python
"""Animate the rotating |211> axion cloud: equatorial slices of phi from a
sequence of GRChombo plot files -> GIF (+ a static filmstrip PNG).

The l=m=1 mode is phi ~ Re[(x+iy) e^{-i omega t}] e^{-r/2a0}: a +/- dipole
circling the BH once per 2*pi*m/omega_R (~21.2 M at alpha=0.3). Watching the
pattern lap at the measured omega_R is a visual cross-check of the mode identity.

Run (grviz env):
    grviz/bin/python viz/cloud_movie.py 'hdf5_wRtest/wRtestp_*.hdf5' \
        --out linear_rates/cloud_a030 --width 80
"""
import argparse
import glob
import os

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import yt
from PIL import Image

yt.set_log_level(40)

# palette (dataviz reference, light mode)
SURFACE = "#fcfcfb"; INK = "#0b0b0b"; INK2 = "#52514e"; MUTED = "#898781"


def frb_slice(fn, width, res=400):
    """Equatorial fixed-resolution slice of phi; returns (t, 2D array)."""
    ds = yt.load(fn)
    c = 0.5 * (ds.domain_left_edge + ds.domain_right_edge)
    slc = ds.slice(2, c[2])
    frb = slc.to_frb(width=(width, "code_length"), resolution=res, center=c)
    return float(ds.current_time), np.array(frb[("chombo", "phi")])


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("pattern", help="glob for plot files (quote it)")
    ap.add_argument("--out", default="cloud_movie", help="output basename")
    ap.add_argument("--width", type=float, default=80.0,
                    help="slice width in M (default 80)")
    ap.add_argument("--res", type=int, default=400)
    ap.add_argument("--fps", type=float, default=10.0)
    args = ap.parse_args()

    files = sorted(glob.glob(args.pattern))
    if not files:
        raise SystemExit(f"no files match {args.pattern}")
    print(f"{len(files)} plot files")

    # fixed symmetric color scale from a mid-run frame (fixed across frames!)
    t_mid, a_mid = frb_slice(files[len(files) // 2], args.width, args.res)
    vmax = 1.05 * np.nanmax(np.abs(a_mid))
    half = args.width / 2

    frames = []
    for i, fn in enumerate(files):
        t, arr = frb_slice(fn, args.width, args.res)
        fig, ax = plt.subplots(figsize=(5.4, 4.6), dpi=110, facecolor=SURFACE)
        im = ax.imshow(arr, origin="lower", cmap="RdBu_r", vmin=-vmax,
                       vmax=vmax, extent=[-half, half, -half, half])
        # BH horizon marker (r+ = 1 + sqrt(1-a^2), a=0.9 -> 1.44 M)
        ax.add_patch(plt.Circle((0, 0), 1.436, color=INK, zorder=5))
        ax.set_xlabel("x / M", fontsize=9, color=INK2)
        ax.set_ylabel("y / M", fontsize=9, color=INK2)
        ax.tick_params(colors=MUTED, labelsize=8)
        ax.set_title(r"$|211\rangle$ cloud on Kerr (α=0.3, a=0.9) — "
                     r"$\phi(x,y,0)$", fontsize=10, color=INK, pad=8)
        ax.text(0.03, 0.97, f"t = {t:6.1f} M", transform=ax.transAxes,
                fontsize=10, color=INK, va="top",
                bbox=dict(fc=SURFACE, ec="none", alpha=0.8))
        ax.text(0.03, 0.03, "pattern period $2\\pi/\\omega_R \\approx 21\\,$M",
                transform=ax.transAxes, fontsize=8, color=INK2, va="bottom",
                bbox=dict(fc=SURFACE, ec="none", alpha=0.8))
        cb = fig.colorbar(im, ax=ax, shrink=0.85)
        cb.set_label(r"$\phi$", fontsize=9, color=INK2)
        cb.ax.tick_params(colors=MUTED, labelsize=7)
        fig.tight_layout()
        fig.canvas.draw()
        img = np.asarray(fig.canvas.buffer_rgba())[..., :3]
        frames.append(Image.fromarray(img))
        plt.close(fig)
        if i % 10 == 0:
            print(f"  frame {i}/{len(files)} (t={t:.0f})")

    gif = f"{args.out}.gif"
    frames[0].save(gif, save_all=True, append_images=frames[1:],
                   duration=int(1000 / args.fps), loop=0)
    print(f"wrote {gif} ({len(frames)} frames)")

    # filmstrip: 4 consecutive frames ~ one rotation (5 M cadence, 21 M period)
    i0 = min(len(frames) - 4, int(0.8 * len(frames)))
    strip = frames[i0:i0 + 4]
    w, h = strip[0].size
    canvas = Image.new("RGB", (w * 4, h), SURFACE)
    for k, f in enumerate(strip):
        canvas.paste(f, (k * w, 0))
    png = f"{args.out}_strip.png"
    canvas.save(png)
    print(f"wrote {png} (frames {i0}..{i0+3}, ~one rotation)")


if __name__ == "__main__":
    main()
