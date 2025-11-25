#!/usr/bin/env python3
"""
anim_poco2d.py
Lê density.bin (e opcionalmente phase.bin) gerado por calc_poco2d.c e anima.
Opções:
  python anim_poco2d.py --in density.bin --phase density_phase.bin --out movie.mp4
"""

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation
import argparse
import os
import matplotlib.colors as colors

def read_bin(fname):
    with open(fname, "rb") as f:
        Nx = np.fromfile(f, dtype=np.int32, count=1)[0]
        Ny = np.fromfile(f, dtype=np.int32, count=1)[0]
        frames = np.fromfile(f, dtype=np.int32, count=1)[0]
        x0 = np.fromfile(f, dtype=np.float64, count=1)[0]
        x1 = np.fromfile(f, dtype=np.float64, count=1)[0]
        y0 = np.fromfile(f, dtype=np.float64, count=1)[0]
        y1 = np.fromfile(f, dtype=np.float64, count=1)[0]
        dt = np.fromfile(f, dtype=np.float64, count=1)[0]
        total = Nx*Ny*frames
        data = np.fromfile(f, dtype=np.float64, count=total)
        if data.size != total:
            raise RuntimeError("File does not contain expected amount of data")
        data = data.reshape((frames, Ny, Nx))
    return data, (Nx,Ny,frames,(x0,x1,y0,y1,dt))

def main():
    p = argparse.ArgumentParser()
    p.add_argument("--in", dest="infile", default="density.bin")
    p.add_argument("--phase", dest="phasefile", default=None)
    p.add_argument("--out", dest="out", default=None)
    p.add_argument("--particles", dest="npart", type=int, default=500)
    p.add_argument("--cmap", dest="cmap", default="magma")
    args = p.parse_args()

    data, meta = read_bin(args.infile)
    Nx,Ny,frames,meta2 = meta
    x0,x1,y0,y1,dt = meta2

    phase_data = None
    if args.phasefile and os.path.exists(args.phasefile):
        phase_data, meta_p = read_bin(args.phasefile)
        print("Loaded phase data")

    data_max = data.max()
    if data_max <= 0: data_max = 1.0
    data = data / data_max

    xs = np.linspace(x0, x1, Nx)
    ys = np.linspace(y0, y1, Ny)
    extent = [x0, x1, y0, y1]

    fig, ax = plt.subplots(figsize=(6,6))
    ax.set_facecolor("black")
    ax.set_xticks([]); ax.set_yticks([])
    cmap = plt.get_cmap(args.cmap)
    norm = colors.Normalize(vmin=0, vmax=1)

    im = ax.imshow(data[0], origin="lower", extent=extent, cmap=cmap, norm=norm, interpolation="bilinear")
    cbar = plt.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
    cbar.set_label("|ψ|^2 (normalized)")

    # particles sampled from density
    rng = np.random.default_rng(42)
    n_particles = args.npart
    scat = ax.scatter([], [], s=8, c="cyan", alpha=0.85, edgecolors='none')

    time_text = ax.text(0.02, 0.95, "", color="white", transform=ax.transAxes)

    # precompute indexes to speed sampling: flatten cumulative cdf per frame
    cdfs = []
    flats = []
    for fidx in range(frames):
        flat = data[fidx].ravel()
        flats.append(flat)
        s = flat.sum()
        if s <= 0:
            cdfs.append(None)
        else:
            cdf = np.cumsum(flat)/s
            cdfs.append(cdf)

    def sample_from_frame(fidx):
        cdf = cdfs[fidx]
        if cdf is None:
            idxs = rng.integers(0, Nx*Ny, size=n_particles)
        else:
            r = rng.random(n_particles)
            idxs = np.searchsorted(cdf, r)
        ys_idx = idxs // Nx
        xs_idx = idxs % Nx
        xsamp = x0 + (xs_idx + 0.5)*(x1-x0)/Nx
        ysamp = y0 + (ys_idx + 0.5)*(y1-y0)/Ny
        return xsamp, ysamp

    def init():
        im.set_data(data[0])
        scat.set_offsets(np.empty((0,2)))
        time_text.set_text("")
        return im, scat, time_text

    def update(i):
        im.set_data(data[i])
        # pulsating brightness / colormap intensity
        alpha = 0.6 + 0.4 * np.sin(2*np.pi*0.5*i*dt)
        im.set_alpha(alpha)
        xsamp, ysamp = sample_from_frame(i)
        scat.set_offsets(np.column_stack([xsamp, ysamp]))
        # optional phase overlay: if present, use hue mapping (not implemented heavy)
        time_text.set_text(f"t = {i*dt:.3f} s")
        return im, scat, time_text

    ani = FuncAnimation(fig, update, frames=frames, init_func=init, interval=30, blit=False)

    if args.out:
        print("Saving animation to", args.out, "— this may take time and require ffmpeg")
        ani.save(args.out, fps=int(1.0/dt), dpi=180)
    else:
        plt.show()

if __name__ == "__main__":
    main()