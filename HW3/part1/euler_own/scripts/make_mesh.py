"""O-grids for the RAE 2822 (sharp TE) with the course hyperbolic mesher (HW3/scripts/HyperbolicMesher.py).

Fine (production) grid 513 x 257: 513 wall nodes (finest NACA 2412 grid class), LE and TE surface spacing
0.0005 c, first cell 0.001 c, growth sqrt(1.06), far field ~58 c.
Coarse check grid 257 x 129: every spacing doubled (LE/TE 0.001, first cell 0.002, growth 1.06), the same
settings as the provided naca2412_*TE.x mesher grids; same far field.

Run: py -3.11 part1/euler_own/scripts/make_mesh.py   (from HW3/)
"""
import os
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
OWN = os.path.dirname(HERE)
HW3 = os.path.dirname(os.path.dirname(OWN))
sys.path.insert(0, os.path.join(HW3, "scripts"))
import HyperbolicMesher as hm  # noqa: E402

GEO = os.path.join(OWN, "geometry", "rae2822.dat")
MESH = os.path.join(OWN, "mesh")

GRIDS = {
    # name: wall points, TE cells (blunt TE only), layers, LE spacing, first cell, growth
    "rae2822_257x129": dict(n=257, te=4, nj=129, le=0.001, h0=0.002, g=1.06),
    "rae2822_513x257": dict(n=513, te=4, nj=257, le=0.0005, h0=0.001, g=1.06**0.5),
    # 13.2 % thick variant (geometry/rae2822t132.dat), fine settings
    "rae2822t132_513x257": dict(n=513, te=4, nj=257, le=0.0005, h0=0.001, g=1.06**0.5, geo="rae2822t132.dat"),
}


def build(name, p):
    print(f"\n=== {name} ===")
    geo = os.path.join(os.path.dirname(GEO), p["geo"]) if "geo" in p else GEO
    wall = hm.read_airfoil_file(geo, p["n"], le_spacing=p["le"], te_spacing=None, max_ratio=1.1,
                                n_te_cells=p["te"], smooth=True, smoothing_factor=0.5)
    grid = hm.hyperbolic_mesher(wall, n_layers=p["nj"], initial_step=p["h0"], growth_factor=p["g"],
                                smoothing_factor=0.3, smoothing_iterations=2, smoothing_ramp_layers=10 * p["nj"] // 129,
                                blend_distance=1.0, te_direction=None)
    q = hm.mesh_quality(grid, p["h0"])
    assert q["n_invalid"] == 0
    hm.write_plot3d(grid, os.path.join(MESH, name + ".x"))
    np.savetxt(os.path.join(MESH, name + "_wall.dat"), grid[:, 0, :], fmt="%.10f",
               header=f"{name} wall points (j = 0), TE lower -> LE -> TE upper, x y")
    return grid, q


def plot(grid, name):
    fig, axs = plt.subplots(1, 3, figsize=(12, 4))
    zooms = [((-1.5, 2.5), (-2, 2)), ((-0.05, 0.25), (-0.12, 0.12)), ((0.9, 1.04), (-0.05, 0.05))]
    for ax, (xl, yl) in zip(axs, zooms):
        for j in range(grid.shape[1]):
            ax.plot(grid[:, j, 0], grid[:, j, 1], "k-", lw=0.25)
        for i in range(grid.shape[0]):
            ax.plot(grid[i, :, 0], grid[i, :, 1], "k-", lw=0.25)
        ax.set_xlim(*xl)
        ax.set_ylim(*yl)
        ax.set_aspect("equal")
    axs[0].set_title(f"{name}")
    axs[1].set_title("leading edge")
    axs[2].set_title("trailing edge")
    fig.tight_layout()
    fig.savefig(os.path.join(MESH, name + ".png"), dpi=170)
    plt.close(fig)


if __name__ == "__main__":
    os.makedirs(MESH, exist_ok=True)
    only = sys.argv[1:]  # optional: names of the grids to (re)build
    with open(os.path.join(MESH, "quality.txt" if not only else "quality_" + "_".join(only) + ".txt"), "w") as f:
        for name, p in GRIDS.items():
            if only and name not in only:
                continue
            g, q = build(name, p)
            plot(g, name)
            f.write(f"{name}: {g.shape[0]} x {g.shape[1]} nodes, settings {p}\n")
            for k, v in q.items():
                f.write(f"    {k:32s} {v}\n")
