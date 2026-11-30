"""RAE 2822 geometry: read the coordinates (Lednicer file), write the shared Selig-order file,
print thickness / camber / TE data and plot the shape against NACA 2412.

Source: UIUC airfoil coordinate database (m-selig.ae.illinois.edu/ads/coord/rae2822.dat), identical to
airfoiltools.com "rae2822-il" (Selig and Lednicer files checked point by point); 65 points per surface,
6 decimals, sharp closed TE.

Run: py -3.11 part1/euler_own/scripts/make_geometry.py   (from HW3/)
"""
import os
import numpy as np
from scipy.interpolate import CubicSpline
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
OWN = os.path.dirname(HERE)
GEO = os.path.join(OWN, "geometry")


def read_lednicer(fn):
    rows = [l.split() for l in open(fn).read().splitlines()[1:] if l.strip()]
    nu, nl = int(float(rows[0][0])), int(float(rows[0][1]))
    d = np.array([[float(a), float(b)] for a, b in rows[1:]])
    return d[:nu], d[nu:nu + nl]  # upper LE->TE, lower LE->TE


def naca2412(n=201):
    b = np.linspace(0, np.pi, n)
    x = 0.5 * (1 - np.cos(b))
    m, p, t = 0.02, 0.4, 0.12
    yt = 5 * t * (0.2969 * np.sqrt(x) - 0.1260 * x - 0.3516 * x**2 + 0.2843 * x**3 - 0.1036 * x**4)
    yc = np.where(x < p, m / p**2 * (2 * p * x - x**2), m / (1 - p)**2 * ((1 - 2 * p) + 2 * p * x - x**2))
    dy = np.where(x < p, 2 * m / p**2 * (p - x), 2 * m / (1 - p)**2 * (p - x))
    th = np.arctan(dy)
    return (x - yt * np.sin(th), yc + yt * np.cos(th)), (x + yt * np.sin(th), yc - yt * np.cos(th)), (x, yc), 2 * yt


def main():
    up, lo = read_lednicer(os.path.join(GEO, "rae2822_lednicer_source.dat"))
    assert np.allclose(up[:, 0], lo[:, 0])
    x = up[:, 0]
    t = up[:, 1] - lo[:, 1]
    c = 0.5 * (up[:, 1] + lo[:, 1])
    it, ic = t.argmax(), c.argmax()
    xf = np.linspace(0, 1, 20001)
    tf, cf = CubicSpline(x, t)(xf), CubicSpline(x, c)(xf)
    print(f"points per surface {len(x)}, x from {x[0]} to {x[-1]}")
    print(f"max thickness {t[it]:.5f} at x = {x[it]:.3f} (spline {tf.max():.5f} at {xf[tf.argmax()]:.3f})")
    print(f"max camber    {c[ic]:.5f} at x = {x[ic]:.3f} (spline {cf.max():.5f} at {xf[cf.argmax()]:.3f})")
    print(f"TE: upper y = {up[-1, 1]:+.6f}, lower y = {lo[-1, 1]:+.6f}, TE thickness {t[-1]:.6f} c")

    loop = np.vstack((up[::-1], lo[1:]))  # Selig: TE upper -> LE -> TE lower
    out = os.path.join(GEO, "rae2822.dat")
    with open(out, "w") as f:
        f.write("# RAE 2822 supercritical airfoil, chord 1. Source: UIUC airfoil database rae2822.dat"
                " = airfoiltools.com rae2822-il (identical), 65 points per surface\n")
        f.write(f"# t/c = {tf.max():.4f} at x = {xf[tf.argmax()]:.3f}; max camber {cf.max():.4f} at x = "
                f"{xf[cf.argmax()]:.3f}; sharp closed TE (y = 0 at x = 1 on both surfaces)\n")
        f.write(f"# ordering: Selig, single closed loop TE (1, 0) -> upper -> LE (0, 0) -> lower -> TE (1, 0);"
                f" {len(loop)} points, LE once, first point = last point\n")
        f.write("# columns: x/c  y/c\n")
        for xx, yy in loop:
            f.write(f"{xx:10.6f} {yy:10.6f}\n")
    print("wrote", out)

    # Thicker variant for the swept wing (t/c >= 12 % streamwise -> 12 / cos 25 = 13.2 % normal to the LE):
    # thickness distribution scaled, camber line unchanged.
    tc_new = 0.132
    k = tc_new / tf.max()
    up2 = np.c_[x, c + k * 0.5 * t]
    lo2 = np.c_[x, c - k * 0.5 * t]
    loop2 = np.vstack((up2[::-1], lo2[1:]))
    out2 = os.path.join(GEO, "rae2822t132.dat")
    with open(out2, "w") as f:
        f.write(f"# RAE 2822 with the thickness distribution scaled by {k:.5f} to t/c = {tc_new:.3f}, camber line"
                " unchanged (y = yc +- k t/2 at the 65 x stations of rae2822.dat)\n")
        f.write("# ordering: Selig, single closed loop TE (1, 0) -> upper -> LE (0, 0) -> lower -> TE (1, 0);"
                f" {len(loop2)} points\n")
        f.write("# columns: x/c  y/c\n")
        for xx, yy in loop2:
            f.write(f"{xx:10.6f} {yy:10.6f}\n")
    print(f"wrote {out2} (scale {k:.5f}, t/c {(up2[:,1]-lo2[:,1]).max():.4f})")

    (xu, yu), (xl, yl), (xc, yc), tn = naca2412()
    fig, ax = plt.subplots(2, 1, figsize=(7.0, 4.0), gridspec_kw={"height_ratios": [1.25, 1]})
    a = ax[0]
    a.plot(loop[:, 0], loop[:, 1], "-", color="#1f4e9c", lw=1.6, label="RAE 2822")
    a.plot(np.r_[xu[::-1], xl[1:]], np.r_[yu[::-1], yl[1:]], "--", color="#c0392b", lw=1.3, label="NACA 2412")
    a.set_aspect("equal")
    a.set_xlim(-0.02, 1.02)
    a.set_ylabel("$y/c$")
    a.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=2, frameon=False, fontsize=9)
    a.grid(alpha=0.3)
    b = ax[1]
    b.plot(x, c, "-", color="#1f4e9c", lw=1.6, label="camber, RAE 2822")
    b.plot(xc, yc, "--", color="#c0392b", lw=1.3, label="camber, NACA 2412")
    b.plot(x, t / 5, "-", color="#1f4e9c", lw=0.9, alpha=0.55, label="thickness / 5, RAE 2822")
    b.plot(xc, tn / 5, "--", color="#c0392b", lw=0.9, alpha=0.55, label="thickness / 5, NACA 2412")
    b.set_xlabel("$x/c$")
    b.set_ylabel("$y/c$")
    b.set_xlim(-0.02, 1.02)
    b.set_ylim(-0.002, 0.034)
    b.grid(alpha=0.3)
    b.legend(ncol=2, fontsize=7.5, frameon=False, loc="upper left")
    fig.tight_layout()
    for p in (os.path.join(GEO, "rae2822_shape.png"), os.path.join(OWN, "figures", "airfoil_shape_vs_naca2412.png")):
        fig.savefig(p, dpi=200)
    print("wrote figures")


if __name__ == "__main__":
    main()
