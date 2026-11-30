"""HSPM + Prandtl-Glauert tools for HW3 Part 1.

The course panel code (scripts/HSPM/HSPM.py, sourcePanel.py) is imported unchanged.
Only the driver differs from HSPM.run():
  * the influence matrix does not depend on alpha, so it is assembled once per geometry
    (HSPM.run() re-assembles it at every alpha; the result is identical, it is only faster);
  * no CPsol_*.dat files are written to the working directory;
  * Cp, Vt and the collocation points are returned for post-processing.

Compressibility (Prandtl-Glauert, applied to the incompressible HSPM solution at the same alpha):
  Cp(M) = Cp0 / beta,  CL(M) = CL0 / beta,  beta = sqrt(1 - M^2).
"""
import os
import sys
import time
from math import pi, sqrt

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
HW3 = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(HW3, "scripts", "HSPM"))

import HSPM  # noqa: E402  (course code)
import geometryGenerator  # noqa: E402  (course code)
from Vector3 import Vector3  # noqa: E402
from sourcePanel import sourcePanel  # noqa: E402

GAMMA = 1.4


# ----------------------------------------------------------------------------- geometry
def read_dat(path):
    """Read a Selig-type .dat (title line optional). Returns x, y as stored."""
    rows = []
    with open(path) as f:
        for line in f:
            p = line.split()
            if len(p) < 2:
                continue
            try:
                rows.append((float(p[0]), float(p[1])))
            except ValueError:
                continue
    xy = np.array(rows)
    return xy[:, 0], xy[:, 1]


def to_hspm_order(x, y):
    """HSPM (GenerateNACA4digit, Kutta condition on panels 0 and N-1) expects the contour
    from the trailing edge along the LOWER surface to the leading edge and back along the
    UPPER surface to the trailing edge (clockwise in x-y). Selig files start on the upper
    surface: reverse them in that case."""
    i_le = np.argmin(x)
    if np.mean(y[:i_le]) > np.mean(y[i_le:]):  # first half is the upper surface
        x, y = x[::-1].copy(), y[::-1].copy()
    return x, y


def resample_cosine(x, y, n_per_surface):
    """Re-distribute the contour with n_per_surface points per surface, cosine spacing in x
    (clustered at LE and TE, like GenerateNACA4digit). Cubic spline through the original
    points, parametrised by arc length on each surface. Input in HSPM order."""
    from scipy.interpolate import CubicSpline
    i_le = np.argmin(x)
    xs = 0.5 * (1.0 - np.cos(np.linspace(0.0, pi, n_per_surface)))  # LE -> TE
    out = []
    for xx, yy in ((x[i_le::-1], y[i_le::-1]), (x[i_le:], y[i_le:])):  # lower, upper (LE->TE)
        s = np.concatenate([[0.0], np.cumsum(np.hypot(np.diff(xx), np.diff(yy)))])
        sx, sy = CubicSpline(s, xx), CubicSpline(s, yy)
        # invert x(s) on a fine grid
        sf = np.linspace(0.0, s[-1], 20001)
        xf = sx(sf)
        x0, x1 = xf[0], xf[-1]
        st = np.interp(x0 + (x1 - x0) * xs, xf, sf)
        out.append((sx(st), sy(st)))
    (xl, yl), (xu, yu) = out
    xn = np.concatenate([xl[::-1], xu[1:]])
    yn = np.concatenate([yl[::-1], yu[1:]])
    return xn, yn


def naca4_xy(m, p, t, n_per_surface):
    """Contour of the course generator GenerateNACA4digit (HSPM order)."""
    panels = geometryGenerator.GenerateNACA4digit(m, p, t, n_per_surface)
    x = [pa.p1[0] for pa in panels] + [panels[-1].p2[0]]
    y = [pa.p1[2] for pa in panels] + [panels[-1].p2[2]]
    return np.array(x), np.array(y)


def panels_from_xy(x, y):
    return [sourcePanel(Vector3(x[i], 0.0, y[i]), Vector3(x[i + 1], 0.0, y[i + 1]))
            for i in range(len(x) - 1)]


# ----------------------------------------------------------------------------- solver
def solve_polar(panels, alphas, ref=(0.25, 0.0, 0.0)):
    """Incompressible HSPM solution with the course class. Returns dict with arrays
    alpha, CL0, CM0, CD0, Cp0[nalpha, npanels], Vt[...], xc, yc, timings."""
    t0 = time.perf_counter()
    prob = HSPM.HSPM(listOfPanels=panels, alphaRange=list(alphas), referencePoint=list(ref))
    prob.computeInfluenceMatrix()
    t_matrix = time.perf_counter() - t0
    cps, vts = [], []
    for a in alphas:
        ar = a * pi / 180.0
        prob.updateFlow(ar)
        prob.computeRHS(ar)
        prob.solve()
        prob.computeCPandVtang()
        prob.computeForces()
        cps.append(prob.CP.copy())
        vts.append(np.array([pa.Vtangentielle for pa in panels]))
    t_total = time.perf_counter() - t0
    xc = np.array([pa.collocationPoint()[0] for pa in panels])
    yc = np.array([pa.collocationPoint()[2] for pa in panels])
    return dict(alpha=np.array(alphas, float), CL0=np.array(prob.CL), CD0=np.array(prob.CD),
                CM0=np.array(prob.CM), Cp0=np.array(cps), Vt=np.array(vts),
                dCp0_valarezo=np.array(prob.deltaCPvalarezo), xc=xc, yc=yc,
                t_matrix=t_matrix, t_total=t_total, npan=len(panels), prob=prob)


# ----------------------------------------------------------------------------- compressible relations
def beta(M):
    return sqrt(1.0 - M * M)


def cp_star(M, g=GAMMA):
    """Critical pressure coefficient (local Mach = 1)."""
    return 2.0 / (g * M * M) * (((2.0 + (g - 1.0) * M * M) / (g + 1.0)) ** (g / (g - 1.0)) - 1.0)


def cp_from_mis(Mis, M, g=GAMMA):
    """Cp that corresponds to the isentropic Mach Mis at freestream M."""
    pr = ((1.0 + 0.5 * (g - 1.0) * M * M) / (1.0 + 0.5 * (g - 1.0) * Mis * Mis)) ** (g / (g - 1.0))
    return 2.0 / (g * M * M) * (pr - 1.0)


def mis_from_cp(cp, M, g=GAMMA):
    """Isentropic Mach from the local Cp (total pressure conserved)."""
    pr = 1.0 + 0.5 * g * M * M * np.asarray(cp, float)  # p / p_inf
    # Cp below the vacuum value -2/(g M^2) (possible with PG at high M) -> p <= 0: Mis = inf
    with np.errstate(divide="ignore", invalid="ignore"):
        m2 = np.where(pr > 0.0, 2.0 / (g - 1.0) * ((1.0 + 0.5 * (g - 1.0) * M * M) * np.abs(pr) ** (-(g - 1.0) / g) - 1.0), np.inf)
    return np.sqrt(np.maximum(m2, 0.0))


def crossing(xv, yv, target):
    """First x where yv crosses target (linear interpolation), yv assumed increasing there."""
    xv, yv = np.asarray(xv), np.asarray(yv)
    for i in range(len(yv) - 1):
        if (yv[i] - target) * (yv[i + 1] - target) <= 0.0 and yv[i + 1] != yv[i]:
            return xv[i] + (target - yv[i]) * (xv[i + 1] - xv[i]) / (yv[i + 1] - yv[i])
    return np.nan


def cp_karman_tsien(cp0, M):
    """Karman-Tsien correction (W9 s.36), used only as a check of PG."""
    b = sqrt(1.0 - M * M)
    den = b + M * M / (1.0 + b) * np.asarray(cp0, float) / 2.0
    # the KT denominator vanishes for very negative Cp0 (Cp -> -inf): no solution beyond
    with np.errstate(divide="ignore"):
        return np.where(den > 0.0, cp0 / den, -np.inf)


def write_polar(path, aoa, cl, cd, flag, onset=None, comment_file=None):
    """NL-VLM format: header 'aoa cl cd buffet/stall', rows 'aoa cl cd flag'.
    If onset (alpha, cl) is given, an extra row is inserted at the exact onset AoA with
    flag 1 (Polar.flagOnset takes the first flagged row as the onset)."""
    rows = [(a, c, d, int(f)) for a, c, d, f in zip(aoa, cl, cd, flag)]
    if onset is not None and np.isfinite(onset[0]):
        a0 = onset[0]
        rows = [r for r in rows if abs(r[0] - a0) > 1e-3]
        rows.append((a0, onset[1], onset[2] if len(onset) > 2 else 0.0, 1))
        rows.sort(key=lambda r: r[0])
        # every row at or past the onset is flagged
        rows = [(a, c, d, 1 if a >= a0 - 1e-9 else 0) for a, c, d, f in rows]
    with open(path, "w") as f:
        f.write("aoa cl cd buffet/stall\n")
        for a, c, d, fl in rows:
            f.write("%.4f %.12e %.12e %d\n" % (a, c, d, fl))
