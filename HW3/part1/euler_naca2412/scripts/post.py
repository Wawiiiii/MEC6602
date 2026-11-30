"""Post-processing of the Euler runs: surface Cp -> Cp_peak, Cp_TE, Valarezo dCp, max isentropic Mach.

Formulas (notes/METHODS.md):
  dCp (Valarezo)  = Cp_TE - Cp_peak, Cp_TE = mean of the two TE wall faces, Cp_peak = min surface Cp
  M_is            = sqrt(2/(g-1) [ (1 + (g-1)/2 M^2) (p/p_inf)^(-(g-1)/g) - 1 ]),  p/p_inf = 1 + g/2 M^2 Cp
"""
import json
import os

import numpy as np

G = 1.4
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, ".."))
RUNS = os.path.join(ROOT, "runs")


def read_surface(path):
    """x/c, y/c, Cp, p at the wall faces, order TE -> lower -> LE -> upper -> TE."""
    d = np.loadtxt(path, comments=("#", "TITLE", "VARIABLES", "ZONE"))
    return d[:, 0], d[:, 1], d[:, 2]


def mis_from_cp(cp, minf):
    pr = 1.0 + 0.5 * G * minf**2 * cp
    m2 = 2.0 / (G - 1.0) * ((1.0 + 0.5 * (G - 1.0) * minf**2) * pr ** (-(G - 1.0) / G) - 1.0)
    return np.sqrt(np.maximum(m2, 0.0))  # p slightly above p0 at the stagnation point -> 0


def cp_from_mis(mis, minf):
    return 2.0 / (G * minf**2) * (((1 + 0.5 * (G - 1) * minf**2) / (1 + 0.5 * (G - 1) * mis**2)) ** (G / (G - 1)) - 1)


def surface_metrics(tag):
    d = os.path.join(RUNS, tag)
    with open(os.path.join(d, "result.json")) as f:
        r = json.load(f)
    x, y, cp = read_surface(os.path.join(d, "surface.dat"))
    ile = int(np.argmin(x))
    k = int(np.argmin(cp))
    cp_te = 0.5 * (cp[0] + cp[-1])
    mis = mis_from_cp(cp, r["mach"])
    upper = np.arange(len(x)) > ile
    # force convergence: max - min of CL and CD over the last 10 iterations (history: it, R, drop, CL, CD, CM, s)
    try:
        h = np.loadtxt(os.path.join(d, "history.dat"), comments="#", ndmin=2)
        h = h[-10:]
        r["dCL10"], r["dCD10"] = float(np.ptp(h[:, 3])), float(np.ptp(h[:, 4]))
        r["dforce10"] = max(r["dCL10"], r["dCD10"])
    except Exception:
        r["dforce10"] = r["dCL10"] = r["dCD10"] = None
    xu, mu = x[upper], mis[upper]
    ms, xs = shock_foot(xu, mu)
    r.update(Cp_peak=float(cp[k]), x_peak=float(x[k]), peak_side="upper" if k > ile else "lower",
             Cp_TE=float(cp_te), dCp=float(cp_te - cp[k]), Mis_max=float(mis.max()),
             Mis_max_upper=float(mu.max()), x_Mis_max_upper=float(xu[int(np.argmax(mu))]),
             x_Mis_max=float(x[int(np.argmax(mis))]), Mis_shock=ms, x_shock=xs)
    return r


def shock_foot(xu, mu, span=4, min_jump=0.1):
    """Upper-surface shock (faces ordered LE -> TE): the steepest compression over `span` faces that goes
    from supersonic to subsonic, Mis[i] > 1 > Mis[i+span], with a Mis drop > min_jump over < 0.05 c
    (the captured shock is spread over 2-3 cells; an isentropic recompression is far more gradual).
    Shock-foot Mis = max Mis over the faces just upstream (i-span .. i+1); shock x/c = sonic crossing.
    Returns (0.0, None) if there is no shock."""
    best, ib = 0.0, None
    for i in range(len(mu) - span):
        j = i + span
        d = mu[i] - mu[j]
        if mu[i] > 1.0 > mu[j] and d > min_jump and xu[j] - xu[i] < 0.05 and d > best:
            best, ib = d, i
    if ib is None:
        return 0.0, None
    lo = max(ib - span, 0)
    seg = mu[lo:ib + span + 1]
    ms = float(seg[: ib - lo + 2].max())
    # sonic crossing inside the jump
    for q in range(ib, ib + span):
        if mu[q] > 1.0 >= mu[q + 1]:
            xs = xu[q] + (mu[q] - 1.0) / (mu[q] - mu[q + 1]) * (xu[q + 1] - xu[q])
            return ms, float(xs)
    return ms, float(xu[ib])


def load(tags):
    return [surface_metrics(t) for t in tags]


def cross(xv, yv, level):
    """First upward crossing of yv = level (linear interpolation), xv ascending. None if not reached."""
    xv, yv = np.asarray(xv), np.asarray(yv)
    for i in range(len(xv) - 1):
        if yv[i] < level <= yv[i + 1]:
            return float(xv[i] + (level - yv[i]) * (xv[i + 1] - xv[i]) / (yv[i + 1] - yv[i]))
    return None


def interp_at(xv, yv, x0):
    return float(np.interp(x0, xv, yv))
