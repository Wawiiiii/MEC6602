"""HW3 Part 2: wing design drivers (one command per design, polar files as arguments).

  python3 design.py wing1 --polar ../polars/naca2412_euler_M0.20.dat --tag euler
  python3 design.py wing2 --polar ../polars/rae2822_euler_M0.70.dat --polar ../polars/rae2822_euler_M0.74.dat --tag euler

Process (same for both wings, one main method):
  0. deliberately sub-optimal baseline (b 20 m, S 60/70 m2, LE sweep 25 deg (wing 1) , taper 0.3, no twist)
  1. sizing: one-at-a-time parameter sweeps of the global variables (S, LE sweep, b), each fixed at
     its best feasible value before the next sweep
  2. shape: compass (coordinate pattern) search on the chord and twist variables
     (cr, ct, crank station, crank twist, tip twist; + S for wing 2), steps halved when no
     coordinate improves, stop at the minimum steps
  3. analysis of the final design (spanload, a_e vs onset, drag breakdown, buffet / stall margin)
Every evaluation is stored in runs/<tag>/<wing>.json (history + final analysis).
"""
import os, re, sys, json, math, time, argparse
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")   # before numpy: single-threaded BLAS (much faster for small solves)
import numpy as np
from wingtools import (Design, LOWSPEED, CRUISE, WEIGHT, build_streamwise_polar, mach_of,
                       onset_search, make_vlm, quiet, polar_cl_onset)

HERE = os.path.dirname(os.path.abspath(__file__))
TC_REQ = 0.12          # streamwise t/c constraint


# --------------------------------------------------------------------------- polars per design
def tc_of(fn):
    """normal t/c of the 2D section from the file name (rae2822t132_* = 13.2 %, naca2412 = 12 %, rae2822 = 12.1 %)"""
    b = os.path.basename(fn).lower()
    m = re.search(r"t(\d{3})_", b)
    if m: return int(m.group(1)) / 1000.0
    m = re.match(r"naca\d\d(\d\d)", b)
    if m: return int(m.group(1)) / 100.0
    return 0.121 if b.startswith("rae2822") else 0.12


class PolarSet:
    """2D section polars (normal Mach, normal t/c) -> streamwise NL-VLM polar for a given LE sweep.

    For sweep L the strip needs the section normal to the LE at M_n = M cos L with t/c_n = 0.12/cos L
    (t/c >= 12 % streamwise, user decision). The polar family (same t/c) closest to t/c_n is used;
    within it, linear interpolation in Mach at M_e = M_n + (t/c_n - t/c_file) (Korn: equal
    M_DD + t/c at equal cl) if korn=True, else at M_n. Mach outside the family range is clamped and
    the mismatch is reported (info[...]['dM'])."""

    def __init__(self, files, mach, cache, korn=True, tc_req=TC_REQ):
        self.src = [(mach_of(f), tc_of(f), os.path.abspath(f)) for f in files]
        self.mach, self.cache, self.korn, self.tc_req = mach, cache, korn, tc_req
        self.info = {}
        os.makedirs(cache, exist_ok=True)

    def select(self, sweep):
        cL = math.cos(math.radians(sweep))
        Mn = self.mach * cL
        tcn = self.tc_req / cL if self.tc_req else None
        tcs = sorted({t for _, t, _ in self.src})
        tcf = min(tcs, key=lambda t: (abs(t - tcn), -t)) if tcn else min(tcs)
        fam = {m: f for m, t, f in self.src if t == tcf}
        dtc = (tcn - tcf) if (self.korn and tcn) else 0.0
        Me = Mn + dtc
        Ms = sorted(fam)
        dM = 0.0 if Ms[0] <= Me <= Ms[-1] else min(Ms, key=lambda m: abs(m - Me)) - Me
        return fam, Mn, dtc, tcn, tcf, dM

    def available(self, sweep, tol=0.0125):
        return abs(self.select(sweep)[5]) <= tol

    def file(self, sweep):
        key = round(sweep, 4)
        if key not in self.info:
            fam, Mn, dtc, tcn, tcf, dM = self.select(sweep)
            out = os.path.join(self.cache, "polar_L%07.4f.dat" % sweep)
            self.info[key] = build_streamwise_polar(fam, Mn, sweep, out, korn_dtc=dtc)
            self.info[key].update(tc_needed=tcn, tc_file=tcf, dM=dM)
        return self.info[key]["file"]


def scaled(d, b=None, S=None):
    """same chord ratios (cr:ck:ct) and crank station, new span and/or area"""
    b = d.b if b is None else b
    S = d.S if S is None else S
    k = (S / d.S) * (d.b / b)
    return d.copy(b=b, S=S, cr=d.cr * k, ct=d.ct * k)


def straight_taper(b, S, taper, sweep, etak=0.35, twk=0.0, twt=0.0, name=""):
    cr = 2.0 * S / (b * (1.0 + taper))
    return Design(b=b, S=S, sweep=sweep, etak=etak, cr=cr, ct=taper * cr, twk=twk, twt=twt, name=name)


# --------------------------------------------------------------------------- evaluations
def slim(r):
    if r is None:
        return None
    keep = ("alpha", "CL", "CDw", "CDp", "CDi", "CD", "L", "D", "Dw", "Dp", "Di", "oswald", "nflag",
            "margin", "eta_crit", "extrap_lo", "extrap_hi", "converged", "root_moment")
    return {k: r[k] for k in keep if k in r}


def eval_wing1(d, polars, mesh, eta_crit_max=None, full=False, coupling="course", ail_margin=None):
    """max lift at M 0.2 sea level: L_max = q S CL_max, CL_max by the critical-section method"""
    v = d.violations()
    out = dict(design=d.asdict(), feasible=False, reasons=list(v), obj=None, viol=float("inf"))
    if v:
        return out
    pf = polars.file(d.sweep)
    t = time.time()
    on, pts = onset_search(d, LOWSPEED, pf, ni=mesh[0], nj=mesh[1], coupling=coupling)
    out["time"] = time.time() - t
    out["npts"] = len(pts)
    if on is None:
        out["reasons"].append("no onset bracket")
        return out
    lv = on["last_valid"]
    out.update(CLmax=on["CL"], alpha_max=on["alpha"], eta_crit=on["eta_crit"],
               Lmax=LOWSPEED["q"] * d.S * on["CL"], extrap=bool(lv["extrap_hi"]), extrap_lo=bool(lv["extrap_lo"]),
               converged=bool(lv["converged"]), onset=slim(on))
    if out["extrap"]: out["reasons"].append("polar extrapolated above range")
    if not out["converged"]: out["reasons"].append("NL-VLM not converged")
    if eta_crit_max is not None and on["eta_crit"] > eta_crit_max + 1e-9:
        out["reasons"].append("stall outboard of eta %.2f" % eta_crit_max)
    # aileron region (eta >= 0.7): margin to stall onset when the first strip stalls
    eta, ae = np.array(lv["eta"]), np.array(lv["alpha_e"])
    out["ail_margin"] = float(lv["margin"] + ae.max() - ae[eta >= 0.7].max())
    if ail_margin is not None and out["ail_margin"] < ail_margin - 1e-9:
        out["reasons"].append("aileron margin < %.1f deg" % ail_margin)
    out["feasible"] = not out["reasons"]
    out["obj"] = -out["Lmax"] / 1000.0        # minimize -L [kN]
    # constraint violation measure (ranks infeasible designs so the search can leave an infeasible start)
    out["viol"] = (max(0.0, (ail_margin or 0.0) - out["ail_margin"]) + 10.0 * out["extrap"]
                   + 10.0 * (not out["converged"]))
    if full:
        out["onset_full"] = on
        out["sweep_pts"] = pts
        out["polar"] = polars.info[round(d.sweep, 4)]
    return out


def eval_wing2(d, polars, mesh, need13=True, full=False, coupling="course", gload=1.3, mmin=0.1):
    """min drag at M 0.78, 38 000 ft, W = 40 000 kg (iso-CL), no flagged strip at 1 g (and at 1.3 g)"""
    v = d.violations()
    out = dict(design=d.asdict(), feasible=False, reasons=list(v), obj=None, viol=float("inf"))
    if v:
        return out
    pf = polars.file(d.sweep)
    clc = WEIGHT / (CRUISE["q"] * d.S)
    t = time.time()
    with quiet():
        vl = make_vlm(d, CRUISE, pf, ni=mesh[0], nj=mesh[1], coupling=coupling)
        r1 = vl.isocl(clc, alpha0=2.0)
        r13 = vl.isocl(gload * clc, alpha0=r1["alpha"] + 1.0)
    out["time"] = time.time() - t
    out.update(CLcruise=clc, D=r1["D"], cruise=slim(r1), g13=slim(r13),
               margin=r1["margin"], margin13=r13["margin"],
               LD=WEIGHT / r1["D"], extrap=bool(r1["extrap_hi"]), extrap_lo=bool(r1["extrap_lo"]),
               )
    # margins required >= mmin [deg] (robustness to the VLM mesh: the fine mesh moves the margin by ~0.01-0.02 deg)
    if r1["nflag"] > 0 or r1["margin"] < mmin: out["reasons"].append("buffet at 1 g")
    if need13 and (r13["nflag"] > 0 or r13["margin"] < mmin): out["reasons"].append("buffet at %.2f g" % gload)
    if out["extrap"]: out["reasons"].append("polar extrapolated above range")
    if not r1["converged"] or r1.get("isocl_failed"): out["reasons"].append("NL-VLM not converged")
    out["feasible"] = not out["reasons"]
    out["obj"] = r1["D"] / 1000.0             # kN
    out["viol"] = (max(0.0, mmin - r1["margin"]) + (max(0.0, mmin - r13["margin"]) if need13 else 0.0)
                   + 10.0 * out["extrap"] + 10.0 * (not r1["converged"]))
    if full:
        out["cruise_full"], out["g13_full"] = r1, r13
        out["polar"] = polars.info[round(d.sweep, 4)]
    return out


# --------------------------------------------------------------------------- search
class Recorder:
    def best(self):
        b = None
        for r in self.hist:
            if better(r, b): b = r
        return b

    def __init__(self, evaluate):
        self.evaluate, self.hist, self.cache = evaluate, [], {}

    def __call__(self, d, stage, note=""):
        key = tuple(round(getattr(d, k), 6) for k in Design.keys)
        if key in self.cache:                      # already evaluated: not re-run, not re-counted
            return self.cache[key]
        r = self.evaluate(d)
        self.cache[key] = r
        r.update(stage=stage, note=note, n=len(self.hist))
        self.hist.append(r)
        o = "%.4f" % r["obj"] if r["obj"] is not None else "  --  "
        print("  [%3d] %-8s %-16s obj=%s %s %s" % (r["n"], stage, note, o, "ok " if r["feasible"] else "INF",
                                                 ",".join(r["reasons"])), flush=True)
        return r


def better(a, b):
    """a better than b (both results); feasibility first"""
    if b is None: return a["obj"] is not None
    if a["obj"] is None: return False
    if b["obj"] is None: return True
    if a["feasible"] != b["feasible"]: return a["feasible"]
    if not a["feasible"] and abs(a["viol"] - b["viol"]) > 1e-6:
        return a["viol"] < b["viol"]              # both infeasible: smaller violation first
    return a["obj"] < b["obj"] - 1e-6


def score(r, K):
    """penalized objective used to rank the sizing sweeps: obj + K * (constraint violation)"""
    if r is None or r["obj"] is None or math.isinf(r["viol"]):
        return float("inf")
    return r["obj"] + K * r["viol"]


def sweep1d(rec, d0, var, values, stage, make, K):
    """one-at-a-time sweep from d0 (d0 itself included): returns best design by penalized objective"""
    r0 = rec(d0, stage, "start")
    x0 = (d0.ct / d0.cr) if var == "taper" else getattr(d0, var)
    if [var, float(x0)] not in r0.setdefault("sweeps", []):
        r0["sweeps"].append([var, float(x0)])
    res, bestd, bs = [], d0, score(r0, K)
    for x in values:
        d = make(d0, x)
        r = rec(d, stage, "%s=%.3f" % (var, x))
        r.setdefault("sweeps", []).append([var, float(x)])
        res.append(r)
        if score(r, K) < bs - 1e-9:
            bs, bestd = score(r, K), d
    return bestd, bs, res


def compass(rec, d0, r0, vars_, steps, minsteps, bounds, stage="shape", max_evals=400):
    """coordinate pattern search: try +step then -step on each variable, accept feasible
    improvements (and repeat the successful move once), halve all steps when a full cycle fails"""
    d, best = d0, r0
    steps = dict(steps)
    n0 = len(rec.hist)
    while len(rec.hist) - n0 < max_evals:
        improved = False
        for v in vars_:
            for sgn in (+1, -1):
                x = getattr(d, v) + sgn * steps[v]
                lo, hi = bounds[v]
                if x < lo - 1e-9 or x > hi + 1e-9:
                    continue
                dn = d.copy(**{v: x})
                r = rec(dn, stage, "%s%+.3f" % (v, sgn * steps[v]))
                if better(r, best):
                    d, best, improved = dn, r, True
                    # pattern move: try one more step in the same direction
                    x2 = x + sgn * steps[v]
                    if lo - 1e-9 <= x2 <= hi + 1e-9:
                        dn2 = d.copy(**{v: x2})
                        r2 = rec(dn2, stage, "%s%+.3f" % (v, 2 * sgn * steps[v]))
                        if better(r2, best):
                            d, best = dn2, r2
                    break
        if not improved:
            if all(steps[v] <= minsteps[v] + 1e-12 for v in vars_):
                break
            for v in vars_:
                steps[v] = max(minsteps[v], steps[v] / 2.0)
            print("  steps halved:", {k: round(s, 4) for k, s in steps.items()}, flush=True)
    return d, best


# --------------------------------------------------------------------------- wing 1
def run_wing1(args):
    out_dir = os.path.join(HERE, "runs", args.tag); os.makedirs(out_dir, exist_ok=True)
    polars = PolarSet(args.polar, LOWSPEED["mach"], os.path.join(out_dir, "polars_w1"), korn=False)  # low speed: no Korn
    mesh = tuple(args.mesh)
    eta_max = None if args.eta_crit_max <= 0 else args.eta_crit_max
    am = None if args.ail_margin <= 0 else args.ail_margin
    rec = Recorder(lambda d: eval_wing1(d, polars, mesh, eta_crit_max=eta_max, coupling=args.coupling, ail_margin=am))
    t0 = time.time()
    print("WING 1 (max lift, M 0.2 sea level), polars:", args.polar, "mesh", mesh)
    d0 = straight_taper(20.0, 60.0, 0.3, 25.0, name="baseline")
    r0 = rec(d0, "baseline")
    # stage 1: sizing
    K = 50.0   # kN per deg of aileron-margin shortfall (ranking of the sizing sweeps only)
    d, _, _ = sweep1d(rec, d0, "S", [50, 55, 65, 70, 75], "S", lambda d, x: scaled(d, S=x), K)
    d, _, _ = sweep1d(rec, d, "sweep", [20, 15, 10, 5, 0], "sweep", lambda d, x: d.copy(sweep=x), K)
    d, _, _ = sweep1d(rec, d, "b", [16, 18, 21, 22, 23, 24, 25], "b", lambda d, x: scaled(d, b=x), K)
    d, _, _ = sweep1d(rec, d, "taper", [0.2, 0.4, 0.5, 0.6, 0.7, 0.8, 1.0], "taper",
                      lambda d, x: straight_taper(d.b, d.S, x, d.sweep, etak=d.etak), K)
    d, _, _ = sweep1d(rec, d, "twt", [-1, -2, -3, -4, -5, -6], "twist",
                      lambda d, x: d.copy(twk=x * d.etak, twt=x), K)
    best = rec(d, "twist", "start")
    # stage 2: compass search on span, area, chords and twist (feasibility first)
    vars_ = ["b", "S", "cr", "ct", "etak", "twk", "twt"]
    steps = dict(b=1.0, S=2.0, cr=0.4, ct=0.3, etak=0.1, twk=1.0, twt=1.0)
    mins = dict(b=0.0625, S=0.125, cr=0.025, ct=0.02, etak=0.0125, twk=0.0625, twt=0.0625)
    bounds = dict(b=(10.0, 25.0), S=(40.0, 75.0), cr=(2.5, 9.0), ct=(0.5, 5.0), etak=(0.15, 0.7),
                  twk=(-6.0, 4.0), twt=(-8.0, 4.0))
    d, best = compass(rec, d, best, vars_, steps, mins, bounds, max_evals=args.max_evals)
    d.name = "final"
    print("final:", d.label(), "Lmax %.1f kN CLmax %.4f" % (best["Lmax"] / 1e3, best["CLmax"]))
    final = eval_wing1(d, polars, mesh, eta_crit_max=eta_max, full=True, coupling=args.coupling, ail_margin=am)
    base = eval_wing1(d0, polars, mesh, eta_crit_max=eta_max, full=True, coupling=args.coupling, ail_margin=am)
    res = dict(wing=1, tag=args.tag, polars=[os.path.relpath(p, HERE) for p in args.polar], mesh=mesh,
               eta_crit_max=eta_max, ail_margin=am, history=rec.hist, final=final, baseline=base,
               final_design=d.asdict(), baseline_design=d0.asdict(), time=time.time() - t0,
               flight=LOWSPEED)
    res["coupling"] = args.coupling
    with open(os.path.join(out_dir, (args.out or "wing1") + ".json"), "w") as f:
        json.dump(res, f, indent=1, default=float)
    print("wing 1 done in %.0f s, %d evaluations" % (res["time"], len(rec.hist)))
    return res


# --------------------------------------------------------------------------- wing 2
def run_wing2(args):
    out_dir = os.path.join(HERE, "runs", args.tag); os.makedirs(out_dir, exist_ok=True)
    polars = PolarSet(args.polar, CRUISE["mach"], os.path.join(out_dir, "polars_w2"),
                      korn=True, tc_req=TC_REQ if args.tc == "streamwise" else None)
    mesh = tuple(args.mesh)
    need13 = not args.no13g
    rec = Recorder(lambda d: eval_wing2(d, polars, mesh, need13=need13, coupling=args.coupling, gload=args.gload, mmin=args.margin_min))
    t0 = time.time()
    print("WING 2 (min drag, M 0.78, 38 000 ft, 40 t), polars:", args.polar, "mesh", mesh,
          "t/c convention", args.tc, "1.3 g constraint", need13)
    d0 = straight_taper(20.0, 70.0, 0.3, args.base_sweep, name="baseline")
    r0 = rec(d0, "baseline")
    d = d0
    K = 5.0    # kN per deg of buffet-margin deficit (ranking of the sizing sweeps only)
    # sweep study: only sweeps for which a section polar exists at M cos L (and t/c 0.12/cos L)
    Ls = [x for x in np.arange(0.0, 25.01, 2.5) if x != d0.sweep and polars.available(x, tol=args.sweep_tol)]
    print("  sweeps with a polar:", Ls, flush=True)
    if Ls:
        d, _, _ = sweep1d(rec, d, "sweep", Ls, "sweep", lambda d, x: d.copy(sweep=x), K)
    d, _, _ = sweep1d(rec, d, "b", [18, 21, 22, 23, 24, 25], "b", lambda d, x: scaled(d, b=x), K)
    d, _, _ = sweep1d(rec, d, "S", [55, 60, 62.5, 65, 67.5, 72.5, 75], "S", lambda d, x: scaled(d, S=x), K)
    d, _, _ = sweep1d(rec, d, "taper", [0.2, 0.25, 0.35, 0.4, 0.5, 0.6], "taper",
                      lambda d, x: straight_taper(d.b, d.S, x, d.sweep, etak=d.etak), K)
    d, _, _ = sweep1d(rec, d, "twt", [-1, -2, -3, -4, -5], "twist",
                      lambda d, x: d.copy(twk=x * d.etak, twt=x), K)
    best = rec(d, "twist", "start")
    vars_ = ["b", "S", "cr", "ct", "etak", "twk", "twt"]
    steps = dict(b=1.0, S=2.0, cr=0.4, ct=0.2, etak=0.1, twk=1.0, twt=1.0)
    mins = dict(b=0.0625, S=0.125, cr=0.025, ct=0.0125, etak=0.0125, twk=0.0625, twt=0.0625)
    bounds = dict(b=(10.0, 25.0), S=(40.0, 75.0), cr=(2.5, 9.0), ct=(0.5, 4.0), etak=(0.15, 0.7),
                  twk=(-6.0, 4.0), twt=(-8.0, 4.0))
    d, best = compass(rec, d, best, vars_, steps, mins, bounds, max_evals=args.max_evals)
    d.name = "final"
    print("final:", d.label(), "D %.1f N" % best["D"])
    final = eval_wing2(d, polars, mesh, need13=need13, full=True, coupling=args.coupling, gload=args.gload, mmin=args.margin_min)
    base = eval_wing2(d0, polars, mesh, need13=need13, full=True, coupling=args.coupling, gload=args.gload, mmin=args.margin_min)
    res = dict(wing=2, tag=args.tag, polars=[os.path.relpath(p, HERE) for p in args.polar], mesh=mesh,
               tc=args.tc, need13=need13, gload=args.gload, margin_min=args.margin_min, history=rec.hist, final=final,
               baseline=base, final_design=d.asdict(), baseline_design=d0.asdict(),
               time=time.time() - t0, flight=CRUISE, weight=WEIGHT)
    res["coupling"] = args.coupling
    with open(os.path.join(out_dir, (args.out or "wing2") + ".json"), "w") as f:
        json.dump(res, f, indent=1, default=float)
    print("wing 2 done in %.0f s, %d evaluations" % (res["time"], len(rec.hist)))
    return res


def parser():
    p = argparse.ArgumentParser()
    p.add_argument("wing", choices=["wing1", "wing2"])
    p.add_argument("--polar", action="append", required=True, help="2D polar file(s), Mach read from _M<x.xx>")
    p.add_argument("--tag", default="test")
    p.add_argument("--mesh", type=int, nargs=2, default=[4, 25])
    p.add_argument("--max-evals", type=int, default=400)
    p.add_argument("--eta-crit-max", type=float, default=0.0, help="wing 1: require first stall inboard of this eta (0 = off)")
    p.add_argument("--ail-margin", type=float, default=1.0,
                   help="wing 1: stall margin [deg] required on the aileron region eta >= 0.7 when the first strip stalls (0 = off)")
    p.add_argument("--tc", choices=["streamwise", "normal"], default="streamwise",
                   help="wing 2: t/c >= 12 %% streamwise (Korn Mach shift of the polar) or normal to the LE")
    p.add_argument("--base-sweep", type=float, default=0.0, help="wing 2 baseline LE sweep (0: rae2822 M0.78 polar)")
    p.add_argument("--coupling", choices=["course", "slides"], default="slides",
                   help="course vlm.py (2 pi) or slide-consistent (2 pi cos L, = nlvlm/vlm_slides.py)")
    p.add_argument("--out", default=None, help="output json name (default wing1/wing2)")
    p.add_argument("--no13g", action="store_true", help="wing 2: drop the manoeuvre buffet constraint")
    p.add_argument("--margin-min", type=float, default=0.1, help="wing 2: required buffet margin [deg] at 1 g and at g_req")
    p.add_argument("--gload", type=float, default=1.3, help="wing 2: load factor of the buffet constraint (WD s.34: 1.3)")
    p.add_argument("--sweep-tol", type=float, default=0.0125,
                   help="wing 2 sweep study: max Mach clamping of the polar for a sweep to be tried (0 = only sweeps "
                        "whose polar is interpolated inside the tabulated Mach range)")
    return p


if __name__ == "__main__":
    a = parser().parse_args()
    (run_wing1 if a.wing == "wing1" else run_wing2)(a)
