"""Run the HW2 Euler solver (HW2/build/Release/euler.exe) and post-process one run.

Main method of HW2 (report.tex): second-order Roe + MUSCL / Hemker-Koren (eps = (5h)^3), extrapolated
wall pressure, implicit BDF1 + Jacobian-free GMRES (SGS preconditioner), CFL 1 -> 1e8 (SER ramp),
FMG start, residual drop 1e-10. Chord 1, moment about (0.25, 0).

Note: the euler.exe build in HW2/build/Release (13 Nov) predates the fixed-CL, limiter, summary and
farfield_vortex keys of the current HW2 source, so fixed CL is done here by a secant on alpha over
separate runs (fixed_cl()). It reproduces the HW2 report numbers (M 0.5, alpha 1.25, 129x129:
CL 0.17762119, CD 0.00166278, CM -0.00208267).
"""
import os
import re
import subprocess
import time
import json
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OWN = os.path.dirname(HERE)
EXE = os.path.abspath(os.path.join(OWN, "..", "..", "..", "HW2", "build", "Release", "euler.exe"))
MESH_DIR = os.path.join(OWN, "mesh")
RUNS = os.path.join(OWN, "runs")
GAMMA = 1.4

# GMRES restart 100 / 400 iterations (HW2 report: m = 150-200, 400-800 inner iterations on the finest grids):
# with the example.txt values (30 / 60) GMRES broke down at high CFL on this grid (lin. rel. res 0.7-1.0, the
# residual froze at a drop of 1e-4 - 5e-4 with wrong forces, e.g. M 0.74 CL 0.5975 instead of 0.6000).
BASE = dict(order=2, scheme="bdf1", linear_solver="gmres", cfl0=1, cfl_max=1e8, gmres_restart=100,
            gmres_max_iter=400, gmres_rtol=1e-3, limiter_k=5, wall_pressure="extrapolated", max_iter=100,
            tol=1e-10, fmg_levels=3, fmg_tol=1e-6, chord=1.0, xref=0.25, yref=0.0, print_every=1)
BASE_STRICT = dict(BASE)
# Convergence: the solver runs to a residual drop of 1e-10 (HW2 main method); a run is accepted at a drop
# <= 1e-6 with CL and CD steady to 1e-5 over the last 10 iterations (user rule, 25 Nov).
# A run whose residual does not decrease over 50 iterations (best drop of the last 50 iterations not 2x below
# the best before them) is stopped as stalled and retried with the convergence keys of LADDER; if nothing
# reaches 1e-8, the attempt with the lowest final drop is kept and flagged (converged = "stalled").
DROP_OK = 1e-6     # user rule (25 Nov): accepted at a drop <= 1e-6 if the forces are converged:
FORCE_TOL = 1e-5   # CL and CD vary by less than FORCE_TOL over the last FORCE_WINDOW iterations
FORCE_WINDOW = 10
STALL_WINDOW = 50
WALL_CAP = 3600.0
# Stall test on M 0.70, alpha 1.5 (runs/stalltest_*): default keys stall at a drop of 4e-5, gmres_restart 60 /
# gmres_max_iter 200 / cfl_max 1e5 at 3.3e-5, gmres_max_iter 200 / cfl_max 1e3 / max_change 0.2 at 2.6e-5 (best),
# all with CL steady to 1e-5. Agent C converged the same kind of stall (NACA 2412, 513) with cfl_max = 1e4.
# Retries (settings that converged agent C's stalls on 513): cfl_max 1e4 (stall-killed like the first attempt),
# then gmres_max_iter 400 / gmres_restart 100 / cfl_max 1e4 run to RETRY_MAX_ITER without a stall kill (it
# writes its surface file); the attempt with a surface file and the lowest drop is kept and flagged.
# User decision (25 Nov): at most ONE retry, with cfl_max 1e4 (run to RETRY_MAX_ITER, no stall kill, so it
# writes its surface file); if it still stalls above 1e-6 the point is kept (forces steady) and flagged.
LADDER = [
    {},
    dict(cfl_max=1e4),
]
RETRY_MAX_ITER = 150  # the last retry is not killed on a stall: it ends at this cap and writes its surface file
LOG = os.path.join(RUNS, "campaign_log.txt")


def log_line(msg):
    with open(LOG, "a") as f:
        f.write(time.strftime("%H:%M:%S ") + msg + "\n")


def mis_from_cp(cp, mach):
    """Isentropic Mach from Cp: p/p_inf = 1 + gamma/2 M^2 Cp, p0 constant."""
    pr = 1.0 + 0.5 * GAMMA * mach**2 * np.asarray(cp)
    pr = np.maximum(pr, 1e-12)
    t0 = 1.0 + 0.5 * (GAMMA - 1.0) * mach**2
    return np.sqrt(np.maximum(2.0 / (GAMMA - 1.0) * (t0 * pr ** (-(GAMMA - 1.0) / GAMMA) - 1.0), 0.0))


def cp_star(mach):
    t0 = 1.0 + 0.5 * (GAMMA - 1.0) * mach**2
    return 2.0 / (GAMMA * mach**2) * ((t0 / (0.5 * (GAMMA + 1.0))) ** (GAMMA / (GAMMA - 1.0)) - 1.0)


def read_surface(path):
    data = []
    with open(path) as f:
        for line in f:
            p = line.split()
            if len(p) < 4:
                continue
            try:
                data.append([float(v) for v in p[:4]])
            except ValueError:
                continue
    return np.array(data)  # x/c, y/c, Cp, p ; order TE -> lower -> LE -> upper -> TE


def run_name(mach, alpha):
    return f"M{mach:.3f}_a{alpha:+.4f}"


def _history(d):
    h = os.path.join(d, "history.dat")
    rows = []
    if os.path.exists(h):
        for l in open(h):
            p = l.split()
            if len(p) >= 6 and not l.startswith("#"):
                try:
                    rows.append([float(v) for v in p[:7]])
                except ValueError:
                    pass
    return rows


def _run_once(d, kv, kill_on_stall=True):
    """Run euler.exe in d with the settings kv; stop it if the residual stalls (kill_on_stall; a killed run
    writes no surface file). Returns a result dict."""
    for old in ("history.dat", "surface.dat", "field.dat", "log.txt"):
        if os.path.exists(os.path.join(d, old)):
            os.remove(os.path.join(d, old))  # never read a previous run's history
    with open(os.path.join(d, "case.txt"), "w") as f:
        for k, v in kv.items():
            f.write(f"{k} = {v}\n")
    t0 = time.perf_counter()
    stalled = False
    with open(os.path.join(d, "log.txt"), "w") as log:
        p = subprocess.Popen([EXE, "case.txt"], cwd=d, stdout=log, stderr=subprocess.STDOUT)
        while p.poll() is None:
            time.sleep(3)
            rows = _history(d)
            n = len(rows)
            if kill_on_stall and n >= STALL_WINDOW + 30:
                drops = [r[2] for r in rows]
                if min(drops[-STALL_WINDOW:]) > 0.5 * min(drops[:-STALL_WINDOW]) and min(drops) > DROP_OK:
                    stalled = True
            if stalled or time.perf_counter() - t0 > WALL_CAP:
                stalled = True
                p.kill()
                p.wait()
                break
        rc = p.returncode
    wall = time.perf_counter() - t0
    txt = open(os.path.join(d, "log.txt")).read()
    m = re.search(r"CL = ([-\d.eE+]+)\s+CD = ([-\d.eE+]+)\s+CM = ([-\d.eE+]+)", txt)
    conv = None if "not converged" in txt else re.search(
        r"converged \(([^)]*)\) after (\d+) iterations, ([\d.]+) s.*?drop ([\d.eE+-]+)\)", txt)
    fmg = sum(float(x) for x in re.findall(r"FMG start: .*?, ([\d.]+) s,", txt))
    r = dict(rc=rc, wall_s=round(wall, 2), fmg_s=round(fmg, 2), threads=kv["threads"])
    rows = _history(d)
    if len(rows) >= FORCE_WINDOW:
        w = rows[-FORCE_WINDOW:]
        r["force_var"] = max(max(x[3] for x in w) - min(x[3] for x in w), max(x[4] for x in w) - min(x[4] for x in w))
    if m and conv:
        r.update(cl=float(m.group(1)), cd=float(m.group(2)), cm=float(m.group(3)),
                 converged="residual" if conv.group(1).startswith("residual") else "cauchy",
                 iterations=int(conv.group(2)), drop=float(conv.group(4)))
    elif rows:
        last = rows[-1]  # stopped or iteration limit: forces of the last iteration (surface of the last output)
        r.update(cl=last[3], cd=last[4], cm=last[5], iterations=int(last[0]), drop=last[2],
                 converged="stalled" if stalled else "iteration limit", min_drop=min(x[2] for x in rows))
    # final user rule (25 Nov 02:00): accepted if the residual converged, or if the forces are converged
    # (CL and CD vary by < 1e-5 over the last 10 iterations) whatever the final drop (stalled residual)
    r["accepted_attempt"] = bool(r.get("converged") == "residual" or r.get("force_var", 1.0) < FORCE_TOL)
    return r


def _surface_data(r, d, mach):
    s = os.path.join(d, "surface.dat")
    if not os.path.exists(s):
        return
    sd = read_surface(s)
    mis = mis_from_cp(sd[:, 2], mach)
    k = int(np.argmax(mis))
    r.update(mis_max=float(mis[k]), x_mis_max=float(sd[k, 0]), y_mis_max=float(sd[k, 1]),
             cp_min=float(sd[:, 2].min()))
    ile = int(np.argmin(sd[:, 0]))  # upper / lower surface split at the LE (min x)
    r.update(mis_max_upper=float(mis[ile:].max()), mis_max_lower=float(mis[:ile + 1].max()))
    # Valarezo pressure difference: Cp_TE (mean of the two faces next to the TE) - Cp_peak
    r.update(cp_te=float(0.5 * (sd[0, 2] + sd[-1, 2])),
             dcp_valarezo=float(0.5 * (sd[0, 2] + sd[-1, 2]) - sd[:, 2].min()))


def run_case(mesh, mach, alpha, group, threads=2, field=False, extra=None, force=False, ladder=True):
    """One Euler run in runs/<group>/<mesh>/<name>/ (retries in try1/, try2/). Returns a dict of results
    (cached in result.json; "dir" is the folder of the attempt kept)."""
    mesh_name = os.path.splitext(os.path.basename(mesh))[0]
    d0 = os.path.join(RUNS, group, mesh_name, run_name(mach, alpha))
    os.makedirs(d0, exist_ok=True)
    res_file = os.path.join(d0, "result.json")
    tries = []
    best = None
    done_keys = []
    if os.path.exists(res_file) and not force:
        with open(res_file) as f:
            old = json.load(f)
        done_keys = [t.get("keys", {}) for t in old.get("tries", [])]
        if old.get("accepted") or not ladder or all(
                {k: float(v) for k, v in keys.items()} in
                [{k: float(v) for k, v in dk.items()} for dk in done_keys] for keys in LADDER):
            return old
        # stalled run and the ladder has new keys: resume with the untried attempts only
        tries, best = old["tries"], old
        log_line(f"resume stalled {group}/{mesh_name}/{run_name(mach, alpha)} with untried keys")
    norm = [{k: float(v) for k, v in dk.items()} for dk in done_keys]
    for k, keys in enumerate(LADDER if ladder else [{}]):
        if {kk: float(v) for kk, v in keys.items()} in norm:
            continue
        d = d0 if not tries else os.path.join(d0, f"try{len(tries)}")  # never overwrite a kept attempt
        os.makedirs(d, exist_ok=True)
        kv = dict(BASE)
        if extra:
            kv.update(extra)
        kv.update(keys)
        last = k == len(LADDER) - 1 or not ladder
        if last and k > 0:
            kv["max_iter"] = RETRY_MAX_ITER  # last retry runs to its cap (no kill) so it writes the surface file
        kv.update(mesh=os.path.relpath(os.path.join(MESH_DIR, mesh), d).replace("\\", "/"), mach=mach,
                  alpha=f"{alpha:.6f}", threads=threads, history="history.dat", surface="surface.dat",
                  field="field.dat" if field else "none")
        r = _run_once(d, kv, kill_on_stall=False)  # max_iter 100: a stalled run ends there with its surface file
        r.update(mesh=mesh_name, mach=mach, alpha=alpha, attempt=k, keys=keys,
                 dir=os.path.relpath(d, OWN).replace("\\", "/"))
        _surface_data(r, d, mach)
        tries.append({x: r.get(x) for x in ("attempt", "keys", "converged", "iterations", "drop", "wall_s", "cl", "cd")})
        # keep the attempt with a surface file and the lowest final drop
        def score(x):
            return ("mis_max" not in x, x.get("drop", 1.0))
        if "cl" in r and (best is None or score(r) < score(best)):
            best = r
        if r.get("accepted_attempt"):
            break
    best = dict(best)
    best["tries"] = tries
    best["wall_s"] = round(sum(t["wall_s"] for t in tries), 2)  # total wall time of all attempts
    best["accepted"] = bool(best.get("accepted_attempt"))
    if not best["accepted"]:
        best["converged"] = "stalled"
    with open(res_file, "w") as f:
        json.dump(best, f, indent=1)
    log_line(f"run {group}/{mesh_name}/{run_name(mach, alpha)}: CL {best.get('cl', float('nan')):.5f} "
             f"CD {best.get('cd', float('nan')):.6f} Mis {best.get('mis_max_upper', float('nan')):.3f} "
             f"{best['converged']} drop {best.get('drop', float('nan')):.1e} attempts {len(tries)} "
             f"{best['wall_s']:.0f} s")
    return best


def fixed_cl(mesh, mach, cl_target, alpha0, slope=0.12, group="fixedcl", threads=2, tol=2e-4, max_runs=8):
    """Secant on alpha (separate converged runs) until |CL - target| < tol; then CD, Mis_max, CM,
    alpha are interpolated linearly to the target between the two closest runs."""
    pts = []
    a = alpha0
    for _ in range(max_runs):
        r = run_case(mesh, mach, round(a, 4), group, threads)
        pts.append(r)
        if abs(r["cl"] - cl_target) < tol:
            break
        if len(pts) == 1:
            a = a + (cl_target - r["cl"]) / slope
        else:
            p1, p2 = pts[-2], pts[-1]
            s = (p2["cl"] - p1["cl"]) / (p2["alpha"] - p1["alpha"]) if p2["alpha"] != p1["alpha"] else slope
            if s <= 0.02:
                s = slope
            a = p2["alpha"] + (cl_target - p2["cl"]) / s
            a = float(np.clip(a, p2["alpha"] - 2.0, p2["alpha"] + 2.0))
    pts_sorted = sorted(pts, key=lambda p: abs(p["cl"] - cl_target))
    p1, p2 = pts_sorted[0], pts_sorted[1] if len(pts_sorted) > 1 else pts_sorted[0]
    out = dict(mach=mach, cl=cl_target, runs=len(pts), wall_s=round(sum(p["wall_s"] for p in pts), 1),
               closest_dir=p1["dir"], converged=all(p.get("accepted") for p in (p1, p2)),
               cl_err_closest=p1["cl"] - cl_target)
    for k in ("alpha", "cd", "cm", "mis_max", "mis_max_upper", "x_mis_max"):
        if p2 is p1 or p2["cl"] == p1["cl"]:
            out[k] = p1[k]
        else:
            w = (cl_target - p1["cl"]) / (p2["cl"] - p1["cl"])
            out[k] = p1[k] + w * (p2[k] - p1[k])
    out["x_mis_max"] = p1["x_mis_max"]
    return out, pts
