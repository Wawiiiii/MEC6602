"""Post-processing of the RAE 2822 Euler campaign: criteria, shared polars, figures, tables.

    py -3.11 post.py        (after campaign.py; uses the cached runs/<group>/<mesh>/<case>/result.json)

Criteria (HW3/notes/METHODS.md, slides W9):
  buffet onset   : max isentropic Mach on the upper surface (from Cp) = 1.3 (W9 s.55), linear interpolation
  Valarezo       : Cp_TE - Cp_peak = 14 at M 0.2 (W9 s.58), linear interpolation
  drag rise      : Korn M_DD = kappa_A - CL/10 - t/c, kappa_A = 0.95 (supercritical) (W9 s.40);
                   dCD/dM = 0.1; CD = CD0 + 20 counts with CD0 = mean CD of the M 0.60-0.64 points (W9 s.42)
Polar files (NL-VLM format, W9 s.73): header 'aoa cl cd buffet/stall', rows 'aoa cl cd flag', alpha
ascending, flag 1 at and beyond the onset; a row interpolated at the onset angle (flag 1) is inserted so
the NL-VLM onset (first flagged tabulated angle) is the computed one, not the next 0.5 deg point.
"""
import glob
import json
import os

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import run_lib as rl

OWN = rl.OWN
HW3 = os.path.dirname(os.path.dirname(OWN))
FIG = os.path.join(OWN, "figures")
POL = os.path.join(HW3, "polars")
TC = 0.1211
KAPPA = 0.95
CL_T = 0.6
MIS_BUF = 1.3
DCP_VAL = 14.0
BUF = "mis_foot"   # main buffet criterion: M_is at the shock foot (W9 s.55); "mis_max_upper" = max M_is (also reported)
C1, C2, C3, C4, C5 = "#1f4e9c", "#c0392b", "#2e8b57", "#d68910", "#6c3483"
plt.rcParams.update({"font.size": 9, "axes.grid": True, "grid.alpha": 0.3, "savefig.dpi": 200,
                     "figure.dpi": 100, "legend.frameon": False})


def shock_foot(r):
    """Upper surface: shock = steepest drop of the isentropic Mach over 3 faces (x/c 0.005-0.98);
    shock-foot Mach = max M_is in the 8 faces upstream of it. Adds mis_foot, x_shock, dmis_shock."""
    sd = surface(r)
    ile = int(np.argmin(sd[:, 0]))
    up = sd[ile:]
    x, mis = up[:, 0], rl.mis_from_cp(up[:, 2], r["mach"])
    dm = mis[3:] - mis[:-3]
    ok = (x[:-3] > 0.005) & (x[:-3] < 0.98)
    i = int(np.argmin(np.where(ok, dm, np.inf)))
    j0 = max(i - 8, 0)
    k = j0 + int(np.argmax(mis[j0:i + 2]))
    r.update(mis_foot=float(mis[k]), x_shock=float(x[i + 1]), dmis_shock=float(-dm[i]),
             x_mis_upper=float(x[int(np.argmax(mis))]))
    if mis.max() < 1.0 or -dm[i] < 0.15:
        # subcritical, or a supersonic pocket closed without a shock (M_is drop < 0.15 over 3 faces): the foot
        # value is the max M_is (continuous for the interpolation)
        r.update(mis_foot=float(mis.max()), x_shock=None, dmis_shock=0.0)
    return r


def load_group(group, mesh="rae2822_513x257"):
    res = [json.load(open(f)) for f in glob.glob(os.path.join(rl.RUNS, group, mesh, "*", "result.json"))]
    res = [shock_foot(r) for r in res if "cl" in r and os.path.exists(os.path.join(OWN, r["dir"], "surface.dat"))]
    for r in res:  # final acceptance rule: residual converged, or forces steady (< 1e-5 over 10 its)
        rows = rl._history(os.path.join(OWN, r["dir"]))
        if len(rows) >= 10:
            w = rows[-10:]
            r["dcl10"] = max(x[3] for x in w) - min(x[3] for x in w)
            r["dcd10"] = max(x[4] for x in w) - min(x[4] for x in w)
        r["stalled"] = r.get("converged") != "residual"
        r["accepted"] = (not r["stalled"]) or max(r.get("dcl10", 1), r.get("dcd10", 1)) < 1e-5
    return sorted(res, key=lambda r: (r["mach"], r["alpha"]))


def fixedcl_from_runs(mesh="rae2822_513x257"):
    """CL = 0.6 values per Mach: linear interpolation in CL between the two runs closest to the target."""
    runs = load_group("fixedcl", mesh)
    out = []
    for M in sorted(set(r["mach"] for r in runs)):
        allp = [r for r in runs if r["mach"] == M]
        acc = [r for r in allp if r.get("accepted")]
        use = acc if len(acc) >= 2 or (len(acc) == 1 and abs(acc[0]["cl"] - CL_T) < 2e-3) else allp
        pts = sorted(use, key=lambda r: abs(r["cl"] - CL_T))
        p1 = pts[0]
        # second point: the closest one on the other side of the target (bracketing), else the next closest
        other = [r for r in pts[1:] if (r["cl"] - CL_T) * (p1["cl"] - CL_T) < 0]
        p2 = other[0] if other else (pts[1] if len(pts) > 1 else pts[0])
        w = 0.0 if p2["cl"] == p1["cl"] else (CL_T - p1["cl"]) / (p2["cl"] - p1["cl"])
        row = dict(mach=M, runs=len(pts), wall_s=sum(p["wall_s"] for p in pts), closest_dir=p1["dir"],
                   cl_err_closest=p1["cl"] - CL_T,
                   converged=all(p.get("accepted") for p in (p1, p2)),
                   worst_drop=max(p.get("drop", 1.0) for p in (p1, p2)))
        for k in ("alpha", "cd", "cm", "mis_max_upper", "mis_foot", "x_shock"):
            if p1[k] is None or p2[k] is None:
                row[k] = p1[k]
            else:
                row[k] = p1[k] + w * (p2[k] - p1[k])
        out.append(row)
    return out


def crossing(x, y, level):
    """First x where y crosses level going up (linear interpolation), None if never."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    for i in range(1, len(x)):
        if y[i - 1] < level <= y[i]:
            return float(x[i - 1] + (level - y[i - 1]) * (x[i] - x[i - 1]) / (y[i] - y[i - 1]))
    return None


def interp_at(x, y, x0):
    return float(np.interp(x0, x, y))


def surface(r):
    return rl.read_surface(os.path.join(OWN, r["dir"], "surface.dat"))


def write_polar(name, res, onset, kind, note):
    a = np.array([r["alpha"] for r in res])
    cl = np.array([r["cl"] for r in res])
    cd = np.array([r["cd"] for r in res])
    rows = [(ai, ci, di, int(onset is not None and ai >= onset - 1e-9)) for ai, ci, di in zip(a, cl, cd)]
    if onset is not None and not np.any(np.isclose(a, onset, atol=1e-4)):
        rows.append((onset, interp_at(a, cl, onset), interp_at(a, cd, onset), 1))
    rows.sort()
    path = os.path.join(POL, name)
    with open(path, "w") as f:
        f.write("aoa cl cd buffet/stall\n")
        for ai, ci, di, fl in rows:
            f.write(f"{ai:.4f} {ci:.12e} {di:.12e} {fl}\n")
    with open(path.replace(".dat", "_README.txt"), "w") as f:
        f.write(note + "\n")
    return path


def polar_summary(res, mach):
    a = np.array([r["alpha"] for r in res])
    cl = np.array([r["cl"] for r in res])
    mis = np.array([r[BUF] for r in res])
    ab = crossing(a, mis, MIS_BUF)
    out = dict(mach=mach, n=len(res), alpha_buffet=ab, cl_buffet=interp_at(a, cl, ab) if ab is not None else None,
               cd_buffet=interp_at(a, [r["cd"] for r in res], ab) if ab is not None else None,
               cm_buffet=interp_at(a, [r["cm"] for r in res], ab) if ab is not None else None,
               alpha_crit=crossing(a, [r["mis_max_upper"] for r in res], 1.0))
    amax = crossing(a, [r["mis_max_upper"] for r in res], MIS_BUF)
    out.update(alpha_buffet_mismax=amax, cl_buffet_mismax=interp_at(a, cl, amax) if amax is not None else None)
    out["cl_crit"] = interp_at(a, cl, out["alpha_crit"]) if out["alpha_crit"] is not None else None
    lin = np.abs(a) <= 1.0
    s, c0 = np.polyfit(a[lin], cl[lin], 1)
    out.update(cl_alpha_per_deg=float(s), alpha_zero_lift=float(-c0 / s))
    out["alpha_cl06"] = float(np.interp(CL_T, cl, a)) if cl.max() >= CL_T else None
    out["wall_mean_s"] = float(np.mean([r["wall_s"] for r in res]))
    out["all_converged"] = all(r.get("accepted") for r in res)
    return out


# --------------------------------------------------------------------------- figures
def fig_cp(cases, title, fname, mach_for_star=None):
    fig, ax = plt.subplots(figsize=(6.4, 4.2))
    cols = [C1, C2, C3, C4, C5, "#555555"]
    for k, (r, lab) in enumerate(cases):
        sd = surface(r)
        ax.plot(sd[:, 0], sd[:, 2], "-", color=cols[k % 6], lw=1.2, label=lab)
        M = r["mach"]
        if mach_for_star is None or k == 0:
            cs = rl.cp_star(M)
            ax.axhline(cs, color=cols[k % 6] if mach_for_star is None else "k", ls=":", lw=0.9)
    if mach_for_star is not None:
        cs = rl.cp_star(mach_for_star)
        ax.text(1.0, cs, f" $C_p^*$ = {cs:.3f}", va="bottom", ha="right", fontsize=8)
        cb = cp_from_mis(MIS_BUF, mach_for_star)
        ax.axhline(cb, color="k", ls="--", lw=0.8)
        ax.text(1.0, cb, f" $M_{{is}}$ = 1.3: $C_p$ = {cb:.3f}", va="bottom", ha="right", fontsize=8)
    else:
        ax.text(0.03, 0.02, "dotted: $C_p^*$ of each Mach (same colour)", transform=ax.transAxes, ha="left",
                fontsize=7.5)
    ax.invert_yaxis()
    ax.set_xlabel("$x/c$")
    ax.set_ylabel("$C_p$")
    ax.set_title(title, fontsize=9)
    ax.legend(fontsize=7.5, loc="lower right")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, fname))
    plt.close(fig)


def cp_from_mis(mis, M, g=1.4):
    return 2 / (g * M**2) * (((1 + 0.5 * (g - 1) * M**2) / (1 + 0.5 * (g - 1) * mis**2)) ** (g / (g - 1)) - 1)


def read_p3d(fn):
    t = open(fn).read().split()
    ni, nj = int(t[1]), int(t[2])
    v = np.array(t[3:], float)
    return v[:ni * nj].reshape(nj, ni).T, v[ni * nj:].reshape(nj, ni).T


def fig_mesh():
    x, y = read_p3d(os.path.join(OWN, "mesh", "rae2822_513x257.x"))
    fig, axs = plt.subplots(1, 3, figsize=(10, 3.4))
    zooms = [((-1.5, 2.5), (-2, 2)), ((-0.03, 0.12), (-0.06, 0.06)), ((0.93, 1.03), (-0.04, 0.04))]
    for ax, (xl, yl) in zip(axs, zooms):
        ax.plot(x, y, "k-", lw=0.2)
        ax.plot(x.T, y.T, "k-", lw=0.2)
        ax.set_xlim(*xl)
        ax.set_ylim(*yl)
        ax.set_aspect("equal")
        ax.grid(False)
    axs[0].set_title("RAE 2822, 513 x 257 O-grid (far field 58 c)", fontsize=9)
    axs[1].set_title("leading edge", fontsize=9)
    axs[2].set_title("trailing edge", fontsize=9)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "mesh_rae2822_513x257.png"))
    plt.close(fig)


def md_table(rows, cols, fmts):
    out = ["| " + " | ".join(cols) + " |", "|" + "---|" * len(cols)]
    for r in rows:
        out.append("| " + " | ".join("-" if r.get(c) is None else (f % r[c] if isinstance(r[c], (int, float)) else str(r[c]))
                                     for c, f in zip(cols, fmts)) + " |")
    return "\n".join(out)


def run_name_short(r):
    return rl.run_name(r["mach"], r["alpha"])


def write_tables(S):
    L = []
    if S.get("gridcheck"):
        L += ["## Mesh check", md_table(S["gridcheck"], ["mesh", "mach", "alpha", "cl", "cd", "cm", "mis_max_upper",
                                                         "x_mis_max", "iterations", "drop", "wall_s"],
                                        ["%s", "%.2f", "%.2f", "%.5f", "%.6f", "%.5f", "%.4f", "%.3f", "%d", "%.1e", "%.1f"]), ""]
    for g in ("polar_M0.70", "polar_M0.70_t132", "polar_M0.71_t132", "polar_M0.78", "polar_M0.20"):
        if g in S:
            L += [f"## {g}", md_table(S[g]["rows"], ["alpha", "cl", "cd", "cm", "mis_max_upper", "x_mis_upper", "mis_foot", "x_shock", "dmis_shock",
                                                    "mis_max_lower", "x_mis_max", "cp_min", "dcp_valarezo", "iterations",
                                                    "drop", "attempt", "wall_s", "converged"],
                                      ["%.2f", "%.5f", "%.6f", "%.5f", "%.4f", "%.3f", "%.4f", "%.3f", "%.3f", "%.4f", "%.3f", "%.4f", "%.3f",
                                       "%d", "%.1e", "%d", "%.1f", "%s"]), ""]
    if "fixedcl" in S:
        L += ["## fixed CL 0.6", md_table(S["fixedcl"]["rows"], ["mach", "alpha", "cd", "cm", "mis_max", "mis_foot", "x_shock", "dcd_dm",
                                                                "runs", "wall_s", "worst_drop", "converged", "cl_err"],
                                          ["%.3f", "%.4f", "%.6f", "%.5f", "%.4f", "%.4f", "%.3f", "%.4f", "%d", "%.1f", "%.1e", "%s", "%.1e"]), ""]
    st = []
    for g in ("polar_M0.70", "fixedcl", "polar_M0.70_t132", "polar_M0.71_t132", "polar_M0.78", "polar_M0.20"):
        mesh = "rae2822t132_513x257" if "t132" in g else "rae2822_513x257"
        for r in load_group(g, mesh):
            if r.get("stalled"):
                st.append(dict(run=f"{g}/{run_name_short(r)}", drop=r.get("drop"), iterations=r.get("iterations"),
                               dcl10=r.get("dcl10"), dcd10=r.get("dcd10"),
                               status="accepted" if r.get("accepted") else "kept, flagged"))
    L += ["## stalled runs (residual not converged)", md_table(st, ["run", "drop", "iterations", "dcl10", "dcd10", "status"],
                                                              ["%s", "%.1e", "%d", "%.1e", "%.1e", "%s"]), ""]
    if "walltime" in S:
        rows = [dict(group=k, **v) for k, v in S["walltime"].items()]
        L += ["## wall time per run", md_table(rows, ["group", "n", "mean_s", "min_s", "max_s", "mean_its", "threads", "total_s"],
                                               ["%s", "%d", "%.1f", "%.1f", "%.1f", "%.1f", "%s", "%.0f"]), ""]
    open(os.path.join(OWN, "runs", "tables.md"), "w").write("\n".join(L))


def main():
    os.makedirs(FIG, exist_ok=True)
    fig_mesh()
    os.makedirs(POL, exist_ok=True)
    S = {}

    # ---------------- grid check
    gc = load_group("gridcheck", "rae2822_257x129") + load_group("gridcheck", "rae2822_513x257")
    S["gridcheck"] = [{k: r.get(k) for k in ("mesh", "mach", "alpha", "cl", "cd", "cm", "mis_max_upper",
                                             "x_mis_max", "iterations", "drop", "wall_s", "converged")} for r in gc]
    if gc:
        pairs = {}
        for r in gc:
            pairs.setdefault(r["alpha"], {})[r["mesh"]] = r
        fig, ax = plt.subplots(figsize=(6.4, 3.8))
        for k, (al, d) in enumerate(sorted(pairs.items())):
            for mesh, ls in (("rae2822_257x129", "--"), ("rae2822_513x257", "-")):
                if mesh in d:
                    sd = surface(d[mesh])
                    ax.plot(sd[:, 0], sd[:, 2], ls, color=[C1, C2][k % 2], lw=1.1,
                            label=f"$\\alpha$ = {al:.1f}$^\\circ$, {mesh.split('_')[1]}")
        ax.axhline(rl.cp_star(0.7), color="k", ls=":", lw=0.8)
        ax.invert_yaxis()
        ax.set_xlabel("$x/c$")
        ax.set_ylabel("$C_p$")
        ax.set_title("RAE 2822, M 0.70: mesh check (dotted: $C_p^*$)", fontsize=9)
        ax.legend(fontsize=7.5)
        fig.tight_layout()
        fig.savefig(os.path.join(FIG, "gridcheck_cp_M070.png"))
        plt.close(fig)

    # ---------------- AoA polars
    polars = {}
    for group, mach, name, mesh in (("polar_M0.70", 0.70, "rae2822_euler_M0.70.dat", "rae2822_513x257"),
                                    ("polar_M0.70_t132", 0.70, "rae2822t132_euler_M0.70.dat", "rae2822t132_513x257"),
                                    ("polar_M0.71_t132", 0.71, "rae2822t132_euler_M0.71.dat", "rae2822t132_513x257"),
                                    ("polar_M0.74", 0.74, "rae2822_euler_M0.74.dat", "rae2822_513x257"),
                                    ("polar_M0.78", 0.78, "rae2822_euler_M0.78.dat", "rae2822_513x257"),
                                    ("polar_M0.20", 0.20, "rae2822_euler_M0.20.dat", "rae2822_513x257")):
        allres = [r for r in load_group(group, mesh) if "cl" in r]
        res = [r for r in allres if r.get("drop", 1.0) < 1e-3]  # a run that did not converge at all is left out
        dropped = [r for r in allres if r.get("drop", 1.0) >= 1e-3]
        if len(res) < 3 or not os.path.exists(os.path.join(rl.RUNS, group + ".json")):
            continue  # stage not finished: no partial polar in the shared folder
        sm = polar_summary(res, mach)
        a = np.array([r["alpha"] for r in res])
        if mach == 0.20:
            dcp = np.array([r["dcp_valarezo"] for r in res])
            ast = crossing(a, dcp, DCP_VAL)
            sm.update(alpha_stall=ast, clmax=interp_at(a, [r["cl"] for r in res], ast) if ast is not None else None)
            onset, kind = ast, "stall (Valarezo, Cp_TE - Cp_peak = 14)"
        else:
            onset, kind = sm["alpha_buffet"], "buffet (upper-surface isentropic Mach at the shock foot = 1.3)"
        sm["onset"] = onset
        sm["kind"] = kind
        thick = "13.2 % thick variant (thickness x 1.0899, camber unchanged)" if "t132" in group else "RAE 2822 (t/c 12.1 %)"
        note = (f"{name}: {thick}, 2D Euler (HW2 solver, 2nd-order Roe/MUSCL Hemker-Koren, BDF1+GMRES, residual drop "
                f"1e-10), mesh {mesh} (O-grid, 513 wall nodes, first cell 0.001 c, far field ~58 c), M {mach:.2f}.\n"
                f"cd = inviscid (wave + numerical) drag, NO friction. Normal-section quantities (no sweep conversion).\n"
                f"flag = 1 at and beyond the {kind} onset alpha = "
                f"{'none in range' if onset is None else f'{onset:.3f} deg'}; the onset row is interpolated "
                f"(not a run). Negative angles: lower-surface shocks are NOT flagged (flag only for the "
                f"positive-alpha onset, as the NL-VLM takes the first flagged angle as onset).\n"
                + "Convergence: every run reached a residual drop of 1e-10 except: " + (", ".join(
                    f"alpha {r['alpha']:+.2f} (residual stalled at a drop of {r['drop']:.1e}; CL varies by "
                    f"{r.get('dcl10', float('nan')):.1e} and CD by {r.get('dcd10', float('nan')):.1e} over the last "
                    f"10 iterations: {'accepted' if r.get('accepted') else 'kept, flagged (above the 1e-5 rule)'})"
                    for r in res if r.get("stalled")) or "none")
                + ("" if not dropped else "\nLeft out (residual did not converge, drop >= 1e-3, forces meaningless): "
                   + ", ".join(f"alpha {r['alpha']:+.2f} (drop {r['drop']:.1e})" for r in dropped)))
        sm["polar_file"] = write_polar(name, res, onset, kind, note)
        sm["rows"] = [{k: r.get(k) for k in ("alpha", "cl", "cd", "cm", "mis_max_upper", "x_mis_upper", "mis_foot", "x_shock", "dmis_shock", "mis_max_lower", "x_mis_max",
                                             "cp_min", "dcp_valarezo", "iterations", "drop", "attempt", "wall_s", "converged")}
                      for r in res]
        polars[group] = (sm, res)
        S[group] = sm

    # Mis_max vs alpha and CL vs alpha (transonic polars)
    if "polar_M0.70" in polars:
        fig, axs = plt.subplots(1, 2, figsize=(8.6, 3.6))
        for (g, lab, col) in (("polar_M0.70", "M 0.70", C1), ("polar_M0.70_t132", "M 0.70, 13.2 % thick", C5),
                              ("polar_M0.71_t132", "M 0.71, 13.2 % thick", "#888888"),
                              ("polar_M0.74", "M 0.74", C3), ("polar_M0.78", "M 0.78", C2)):
            if g not in polars:
                continue
            sm, res = polars[g]
            a = [r["alpha"] for r in res]
            axs[0].plot(a, [r["mis_foot"] for r in res], "o-", ms=3, color=col, lw=1.1, label=lab)
            axs[0].plot(a, [r["mis_max_upper"] for r in res], "--", color=col, lw=0.7, alpha=0.7)
            axs[1].plot(a, [r["cl"] for r in res], "o-", ms=3, color=col, lw=1.1, label=lab)
            if sm["alpha_buffet"] is not None:
                axs[0].plot(sm["alpha_buffet"], MIS_BUF, "x", color=col, ms=8, mew=2)
                axs[1].plot(sm["alpha_buffet"], sm["cl_buffet"], "x", color=col, ms=8, mew=2)
        axs[0].axhline(MIS_BUF, color="k", ls="--", lw=0.8)
        axs[0].axhline(1.0, color="k", ls=":", lw=0.8)
        axs[0].set_xlabel("$\\alpha$ (deg)")
        axs[0].set_ylabel("$M_{is}$ at the shock foot (dashed: max $M_{is}$)")
        axs[1].set_xlabel("$\\alpha$ (deg)")
        axs[1].set_ylabel("$C_L$")
        axs[1].axhline(CL_T, color="k", ls=":", lw=0.8)
        axs[0].legend(fontsize=7.5)
        axs[0].set_title("x = buffet onset ($M_{is}$ = 1.3)", fontsize=9)
        fig.tight_layout()
        fig.savefig(os.path.join(FIG, "mis_max_and_cl_vs_alpha.png"))
        plt.close(fig)

        sm, res = polars["polar_M0.70"]
        fig, axs = plt.subplots(1, 2, figsize=(8.6, 3.6))
        cl = [r["cl"] for r in res]
        axs[0].plot([r["cd"] * 1e4 for r in res], cl, "o-", ms=3, color=C1)
        axs[0].set_xlabel("$C_D$ (counts, inviscid)")
        axs[0].set_ylabel("$C_L$")
        axs[1].plot([r["alpha"] for r in res], [r["cm"] for r in res], "o-", ms=3, color=C1)
        axs[1].set_xlabel("$\\alpha$ (deg)")
        axs[1].set_ylabel("$C_M$ (c/4)")
        if sm["alpha_buffet"] is not None:
            axs[0].axhline(sm["cl_buffet"], color="k", ls="--", lw=0.8)
            axs[0].text(axs[0].get_xlim()[1], sm["cl_buffet"], "buffet onset ", ha="right", va="bottom", fontsize=8)
            axs[1].axvline(sm["alpha_buffet"], color="k", ls="--", lw=0.8)
        fig.suptitle("RAE 2822, M 0.70, Euler 513x257", fontsize=9)
        fig.tight_layout()
        fig.savefig(os.path.join(FIG, "polar_M070_cd_cm.png"))
        plt.close(fig)

        # Cp at key points of the M 0.70 polar: subcritical, near CL 0.6, at onset (closest), beyond
        a = np.array([r["alpha"] for r in res])
        pick = []
        for target in (0.0, sm["alpha_cl06"] or 1.0, sm["alpha_buffet"] or 2.5, (sm["alpha_buffet"] or 2.5) + 1.0):
            i = int(np.argmin(np.abs(a - target)))
            if res[i] not in [p for p, _ in pick]:
                pick.append((res[i], f"$\\alpha$ = {res[i]['alpha']:.1f}$^\\circ$, $C_L$ = {res[i]['cl']:.3f}, "
                                     f"$M_{{is}}$ shock foot {res[i]['mis_foot']:.2f}, max {res[i]['mis_max_upper']:.2f}"))
        fig_cp(pick, "RAE 2822, M 0.70, Euler 513x257", "cp_M070_key_alphas.png", mach_for_star=0.70)

    if "polar_M0.20" in polars:
        sm, res = polars["polar_M0.20"]
        fig, axs = plt.subplots(1, 2, figsize=(8.6, 3.6))
        a = [r["alpha"] for r in res]
        axs[0].plot(a, [r["cl"] for r in res], "o-", ms=3, color=C1)
        axs[0].set_xlabel("$\\alpha$ (deg)")
        axs[0].set_ylabel("$C_L$")
        axs[1].plot(a, [r["dcp_valarezo"] for r in res], "o-", ms=3, color=C1)
        axs[1].axhline(DCP_VAL, color="k", ls="--", lw=0.8)
        axs[1].set_xlabel("$\\alpha$ (deg)")
        axs[1].set_ylabel("$C_{p,TE} - C_{p,peak}$")
        if sm.get("alpha_stall") is not None:
            axs[0].plot(sm["alpha_stall"], sm["clmax"], "x", color=C2, ms=9, mew=2, label="Valarezo $C_{L,max}$")
            axs[0].legend()
            axs[1].plot(sm["alpha_stall"], DCP_VAL, "x", color=C2, ms=9, mew=2)
        fig.suptitle("RAE 2822, M 0.20, Euler 513x257", fontsize=9)
        fig.tight_layout()
        fig.savefig(os.path.join(FIG, "polar_M020_valarezo.png"))
        plt.close(fig)

    # ---------------- fixed CL Mach sweep
    fp = os.path.join(rl.RUNS, "fixedcl.json")
    if os.path.exists(fp):
        fc = fixedcl_from_runs()
        M = np.array([r["mach"] for r in fc])
        cd = np.array([r["cd"] for r in fc])
        al = np.array([r["alpha"] for r in fc])
        mis = np.array([r[BUF] for r in fc])
        mismax = np.array([r["mis_max_upper"] for r in fc])
        base = M <= 0.645
        cd0 = float(cd[base].mean())
        dcd = np.gradient(cd, M)
        m_20 = crossing(M, cd - cd0, 0.0020)
        m_slope = crossing(M, dcd, 0.1)
        m_korn = KAPPA - CL_T / 10 - TC
        m_buf = crossing(M, mis, MIS_BUF)
        m_buf_max = crossing(M, mismax, MIS_BUF)
        m_crit = crossing(M, mismax, 1.0)
        S["fixedcl"] = dict(cd0=cd0, M_dd_20counts=m_20, M_dd_slope=m_slope, M_dd_korn=m_korn, M_buffet=m_buf, M_buffet_mismax=m_buf_max,
                            M_crit=m_crit, kappa=KAPPA, tc=TC,
                            rows=[dict(mach=r["mach"], alpha=r["alpha"], cd=r["cd"], cm=r["cm"], mis_max=r["mis_max_upper"],
                                       mis_foot=r["mis_foot"], x_shock=r["x_shock"], dcd_dm=float(d), runs=r["runs"], wall_s=r["wall_s"], worst_drop=r["worst_drop"],
                                       converged=r["converged"], cl_err=r["cl_err_closest"])
                                  for r, d in zip(fc, dcd)])
        fig, axs = plt.subplots(3, 1, figsize=(6.4, 7.4), sharex=True)
        axs[0].plot(M, cd * 1e4, "o-", ms=3.5, color=C1, label="Euler, $C_L$ = 0.6")
        axs[0].axhline((cd0 + 0.002) * 1e4, color="k", ls=":", lw=0.8)
        axs[0].text(M[0], (cd0 + 0.002) * 1e4, " $C_{D0}$ + 20 counts", va="bottom", fontsize=8)
        for mm, lab, col, mk in ((m_20, "+20 counts", C2, "s"), (m_slope, "d$C_D$/d$M$ = 0.1", C3, "D"),
                                 (m_korn, "Korn ($\\kappa_A$ 0.95)", C4, "^"), (m_buf, "buffet ($M_{is}$ 1.3)", C5, "v")):
            if mm is None:
                continue
            for ax in axs:
                ax.axvline(mm, color=col, ls="--", lw=0.9)
            axs[0].plot([], [], ls="--", color=col, label=f"{lab}: M = {mm:.3f}")
        axs[0].set_ylabel("$C_D$ (counts, inviscid)")
        axs[0].legend(fontsize=7.5, loc="upper left")
        axs[1].plot(M, dcd, "o-", ms=3.5, color=C1)
        axs[1].axhline(0.1, color="k", ls=":", lw=0.8)
        axs[1].set_ylabel("d$C_D$/d$M$")
        ax2 = axs[2]
        ax2.plot(M, al, "o-", ms=3.5, color=C1, label="$\\alpha$ for $C_L$ = 0.6")
        ax2.set_ylabel("$\\alpha$ (deg)")
        ax3 = ax2.twinx()
        ax3.plot(M, mis, "s-", ms=3, color=C2, lw=1, label="$M_{is}$ at the shock foot")
        ax3.plot(M, mismax, "--", color=C2, lw=0.8, label="max $M_{is}$")
        ax3.axhline(MIS_BUF, color=C2, ls=":", lw=0.8)
        ax3.set_ylabel("$M_{is}$ (upper surface)", color=C2)
        ax3.grid(False)
        ax2.set_xlabel("$M_\\infty$")
        h1, l1 = ax2.get_legend_handles_labels()
        h2, l2 = ax3.get_legend_handles_labels()
        ax2.legend(h1 + h2, l1 + l2, fontsize=7.5, loc="center left")
        fig.suptitle("RAE 2822, fixed $C_L$ = 0.6, Euler 513x257", fontsize=9)
        fig.tight_layout()
        fig.savefig(os.path.join(FIG, "clsweep_cd_alpha_vs_M.png"))
        plt.close(fig)

        # Cp at CL 0.6 for a few Mach numbers (closest run to CL 0.6)
        cases = []
        for mm in (0.66, 0.70, 0.74, 0.76, 0.78, 0.80):
            r = [x for x in fc if abs(x["mach"] - mm) < 1e-6]
            if r:
                rr = json.load(open(os.path.join(OWN, r[0]["closest_dir"], "result.json")))
                cases.append((rr, f"M {mm:.2f} ($\\alpha$ = {rr['alpha']:.2f}$^\\circ$, $C_L$ = {rr['cl']:.3f})"))
        fig_cp(cases, "RAE 2822, $C_L$ = 0.6, Euler 513x257", "cp_CL06_vs_M.png")

    # ---------------- wall time
    allr = [json.load(open(f)) for f in glob.glob(os.path.join(rl.RUNS, "**", "result.json"), recursive=True)]
    S["walltime"] = {}
    for g in sorted(set(r["dir"].split("/")[1] for r in allr)):
        for mesh in sorted(set(r["mesh"] for r in allr if r["dir"].split("/")[1] == g)):
            w = [r["wall_s"] for r in allr if r["dir"].split("/")[1] == g and r["mesh"] == mesh]
            it = [r.get("iterations", 0) for r in allr if r["dir"].split("/")[1] == g and r["mesh"] == mesh]
            th = sorted(set(r["threads"] for r in allr if r["dir"].split("/")[1] == g and r["mesh"] == mesh))
            S["walltime"][f"{g}/{mesh}"] = dict(n=len(w), mean_s=float(np.mean(w)), min_s=float(np.min(w)),
                                                max_s=float(np.max(w)), mean_its=float(np.mean(it)), threads=th,
                                                total_s=float(np.sum(w)))

    # ---------------- comparison with NACA 2412 (agent C), if available
    comp = {}
    for M in ("0.70",):
        f = os.path.join(POL, f"naca2412_euler_M{M}.dat")
        if os.path.exists(f):
            d = np.loadtxt(f, skiprows=1)
            comp["naca2412_M0.70"] = d.tolist()
    S["naca2412_available"] = bool(comp)
    json.dump(S, open(os.path.join(OWN, "summary.json"), "w"), indent=1, default=float)
    write_tables(S)
    short = {g: {k: v for k, v in S[g].items() if k != "rows"} for g in S if isinstance(S[g], dict) and g != "walltime"}
    print(json.dumps(short, indent=1, default=float))


if __name__ == "__main__":
    main()
