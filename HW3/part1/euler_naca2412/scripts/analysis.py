"""Post-processing of the campaign: key numbers (data/key_numbers.json), tables (data/tables.md), figures.

py -3.11 analysis.py
"""
import glob
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import post

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, ".."))
DATA = os.path.join(ROOT, "data")
FIG = os.path.join(ROOT, "figures")
POLARS = os.path.abspath(os.path.join(ROOT, "..", "..", "polars"))
MESH = "p513"
CL_T, DCP_CRIT, MIS_B, KAPPA, TC = 0.6, 14.0, 1.3, 0.87, 0.12

INK, INK2, GRIDC = "#0b0b0b", "#52514e", "#e4e3df"
C = {0.2: "#2a78d6", 0.5: "#eb6834", 0.7: "#1baf7a", 0.78: "#6250d6"}
plt.rcParams.update({"font.size": 9, "axes.edgecolor": "#c3c2b7", "axes.labelcolor": INK, "xtick.color": INK2,
                     "ytick.color": INK2, "axes.grid": True, "grid.color": GRIDC, "grid.linewidth": 0.6,
                     "legend.frameon": False, "lines.linewidth": 2.0, "lines.markersize": 4.5})


def load_json(name):
    p = os.path.join(DATA, name)
    if not os.path.exists(p):
        return None
    with open(p) as f:
        return json.load(f)


def hspm(mach):
    p = os.path.join(POLARS, f"naca2412_hspmPG_M{mach:.2f}.dat")
    if not os.path.exists(p):
        return None
    return np.loadtxt(p, skiprows=1)


def arr(rs, k):
    return np.array([r[k] for r in rs])


def target_from_tags(tags):
    """Interpolate the CL = 0.6 values from the secant runs (two closest to the target)."""
    rs = sorted([post.surface_metrics(t) for t in tags], key=lambda r: abs(r["CL"] - CL_T))
    r0, r1 = sorted(rs[:2], key=lambda r: r["CL"])
    w = (CL_T - r0["CL"]) / (r1["CL"] - r0["CL"])
    out = dict(mach=r0["mach"], tags=tags, n_runs=len(tags), wall_s=sum(r["wall_s"] for r in rs),
               max_drop=max(r.get("drop", 1) for r in rs[:2]), cl_err_closest=abs(rs[0]["CL"] - CL_T))
    for k in ("alpha_in", "CD", "CM", "Mis_max", "Mis_max_upper", "Mis_shock", "Cp_peak"):
        out["alpha" if k == "alpha_in" else k] = r0[k] + w * (r1[k] - r0[k])
    out["x_Mis_max_upper"] = rs[0]["x_Mis_max_upper"]
    out["x_shock"] = rs[0]["x_shock"]
    return out


def fmt(v, f=".4f"):
    return "-" if v is None else format(v, f)


def tables(pol, fcs, key):
    L = []
    for m in (0.2, 0.5, 0.7, 0.78):
        if not pol.get(m):
            continue
        L.append(f"\n### AoA polar M {m} (513x513)\n")
        L.append("| alpha | CL | CD | CM | Cp_peak | Cp_TE | dCp | Mis max upper (x/c) | Mis shock foot (x_shock) "
                 "| flag | residual drop | it | wall [s] | settings |")
        L.append("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
        on = pol[m]["onset_alpha"]
        for r in pol[m]["runs"]:
            fl = int(on is not None and r["alpha_in"] >= on)
            L.append(f"| {r['alpha_in']:g} | {r['CL']:.4f} | {r['CD']:.5f} | {r['CM']:.4f} | {r['Cp_peak']:.3f} | "
                     f"{r['Cp_TE']:.3f} | {r['dCp']:.3f} | {r['Mis_max_upper']:.3f} ({r['x_Mis_max_upper']:.3f}) | "
                     f"{fmt(r['Mis_shock'], '.3f') if r['x_shock'] else '-'} ({fmt(r['x_shock'], '.3f')}) | {fl} | "
                     f"{r.get('drop', float('nan')):.1e} | {r.get('iterations', '-')} | {r['wall_s']:.0f} | "
                     f"{', '.join(f'{k}={v:g}' for k, v in r.get('extra', {}).items()) or 'main'} |")
    for mk, s in fcs.items():
        L.append(f"\n### Fixed CL = 0.6 Mach sweep ({mk}), values interpolated at CL = 0.6 between the two closest runs\n")
        L.append("| M | alpha | CD | CD [counts] | CM | Mis max upper (x/c) | Mis shock foot (x_shock) | runs | "
                 "worst drop of the 2 used | wall [s] |")
        L.append("|---|---|---|---|---|---|---|---|---|---|")
        for t in s:
            L.append(f"| {t['mach']:.2f} | {t['alpha']:.4f} | {t['CD']:.6f} | {t['CD'] * 1e4:.1f} | {t['CM']:.4f} | "
                     f"{t['Mis_max_upper']:.3f} ({t['x_Mis_max_upper']:.3f}) | "
                     f"{t['Mis_shock']:.3f} ({fmt(t['x_shock'], '.3f')}) | {t['n_runs']} | {t['max_drop']:.1e} | "
                     f"{t['wall_s']:.0f} |")
    # runs that stopped above a residual drop of 1e-8 (stall detector), all 513 campaign runs
    import glob as _g
    L.append("\n### Runs that stalled above a residual drop of 1e-8 (513 campaign)\n")
    L.append("| run | final drop | dCL last 10 it | dCD last 10 it | accepted (forces < 1e-5) |")
    L.append("|---|---|---|---|---|")
    for rf in sorted(_g.glob(os.path.join(post.RUNS, "p513_*", "result.json"))):
        t = os.path.basename(os.path.dirname(rf))
        try:
            r = post.surface_metrics(t)
        except Exception:
            continue
        if r.get("drop", 1) > 1e-8:
            ok = r["dforce10"] is not None and r["dforce10"] < 1e-5
            L.append(f"| {t} | {r.get('drop', float('nan')):.1e} | {fmt(r['dCL10'], '.1e')} | {fmt(r['dCD10'], '.1e')} | "
                     f"{'yes' if ok else 'NO'} |")
    with open(os.path.join(DATA, "tables.md"), "w") as f:
        f.write("\n".join(L) + "\n")


def main():
    key = {}
    pol = {m: load_json(f"polar_{MESH}_M{m:.2f}.json") for m in (0.2, 0.5, 0.7, 0.78)}
    for m, p in pol.items():  # refresh the surface metrics (shock-foot fields)
        if p:
            p["runs"] = sorted([post.surface_metrics(r["tag"]) for r in p["runs"]], key=lambda r: r["alpha_in"])

    # ---- M 0.2: Valarezo
    if pol[0.2]:
        rs = pol[0.2]["runs"]
        a, cl, dcp = arr(rs, "alpha_in"), arr(rs, "CL"), arr(rs, "dCp")
        amax = post.cross(a, dcp, DCP_CRIT)
        key["M0.2"] = dict(alpha_max=amax, CLmax=post.interp_at(a, cl, amax) if amax else None,
                           alpha_max_dCp12=post.cross(a, dcp, 12.0),
                           CLmax_dCp12=post.interp_at(a, cl, post.cross(a, dcp, 12.0)) if post.cross(a, dcp, 12.0) else None,
                           lift_slope_per_deg=float(np.polyfit(a[(a >= -4) & (a <= 4)], cl[(a >= -4) & (a <= 4)], 1)[0]),
                           alpha_L0=float(-np.polyfit(a[(a >= -4) & (a <= 4)], cl[(a >= -4) & (a <= 4)], 1)[1] /
                                          np.polyfit(a[(a >= -4) & (a <= 4)], cl[(a >= -4) & (a <= 4)], 1)[0]),
                           wall_s_mean=float(arr(rs, "wall_s").mean()))
    # ---- M 0.5 / 0.7: buffet
    for m in (0.5, 0.7, 0.78):
        if pol.get(m):
            rs = pol[m]["runs"]
            a, cl, mis = arr(rs, "alpha_in"), arr(rs, "CL"), arr(rs, "Mis_max_upper")
            msh = arr(rs, "Mis_shock")
            ab = post.cross(a, mis, MIS_B)
            abs_ = post.cross(a, msh, MIS_B)
            ac = post.cross(a, mis, 1.0)
            key[f"M{m}"] = dict(alpha_buffet_maxMis=ab, CL_buffet_maxMis=post.interp_at(a, cl, ab) if ab else None,
                                alpha_buffet_shockfoot=abs_,
                                CL_buffet_shockfoot=post.interp_at(a, cl, abs_) if abs_ else None,
                                alpha_crit=ac, CL_crit=post.interp_at(a, cl, ac) if ac else None,
                                wall_s_mean=float(arr(pol[m]["runs"], "wall_s").mean()),
                                drops_max=float(max(r.get("drop", 1) for r in rs)))
            key[f"M{m}"]["alpha_buffet"] = abs_
            key[f"M{m}"]["CL_buffet"] = key[f"M{m}"]["CL_buffet_shockfoot"]

    # ---- fixed CL (values re-interpolated from the secant runs, with the shock-foot fields)
    fc = {k: load_json(f"fixedcl_{k}.json") for k in ("p513", "p257")}
    fc = {k: [target_from_tags(t["tags"]) for t in s] for k, s in fc.items() if s}
    for mk, s in fc.items():
        M, cd, mis, al = arr(s, "mach"), arr(s, "CD"), arr(s, "Mis_max_upper"), arr(s, "alpha")
        msh = arr(s, "Mis_shock")
        cd0 = float(cd[M <= 0.56].mean())
        dcd = np.gradient(cd, M)
        d = dict(CD0=cd0, M_buffet=post.cross(M, msh, MIS_B), M_buffet_maxMis=post.cross(M, mis, MIS_B),
                 M_crit=post.cross(M, mis, 1.0),
                 M_DD_20counts=post.cross(M, cd - cd0, 0.0020), M_DD_slope=post.cross(M, dcd, 0.1),
                 M_DD_Korn=KAPPA - CL_T / 10 - TC, wall_s_total=float(arr(s, "wall_s").sum()),
                 runs_total=int(arr(s, "n_runs").sum()))
        key[f"CL0.6_{mk}"] = d

    with open(os.path.join(DATA, "key_numbers.json"), "w") as f:
        json.dump(key, f, indent=1)
    print(json.dumps(key, indent=1))
    tables(pol, fc, key)
    figures(pol, fc, key)


def figures(pol, fc, key):
    os.makedirs(FIG, exist_ok=True)
    # CL-alpha
    fig, ax = plt.subplots(figsize=(6.2, 4.4))
    for m in (0.2, 0.5, 0.7, 0.78):
        h = hspm(m)
        if h is not None:
            ax.plot(h[:, 0], h[:, 1], color=C[m], lw=1.0, ls="--", alpha=0.8)
        if not pol.get(m):
            continue
        rs = pol[m]["runs"]
        a, cl = arr(rs, "alpha_in"), arr(rs, "CL")
        ax.plot(a, cl, "-o", color=C[m], label=f"Euler M {m}")
    if "M0.2" in key and key["M0.2"]["alpha_max"]:
        k = key["M0.2"]
        ax.plot(k["alpha_max"], k["CLmax"], "s", ms=9, mfc="none", mec=INK, mew=1.5)
        ax.annotate(f"CLmax {k['CLmax']:.2f} (Valarezo)", (k["alpha_max"], k["CLmax"]), xytext=(-125, 8),
                    textcoords="offset points", color=INK)
    for m in (0.5, 0.7, 0.78):
        k = key.get(f"M{m}")
        if k and k["alpha_buffet"]:
            ax.plot(k["alpha_buffet"], k["CL_buffet"], "D", ms=8, mfc="none", mec=INK, mew=1.5)
            ax.annotate(f"buffet M {m}", (k["alpha_buffet"], k["CL_buffet"]), xytext=(8, -14),
                        textcoords="offset points", color=INK)
    ax.plot([], [], color=INK2, lw=1.0, ls="--", label="HSPM + PG")
    ax.set_xlabel("alpha [deg]")
    ax.set_ylabel("CL")
    ax.legend(loc="upper left")
    ax.set_title("NACA 2412, 2D Euler (513 x 513)", loc="left", color=INK)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "cl_alpha.png"), dpi=200)
    plt.close(fig)

    # Valarezo dCp and Mis_max vs alpha
    fig, ax = plt.subplots(1, 2, figsize=(9, 3.6))
    if pol[0.2]:
        rs = pol[0.2]["runs"]
        ax[0].plot(arr(rs, "alpha_in"), arr(rs, "dCp"), "-o", color=C[0.2], label="Euler M 0.2")
        ax[0].axhline(DCP_CRIT, color=INK, lw=1.0, ls=":")
        ax[0].text(-4, DCP_CRIT + 0.3, "dCp = 14 (Valarezo)", color=INK)
        ax[0].set_xlabel("alpha [deg]")
        ax[0].set_ylabel("dCp = Cp_TE - Cp_peak")
        ax[0].set_title("M 0.2: Valarezo pressure difference", loc="left", color=INK)
    for m in (0.5, 0.7, 0.78):
        if pol.get(m):
            rs = pol[m]["runs"]
            ax[1].plot(arr(rs, "alpha_in"), arr(rs, "Mis_max_upper"), "-o", color=C[m], label=f"M {m}")
    ax[1].axhline(MIS_B, color=INK, lw=1.0, ls=":")
    ax[1].text(2.6, MIS_B - 0.045, "M_is = 1.3", color=INK)
    ax[1].set_xlabel("alpha [deg]")
    ax[1].set_ylabel("max surface isentropic Mach")
    ax[1].set_title("Buffet criterion", loc="left", color=INK)
    ax[1].legend(loc="lower right")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "valarezo_and_mis.png"), dpi=200)
    plt.close(fig)

    # Cp distributions at key alphas
    fig, ax = plt.subplots(1, 4, figsize=(15, 3.8))
    picks = {0.2: [4, 10, 13, 15], 0.5: [2, 6, 10], 0.7: [0, 1, 1.5, 2, 3], 0.78: [-2, -1, 0, 1, 2]}
    seq = ["#9ec5f4", "#5c9ee8", "#2a78d6", "#1a4f93", "#0d2c55"]
    for k, m in enumerate((0.2, 0.5, 0.7, 0.78)):
        if not pol.get(m):
            continue
        tags = {r["alpha_in"]: r["tag"] for r in pol[m]["runs"]}
        for n, a in enumerate(picks[m]):
            if float(a) not in tags:
                continue
            p = os.path.join(post.RUNS, tags[float(a)], "surface.dat")
            x, y, cp = post.read_surface(p)
            ax[k].plot(x, cp, color=seq[n + (5 - len(picks[m]))], lw=1.4, label=f"alpha {a}")
        if m != 0.2:
            cps = post.cp_from_mis(1.0, m)
            cpb = post.cp_from_mis(MIS_B, m)
            ax[k].axhline(cps, color=INK2, lw=0.8, ls=":")
            ax[k].axhline(cpb, color=INK, lw=0.8, ls="--")
            ax[k].text(0.55, cpb - 0.12 * (1 if m == 0.7 else 2), "M_is = 1.3", color=INK, fontsize=8)
            ax[k].text(0.55, cps + 0.05, "Cp*", color=INK2, fontsize=8)
        ax[k].invert_yaxis()
        ax[k].set_xlabel("x/c")
        ax[k].set_ylabel("Cp")
        ax[k].set_title(f"M {m}", loc="left", color=INK)
        ax[k].legend(loc="lower right", fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "cp_distributions.png"), dpi=200)
    plt.close(fig)

    # fixed CL sweep
    s = fc.get("p513")
    if s:
        k = key["CL0.6_p513"]
        M, cd, al, mis = arr(s, "mach"), arr(s, "CD"), arr(s, "alpha"), arr(s, "Mis_shock")
        fig, ax = plt.subplots(1, 3, figsize=(12, 3.7))
        ax[0].plot(M, cd * 1e4, "-o", color=C[0.2], label="Euler 513")
        s2 = fc.get("p257")
        if s2:
            ax[0].plot(arr(s2, "mach"), arr(s2, "CD") * 1e4, "--", color=INK2, lw=1.0, label="Euler 257")
        ax[0].axhline((k["CD0"] + 0.002) * 1e4, color=INK2, lw=0.8, ls=":")
        ax[0].text(0.602, (k["CD0"] + 0.002) * 1e4 + 3, "CD0 + 20 counts", color=INK2, fontsize=8)
        marks = [("Korn", k["M_DD_Korn"], (0, (1, 1.5))), ("dCD/dM = 0.1", k["M_DD_slope"], "--"),
                 ("+20 counts", k["M_DD_20counts"], "-.")]
        for n, (lab, mm, ls) in enumerate(marks):
            if mm:
                ax[0].axvline(mm, color=INK, lw=1.0, ls=ls)
                ax[0].text(0.6025, 200 - 16 * n, f"{lab}: M_DD = {mm:.3f}", color=INK, fontsize=8)
                ax[0].plot([0.6, 0.6], [0, 0], color=INK, lw=1.0, ls=ls)
        ax[0].set_xlim(0.6, 0.76)
        ax[0].set_ylim(0, 260)
        ax[0].set_xlabel("M")
        ax[0].set_ylabel("CD [counts]")
        ax[0].set_title("Drag rise at CL = 0.6", loc="left", color=INK)
        ax[0].legend(loc="upper left")
        ax[1].plot(M, al, "-o", color=C[0.5])
        ax[1].set_xlabel("M")
        ax[1].set_ylabel("alpha [deg]")
        ax[1].set_title("alpha for CL = 0.6", loc="left", color=INK)
        ax[2].plot(M, arr(s, "Mis_max_upper"), "-o", color=C[0.7], label="max upper-surface M_is")
        sh = mis > 0
        ax[2].plot(M[sh], mis[sh], "x", ms=7, color=INK, label="shock-foot M_is")
        ax[2].legend(loc="upper left")
        ax[2].axhline(MIS_B, color=INK, lw=1.0, ls=":")
        if k["M_buffet"]:
            ax[2].plot(k["M_buffet"], MIS_B, "D", ms=9, mfc="none", mec=INK, mew=1.4)
            ax[2].annotate(f"buffet M {k['M_buffet']:.3f}", (k["M_buffet"], MIS_B), xytext=(10, -14),
                           textcoords="offset points", color=INK)
        ax[2].set_xlabel("M")
        ax[2].set_ylabel("max surface isentropic Mach")
        ax[2].set_title("Buffet limit at CL = 0.6", loc="left", color=INK)
        fig.tight_layout()
        fig.savefig(os.path.join(FIG, "fixed_cl06_sweep.png"), dpi=200)
        plt.close(fig)


if __name__ == "__main__":
    main()
