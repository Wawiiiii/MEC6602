"""NACA 2412 figures for the HW3 report (Part 1), HW2 report style. Plotting only: reads the saved data.

py -3.11 report_figures.py   ->  HW3/report/figures/naca_*.png

Euler: 513 x 513 polars (data/polar_p513_M*.json), CL = 0.6 sweep (data/fixedcl_p513.json, values
re-interpolated at CL = 0.6 from the secant runs with post.surface_metrics, as in analysis.py),
surface Cp (runs/<tag>/surface.dat). Key numbers: data/key_numbers.json.
HSPM + Prandtl-Glauert: ../hspm/data/naca2412_hspmPG_*.
"""
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import MultipleLocator

import post

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, ".."))                  # part1/euler_naca2412
DATA = os.path.join(ROOT, "data")
HSPM = os.path.abspath(os.path.join(ROOT, "..", "hspm", "data"))  # part1/hspm/data
FIG = os.path.abspath(os.path.join(ROOT, "..", "..", "report", "figures"))
CL_T, DCP_CRIT, MIS_B = 0.6, 14.0, 1.3

plt.rcParams.update({"font.family": "Times New Roman", "mathtext.fontset": "stix", "font.size": 9,
                     "axes.grid": True, "grid.color": "#dddddd", "grid.linewidth": 0.5,
                     "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
                     "xtick.direction": "in", "ytick.direction": "in",
                     "legend.frameon": False, "legend.fontsize": 8, "legend.handlelength": 2.0,
                     "lines.linewidth": 1.0, "lines.markersize": 3.0})
FS = (3.3, 2.4)
K, G1, G2 = "black", "#666666", "#9a9a9a"
EU = dict(color=K, ls="-", marker="o", ms=2.8, lw=1.0, label="Euler")
HS = dict(color=G1, ls="--", lw=1.0, label="HSPM + PG")
REF = dict(color=K, ls=":", lw=0.7)
OPEN = dict(ls="none", marker="s", ms=6.5, mfc="none", mec=K, mew=0.9)


def jload(path):
    with open(path) as f:
        return json.load(f)


def save(fig, name):
    os.makedirs(FIG, exist_ok=True)
    fig.savefig(os.path.join(FIG, name), dpi=300, bbox_inches="tight", pad_inches=0.02)
    plt.close(fig)
    print("wrote", name)


def euler_polar(m):
    p = jload(os.path.join(DATA, f"polar_p513_M{m:.2f}.json"))
    rs = sorted(p["runs"], key=lambda r: r["alpha_in"])
    return {k: np.array([np.nan if r[k] is None else r[k] for r in rs], float)
            for k in ("alpha_in", "CL", "CD", "dCp", "Mis_max_upper", "Mis_shock")} | {"tag": [r["tag"] for r in rs]}


def hspm_table(m):
    """aoa CL CM CD Cp_min_up Cp_min_lo Mis_max_up Mis_max_lo dCp_valarezo_PG flag ..."""
    return np.loadtxt(os.path.join(HSPM, f"naca2412_hspmPG_M{m:.2f}_table.dat"))


def fixed_cl_target(tags):
    """CL = 0.6 values interpolated between the two runs closest to the target (same as analysis.py)."""
    rs = sorted([post.surface_metrics(t) for t in tags], key=lambda r: abs(r["CL"] - CL_T))
    r0, r1 = sorted(rs[:2], key=lambda r: r["CL"])
    w = (CL_T - r0["CL"]) / (r1["CL"] - r0["CL"])
    out = dict(mach=r0["mach"])
    for k in ("alpha_in", "CD", "Mis_max", "Mis_max_upper", "Mis_shock"):
        out[k] = r0[k] + w * (r1[k] - r0[k])
    out["has_shock"] = rs[0]["x_shock"] is not None and rs[1]["x_shock"] is not None
    return out


def fig_cl(m, amark, clmark, lab, name, alim, ylim, loc="upper left", xstep=None):
    e, h = euler_polar(m), hspm_table(m)
    sel = h[:, 0] <= e["alpha_in"].max() + 0.01
    fig, ax = plt.subplots(figsize=FS)
    ax.plot(e["alpha_in"], e["CL"], **EU)
    ax.plot(h[sel, 0], h[sel, 1], **HS)
    ax.plot(amark, clmark, label=lab, **OPEN)
    ax.set_xlabel(r"$\alpha$ [deg]")
    ax.set_ylabel(r"$C_L$")
    ax.set_xlim(*alim)
    ax.set_ylim(*ylim)
    if xstep:
        ax.xaxis.set_major_locator(MultipleLocator(xstep))
    ax.legend(loc=loc)
    save(fig, name)


def main():
    key = jload(os.path.join(DATA, "key_numbers.json"))
    k2, k5, k7, kc = key["M0.2"], key["M0.5"], key["M0.7"], key["CL0.6_p513"]

    # 1-3: CL vs alpha
    fig_cl(0.2, k2["alpha_max"], k2["CLmax"], r"$C_{L,\max}$ (Valarezo)", "naca_cl_M02.png", (-4.5, 18.5), (-0.4, 2.6))
    fig_cl(0.5, k5["alpha_buffet"], k5["CL_buffet"], "Buffet onset", "naca_cl_M05.png", (-4.5, 10.5), (-0.4, 1.7),
           xstep=2)
    fig_cl(0.7, k7["alpha_buffet"], k7["CL_buffet"], "Buffet onset", "naca_cl_M07.png", (-2.3, 6.3), (-0.05, 1.45))

    # 4: Valarezo dCp at M 0.2
    e, h = euler_polar(0.2), hspm_table(0.2)
    sel = h[:, 0] <= 18.01
    fig, ax = plt.subplots(figsize=FS)
    ax.plot(e["alpha_in"], e["dCp"], **EU)
    ax.plot(h[sel, 0], h[sel, 8], **HS)
    ax.axhline(DCP_CRIT, **REF)
    ax.set_xlabel(r"$\alpha$ [deg]")
    ax.set_ylabel(r"$\Delta C_p$")
    ax.set_xlim(-4.5, 18.5)
    ax.set_ylim(0, 21)
    ax.legend(loc="upper left")
    save(fig, "naca_dcp_M02.png")

    # 5: M 0.7 shock-foot M_is (Euler, where a shock exists) and max upper M_is (HSPM + PG)
    e, h = euler_polar(0.7), hspm_table(0.7)
    sh = np.nan_to_num(e["Mis_shock"]) > 0
    sel = (h[:, 0] >= -2.01) & (h[:, 0] <= 6.01) & np.isfinite(h[:, 6])
    fig, ax = plt.subplots(figsize=FS)
    ax.plot(e["alpha_in"][sh], e["Mis_shock"][sh], **(EU | {"label": "Euler, shock foot"}))
    ax.plot(h[sel, 0], h[sel, 6], **(HS | {"label": "HSPM + PG, max"}))
    ax.axhline(MIS_B, **REF)
    ax.set_xlabel(r"$\alpha$ [deg]")
    ax.set_ylabel(r"$M_{is}$")
    ax.set_xlim(-2.3, 6.3)
    ax.set_ylim(0.88, 1.75)
    ax.legend(loc="upper left")
    save(fig, "naca_mis_M07.png")

    # 5b: M 0.5 max upper M_is (Euler line), shock-foot M_is (Euler, open circles where a shock exists),
    # max upper M_is (HSPM + PG)
    e, h = euler_polar(0.5), hspm_table(0.5)
    sh = np.nan_to_num(e["Mis_shock"]) > 0
    sel = (h[:, 0] >= -4.01) & (h[:, 0] <= 10.01) & np.isfinite(h[:, 6])
    fig, ax = plt.subplots(figsize=FS)
    ax.plot(e["alpha_in"], e["Mis_max_upper"], **(EU | {"label": "Euler, max"}))
    ax.plot(e["alpha_in"][sh], e["Mis_shock"][sh], ls="none", marker="o", ms=5, mfc="none", mec="k",
            mew=0.9, label="Euler, shock foot")
    ax.plot(h[sel, 0], h[sel, 6], **(HS | {"label": "HSPM + PG, max"}))
    ax.axhline(MIS_B, **REF)
    ax.set_xlabel(r"$\alpha$ [deg]")
    ax.set_ylabel(r"$M_{is}$")
    ax.set_xlim(-4.5, 10.5)
    ax.set_ylim(0.5, 1.75)
    ax.xaxis.set_major_locator(MultipleLocator(2))
    ax.legend(loc="upper left")
    save(fig, "naca_mis_M05.png")

    # 6: Euler Cp at M 0.7, alpha 1.0 (below onset) and 1.5 (just above)
    e = euler_polar(0.7)
    fig, ax = plt.subplots(figsize=FS)
    for a, col in ((1.0, G2), (1.5, K)):
        i = int(np.argmin(abs(e["alpha_in"] - a)))
        x, _, cp = post.read_surface(os.path.join(post.RUNS, e["tag"][i], "surface.dat"))
        ax.plot(x, cp, color=col, lw=1.0, label=rf"$\alpha = {a:g}^\circ$")
    cps, cpb = post.cp_from_mis(1.0, 0.7), post.cp_from_mis(MIS_B, 0.7)
    for c, t in ((cps, r"$C_p^*$"), (cpb, r"$M_{is} = 1.3$")):
        ax.axhline(c, **REF)
        ax.text(0.985, c + 0.04, t, ha="right", va="top", fontsize=8)
    ax.set_xlabel(r"$x/c$")
    ax.set_ylabel(r"$C_p$")
    ax.set_xlim(-0.02, 1.02)
    ax.set_ylim(1.15, -1.7)  # inverted, negative up
    ax.legend(loc="lower center", ncol=2)
    save(fig, "naca_cp_M07.png")

    # 7-8: CL = 0.6 Mach sweep
    fc = [fixed_cl_target(t["tags"]) for t in jload(os.path.join(DATA, "fixedcl_p513.json"))]
    M = np.array([t["mach"] for t in fc])
    cd = np.array([t["CD"] for t in fc]) * 1e4
    mis = np.array([t["Mis_max_upper"] for t in fc])
    msh = np.array([t["Mis_shock"] if t["has_shock"] else np.nan for t in fc])
    cd0 = kc["CD0"] * 1e4

    fig, ax = plt.subplots(figsize=FS)
    ax.plot(M, cd, color=K, ls="-", lw=1.0, label="Euler")
    ax.axhline(cd0 + 20, color=K, ls=":", lw=0.7, label=r"$C_{D0}$ + 20 counts")
    mk = [(kc["M_DD_slope"], "v", r"$dC_D/dM = 0.1$"), (kc["M_DD_20counts"], "s", "+20 counts"),
          (kc["M_DD_Korn"], "+", "Korn")]
    for mm, sym, lab in mk:
        ax.plot(mm, np.interp(mm, M, cd), ls="none", marker=sym, ms=6.5 if sym != "+" else 5, mfc="none",
                mec=K, mew=0.9, label=r"$M_{DD}$, " + lab)
    ax.set_xlabel(r"$M_\infty$")
    ax.set_ylabel(r"$C_D$ [counts]")
    ax.set_xlim(0.62, 0.73)
    ax.set_ylim(0, 125)
    ax.legend(loc="upper left")
    save(fig, "naca_cd_CL06.png")

    hs = np.loadtxt(os.path.join(HSPM, "naca2412_hspmPG_CL0.60_sweep.dat"))  # M alpha CL Cpmin_up Cpmin_lo Cp* Mis_max_up
    fig, ax = plt.subplots(figsize=FS)
    ax.plot(M, mis, color=K, ls="-", lw=1.0, label=r"Euler, max")
    ax.plot(M, msh, ls="none", marker="o", ms=3.5, mfc="none", mec=K, mew=0.8, label="Euler, shock foot")
    sel = (hs[:, 0] <= 0.80) & np.isfinite(hs[:, 6])
    ax.plot(hs[sel, 0], hs[sel, 6], **(HS | {"label": "HSPM + PG, max"}))
    ax.axhline(1.0, **REF)
    ax.axhline(MIS_B, **REF)
    ax.set_xlabel(r"$M_\infty$")
    ax.set_ylabel(r"$M_{is}$")
    ax.set_xlim(0.55, 0.76)
    ax.set_ylim(0.8, 1.5)
    ax.legend(loc="upper left")
    save(fig, "naca_mis_CL06.png")

    # numbers the markers sit on (for the report text)
    print(f"CLmax {k2['CLmax']:.3f} at {k2['alpha_max']:.2f} deg; M0.5 buffet {k5['alpha_buffet']:.2f} deg "
          f"CL {k5['CL_buffet']:.3f}; M0.7 buffet {k7['alpha_buffet']:.3f} deg CL {k7['CL_buffet']:.3f}")
    print(f"CD0 {cd0:.2f} counts; M_DD slope {kc['M_DD_slope']:.4f} (CD {np.interp(kc['M_DD_slope'], M, cd):.1f}), "
          f"+20 {kc['M_DD_20counts']:.4f} (CD {np.interp(kc['M_DD_20counts'], M, cd):.1f}), Korn {kc['M_DD_Korn']:.3f}; "
          f"Mcrit {kc['M_crit']:.4f}, M_buffet {kc['M_buffet']:.4f}")
    print("Cp* %.4f, Cp(Mis 1.3) %.4f at M 0.7" % (cps, cpb))
    print("CL0.6 sweep: M, max Mis, shock-foot Mis")
    for a, b, c in zip(M, mis, msh):
        print(f"  {a:.2f} {b:.3f} {c:.3f}")


if __name__ == "__main__":
    main()
