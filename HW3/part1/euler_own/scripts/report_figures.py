"""Report figures for HW3 Part 1, own transonic airfoil (RAE 2822, 12.1 %), items 3 and 4,
and the NACA 2412 vs RAE 2822 comparisons. Plotting only: reads the cached results, runs nothing.

    py -3.11 report_figures.py      ->  HW3/report/figures/*.png

Sources (all values as in euler_own/RESULTS.md and hspm/RESULTS.md):
  euler_own/summary.json              M 0.70 polar rows, CL 0.6 sweep rows, buffet / M_DD numbers
  euler_own/runs/polar_M0.70/...      surface.dat of the Cp figure
  hspm/data/rae2822_hspmPG_M0.70_*    HSPM + Prandtl-Glauert polar at M 0.70
  euler_naca2412/data/*_p513*.json    NACA 2412 Euler (agent C)
Shock-foot M_is without a shock (subcritical, or a supersonic pocket closed by a gradual
recompression, M_is drop < 0.15 over 3 faces): the max upper-surface M_is (post.py: shock_foot).
"""
import json
import os

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import run_lib as rl

HERE = os.path.dirname(os.path.abspath(__file__))
OWN = os.path.dirname(HERE)                      # HW3/part1/euler_own
P1 = os.path.dirname(OWN)                        # HW3/part1
HW3 = os.path.dirname(P1)
OUT = os.path.join(HW3, "report", "figures")

plt.rcParams.update({"font.family": "Times New Roman", "mathtext.fontset": "stix", "font.size": 9,
                     "axes.grid": True, "grid.linewidth": 0.4, "grid.alpha": 0.35, "grid.color": "0.6",
                     "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
                     "xtick.direction": "in", "ytick.direction": "in",
                     "legend.fontsize": 7.5, "legend.frameon": True, "legend.framealpha": 0.9,
                     "legend.edgecolor": "0.8", "legend.handlelength": 2.0, "legend.borderpad": 0.3,
                     "legend.labelspacing": 0.25, "lines.linewidth": 1.0})
FS = (3.3, 2.4)
GREY = "0.5"
MIS_BUF = 1.3
GAMMA = 1.4


def save(fig, name):
    fig.savefig(os.path.join(OUT, name), dpi=300, bbox_inches="tight", pad_inches=0.02)
    plt.close(fig)
    print("wrote", name)


def cp_from_mis(mis, M, g=GAMMA):
    return 2 / (g * M**2) * (((1 + 0.5 * (g - 1) * M**2) / (1 + 0.5 * (g - 1) * mis**2)) ** (g / (g - 1)) - 1)


def crossing(x, y, level):
    for i in range(1, len(x)):
        if y[i - 1] < level <= y[i]:
            return x[i - 1] + (level - y[i - 1]) * (x[i] - x[i - 1]) / (y[i] - y[i - 1])
    return None


def read_xy(path):
    pts = []
    for line in open(path):
        p = line.split()
        if len(p) < 2:
            continue
        try:
            pts.append([float(p[0]), float(p[1])])
        except ValueError:
            continue
    return np.array(pts)


# ------------------------------------------------------------------ data
S = json.load(open(os.path.join(OWN, "summary.json")))
P70 = S["polar_M0.70"]
r70 = P70["rows"]
a70 = np.array([r["alpha"] for r in r70])
cl70 = np.array([r["cl"] for r in r70])
foot70 = np.array([r["mis_foot"] for r in r70])
max70 = np.array([r["mis_max_upper"] for r in r70])
A_BUF, CL_BUF = P70["alpha_buffet"], P70["cl_buffet"]          # 3.107 deg, 1.010

FC = S["fixedcl"]
fc = FC["rows"]
Mfc = np.array([r["mach"] for r in fc])
cdfc = np.array([r["cd"] for r in fc]) * 1e4
footfc = np.array([r["mis_foot"] for r in fc])
maxfc = np.array([r["mis_max"] for r in fc])
CD0 = FC["cd0"] * 1e4                                          # 6.72 counts

H = np.load(os.path.join(P1, "hspm", "data", "rae2822_hspmPG_M0.70.npz"))
HS = json.load(open(os.path.join(P1, "hspm", "data", "rae2822_hspmPG_M0.70_summary.json")))
ha, hcl, hmis = H["alpha"], H["CL"], H["mis_up"]
hsel = (ha >= -2.0 - 1e-9) & (ha <= 4.0 + 1e-9)                # same alpha range as the Euler polar

NP = json.load(open(os.path.join(P1, "euler_naca2412", "data", "polar_p513_M0.70.json")))
na = np.array([r["alpha"] for r in NP["runs"]])
ncl = np.array([r["CL"] for r in NP["runs"]])
NFC = json.load(open(os.path.join(P1, "euler_naca2412", "data", "fixedcl_p513.json")))
nM = np.array([r["mach"] for r in NFC])
ncd = np.array([r["CD"] for r in NFC]) * 1e4
N_A_BUF, N_CL_BUF = 1.25, 0.648                                 # euler_naca2412/RESULTS.md

os.makedirs(OUT, exist_ok=True)

# ------------------------------------------------------------------ 1. airfoil shapes
rae = read_xy(os.path.join(OWN, "geometry", "rae2822.dat"))
naca = read_xy(os.path.join(HW3, "grids", "naca2412_sharpTE.dat"))
fig, ax = plt.subplots(figsize=(6.6, 1.6))
ax.plot(rae[:, 0], rae[:, 1], "k-", lw=1.0, label="RAE 2822")
ax.plot(naca[:, 0], naca[:, 1], "--", color=GREY, lw=1.0, label="NACA 2412")
ax.set_aspect("equal")
ax.set_xlim(-0.02, 1.02)
ax.set_ylim(-0.075, 0.095)
ax.set_yticks([-0.05, 0.0, 0.05])
ax.set_xlabel("$x/c$")
ax.set_ylabel("$y/c$")
ax.legend(loc="lower right", ncol=2)
save(fig, "airfoils.png")

# ------------------------------------------------------------------ 2. CL(alpha) at M 0.7
fig, ax = plt.subplots(figsize=FS)
ax.plot(a70, cl70, "k-o", ms=2.5, label="Euler")
ax.plot(ha[hsel], hcl[hsel], "--", color=GREY, label="HSPM + PG")
ax.plot(A_BUF, CL_BUF, "o", ms=6, mfc="white", mec="k", mew=1.0, label="buffet onset (Euler)")
ax.set_xlabel(r"$\alpha$ [deg]")
ax.set_ylabel("$C_L$")
ax.set_xlim(-2.2, 4.2)
ax.legend(loc="upper left")
save(fig, "rae_cl_M07.png")

# ------------------------------------------------------------------ 3. M_is(alpha) at M 0.7
fig, ax = plt.subplots(figsize=FS)
ax.plot(a70, foot70, "k-o", ms=2.5, label="Euler, shock foot")
ax.plot(a70, max70, "-", color="0.65", lw=0.8, label="Euler, max upper")
hm = np.where(np.isfinite(hmis), hmis, np.nan)
ax.plot(ha[hsel], hm[hsel], "--", color=GREY, label="HSPM + PG, max upper")
ax.axhline(MIS_BUF, color="k", ls=":", lw=0.7)
ax.plot(A_BUF, MIS_BUF, "o", ms=6, mfc="white", mec="k", mew=1.0)
ax.plot(HS["alpha_onset"], MIS_BUF, "s", ms=5, mfc="white", mec=GREY, mew=1.0)
ax.set_xlabel(r"$\alpha$ [deg]")
ax.set_ylabel("$M_{is}$")
ax.set_xlim(-2.2, 4.2)
ax.set_ylim(0.85, 1.6)
ax.legend(loc="upper left")
save(fig, "rae_mis_M07.png")

# ------------------------------------------------------------------ 4. Cp at M 0.7, below / above onset
CP_ALPHAS = (2.5, 3.5)    # onset 3.11 deg: 2.5 below (weak shock, foot M_is 1.19), 3.5 just above (1.37)
fig, ax = plt.subplots(figsize=FS)
for al, st in zip(CP_ALPHAS, (dict(color=GREY, ls="--"), dict(color="k", ls="-"))):
    run = json.load(open(os.path.join(OWN, "runs", "polar_M0.70", "rae2822_513x257",
                                      rl.run_name(0.70, al), "result.json")))
    sd = rl.read_surface(os.path.join(OWN, run["dir"], "surface.dat"))   # "dir" = the kept attempt (try1/)
    ax.plot(sd[:, 0], sd[:, 2], lw=0.9, label=rf"$\alpha$ = {al:.1f}$^\circ$", **st)
cs, cb = rl.cp_star(0.70), cp_from_mis(MIS_BUF, 0.70)
ax.axhline(cs, color="k", ls=":", lw=0.6)
ax.axhline(cb, color="k", ls=":", lw=0.6)
ax.text(0.99, cs, "$C_p^*$", ha="right", va="bottom", fontsize=7.5)
ax.text(0.99, cb, "$M_{is}$ = 1.3", ha="right", va="top", fontsize=7.5)
ax.invert_yaxis()
ax.set_xlim(-0.02, 1.02)
ax.set_xlabel("$x/c$")
ax.set_ylabel("$C_p$")
ax.legend(loc="lower center")
save(fig, "rae_cp_M07.png")

# ------------------------------------------------------------------ 5. CD(M) at CL 0.6
fig, ax = plt.subplots(figsize=FS)
ax.plot(Mfc, cdfc, "k-o", ms=2.5, label="Euler")
ax.axhline(CD0 + 20, color="k", ls=":", lw=0.7)
for mm, mk, lab in ((FC["M_dd_slope"], "s", r"$\mathrm{d}C_D/\mathrm{d}M$ = 0.1"), (FC["M_dd_20counts"], "o", "+20 counts"),
                    (FC["M_dd_korn"], "^", "Korn")):
    ax.plot(mm, np.interp(mm, Mfc, cdfc), mk, ms=5.5, mfc="white", mec="k", mew=0.9, label=lab)
ax.set_xlabel(r"$M_\infty$")
ax.set_ylabel("$C_D$ [counts]")
ax.set_xlim(0.595, 0.805)
ax.set_ylim(0, 300)
ax.legend(loc="upper left")
save(fig, "rae_cd_CL06.png")

# ------------------------------------------------------------------ 6. M_is(M) at CL 0.6
fig, ax = plt.subplots(figsize=FS)
# without a shock (M <= 0.72) the shock-foot value is the max M_is (post.py): the foot is drawn only
# where a shock is detected (M >= 0.73), where it also equals the max (RESULTS.md)
shk = np.array([r["x_shock"] is not None for r in fc])
ax.plot(Mfc, maxfc, "k-", lw=1.0, label="max upper surface")
ax.plot(Mfc[shk], footfc[shk], "s", ms=3.5, mfc=GREY, mec=GREY, label="shock foot")
ax.axhline(1.0, color="k", ls=":", lw=0.7)
ax.axhline(MIS_BUF, color="k", ls=":", lw=0.7)
ax.plot(FC["M_crit"], 1.0, "s", ms=5, mfc="white", mec="k", mew=0.9)
ax.plot(FC["M_buffet"], MIS_BUF, "o", ms=6, mfc="white", mec="k", mew=0.9)
ax.set_xlabel(r"$M_\infty$")
ax.set_ylabel("$M_{is}$")
ax.set_xlim(0.595, 0.825)
ax.legend(loc="upper left")
save(fig, "rae_mis_CL06.png")

# ------------------------------------------------------------------ 7. CD(M) at CL 0.6, NACA vs RAE
fig, ax = plt.subplots(figsize=FS)
ax.plot(nM, ncd, "--s", color=GREY, ms=2.5, label="NACA 2412")
ax.plot(Mfc, cdfc, "k-o", ms=2.5, label="RAE 2822")
ax.set_xlabel(r"$M_\infty$")
ax.set_ylabel("$C_D$ [counts]")
ax.set_xlim(0.595, 0.805)
ax.set_ylim(0, 250)
ax.legend(loc="upper left")
save(fig, "cd_CL06.png")

# ------------------------------------------------------------------ 8. CL(alpha) at M 0.7, NACA vs RAE
fig, ax = plt.subplots(figsize=FS)
nsel = na <= 4.0 + 1e-9
ax.plot(na[nsel], ncl[nsel], "--s", color=GREY, ms=2.5, label="NACA 2412")
ax.plot(a70, cl70, "k-o", ms=2.5, label="RAE 2822")
ax.plot(N_A_BUF, N_CL_BUF, "o", ms=6, mfc="white", mec=GREY, mew=1.0)
ax.plot(A_BUF, CL_BUF, "o", ms=6, mfc="white", mec="k", mew=1.0, label="buffet onset")
ax.set_xlabel(r"$\alpha$ [deg]")
ax.set_ylabel("$C_L$")
ax.set_xlim(-2.2, 4.2)
ax.legend(loc="upper left")
save(fig, "cl_M07.png")

print(f"Euler M0.70 onset {A_BUF:.3f} deg CL {CL_BUF:.4f}; HSPM onset {HS['alpha_onset']:.3f} deg CL {HS['CL_onset']:.3f}")
print(f"CL0.6: CD0 {CD0:.2f}, slope {FC['M_dd_slope']:.4f}, 20c {FC['M_dd_20counts']:.4f}, Korn {FC['M_dd_korn']:.4f}, "
      f"buffet {FC['M_buffet']:.4f}, Mcrit {FC['M_crit']:.4f}")
for mm in (FC["M_dd_slope"], FC["M_dd_20counts"], FC["M_dd_korn"]):
    print(f"  CD at M {mm:.4f}: {np.interp(mm, Mfc, cdfc):.1f} counts")
print(f"NACA interp CL at 1.25 deg: {np.interp(1.25, na, ncl):.4f}")
