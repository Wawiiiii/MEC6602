"""Part 2 figures for the report (HW2 report style: Times / stix, 9 pt, 300 dpi, no titles, few curves).
Reads runs/<tag>/{wing1,wing2,tradeoff_g}.json and writes to HW3/report/figures/.
  python3 report_figures.py --tag euler115"""
import os, json, math, argparse
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from wingtools import Design, polar_cl_onset

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "report", "figures")
plt.rcParams.update({"font.family": "Times New Roman", "mathtext.fontset": "stix", "font.size": 9,
                     "axes.grid": True, "grid.color": "#dddddd", "grid.linewidth": 0.5,
                     "xtick.direction": "in", "ytick.direction": "in", "legend.fontsize": 8,
                     "legend.framealpha": 0.9, "lines.linewidth": 1.2})
FS = (3.3, 2.4)
K, G = "k", "0.55"   # final: black, baseline: grey

p = argparse.ArgumentParser(); p.add_argument("--tag", required=True)
a = p.parse_args()
R = os.path.join(HERE, "runs", a.tag)
W1 = json.load(open(os.path.join(R, "wing1.json")))
W2 = json.load(open(os.path.join(R, "wing2.json")))
D = lambda j: Design(**{k: j[k] for k in Design.keys})
os.makedirs(OUT, exist_ok=True)


def save(fig, name):
    fig.savefig(os.path.join(OUT, name), dpi=300, bbox_inches="tight", pad_inches=0.02)
    plt.close(fig)
    print("wrote", name)


def outline(d):
    yk, yt = d.etak * d.b / 2, d.b / 2
    t = math.tan(math.radians(d.sweep))
    pts = [(0, 0), (yt, t * yt), (yt, t * yt + d.ct), (yk, t * yk + d.ck), (0, d.cr)]
    y = [q[0] for q in pts] + [-q[0] for q in pts[::-1]]
    x = [q[1] for q in pts] + [q[1] for q in pts[::-1]]
    return np.array(y), np.array(x)


# planforms: wing 1 | wing 2, baseline dashed grey, final black
fig, axs = plt.subplots(1, 2, figsize=(6.6, 2.0))
for ax, W in zip(axs, (W1, W2)):
    for d, c, ls, lab in ((D(W["baseline_design"]), G, "--", "Baseline"), (D(W["final_design"]), K, "-", "Final")):
        y, x = outline(d)
        ax.plot(y, -x, color=c, ls=ls, label=lab)
    ax.set_aspect("equal")
    ax.set_xlim(-13.5, 13.5)
    ax.set_ylim(-8.0, 0.8)
    ax.set_xlabel(r"$y$ [m]")
axs[0].set_ylabel(r"$-x$ [m]")
h, l = axs[0].get_legend_handles_labels()
fig.tight_layout(w_pad=1.5, rect=(0, 0, 1, 0.86))
fig.legend(h, l, loc="upper center", ncol=2, bbox_to_anchor=(0.5, 0.80))
save(fig, "planforms.png")


# sizing sweeps (one at a time), objective vs variable; open = infeasible
def sizing(W, name, ylab, sign):
    H = W["history"]
    vs = []
    for h in H:
        for v, _ in h.get("sweeps", []):
            if v not in vs:
                vs.append(v)
    unit = dict(S=r"$S$ [m$^2$]", sweep=r"$\Lambda$ [deg]", b=r"$b$ [m]", taper=r"$c_t/c_r$", twt=r"tip twist [deg]")
    fig, axs = plt.subplots(1, len(vs), figsize=(6.6, 1.7))
    for ax, v in zip(np.atleast_1d(axs), vs):
        pts = sorted([(x, sign * h["obj"], h["feasible"]) for h in H for vv, x in h.get("sweeps", [])
                      if vv == v and h["obj"] is not None])
        x = np.array([q[0] for q in pts]); y = np.array([q[1] for q in pts]); f = np.array([q[2] for q in pts], bool)
        ax.plot(x, y, color=K, lw=0.9)
        ax.plot(x[f], y[f], "o", color=K, ms=3.5)
        ax.plot(x[~f], y[~f], "o", mfc="white", mec=K, ms=3.5)
        ax.set_xlabel(unit.get(v, v))
        ax.tick_params(labelsize=7.5)
    np.atleast_1d(axs)[0].set_ylabel(ylab)
    fig.tight_layout(w_pad=0.6)
    save(fig, name)


sizing(W1, "wing1_sizing.png", r"$L_{\max}$ [kN]", -1)
sizing(W2, "wing2_sizing.png", r"$D$ [kN]", 1)

# wing 1: effective angle along the span at C_L,max, with the stall angle of the polar
fig, ax = plt.subplots(figsize=FS)
for k, c, ls, lab in (("baseline", G, "--", "Baseline"), ("final", K, "-", "Final")):
    r = W1[k]
    o = r["onset_full"]
    ax.plot(o["eta"], o["alpha_e"], color=c, ls=ls, label=lab)
    ax.plot(r["eta_crit"], max(o["alpha_e"]), "v", color=c, ms=5)
a_st = polar_cl_onset(W1["final"]["polar"]["file"])[1]
a_sb = polar_cl_onset(W1["baseline"]["polar"]["file"])[1]
ax.axhline(a_st, color=K, ls=":", lw=0.9)
ax.axhline(a_sb, color=G, ls=":", lw=0.9)
ax.axvline(0.7, color="0.75", lw=0.8)
ax.set_xlabel(r"$\eta=2y/b$")
ax.set_ylabel(r"$\alpha_e$ at $C_{L,\max}$ [deg]")
ax.set_xlim(0, 1)
ax.legend(loc="lower left")
save(fig, "wing1_stall.png")

# wing 2: spanload at cruise
fig, ax = plt.subplots(figsize=FS)
for k, c, ls, lab in (("baseline", G, "--", "Baseline"), ("final", K, "-", "Final")):
    q = W2[k]["cruise_full"]
    cbar = W2[k + "_design"]["S"] / W2[k + "_design"]["b"]
    ax.plot(q["eta"], np.array(q["cl"]) * np.array(q["chord"]) / (q["CL"] * cbar), color=c, ls=ls, label=lab)
e = np.linspace(0, 1, 200)
ax.plot(e, 4 / math.pi * np.sqrt(1 - e ** 2), color=K, ls=":", lw=0.9, label="Elliptic")
ax.set_xlabel(r"$\eta=2y/b$")
ax.set_ylabel(r"$c_l\,c/(C_L\,\bar c)$")
ax.set_xlim(0, 1)
ax.legend(loc="lower left")
save(fig, "wing2_spanload.png")

# wing 2: buffet margin per strip, final at 1 g and at the design load factor, baseline at 1 g
gl = W2.get("gload", 1.3)
fig, ax = plt.subplots(figsize=FS)
a_on_f = polar_cl_onset(W2["final"]["polar"]["file"])[1]
a_on_b = polar_cl_onset(W2["baseline"]["polar"]["file"])[1]
qb = W2["baseline"]["cruise_full"]
ax.plot(qb["eta"], a_on_b - np.array(qb["alpha_e"]), color=G, ls="--", label=r"Baseline, 1 g")
q1 = W2["final"]["cruise_full"]
ax.plot(q1["eta"], a_on_f - np.array(q1["alpha_e"]), color=K, label=r"Final, 1 g")
qg = W2["final"]["g13_full"]
ax.plot(qg["eta"], a_on_f - np.array(qg["alpha_e"]), color=K, ls="-.", label=r"Final, %.2f g" % gl)
ax.axhline(0, color=K, lw=0.7)
ax.set_xlabel(r"$\eta=2y/b$")
ax.set_ylabel(r"$\alpha_{\mathrm{buf}}-\alpha_e$ [deg]")
ax.set_xlim(0, 1)
ax.set_ylim(-2.2, 2.2)
ax.legend(loc="lower left")
save(fig, "wing2_margin.png")

# wing 2: drag breakdown baseline vs final (stacked bars, counts)
fig, ax = plt.subplots(figsize=FS)
comp = [("CDi", "Induced", "0.25"), ("CDp", "Friction and form", "0.6"), ("CDw", "Wave", "0.85")]
x = np.arange(2); bottom = np.zeros(2)
for k, l, c in comp:
    v = np.array([W2[s]["cruise"][k] * 1e4 for s in ("baseline", "final")])
    ax.bar(x, v, 0.5, bottom=bottom, color=c, edgecolor="k", linewidth=0.6, label=l)
    bottom += v
ax.set_xticks(x, ["Baseline", "Final"])
ax.set_ylabel(r"$C_D$ [counts]")
ax.set_xlim(-0.6, 2.4)
ax.legend(loc="upper right")
ax.grid(axis="x")
save(fig, "wing2_drag.png")

# wing 2: minimum drag vs required buffet-free load factor
tg = os.path.join(R, "tradeoff_g.json")
if os.path.exists(tg):
    T = json.load(open(tg))
    if not any(abs(t["g_req"] - gl) < 1e-6 for t in T):   # add the final design at its own requirement
        T.append(dict(g_req=gl, D=W2["final"]["D"], feasible=W2["final"]["feasible"]))
        T.sort(key=lambda t: t["g_req"])
    fig, ax = plt.subplots(figsize=FS)
    g = np.array([t["g_req"] for t in T]); dd = np.array([t["D"] / 1e3 for t in T]); f = np.array([t["feasible"] for t in T])
    ax.plot(g, dd, color=K, lw=0.9)
    ax.plot(g[f], dd[f], "o", color=K, ms=4, label="Feasible")
    ax.plot(g[~f], dd[~f], "o", mfc="white", mec=K, ms=4, label="Infeasible")
    ax.set_xlabel(r"Required buffet-free load factor $n$")
    ax.set_ylabel(r"$D$ [kN]")
    ax.legend(loc="upper left")
    save(fig, "wing2_tradeoff.png")
