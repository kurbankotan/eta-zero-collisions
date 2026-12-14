"""Figures of the theorem-led version: (1) exploratory zero landscape with the twelve arithmetic points,
(2) certified continuation tubes of the seven excursions. Usage: python3 figs_v3.py [1] [2]"""
import os as _os
HERE = _os.path.dirname(_os.path.abspath(__file__))
RESDIR = _os.path.join(HERE, 'results')
import sys, json, glob
from fractions import Fraction
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
sys.path.insert(0, HERE)
import etacore as E

mpl.rcParams.update({
    "font.family": "STIXGeneral", "mathtext.fontset": "stix", "font.size": 10.5,
    "axes.linewidth": 0.8, "axes.edgecolor": "#1a1a1a", "axes.labelsize": 11.5,
    "xtick.direction": "in", "ytick.direction": "in", "xtick.top": True, "ytick.right": True,
    "xtick.minor.visible": True, "ytick.minor.visible": True,
    "xtick.major.size": 4.5, "ytick.major.size": 4.5, "xtick.minor.size": 2.2, "ytick.minor.size": 2.2,
    "legend.fancybox": False, "legend.edgecolor": "#1a1a1a", "legend.framealpha": 1.0, "legend.fontsize": 9,
})
PLUM, OCHRE = "#6b3fa0", "#c2850c"
CONTEXT, INK, INK2 = "#a3a3a3", "#1a1a1a", "#5a5a5a"
DASHDOT = (0, (7, 2.5, 1.5, 2.5))
EIGEN = [(1, 23), (2, 22), (3, 21), (4, 20), (6, 18), (8, 16), (12, 12)]
OTHER = [(5, 19), (7, 17), (9, 15), (10, 14), (11, 13)]
EDG = json.load(open(_os.path.join(RESDIR, 'edges_results.json')))
ORDER = ["D", "E", "F", "G", "B", "A", "C"]
OUT = _os.path.join(HERE, "figures") + "/"
CONT = RESDIR + "/"

def tracks():
    return {n: E.trace(a, z) for n, (a, z) in E.SEEDS.items()}

def fig1():
    AV = np.round(np.arange(0.0, 1.75001, 0.0025), 6)
    XS = np.arange(0.0005, 20.0, 0.001)
    Wm = np.stack([E.wcoef(a) for a in AV], axis=1)
    Hm = np.empty((len(XS), len(AV))); Dm = np.empty((len(XS), len(AV)))
    for i0 in range(0, len(XS), 2500):
        ph = np.outer(XS[i0:i0 + 2500], E.U)
        Hm[i0:i0 + 2500] = np.cos(ph) @ Wm
        Dm[i0:i0 + 2500] = -(np.sin(ph) * E.U) @ Wm
    real_pts, defects = [], []
    for j, a in enumerate(AV):
        h, dh = Hm[:, j], Dm[:, j]
        sc = np.nonzero(np.sign(h[:-1]) != np.sign(h[1:]))[0]
        real_pts += [(a, v) for v in XS[sc] - h[sc] * (XS[sc + 1] - XS[sc]) / (h[sc + 1] - h[sc])]
        ex = np.nonzero(np.sign(dh[:-1]) != np.sign(dh[1:]))[0]
        defects += [(a, XS[i]) for i in ex if (dh[i] < 0 < dh[i + 1] and h[i] > 0) or (dh[i] > 0 > dh[i + 1] and h[i] < 0)]
    real_pts, defects = np.array(real_pts), np.array(defects)
    print("real points", len(real_pts), "defects", len(defects))
    tr = tracks()
    fig, ax = plt.subplots(figsize=(9, 5.4))
    ax.scatter(real_pts[:, 0], real_pts[:, 1], s=0.55, color=CONTEXT, linewidths=0, rasterized=True,
               label=r"real zeros of $H(a,\cdot)$ (float64 scan)")
    ax.scatter(defects[:, 0], defects[:, 1], s=9, marker="^", color=PLUM, linewidths=0,
               label="defects (nearby nonreal pair)")
    for A, B in EIGEN:
        aa = 0.5 * np.log(B / A)
        ax.axvline(aa, color=INK, lw=0.75, ls=DASHDOT)
        ax.text(aa, 20.25, f"${A}\\cdot{B}$", ha="center", va="bottom", fontsize=9)
    for A, B in OTHER:
        aa = 0.5 * np.log(B / A)
        ax.axvline(aa, color=INK2, lw=0.7, ls=(0, (1, 2.2)))
        ax.text(aa, 20.25, f"${A}\\cdot{B}$", ha="center", va="bottom", fontsize=8, color=INK2)
    for n in ORDER:
        aL, aR = float(EDG[n]["left"]["center"][0]), float(EDG[n]["right"]["center"][0])
        ax.plot([aL, aR], [0.35, 0.35], color=PLUM, lw=3.2, solid_capstyle="butt")
        t = tr[n]; i = int(np.argmax(t[:, 2]))
        xa, ya = t[i, 0], min(t[i, 1] + 0.45, 19.55)
        if t[i, 1] > 19.6:
            xa, ya = xa + 0.035, 19.3
        ax.text(xa, ya, n, ha="center", fontsize=10.5, fontstyle="italic", fontweight="bold", color=INK)
    z1014 = json.load(open(_os.path.join(RESDIR, 'zero_10_14.json')))
    ax.scatter([z1014["a_float"]], [float(z1014["center"][0])], marker="o", s=34, color=OCHRE, edgecolor=INK,
               linewidths=0.7, zorder=6, label=r"certified nonreal zero at $\frac{1}{2}\log\frac{14}{10}$")
    ax.plot([], [], color=PLUM, lw=3.2, label=r"certified excursion intervals $[a_L,a_R]$")
    ax.set_xlim(-0.02, 1.77); ax.set_ylim(0, 20); ax.set_xlabel(r"$a$"); ax.set_ylabel(r"$x=\mathrm{Re}\,z$")
    leg = ax.legend(loc="lower left", bbox_to_anchor=(0.0, 0.045), handletextpad=0.4)
    hs = getattr(leg, "legend_handles", None) or getattr(leg, "legendHandles")
    hs[0].set_sizes([12]); hs[1].set_sizes([30])
    plt.tight_layout(); plt.savefig(OUT + "fig_zero_landscape_v3.png", dpi=300); plt.close(fig)
    json.dump(dict(n_real=int(len(real_pts)), n_defects=int(len(defects))), open(OUT + "fig1_stats.json", "w"))

def load_runs(n):
    cont = CONT
    import os
    if os.path.exists(cont + f"result_{n}_chain0.json"):
        ch = json.load(open(cont + f"result_{n}_chain0.json"))["intervals"] + json.load(open(cont + f"result_{n}_chain1.json"))["intervals"]
        ed = json.load(open(cont + f"result_{n}_edges.json"))["edges"]
    else:
        r = json.load(open(cont + f"result_{n}_all.json")); ch = r["intervals"]
        try:
            ed = json.load(open(cont + f"result_{n}_edges.json"))["edges"]
        except FileNotFoundError:
            ed = r["edges"]
    return sorted(ch, key=lambda d: Fraction(d["a"][0])), ed

def fig2():
    tr = tracks()
    fig, axs = plt.subplots(2, 4, figsize=(11, 5.6))
    axs = axs.ravel()
    for p, n in enumerate(ORDER):
        ax = axs[p]
        ch, ed = load_runs(n)
        for d in ch:
            lo, hi = float(Fraction(d["a"][0])), float(Fraction(d["a"][1]))
            x0, x1, y0, y1 = d["box"]
            ax.add_patch(Rectangle((lo, y0), hi - lo, y1 - y0, facecolor=PLUM, alpha=0.22, edgecolor=PLUM, lw=0.4))
        for side in ("left", "right"):
            e = ed[side]; R0 = e["R0"]
            lo, hi = float(Fraction(R0["a"][0])), float(Fraction(R0["a"][1]))
            ax.add_patch(Rectangle((lo, 0), hi - lo, R0["box"][3], facecolor="none", edgecolor=OCHRE, lw=0.9, hatch="////"))
        t = tr[n]
        ax.plot(t[:, 0], t[:, 2], color=INK, lw=0.9)
        aL, aR = float(EDG[n]["left"]["center"][0]), float(EDG[n]["right"]["center"][0])
        ax.scatter([aL, aR], [0, 0], marker="*", s=70, color=OCHRE, edgecolor=INK, linewidths=0.5, zorder=5, clip_on=False)
        ax.set_xlim(aL - 0.06 * (aR - aL), aR + 0.06 * (aR - aL))
        top = max(max(d["box"][3] for d in ch), 0.12)
        ax.set_ylim(0, top * 1.22)
        lab = dict(boxstyle="square,pad=0.15", facecolor="white", edgecolor="none", alpha=0.9)
        ax.text(0.04, 0.95, n, transform=ax.transAxes, fontsize=12, fontstyle="italic", fontweight="bold", va="top", bbox=lab)
        ax.text(0.96, 0.95, f"{len(ch)} boxes", transform=ax.transAxes, fontsize=8.5, ha="right", va="top", color=INK2, bbox=lab)
        ax.tick_params(labelsize=8)
        ax.xaxis.set_major_locator(mpl.ticker.MaxNLocator(3))
        if p % 4 == 0:
            ax.set_ylabel(r"$\mathrm{Im}\,z$")
        ax.set_xlabel(r"$a$", fontsize=10)
    # panel 8: excursion A in the z-plane
    ax = axs[7]
    ch, ed = load_runs("A")
    for d in ch:
        x0, x1, y0, y1 = d["box"]
        ax.add_patch(Rectangle((x0, y0), x1 - x0, y1 - y0, facecolor="none", edgecolor=PLUM, lw=0.5, alpha=0.8))
    for side in ("left", "right"):
        b = ed[side]["R0"]["box"]
        ax.add_patch(Rectangle((b[0], b[2]), b[1] - b[0], b[3] - b[2], facecolor="none", edgecolor=OCHRE, lw=0.9, hatch="////"))
    t = tr["A"]
    ax.plot(t[:, 1], t[:, 2], color=INK, lw=0.9); ax.plot(t[:, 1], -t[:, 2], color=INK, lw=0.6, ls=(0, (2, 2)))
    xs = [float(EDG["A"]["left"]["center"][1]), float(EDG["A"]["right"]["center"][1])]
    ax.scatter(xs, [0, 0], marker="*", s=70, color=OCHRE, edgecolor=INK, linewidths=0.5, zorder=5)
    ax.axhline(0, color=CONTEXT, lw=0.6)
    ax.set_xlim(13.6, 15.05); ax.set_ylim(-0.62, 0.62)
    ax.text(0.04, 0.05, "A in the $z$-plane", transform=ax.transAxes, fontsize=10, fontstyle="italic", va="bottom")
    ax.set_xlabel(r"$\mathrm{Re}\,z$", fontsize=10); ax.tick_params(labelsize=8)
    handles = [Rectangle((0, 0), 1, 1, facecolor=PLUM, alpha=0.22, edgecolor=PLUM, lw=0.4),
               Rectangle((0, 0), 1, 1, facecolor="none", edgecolor=OCHRE, hatch="////", lw=0.9),
               mpl.lines.Line2D([], [], color=INK, lw=0.9),
               mpl.lines.Line2D([], [], marker="*", ls="none", color=OCHRE, markeredgecolor=INK, markersize=9)]
    fig.legend(handles, ["chain box (one zero, all $a$ in its interval)", "edge box $R_0$ (two zeros)",
                         "float64 track", "certified double zero"], loc="lower center", ncol=4, frameon=False,
               bbox_to_anchor=(0.5, -0.005))
    plt.tight_layout(rect=(0, 0.06, 1, 1)); plt.savefig(OUT + "fig_tubes.png", dpi=300); plt.close(fig)

if "1" in sys.argv[1:]:
    fig1()
if "2" in sys.argv[1:]:
    fig2()
