# -*- coding: utf-8 -*-
"""
Figures for the MATH 8720 deck.

Every figure is drawn at the exact size it occupies on the slide (build_deck.py
places it at that width), so a 14 pt label here is 14 pt on screen and matches
the slide text. Type scale, in points, kept in step with deckkit.py:
    chart title 16 bold, axis labels 14, tick labels and annotations 13.

Palette: two hues only, validated with the dataviz skill's checker --
  blue   #2a78d6  hyperbolic / Poincare, and the molecule graph as the subject
  orange #eb6834  Euclidean
Everything else is ink or grey, separated by dash pattern plus a direct label,
so identity is never carried by colour alone.
"""

from __future__ import print_function

import json
import math
import os

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT = "fig"
INK = "#171717"
MUTED = "#6B6B6B"
FAINT = "#BEBEBE"
BLUE = "#2a78d6"
ORANGE = "#eb6834"
WHITE = "#FFFFFF"

T_TITLE, T_LABEL, T_TICK, T_NOTE = 16, 14, 13, 13
POINCARE = u"Poincaré"

matplotlib.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "DejaVu Sans"],
    "mathtext.fontset": "custom",
    "mathtext.rm": "Arial",
    "mathtext.it": "Arial:italic",
    "mathtext.bf": "Arial:bold",
    "text.color": INK,
    "axes.labelcolor": INK,
    "axes.edgecolor": FAINT,
    "xtick.color": MUTED,
    "ytick.color": MUTED,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.titlesize": T_TITLE,
    "axes.titleweight": "bold",
    "axes.titlelocation": "left",
    "axes.titlepad": 12,
    "axes.labelsize": T_LABEL,
    "xtick.labelsize": T_TICK,
    "ytick.labelsize": T_TICK,
    "legend.frameon": False,
    "figure.dpi": 200,
    "savefig.dpi": 200,
    "savefig.transparent": True,
    "axes.unicode_minus": True,
})


# --------------------------------------------------------------- language
# MF_LANG=zh draws the same figures with Chinese labels into fig_zh/.  Every
# string that reaches matplotlib is looked up in ZH; anything not in the table
# (numbers, chemical names of assays, single letters) is left alone.
LANG = os.environ.get("MF_LANG", "en")
if LANG == "zh":
    OUT = "fig_zh"
    matplotlib.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei",
                                              "DejaVu Sans"]

ZH = {
    "4, 5, 6, ... all here": u"4、5、6、…… 都在这里",
    "edge: infinitely far from the centre": u"边界：离中心无穷远",
    "Euclidean plane": u"欧氏平面",
    POINCARE + " disk": u"庞加莱圆盘",
    "Euclidean": u"欧氏",
    POINCARE: u"庞加莱",
    "molecule graph": u"分子图",
    "tree": u"树",
    u"16 × 16 grid": u"16 × 16 网格",
    "cycle": u"环",
    "Ball of radius r: the vertices within distance r (average)":
        u"半径 r 的球：距离 r 以内的顶点数（平均）",
    "r (number of edges)": u"r（边数）",
    "number of vertices (log scale)": u"顶点数（对数坐标）",
    "Stress after fitting the molecule graph": u"拟合分子图之后的 stress",
    "coordinates per molecule": u"每个分子的坐标数",
    "stress (0 = perfect fit)": u"stress（0 = 完全吻合）",
    u"δ / diameter for each graph": u"每张图的 δ / 直径",
    "0 = exactly a tree        0.5 = largest possible":
        u"0 = 恰好是树        0.5 = 可能的最大值",
    "Stress in the disk minus stress in the plane":
        u"圆盘的 stress 减去平面的 stress",
    "left of 0: the disk fits better": u"0 的左边：圆盘拟合得更好",
    "Toxicity test SR-MMP": u"毒性测定 SR-MMP",
    "Toxicity test NR-AhR": u"毒性测定 NR-AhR",
    "Tanimoto, no embedding": u"Tanimoto，不做嵌入",
    "graph distance": u"图距离",
    "ROC-AUC (0.5 = random)": u"ROC-AUC（0.5 = 随机）",
    "paracetamol": u"对乙酰氨基酚",
    "aspirin": u"阿司匹林",
    "caffeine": u"咖啡因",
    "an atom": u"一个原子",
    "a chemical bond": u"一根化学键",
    "two molecules that look alike": u"看起来很像的两个分子",
    "two molecules that do not look alike": u"看起来完全不像的两个分子",
    "Tanimoto T = %.2f": u"Tanimoto T = %.2f",
    "20 labelled": u"20 个有标签",
    "480 to predict": u"480 个待预测",
    "shared\nslots": u"共有的\n槽",
    "only in i": u"只在 i 中",
    "only in j": u"只在 j 中",
    "%d of the %d molecules": u"%d 个分子（共 %d 个）",
    "each line joins a molecule to one of its 5 nearest\n"
    "neighbours; orange: toxic in this assay":
        u"每条线把一个分子连到最像它的 5 个分子之一；\n橙色：在这项测定中有活性",
    "toxic": u"有活性",
    "not toxic": u"无活性",
    "%s\nweight %.2f": u"%s\n权重 %.2f",
    "unlabelled": u"待预测",
    "weighted average of the four labels = %.2f": u"四个标签的加权平均 = %.2f",
    "a good ranking: AUC near 1": u"排得好：AUC 接近 1",
    "a useless ranking: AUC near 0.5": u"排得没用：AUC 接近 0.5",
    "predicted score: high": u"预测分数：高",
    "low": u"低",
    "orange: toxic": u"橙色：有活性",
    "the graph: only who is joined to whom": u"图：只记录谁和谁相连",
    "coordinates in the plane": u"平面里的坐标",
    "coordinates in the disk": u"圆盘里的坐标",
    "a tree: one path": u"树：只有一条路",
    "with a cycle: two paths": u"有圈：有两条路",
    u"hyperbolic plane:  πe$^\\rho$": u"双曲平面：πe$^\\rho$",
    u"tree, 3 children per vertex:  3$^L$": u"树，每顶点 3 个子节点：3$^L$",
    u"Euclidean plane:  πr$^2$": u"欧氏平面：πr$^2$",
    "distance from a point": u"到某一点的距离",
    "room at that distance": u"该距离处的空间",
    "distance in the graph": u"图上的距离",
    "distance between the coordinates": u"坐标之间的距离",
    "the line is a perfect fit": u"这条线表示完全吻合",
}


def tr(s):
    """The Chinese label, when one exists and the language is Chinese."""
    if LANG == "zh" and isinstance(s, str):
        return ZH.get(s, s)
    return s


def _translate_axes_methods():
    """Send every label matplotlib is given through the table above."""
    from matplotlib.axes import Axes

    def one(name, idx):
        orig = getattr(Axes, name)

        def wrapper(self, *a, **kw):
            a = list(a)
            if len(a) > idx and isinstance(a[idx], str):
                a[idx] = tr(a[idx])
            return orig(self, *a, **kw)
        setattr(Axes, name, wrapper)

    for name, idx in (("text", 2), ("annotate", 0), ("set_title", 0),
                      ("set_xlabel", 0), ("set_ylabel", 0)):
        one(name, idx)

    orig_ticks = Axes.set_yticklabels

    def yticks(self, labels, *a, **kw):
        return orig_ticks(self, [tr(x) for x in labels], *a, **kw)
    Axes.set_yticklabels = yticks


if LANG == "zh":
    _translate_axes_methods()


def ensure():
    if not os.path.isdir(OUT):
        os.makedirs(OUT)


def figure(w, h, **kw):
    """A figure of exactly w x h inches; constrained layout keeps every label
    inside, and no tight bbox is used, so the saved image is exactly w x h."""
    return plt.subplots(figsize=(w, h), constrained_layout=True, **kw)


def save(fig, name):
    p = os.path.join(OUT, name)
    fig.savefig(p)
    plt.close(fig)
    print("  ", p)
    return p


def load(task="SR-MMP"):
    return json.load(open("results/results_%s.json" % task))


def bare(ax):
    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.set_aspect("equal")


def node(ax, xy, label, filled=False, r=0.22, fs=T_LABEL):
    ax.add_patch(plt.Circle(xy, r, facecolor=BLUE if filled else WHITE,
                            edgecolor=BLUE if filled else INK, lw=1.8, zorder=3))
    ax.text(xy[0], xy[1], label, ha="center", va="center", fontsize=fs,
            fontweight="bold", color=WHITE if filled else INK, zorder=4)


def d_hyp(u, v):
    u, v = np.asarray(u, float), np.asarray(v, float)
    num = 2.0 * np.sum((u - v) ** 2)
    den = (1.0 - np.sum(u ** 2)) * (1.0 - np.sum(v ** 2))
    return float(np.arccosh(1.0 + num / den))


# ------------------------------------------------------- Morgan neighbourhood
def neighborhood():
    """Paracetamol with the radius-1 and radius-2 environment of the amide
    nitrogen highlighted: what one Morgan fingerprint slot records."""
    from rdkit import Chem, RDLogger
    from rdkit.Chem import AllChem
    from rdkit.Chem.Draw import rdMolDraw2D
    RDLogger.DisableLog("rdApp.*")

    mol = Chem.MolFromSmiles("CC(=O)Nc1ccc(O)cc1")
    AllChem.Compute2DCoords(mol)
    centre = 3
    for radius, tag in ((1, "r1"), (2, "r2")):
        env = Chem.FindAtomEnvironmentOfRadiusN(mol, radius, centre)
        atoms = set([centre])
        for b in env:
            bond = mol.GetBondWithIdx(b)
            atoms.add(bond.GetBeginAtomIdx())
            atoms.add(bond.GetEndAtomIdx())
        hl = {a: [(0.165, 0.470, 0.839)] for a in atoms}
        hlb = {b: [(0.165, 0.470, 0.839)] for b in env}
        d = rdMolDraw2D.MolDraw2DCairo(460, 340)
        o = d.drawOptions()
        o.clearBackground = False
        o.bondLineWidth = 3
        o.fillHighlights = True
        o.highlightRadius = 0.36
        d.DrawMoleculeWithHighlights(mol, "", hl, hlb, {}, {})
        d.FinishDrawing()
        p = os.path.join(OUT, "nbhd_%s.png" % tag)
        open(p, "wb").write(d.GetDrawingText())
        print("  ", p)


# ------------------------------------------------------------ Poincare disk
def poincare_disk():
    """Marks at hyperbolic distance 1, 2, 3, ... from the centre, along one
    radius. Euclidean radius of distance r is tanh(r/2)."""
    fig, ax = figure(5.2, 4.35)
    t = np.linspace(0, 2 * np.pi, 400)
    ax.plot(np.cos(t), np.sin(t), color=INK, lw=1.8)
    ax.plot([0, 1], [0, 0], color=FAINT, lw=1.2)
    ax.plot(0, 0, "o", color=INK, ms=6)
    ax.text(0, -0.07, "0", ha="center", va="top", fontsize=T_TICK, color=INK)
    for r in range(1, 9):
        rho = math.tanh(r / 2.0)
        ax.plot([rho, rho], [-0.045, 0.045], color=BLUE, lw=2.0)
        if r <= 3:
            ax.text(rho, 0.08, str(r), ha="center", va="bottom",
                    fontsize=T_LABEL, color=BLUE, fontweight="bold")
    ax.annotate("4, 5, 6, ... all here", xy=(0.975, 0.03), xytext=(0.32, 0.55),
                fontsize=T_NOTE, color=BLUE, ha="center",
                arrowprops=dict(arrowstyle="->", color=BLUE, lw=1.2))
    ax.text(0, -1.12, "edge: infinitely far from the centre", ha="center",
            va="top", fontsize=T_NOTE, color=MUTED)
    ax.set_xlim(-1.1, 1.1)
    ax.set_ylim(-1.32, 1.08)
    bare(ax)
    return save(fig, "poincare_disk.png")


# ------------------------------------------------------- tree, one triangle
def tree_triangle():
    """A small tree with the geodesic triangle D, E, G drawn in blue. In a
    tree every geodesic triangle is a tripod, so each side lies inside the
    union of the other two: delta = 0."""
    fig, ax = figure(5.2, 3.5)
    P = {"A": (0, 2), "B": (-1.6, 1), "C": (1.6, 1),
         "D": (-2.4, 0), "E": (-0.8, 0), "F": (0.8, 0), "G": (2.4, 0)}
    edges = [("A", "B"), ("A", "C"), ("B", "D"), ("B", "E"), ("C", "F"), ("C", "G")]
    tripod = {("B", "D"), ("B", "E"), ("A", "B"), ("A", "C"), ("C", "G")}
    for a, b in edges:
        hot = (a, b) in tripod
        ax.plot([P[a][0], P[b][0]], [P[a][1], P[b][1]],
                color=BLUE if hot else INK, lw=4.0 if hot else 1.8, zorder=1)
    for k, xy in P.items():
        node(ax, xy, k, filled=k in ("D", "E", "G"), r=0.27)
    ax.set_xlim(-2.8, 2.8)
    ax.set_ylim(-0.4, 2.4)
    bare(ax)
    return save(fig, "tree_triangle.png")


# ------------------------------------------------------------ path a-b-c-d
def four_point_path():
    fig, ax = figure(4.9, 0.95)
    xs = [0, 1.4, 2.8, 4.2]
    ax.plot([xs[0], xs[-1]], [0, 0], color=INK, lw=1.8, zorder=1)
    for x0, x1 in zip(xs[:-1], xs[1:]):
        ax.text((x0 + x1) / 2, 0.12, "1", ha="center", va="bottom",
                fontsize=T_TICK, color=MUTED)
    for x, k in zip(xs, "abcd"):
        node(ax, (x, 0), k, r=0.25)
    ax.set_xlim(-0.35, 4.55)
    ax.set_ylim(-0.32, 0.42)
    bare(ax)
    return save(fig, "four_point_path.png")


# ------------------------------------------- four points in a tree: an H
def four_point_tree():
    """The subtree spanned by four points of a tree: two pendant pairs joined
    by a middle path of length m (m = 0 or a pendant of length 0 allowed)."""
    fig, ax = figure(4.3, 1.7)
    P = {"a": (-2.3, 0.8), "b": (-2.3, -0.8), "u": (-0.9, 0.0),
         "v": (0.9, 0.0), "c": (2.3, 0.8), "d": (2.3, -0.8)}
    seg = [("a", "u", "p"), ("b", "u", "q"), ("u", "v", "m"),
           ("v", "c", "r"), ("v", "d", "s")]
    for a, b, lab in seg:
        (x0, y0), (x1, y1) = P[a], P[b]
        ax.plot([x0, x1], [y0, y1], color=BLUE if lab == "m" else INK,
                lw=3.2 if lab == "m" else 1.8, zorder=1)
        mx, my = (x0 + x1) / 2.0, (y0 + y1) / 2.0
        dy = 0.2 if (lab == "m" or my > 0) else -0.2
        ax.text(mx + (0.0 if lab == "m" else (-0.12 if mx < 0 else 0.12)),
                my + dy, lab, ha="center", va="center", fontsize=T_LABEL,
                style="italic", color=BLUE if lab == "m" else MUTED)
    for k in "uv":
        ax.plot(*P[k], "o", color=INK, ms=5, zorder=3)
    for k in "abcd":
        node(ax, P[k], k, r=0.25)
    ax.set_xlim(-2.75, 2.75)
    ax.set_ylim(-1.2, 1.2)
    bare(ax)
    return save(fig, "four_point_tree.png")


# ------------------------------------------------- order-reversing example
QI_POINTS = {"a": (0.0, 0.0), "b": (0.8, 0.0), "c": (-0.45, 0.45), "d": (0.2, 0.0)}
QI_GRAPH = {("a", "b"): 1, ("a", "c"): 2, ("a", "d"): 3,
            ("b", "c"): 1, ("b", "d"): 2, ("c", "d"): 1}


def qi_example():
    """The path a-b-c-d placed in the disk so that a is nearer to d than to b.
    All numbers are computed here and saved for the deck."""
    dh = {"%s%s" % k: d_hyp(QI_POINTS[k[0]], QI_POINTS[k[1]]) for k in QI_GRAPH}
    dg = {"%s%s" % k: v for k, v in QI_GRAPH.items()}
    c_needed = max(abs(dh[k] - dg[k]) for k in dh)
    json.dump({"points": QI_POINTS, "d_H": dh, "d_G": dg,
               "C_needed_with_K1": c_needed},
              open("results/qi_example.json", "w"), indent=2)

    fig, ax = figure(2.7, 2.7)
    t = np.linspace(0, 2 * np.pi, 400)
    ax.plot(np.cos(t), np.sin(t), color=INK, lw=1.8)
    ax.plot([-1, 1], [0, 0], color=FAINT, lw=0.8, zorder=0)
    ax.plot([0, 0], [-1, 1], color=FAINT, lw=0.8, zorder=0)
    offs = {"a": (-0.02, -0.17, "top"), "b": (0.0, 0.11, "bottom"),
            "c": (0.0, 0.11, "bottom"), "d": (0.03, 0.11, "bottom")}
    for k, (x, y) in QI_POINTS.items():
        ax.plot(x, y, "o", ms=11, mfc=WHITE, mec=INK, mew=1.8, zorder=3)
        dx, dy, va = offs[k]
        ax.text(x + dx, y + dy, k, ha="center", va=va, fontsize=T_LABEL,
                fontweight="bold", zorder=4)
    ax.set_xlim(-1.08, 1.08)
    ax.set_ylim(-1.08, 1.08)
    bare(ax)
    save(fig, "qi_disk.png")
    return c_needed


# ------------------------------------------------------- fitted coordinates
def embeddings():
    """The real fitted 2-D coordinates: Euclidean plane beside the disk."""
    z = np.load("results/coords_SR-MMP.npz")
    e = z["euclidean_dim2"]
    h = z["hyperbolic_dim2"]

    fig, axes = figure(9.6, 3.85, ncols=2)
    ax = axes[0]
    ax.scatter(e[:, 0], e[:, 1], s=12, c=ORANGE, alpha=0.75, linewidths=0)
    ax.set_title("Euclidean plane", color=ORANGE, loc="center")
    bare(ax)

    ax = axes[1]
    t = np.linspace(0, 2 * np.pi, 400)
    ax.plot(np.cos(t), np.sin(t), color=FAINT, lw=1.0, zorder=1)
    for r in (0.25, 0.5, 0.75):
        ax.plot(r * np.cos(t), r * np.sin(t), color=FAINT, lw=0.7, zorder=1)
    ax.scatter(h[:, 0], h[:, 1], s=14, c=BLUE, alpha=0.8, linewidths=0, zorder=3)
    ax.set_title(POINCARE + " disk", color=BLUE, loc="center")
    ax.set_xlim(-1.08, 1.08)
    ax.set_ylim(-1.08, 1.08)
    bare(ax)
    return save(fig, "embedding_2d.png")


# ------------------------------------------------------------ ball growth
def growth():
    G = json.load(open("results/growth.json"))
    series = [("molecule_graph", "molecule graph", BLUE, "-", 2.6),
              ("balanced_tree_b3_h5", "tree", INK, "--", 1.8),
              ("grid_16x16", u"16 × 16 grid", MUTED, "-.", 1.8),
              ("cycle_200", "cycle", MUTED, ":", 2.0)]

    fig, ax = figure(7.25, 4.75)
    for key, lab, col, ls, lw in series:
        b = G.get(key, {}).get("ball_sizes", [])
        if not b:
            continue
        r = np.arange(len(b))[:9]
        v = np.array(b)[:9]
        ax.plot(r, v, ls, color=col, lw=lw)
        ax.annotate(lab, (r[-1], v[-1]), xytext=(6, 0),
                    textcoords="offset points", fontsize=T_NOTE,
                    color=col, va="center",
                    fontweight="bold" if key == "molecule_graph" else "normal")
    ax.set_yscale("log")
    ax.set_title("Ball of radius r: the vertices within distance r (average)")
    ax.set_xlabel("r (number of edges)")
    ax.set_ylabel("number of vertices (log scale)")
    ax.set_xlim(0, 11.2)
    ax.set_xticks(range(0, 9))
    ax.grid(axis="y", color=FAINT, lw=0.6, alpha=0.6)
    ax.set_axisbelow(True)
    return save(fig, "growth.png")


# --------------------------------------------------------- stress vs dim
def stress_dim():
    R = load()
    dims = [2, 5, 10]
    eu = [R["embeddings"][str(d)]["euclidean"]["stress"] for d in dims]
    hy = [R["embeddings"][str(d)]["hyperbolic"]["stress"] for d in dims]

    fig, ax = figure(7.25, 5.0)
    ax.plot(dims, eu, "-o", color=ORANGE, lw=2.4, ms=9)
    ax.plot(dims, hy, "-o", color=BLUE, lw=2.4, ms=9)
    ax.annotate("Euclidean", (dims[0], eu[0]), xytext=(-14, 0),
                textcoords="offset points", color=ORANGE,
                fontsize=T_LABEL, fontweight="bold", ha="right", va="center")
    ax.annotate(POINCARE, (dims[0], hy[0]), xytext=(-14, 0),
                textcoords="offset points", color=BLUE,
                fontsize=T_LABEL, fontweight="bold", ha="right", va="center")
    for d, a, b in zip(dims, eu, hy):
        ax.annotate("%.3f" % a, (d, a), xytext=(0, 12), textcoords="offset points",
                    ha="center", fontsize=T_NOTE, color=ORANGE)
        ax.annotate("%.3f" % b, (d, b), xytext=(0, -14), textcoords="offset points",
                    ha="center", va="top", fontsize=T_NOTE, color=BLUE)
    ax.set_title("Stress after fitting the molecule graph")
    ax.set_xlabel("coordinates per molecule")
    ax.set_ylabel("stress (0 = perfect fit)")
    ax.set_xticks(dims)
    ax.set_xlim(-1.4, 11)
    ax.set_ylim(0.08, 0.40)
    ax.grid(axis="y", color=FAINT, lw=0.6, alpha=0.6)
    ax.set_axisbelow(True)
    return save(fig, "stress_dim.png")


# ----------------------------------------------------------- delta ranking
def delta_bars():
    d = load()["delta"]
    items = [("tree", d["controls"]["balanced_tree_b3_h5"]["delta_over_diam"], INK),
             ("molecule graph", d["molecule_graph"]["delta_over_diam"], BLUE),
             (u"16 × 16 grid", d["controls"]["grid_16x16"]["delta_over_diam"], MUTED),
             ("cycle", d["controls"]["cycle_200"]["delta_over_diam"], MUTED)]

    fig, ax = figure(7.25, 4.3)
    ypos = np.arange(len(items))[::-1]
    for y, (lab, v, col) in zip(ypos, items):
        ax.barh(y, v, height=0.55, color=col,
                alpha=1.0 if col in (BLUE, INK) else 0.55)
        ax.text(v + 0.012, y, "%.3f" % v, va="center", fontsize=T_LABEL,
                color=col, fontweight="bold" if col == BLUE else "normal")
    ax.set_yticks(ypos)
    ax.set_yticklabels([i[0] for i in items], fontsize=T_LABEL, color=INK)
    ax.set_title(u"δ / diameter for each graph")
    ax.set_xlabel(u"0 = exactly a tree        0.5 = largest possible")
    ax.set_xlim(0, 0.60)
    ax.grid(axis="x", color=FAINT, lw=0.6, alpha=0.6)
    ax.set_axisbelow(True)
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", length=0)
    return save(fig, "delta_bars.png")


# --------------------------------------------------------- control bars
def gap_runs():
    """Stress(disk) - stress(plane), 2 coordinates, for the four graphs: the
    five float64 fits from random starts (check_controls.py for the controls,
    verify_numerics.py for the molecule graph). Returns {key: list of gaps};
    falls back to the single run in results_SR-MMP.json if a file is missing."""
    R = load()
    ce = R["control_embeddings"]
    runs = {k: [ce[k]["hyp_minus_euc"]] for k in ce}
    runs["molecule_graph"] = [R["embeddings"]["2"]["hyperbolic"]["stress"]
                              - R["embeddings"]["2"]["euclidean"]["stress"]]
    if os.path.exists("results/controls_seeds.json"):
        cs = json.load(open("results/controls_seeds.json"))["controls_dim2"]
        for k in cs:
            runs[k] = [v["gap"] for v in cs[k]["seeds"].values()]
    if os.path.exists("results/numerics_check.json"):
        ns = json.load(open("results/numerics_check.json")).get("dim2_seeds", {})
        if ns:
            runs["molecule_graph"] = [v["gap"] for v in ns.values()]
    return runs


def control_gap():
    """Stress gain from curvature, per graph. Negative = the disk fits better.
    Bar = mean of five fits; the line spans the smallest and largest."""
    runs = gap_runs()
    items = [("tree", runs["balanced_tree_b3_h5"], INK),
             ("molecule graph", runs["molecule_graph"], BLUE),
             (u"16 × 16 grid", runs["grid_16x16"], MUTED),
             ("cycle", runs["cycle_200"], MUTED)]

    fig, ax = figure(7.25, 4.3)
    ypos = np.arange(len(items))[::-1]
    for y, (lab, vals, col) in zip(ypos, items):
        v, lo, hi = float(np.mean(vals)), float(np.min(vals)), float(np.max(vals))
        ax.barh(y, v, height=0.55, color=col,
                alpha=1.0 if col in (BLUE, INK) else 0.55)
        if len(vals) > 1:
            ax.plot([lo, hi], [y, y], color=INK, lw=1.4, solid_capstyle="butt",
                    zorder=3)
            for e in (lo, hi):
                ax.plot([e, e], [y - 0.12, y + 0.12], color=INK, lw=1.4, zorder=3)
        end = lo if v < 0 else hi
        off = -0.006 if v < 0 else 0.006
        ax.text(end + off, y, (u"%+.3f" % v).replace("-", u"−"), va="center",
                ha="right" if v < 0 else "left", fontsize=T_LABEL, color=col,
                fontweight="bold" if col == BLUE else "normal")
    ax.axvline(0, color=INK, lw=1.0)
    ax.set_yticks(ypos)
    ax.set_yticklabels([i[0] for i in items], fontsize=T_LABEL, color=INK)
    ax.set_title("Stress in the disk minus stress in the plane")
    ax.set_xlabel(u"left of 0: the disk fits better")
    ax.set_xlim(-0.245, 0.1)
    ax.grid(axis="x", color=FAINT, lw=0.6, alpha=0.6)
    ax.set_axisbelow(True)
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", length=0)
    return save(fig, "control_gap.png")


# ------------------------------------------------------------- few-shot
def fewshot():
    """Both toxicity tests side by side, same axes. The two embeddings in
    colour; the two no-embedding distances as reference lines."""
    dims = [2, 5, 10]
    fig, axes = figure(11.8, 3.2, ncols=2, sharey=True)
    for ax, task, name in ((axes[0], "SR-MMP", "Toxicity test SR-MMP"),
                           (axes[1], "NR-AhR", "Toxicity test NR-AhR")):
        R = load(task)

        def auc(dim, key):
            return R["fewshot"]["dim%d_shot10" % dim][key]["best"]["auc_mean"]

        tan = auc(2, "tanimoto_baseline")
        gph = auc(2, "graph_shortest_path")
        eu = [auc(d, "euclidean") for d in dims]
        hy = [auc(d, "hyperbolic") for d in dims]

        ax.axhline(tan, color=INK, lw=1.8, ls="--")
        ax.text(10.6, tan + 0.004, "Tanimoto, no embedding", va="bottom",
                ha="right", fontsize=T_NOTE, color=INK, fontweight="bold")
        ax.axhline(gph, color=MUTED, lw=1.6, ls=":")
        # put the graph-distance label on the side away from the dots at 10
        above = max(eu[-1], hy[-1]) < gph
        ax.text(10.6, gph + (0.004 if above else -0.004), "graph distance",
                va="bottom" if above else "top", ha="right",
                fontsize=T_NOTE, color=MUTED)
        ax.plot(dims, eu, "-o", color=ORANGE, lw=2.4, ms=9)
        ax.plot(dims, hy, "-o", color=BLUE, lw=2.4, ms=9)
        ax.annotate("Euclidean", (dims[0], eu[0]), xytext=(-12, 0),
                    textcoords="offset points", color=ORANGE, fontsize=T_NOTE,
                    fontweight="bold", ha="right", va="center")
        ax.annotate(POINCARE, (dims[0], hy[0]), xytext=(-12, 0),
                    textcoords="offset points", color=BLUE, fontsize=T_NOTE,
                    fontweight="bold", ha="right", va="center")
        ax.set_title(name)
        ax.set_xlabel("coordinates per molecule")
        ax.set_xticks(dims)
        ax.set_xlim(-1.6, 10.9)
        ax.grid(axis="y", color=FAINT, lw=0.6, alpha=0.6)
        ax.set_axisbelow(True)
    axes[0].set_ylabel("ROC-AUC (0.5 = random)")
    axes[0].set_ylim(0.53, 0.77)
    return save(fig, "fewshot.png")


# ==========================================================================
#  v4 figures: the background and the standard pipeline
# ==========================================================================

_SAMPLE = {}


def sample(task="SR-MMP", n=500, seed=0):
    """The exact 500 molecules of the experiment: same file, same seed, same
    order as run_experiment.py, checked against the saved similarity matrix."""
    if not _SAMPLE:
        import molgeom as M
        df = M.load_tox21(M.download_tox21("data"))
        sub = df[["smiles", task]].dropna()
        rng = np.random.default_rng(seed)
        idx = rng.choice(len(sub), min(n, len(sub)), replace=False)
        sub = sub.iloc[np.sort(idx)].reset_index(drop=True)
        z = np.load("results/coords_%s.npz" % task)
        _SAMPLE.update(smiles=sub["smiles"].tolist(), y=z["y"], sim=z["sim"],
                       d_graph=z["d_graph"], npz=z)
    return _SAMPLE


def _mol_png(smiles, w=420, h=320, highlight=None):
    """One molecule drawn by RDKit, returned as a PIL image plus the drawer
    (the drawer can map atom positions to pixels, for the annotations)."""
    from io import BytesIO
    from PIL import Image
    from rdkit import Chem, RDLogger
    from rdkit.Chem import AllChem
    from rdkit.Chem.Draw import rdMolDraw2D
    RDLogger.DisableLog("rdApp.*")
    mol = Chem.MolFromSmiles(smiles)
    AllChem.Compute2DCoords(mol)
    d = rdMolDraw2D.MolDraw2DCairo(w, h)
    o = d.drawOptions()
    o.clearBackground = False
    o.bondLineWidth = 3
    rdMolDraw2D.PrepareAndDrawMolecule(d, mol, highlightAtoms=highlight or [])
    d.FinishDrawing()
    return Image.open(BytesIO(d.GetDrawingText())), d, mol


def _show_mol(ax, smiles, title=None, w=420, h=320):
    im, d, mol = _mol_png(smiles, w, h)
    ax.imshow(np.asarray(im))
    ax.set_xlim(0, w)
    ax.set_ylim(h, 0)
    bare(ax)
    if title:
        ax.set_title(title, fontsize=T_LABEL, color=INK, loc="center",
                     fontweight="normal", pad=4)
    return d, mol


def molecules_intro():
    """Three everyday molecules, with one atom and one bond named."""
    names = [("CC(=O)Nc1ccc(O)cc1", "paracetamol"),
             ("CC(=O)Oc1ccccc1C(=O)O", "aspirin"),
             ("Cn1cnc2c1c(=O)n(C)c(=O)n2C", "caffeine")]
    # Chinese titles sit taller, so the panel needs a little more room
    fig, axes = figure(10.8, 3.15 if LANG == "zh" else 2.95, ncols=3)
    for ax, (smi, name) in zip(axes, names):
        _show_mol(ax, smi, name)
    d, mol = _mol_png(names[0][0])[1:]
    ax = axes[0]
    p_n = d.GetDrawCoords(3)                                 # the N atom
    b = mol.GetBondBetweenAtoms(0, 1)                        # the leftmost C-C bond
    p1 = d.GetDrawCoords(b.GetBeginAtomIdx())
    p2 = d.GetDrawCoords(b.GetEndAtomIdx())
    ax.annotate("an atom", xy=(p_n.x + 2, p_n.y + 14), xytext=(p_n.x + 10, 312),
                fontsize=T_NOTE, color=BLUE, ha="center", va="top",
                arrowprops=dict(arrowstyle="->", color=BLUE, lw=1.4))
    ax.annotate("a chemical bond", xy=((p1.x + p2.x) / 2, (p1.y + p2.y) / 2 + 4),
                xytext=(118, 26), fontsize=T_NOTE, color=BLUE, ha="center",
                arrowprops=dict(arrowstyle="->", color=BLUE, lw=1.4))
    return save(fig, "molecules_intro.png")


def similar_pairs():
    """One pair that looks alike and one that does not, with the real
    Tanimoto values. Indices picked from the sample for legibility."""
    s = sample()
    pairs = [(127, 298), (278, 375)]
    fig, axes = figure(7.9, 3.35, nrows=2, ncols=2)
    heads = ["two molecules that look alike",
             "two molecules that do not look alike"]
    for row, (i, j) in enumerate(pairs):
        _show_mol(axes[row][0], s["smiles"][i], w=440, h=290)
        _show_mol(axes[row][1], s["smiles"][j], w=440, h=290)
        tv = float(s["sim"][i, j])
        axes[row][0].text(0.0, 1.01, heads[row], transform=axes[row][0].transAxes,
                          ha="left", va="bottom", fontsize=T_LABEL,
                          fontweight="bold", color=INK)
        axes[row][1].text(1.0, 1.01, tr("Tanimoto T = %.2f") % tv,
                          transform=axes[row][1].transAxes, ha="right",
                          va="bottom", fontsize=T_LABEL, fontweight="bold",
                          color=BLUE if row == 0 else MUTED)
    return save(fig, "similar_pairs.png")


def fewshot_dots():
    """500 molecules, 20 of them labelled."""
    s = sample()
    rng = np.random.default_rng(1)
    pos = np.where(s["y"] == 1)[0]
    neg = np.where(s["y"] == 0)[0]
    lab = set(rng.choice(pos, 10, replace=False)) | set(rng.choice(neg, 10, replace=False))
    fig, ax = figure(4.5, 2.45)
    cols, rows = 25, 20
    for k in range(500):
        x, yy = k % cols, k // cols
        if k in lab:
            c = ORANGE if s["y"][k] == 1 else INK
            ax.plot(x, -yy, "o", ms=5.2, mfc=c, mec=c, zorder=3)
        else:
            ax.plot(x, -yy, "o", ms=4.0, mfc="none", mec=FAINT, mew=0.8)
    ax.set_xlim(-1, cols)
    ax.set_ylim(-rows, 1.8)
    ax.text(0, 0.9, "20 labelled", fontsize=T_NOTE, color=INK, va="bottom")
    ax.text(cols - 1, 0.9, "480 to predict", fontsize=T_NOTE, color=MUTED,
            va="bottom", ha="right")
    bare(ax)
    ax.set_aspect("equal")
    return save(fig, "fewshot_dots.png")


def venn_fingerprint():
    """Two fingerprints as sets: the intersection over the union."""
    fig, ax = figure(4.6, 2.5)
    t = np.linspace(0, 2 * np.pi, 400)
    for cx, col, lab in ((-0.5, BLUE, "A_i"), (0.5, ORANGE, "A_j")):
        ax.fill(cx + np.cos(t), np.sin(t), color=col, alpha=0.16, zorder=1)
        ax.plot(cx + np.cos(t), np.sin(t), color=col, lw=2.0, zorder=2)
        ax.text(cx + (-1.05 if cx < 0 else 1.05), 0.92, lab, fontsize=T_LABEL,
                color=col, fontweight="bold", ha="center")
    ax.text(0, 0, "shared\nslots", ha="center", va="center", fontsize=T_NOTE,
            color=INK, zorder=3)
    ax.text(-1.05, -0.45, "only in i", ha="center", fontsize=T_NOTE, color=MUTED)
    ax.text(1.05, -0.45, "only in j", ha="center", fontsize=T_NOTE, color=MUTED)
    ax.set_xlim(-2.0, 2.0)
    ax.set_ylim(-1.5, 1.35)
    bare(ax)
    return save(fig, "venn_fingerprint.png")


def knn_subgraph(seed_node=41, n_show=30):
    """A real piece of the 5-nearest-neighbour graph."""
    import networkx as nx
    import molgeom as M
    s = sample()
    g = M.knn_graph(s["sim"], k=5)
    order = list(nx.single_source_shortest_path_length(g, seed_node, cutoff=2))
    nodes = order[:n_show]
    sub = g.subgraph(nodes)
    pos = nx.spring_layout(sub, seed=4, k=1.6, iterations=300)

    fig, ax = figure(5.5, 3.5)
    for u, v in sub.edges():
        ax.plot([pos[u][0], pos[v][0]], [pos[u][1], pos[v][1]],
                color=FAINT, lw=1.0, zorder=1)
    tox = [v for v in sub if s["y"][v] == 1]
    non = [v for v in sub if s["y"][v] == 0]
    ax.scatter([pos[v][0] for v in non], [pos[v][1] for v in non], s=70,
               facecolor=WHITE, edgecolor=INK, linewidths=1.4, zorder=3)
    ax.scatter([pos[v][0] for v in tox], [pos[v][1] for v in tox], s=80,
               facecolor=ORANGE, edgecolor=ORANGE, zorder=4)
    ax.set_title(tr("%d of the %d molecules") % (sub.number_of_nodes(),
                                                 g.number_of_nodes()))
    ax.text(0.0, -0.02, "each line joins a molecule to one of its 5 nearest\n"
            "neighbours; orange: toxic in this assay",
            transform=ax.transAxes, fontsize=T_NOTE, color=MUTED, va="top")
    # fill the canvas: pad the narrow axis so the box matches the figure
    p = np.array(list(pos.values()))
    m, ar = 0.10, 5.5 / 3.0
    cx, cy = p[:, 0].mean(), p[:, 1].mean()
    wx = (p[:, 0].max() - p[:, 0].min()) + 2 * m
    wy = (p[:, 1].max() - p[:, 1].min()) + 2 * m
    wx = max(wx, wy * ar)
    wy = wx / ar
    ax.set_xlim(cx - wx / 2, cx + wx / 2)
    ax.set_ylim(cy - wy / 2, cy + wy / 2)
    bare(ax)
    return save(fig, "knn_subgraph.png")


def weighted_prediction():
    """The kernel estimate: near labels count more than far ones."""
    fig, ax = figure(5.3, 2.7)
    pts = [((-1.30, 0.70), 1, "right"), ((-1.05, -0.78), 1, "right"),
           ((1.45, 0.52), 0, "left"), ((2.35, -0.85), 0, "left")]
    num = den = 0.0
    for (x, yy), lab, side in pts:
        w = float(np.exp(-np.hypot(x, yy)))
        num += w * lab
        den += w
        col = ORANGE if lab else INK
        ax.plot([0, x], [0, yy], color=col, lw=0.8 + 5.0 * w, alpha=0.5,
                zorder=1, solid_capstyle="round")
        ax.plot(x, yy, "o", ms=12, mfc=col, mec=col, zorder=3)
        dx = -0.22 if side == "right" else 0.22
        ax.text(x + dx, yy, tr("%s\nweight %.2f")
                % (tr("toxic") if lab else tr("not toxic"), w),
                ha="right" if side == "right" else "left", va="center",
                fontsize=T_NOTE, color=col)
    ax.plot(0, 0, "s", ms=14, mfc=WHITE, mec=BLUE, mew=2.2, zorder=4)
    ax.text(0, 0.22, "unlabelled", ha="center", va="bottom", fontsize=T_NOTE,
            color=BLUE, fontweight="bold")
    ax.text(0, -1.45, tr("weighted average of the four labels = %.2f")
            % (num / den),
            ha="center", va="top", fontsize=T_LABEL, color=INK,
            fontweight="bold")
    ax.set_xlim(-3.4, 3.9)
    ax.set_ylim(-2.0, 1.3)
    bare(ax)
    return save(fig, "weighted_prediction.png")


def auc_ranking():
    """What a good and a useless ranking look like."""
    rng = np.random.default_rng(2)
    n, k = 48, 10
    good = np.zeros(n, bool)
    good[rng.choice(14, k, replace=False)] = True
    bad = np.zeros(n, bool)
    bad[rng.choice(n, k, replace=False)] = True

    fig, ax = figure(5.6, 2.15)
    for row, (mask, lab) in enumerate(((good, "a good ranking: AUC near 1"),
                                       (bad, "a useless ranking: AUC near 0.5"))):
        yy = -row * 2.0
        ax.text(0, yy + 0.55, lab, ha="left", va="bottom", fontsize=T_NOTE,
                color=INK if row == 0 else MUTED)
        for i in range(n):
            c = ORANGE if mask[i] else FAINT
            ax.plot(i, yy, "o", ms=7.0, mfc=c, mec=c)
    ax.annotate("", xy=(n - 1, 2.1), xytext=(0, 2.1),
                arrowprops=dict(arrowstyle="->", color=MUTED, lw=1.2))
    ax.text(0, 2.35, "predicted score: high", fontsize=T_NOTE, color=MUTED)
    ax.text(n - 1, 2.35, "low", fontsize=T_NOTE, color=MUTED, ha="right")
    ax.text(0, -2.75, "orange: toxic", fontsize=T_NOTE, color=ORANGE)
    ax.set_xlim(-1, n)
    ax.set_ylim(-3.2, 3.3)
    bare(ax)
    ax.set_aspect("auto")
    return save(fig, "auc_ranking.png")


def embed_schematic():
    """A graph has no coordinates; embedding gives it some, in a chosen space."""
    import networkx as nx
    g = nx.gnm_random_graph(14, 19, seed=5)
    pos = nx.spring_layout(g, seed=2, k=1.1)
    fig, axes = figure(9.2, 2.6, ncols=3)

    ax = axes[0]
    for u, v in g.edges():
        ax.plot([pos[u][0], pos[v][0]], [pos[u][1], pos[v][1]], color=INK, lw=1.2)
    ax.scatter([p[0] for p in pos.values()], [p[1] for p in pos.values()],
               s=60, facecolor=WHITE, edgecolor=INK, linewidths=1.4, zorder=3)
    ax.set_title("the graph: only who is joined to whom", fontsize=T_NOTE,
                 loc="center", fontweight="normal", color=MUTED)
    bare(ax)

    ax = axes[1]
    ax.add_patch(plt.Rectangle((-1, -1), 2, 2, fill=False, edgecolor=ORANGE, lw=1.8))
    p = np.array(list(pos.values()))
    p = 0.85 * p / np.abs(p).max()
    ax.scatter(p[:, 0], p[:, 1], s=55, color=ORANGE, zorder=3)
    ax.set_title("coordinates in the plane", fontsize=T_NOTE, loc="center",
                 fontweight="normal", color=ORANGE)
    ax.set_xlim(-1.25, 1.25)
    ax.set_ylim(-1.25, 1.25)
    bare(ax)

    ax = axes[2]
    t = np.linspace(0, 2 * np.pi, 400)
    ax.plot(np.cos(t), np.sin(t), color=BLUE, lw=1.8)
    r = np.linalg.norm(p, axis=1, keepdims=True)
    q = p / np.maximum(r, 1e-9) * np.tanh(1.6 * r)
    ax.scatter(q[:, 0], q[:, 1], s=55, color=BLUE, zorder=3)
    ax.set_title("coordinates in the disk", fontsize=T_NOTE, loc="center",
                 fontweight="normal", color=BLUE)
    ax.set_xlim(-1.25, 1.25)
    ax.set_ylim(-1.25, 1.25)
    bare(ax)
    return save(fig, "embed_schematic.png")


def tree_vs_graph():
    """A tree has one path between two vertices; a graph with cycles has more."""
    fig, axes = figure(5.0, 2.45, ncols=2)
    T = {0: (0, 1.6), 1: (-1.1, 0.8), 2: (1.1, 0.8), 3: (-1.7, 0.0),
         4: (-0.5, 0.0), 5: (0.5, 0.0), 6: (1.7, 0.0)}
    te = [(0, 1), (0, 2), (1, 3), (1, 4), (2, 5), (2, 6)]
    path = {(1, 3), (0, 1), (0, 2), (2, 6)}
    ax = axes[0]
    for a, b in te:
        hot = (a, b) in path
        ax.plot([T[a][0], T[b][0]], [T[a][1], T[b][1]],
                color=BLUE if hot else INK, lw=3.4 if hot else 1.4, zorder=1)
    for k, xy in T.items():
        ax.plot(*xy, "o", ms=11, mfc=WHITE, mec=INK, mew=1.4, zorder=3)
    for k, lab in ((3, "u"), (6, "v")):
        ax.text(T[k][0], T[k][1] - 0.3, lab, ha="center", va="top",
                fontsize=T_LABEL, fontweight="bold", color=BLUE)
    ax.set_title("a tree: one path", fontsize=T_NOTE, loc="center",
                 fontweight="normal", color=INK)
    ax.set_xlim(-2.2, 2.2)
    ax.set_ylim(-0.6, 2.0)
    bare(ax)

    G = {0: (0, 1.6), 1: (-1.1, 0.8), 2: (1.1, 0.8), 3: (-1.7, 0.0),
         4: (0, 0.1), 5: (1.7, 0.0)}
    ge = [(0, 1), (0, 2), (1, 3), (1, 4), (2, 4), (2, 5), (3, 4), (4, 5)]
    ax = axes[1]
    for a, b in ge:
        hot = (a, b) in {(1, 3), (0, 1), (0, 2), (2, 5)} or (a, b) in {(3, 4), (4, 5)}
        col = BLUE if (a, b) in {(1, 3), (0, 1), (0, 2), (2, 5)} else (
            ORANGE if (a, b) in {(3, 4), (4, 5)} else INK)
        ax.plot([G[a][0], G[b][0]], [G[a][1], G[b][1]], color=col,
                lw=3.4 if hot else 1.4, zorder=1)
    for k, xy in G.items():
        ax.plot(*xy, "o", ms=11, mfc=WHITE, mec=INK, mew=1.4, zorder=3)
    for k, lab in ((3, "u"), (5, "v")):
        ax.text(G[k][0], G[k][1] - 0.3, lab, ha="center", va="top",
                fontsize=T_LABEL, fontweight="bold", color=BLUE)
    ax.set_title("with a cycle: two paths", fontsize=T_NOTE,
                 loc="center", fontweight="normal", color=INK)
    ax.set_xlim(-2.2, 2.2)
    ax.set_ylim(-0.6, 2.0)
    bare(ax)
    return save(fig, "tree_vs_graph.png")


def growth_schematic():
    """How much room there is at distance r, in three spaces."""
    r = np.linspace(0, 6, 200)
    fig, ax = figure(5.5, 3.0)
    ax.plot(r, np.pi * r ** 2, "-", color=ORANGE, lw=2.4)
    ax.plot(r, np.pi * np.exp(r), "-", color=BLUE, lw=2.6)
    ax.plot(r, 3 ** r, "--", color=INK, lw=1.8)
    ax.set_yscale("log")
    for yy, txt, col, bold in ((1300, u"hyperbolic plane:  πe$^\\rho$", BLUE, True),
                               (620, u"tree, 3 children per vertex:  3$^L$", INK, False),
                               (240, u"Euclidean plane:  πr$^2$", ORANGE, False)):
        ax.text(0.15, yy, txt, color=col, fontsize=T_NOTE, va="center",
                fontweight="bold" if bold else "normal")
    ax.set_xlabel("distance from a point")
    ax.set_ylabel("room at that distance")
    ax.set_xlim(0, 6.6)
    ax.set_ylim(1, 4000)
    ax.grid(axis="y", color=FAINT, lw=0.6, alpha=0.6)
    ax.set_axisbelow(True)
    return save(fig, "growth_schematic.png")


def four_point_pairings():
    """The three ways of splitting four points into two pairs."""
    P = {"a": (0, 1), "b": (1, 1), "c": (0, 0), "d": (1, 0)}
    sets = [([("a", "b"), ("c", "d")], "$S_1$"),
            ([("a", "c"), ("b", "d")], "$S_2$"),
            ([("a", "d"), ("b", "c")], "$S_3$")]
    fig, axes = figure(5.4, 1.95, ncols=3)
    for ax, (pairs, lab) in zip(axes, sets):
        for u, v in pairs:
            ax.plot([P[u][0], P[v][0]], [P[u][1], P[v][1]], color=BLUE, lw=2.4,
                    zorder=1)
        for k, xy in P.items():
            node(ax, xy, k, r=0.19, fs=T_NOTE)
        ax.set_title(lab, fontsize=T_LABEL, loc="center", color=INK)
        ax.set_xlim(-0.45, 1.45)
        ax.set_ylim(-0.45, 1.45)
        bare(ax)
    return save(fig, "four_point_pairings.png")


def shepard():
    """Graph distance against fitted distance, for the plane and the disk."""
    z = np.load("results/coords_SR-MMP.npz")
    dG = z["d_graph"]
    n = dG.shape[0]
    iu, ju = np.triu_indices(n, 1)
    b = dG[iu, ju]
    rng = np.random.default_rng(0)
    pick = rng.choice(len(b), 6000, replace=False)

    def model(coords, hyp):
        u, v = coords[iu], coords[ju]
        if hyp:
            num = 2.0 * ((u - v) ** 2).sum(1)
            den = (1 - (u ** 2).sum(1)) * (1 - (v ** 2).sum(1))
            a = np.arccosh(1.0 + num / np.clip(den, 1e-12, None))
        else:
            a = np.linalg.norm(u - v, axis=1)
        s = float((a * b).sum() / (a * a).sum())
        return s * a

    fig, axes = figure(9.4, 3.2, ncols=2, sharey=True)
    for ax, (key, hyp, col, name) in zip(
            axes, (("euclidean_dim2", False, ORANGE, "Euclidean plane"),
                   ("hyperbolic_dim2", True, BLUE, POINCARE + " disk"))):
        a = model(z[key].astype(np.float64), hyp)
        x = b[pick] + rng.normal(0, 0.10, len(pick))
        ax.plot([0, 8], [0, 8], color=INK, lw=1.2, zorder=3)
        ax.scatter(x, a[pick], s=3, color=col, alpha=0.12, linewidths=0, zorder=2)
        ax.set_title(name, color=col, loc="center")
        ax.set_xlabel("distance in the graph")
        ax.set_xlim(0.2, 7.8)
        ax.set_ylim(0, 9)
        ax.grid(axis="y", color=FAINT, lw=0.6, alpha=0.6)
        ax.set_axisbelow(True)
    axes[0].set_ylabel("distance between the coordinates")
    axes[1].text(0.97, 0.06, "the line is a perfect fit", transform=axes[1].transAxes,
                 ha="right", fontsize=T_NOTE, color=MUTED)
    return save(fig, "shepard.png")


if __name__ == "__main__":
    ensure()
    print("neighbourhood:")
    neighborhood()
    print("figures:")
    poincare_disk()
    tree_triangle()
    four_point_path()
    four_point_tree()
    print("   C needed with K = 1: %.3f" % qi_example())
    embeddings()
    growth()
    stress_dim()
    delta_bars()
    control_gap()
    fewshot()
    print("v4 figures:")
    molecules_intro()
    similar_pairs()
    fewshot_dots()
    venn_fingerprint()
    knn_subgraph()
    weighted_prediction()
    auc_ranking()
    embed_schematic()
    tree_vs_graph()
    growth_schematic()
    four_point_pairings()
    shepard()
    print("done")
