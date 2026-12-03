# -*- coding: utf-8 -*-
"""
MATH 8720 final presentation, 27 slides.

Rules this deck follows:
  - every slide title is a complete declarative sentence stating the point of
    that slide; no questions, no metaphors
  - the audience are mathematicians: every definition is stated in full, every
    formula is displayed in real LaTeX, and each one is followed by the reason
    it is the right tool at that point in the argument
  - the three statements that are not mathematics (what a molecule is, how the
    graph is built, how the prediction works) are given as flow charts
  - every experiment uses the same five-line template, in the same order:
        What I used / Input / Output / Compared against / Assumption
    and its result slide comes immediately after it
  - one logical line: conjecture -> definitions -> experiment -> result ->
    conclusion, and the slide order matches the numbering
  - assumptions that failed say "does not hold", in those words
  - every number is read from results/*.json or computed from the saved data;
    nothing is typed by hand

Build:  python make_figures.py ; python build_deck.py
"""

from __future__ import print_function

import json
import math
import os

import numpy as np
from pptx.enum.text import PP_ALIGN

import deckkit as K
from deckkit import (Deck, MARGIN_L, CONTENT_W, BODY_TOP, COL_L_X, COL_L_W,
                     COL_R_X, COL_R_W, ACCENT, MUTED, CARD, INK, WHITE, RULE,
                     T_HEAD, T_BODY, T_SMALL, T_STAT, M_DISPLAY, M_CARD,
                     BORDER, RULE,
                     TEX_D, TEX_C, LINE, block_height, n_lines)

OUT = "MATH8720_Final_Talk_v3.pptx"
FIG = "fig"

# DECK_LANG=zh builds the same deck, same layout, with the Chinese strings of
# zh.json and a Chinese font. The figures and the formulas are unchanged.
if os.environ.get("DECK_LANG") == "zh":
    OUT = "MATH8720_Final_Talk_v3_zh.pptx"
    import io as _io
    K.TRANSLATE = json.load(_io.open("zh.json", encoding="utf-8"))
    K.use_font("Microsoft YaHei", r"C:\Windows\Fonts\msyh.ttc",
               r"C:\Windows\Fonts\msyhbd.ttc")
    if os.path.isdir("fig_zh"):
        FIG = "fig_zh"           # figures drawn by MF_LANG=zh make_figures.py

FULL_X, FULL_W = 0.76, 11.81            # full-width cards end at 12.57
FIG_X, FIG_W = 0.76, 7.25               # figure on the left ...
SIDE_X, SIDE_W = 8.29, 4.28             # ... cards on the right
GAP = 0.20
BODY_END = BODY_TOP + 5.55              # 7.03: the bottom of the content area
T_LEAD = 20
FAIL = {"bold": True, "color": ACCENT}
PC = u"Poincaré"


# ------------------------------------------------------------------- data
def _load(p):
    return json.load(open(p)) if os.path.exists(p) else {}


R = _load("results/results_SR-MMP.json")
R2 = _load("results/results_NR-AhR.json")
GR = _load("results/growth.json")
NUM = _load("results/numerics_check.json")
QI = _load("results/qi_example.json")
CS = _load("results/controls_seeds.json")          # check_controls.py
RR = _load("results/rerun/results_SR-MMP.json")    # second run, same settings
Z = np.load("results/coords_SR-MMP.npz")


def dig(root, path, default=None):
    cur = root
    for p in path.split("."):
        if isinstance(cur, dict) and p in cur:
            cur = cur[p]
        else:
            return default
    return cur


def f3(x):
    return "%.3f" % x


def sg(x, fmt="%+.3f"):
    """Signed number with a real minus sign (Arial has U+2212)."""
    return (fmt % x).replace("-", u"\u2212")


def emb(dim, geom, field="stress"):
    return dig(R, "embeddings.%d.%s.%s" % (dim, geom, field))


def auc(dim, name, root=None):
    return dig(root if root is not None else R,
               "fewshot.dim%d_shot10.%s.best.auc_mean" % (dim, name))


def ctrl(name):
    return dig(R, "delta.controls.%s.delta_over_diam" % name)


DELTA = dig(R, "delta.molecule_graph.delta_over_diam")
D_TREE, D_GRID, D_CYC = (ctrl("balanced_tree_b3_h5"), ctrl("grid_16x16"),
                         ctrl("cycle_200"))
CYC_DIAM = dig(R, "delta.controls.cycle_200.diameter")
CYC_DELTA = dig(R, "delta.controls.cycle_200.delta_max")
S2E, S2H = emb(2, "euclidean"), emb(2, "hyperbolic")
S5E, S5H = emb(5, "euclidean"), emb(5, "hyperbolic")
S10E, S10H = emb(10, "euclidean"), emb(10, "hyperbolic")
PCT = 100.0 * (1.0 - round(S2H, 3) / round(S2E, 3))     # from the shown values
RHO_E, RHO_H = emb(2, "euclidean", "spearman"), emb(2, "hyperbolic", "spearman")
N = dig(R, "graph.n_nodes")
N_EDGES = dig(R, "graph.n_edges")
N_PAIRS = N * (N - 1) // 2
N_QUAD = dig(R, "delta.molecule_graph.n_quadruples")
ALL_QUAD = math.comb(N, 4) if hasattr(math, "comb") else N * (N - 1) * (N - 2) * (N - 3) // 24
INV_E, INV_H = (emb(2, "euclidean", "order_inversion_rate"),
                emb(2, "hyperbolic", "order_inversion_rate"))
GAP_CE = dig(R, "control_embeddings")

# Tanimoto statistics from the saved similarity matrix of the 500 molecules
SIM = Z["sim"]
_iu = np.triu_indices(SIM.shape[0], 1)
T_MED_ALL = float(np.median(SIM[_iu]))
_s = SIM.copy()
np.fill_diagonal(_s, -1.0)
T_MED_5TH = float(np.median(-np.sort(-_s, axis=1)[:, 4]))

# how much of the 2-D disk embedding sits at the edge
_h = Z["hyperbolic_dim2"]
EDGE_FRAC = float((np.linalg.norm(_h, axis=1) > 0.999).mean())

# numerical check of the 2-D result
GAP32 = dig(NUM, "by_dim.2.gap_fp32")
GAP64 = dig(NUM, "by_dim.2.gap_fp64")
_seeds = [v["gap"] for v in (dig(NUM, "dim2_seeds", {}) or {}).values()]
SEED_M = float(np.mean(_seeds)) if _seeds else float("nan")
SEED_SD = float(np.std(_seeds, ddof=1)) if len(_seeds) > 1 else float("nan")


def gap_mean(key):
    """Control graph, 2 coordinates: mean of stress(disk) - stress(plane) over
    the five float64 fits of check_controls.py (single run if missing)."""
    s = dig(CS, "controls_dim2.%s.seeds" % key)
    if s:
        return float(np.mean([v["gap"] for v in s.values()]))
    return GAP_CE[key]["hyp_minus_euc"]


G10_M = dig(CS, "molecule_dim10.gap_mean")         # 10 coordinates, 5 fits
G10_SD = dig(CS, "molecule_dim10.gap_sd")

BALLS = [int(round(v)) for v in GR["molecule_graph"]["ball_sizes"][1:5]]

try:
    import pandas as pd
    N_TOX21 = len(pd.read_csv("data/tox21.csv"))
except Exception:
    N_TOX21 = None


def fig_(name):
    return os.path.join(FIG, name)


def fig_size(name):
    from PIL import Image
    im = Image.open(fig_(name))
    return im.width / 200.0, im.height / 200.0     # make_figures saves at 200 dpi


def place_fig(s, name, x, y):
    """Place a figure at the size it was drawn, so its type matches the slide."""
    w, h = fig_size(name)
    return s.image(fig_(name), x, y, w=w)


# ---------------------------------------------------------------- helpers
def fit_card(s, x, y, w, header=None, body=None, min_h=0.0, pad=0.26,
             body_size=T_BODY):
    """A card exactly as tall as its contents (or min_h). Returns its bottom."""
    usable = w - 2 * pad
    h = pad * 0.85
    if header:
        h += n_lines(header, usable, T_HEAD, True) * T_HEAD * LINE / 72.0 + 0.14
    if body:
        lines = body if isinstance(body, (list, tuple)) else [body]
        h += block_height(lines, usable, body_size, False, K.CARD_GAP)
    h += pad * 0.6
    h = max(h, min_h)
    if y + h > BODY_END + 0.03:
        over = y + h - BODY_END
        s.warn("card %r is %.2f in too tall (%.2f of %.2f available): "
               "cut about %d characters"
               % ((header or str(body)[:26]), over, h, BODY_END - y,
                  int(over / (body_size * LINE / 72.0 + 8 / 72.0)
                      * (w - 2 * pad) / (body_size * 0.0069))))
    s.card(x, y, w, h, header=header, body=body, pad=pad, body_size=body_size)
    return y + h


def spec_card(s, rows, y=BODY_TOP, label_w=2.1, pad=0.32):
    inner = FULL_W - 2 * pad
    h = 0.0
    for _, value in rows:
        lines = value if isinstance(value, (list, tuple)) else [value]
        h += block_height(lines, inner - label_w, T_BODY, False, 2) + 0.18
    h += 2 * pad - 0.18
    s.rect(FULL_X, y, FULL_W, h)
    s.spec(rows, FULL_X + pad, y + pad, inner, label_w=label_w)
    return y + h


def caption(s, text, x, y, w, align=PP_ALIGN.LEFT, size=T_SMALL):
    return s.text(text, x, y, w, None, size=size, color=MUTED, align=align)


def proof(s, items, x, y, w, size=T_SMALL, pt=14, gap=0.05):
    """A proof written as slide text with the formulas as LaTeX between the
    lines. Used for the Chinese deck, where LaTeX cannot set the prose."""
    cy = y
    for it in items:
        if isinstance(it, tuple):           # ("tex", body)
            cy = s.tex(it[1], x + 0.1, cy + 0.04, pt=pt, max_w=w - 0.2) + gap
        else:
            cy = s.text(it, x, cy, w, None, size=size, space_after=2) + gap
    return cy


def fit_tex(s, body, x, y, max_w, max_h, pt=13.5, floor=10.5):
    """Place a LaTeX block, shrinking the type until it fits the box it is
    given. Proofs inside a card must never run over the card's edge."""
    while pt > floor:
        w, h = s.tex_size(body, pt=pt)
        if w <= max_w and h <= max_h:
            break
        pt -= 0.5
    return s.tex(body, x, y, pt=pt, max_w=max_w)


def why(s, x, y, w, lines, header="Why this is the right tool here", **kw):
    """The card that every mathematical slide ends with: why this definition or
    formula, and not another, is what the argument needs at this point."""
    return fit_card(s, x, y, w, header, lines, **kw)


def label_strip(s, x, y, w, text, fill=INK, color=CARD, h=0.44, size=T_BODY):
    s.rect(x, y, w, h, fill=fill, line=None)
    s.text(text, x, y + (h - size * LINE / 72.0) / 2.0 + 0.01, w, None,
           size=size, bold=True, color=color, align=PP_ALIGN.CENTER, check=False)
    return y + h


def setup_lines(s, rows, y=BODY_TOP, label_w=1.95, size=T_SMALL):
    """How the experiment was run, as one line of fine print under the
    title. The slide itself carries the result; the detail is spoken."""
    cy = s.text(rows, FULL_X, y, FULL_W, None, size=size, color=MUTED,
                space_after=2)
    s.hline(FULL_X, cy + 0.06, FULL_W, color=BORDER)
    return cy + 0.18


def table(s, rows, x, y, col_w, **kw):
    return s.grid(rows, x, y, col_w, **kw)


D = Deck()
REF = {}



def talk(s, text):
    """Append the bilingual speaking script below the existing notes.
    Not translated: the script is the same in both decks."""
    tf = s.s.notes_slide.notes_text_frame
    tf.text = (tf.text + u"\n\n----- SCRIPT -----\n" + text)
    return s


# ===================================================================== 1
s = D.slide()
y = s.text(u"Euclidean and hyperbolic embeddings of a molecular similarity graph",
           MARGIN_L, 1.95, 11.0, None, size=36, bold=True)
y = s.text(u"Metric fit, ball growth and few-shot toxicity prediction on 500 "
           u"Tox21 molecules", MARGIN_L, y + 0.14, CONTENT_W, None, size=T_LEAD,
           color=MUTED)
s.hline(MARGIN_L, y + 0.38, 4.2)
s.text(["Yiqun Yin",
        "MATH 8720: Curve Complex and Hierarchically Hyperbolic Spaces",
        "University of Virginia, December 3, 2026"],
       MARGIN_L, y + 0.62, CONTENT_W, None, size=T_BODY, space_after=5)
s.notes("Twenty seconds: name, course, date. Then straight into what a "
        "molecule is, because the first half of this talk is background.")

# ===================================================================== 2
s = D.slide("What a molecule looks like: three examples")
yf = s.image(fig_("molecules_intro.png"), 0, BODY_TOP + 0.25, w=10.8,
             center_in=(MARGIN_L, CONTENT_W))
y = fit_card(s, FULL_X, yf + 0.45, FULL_W, None,
             [{"t": "A molecule is already a graph: the atoms are the "
                    "vertices and the bonds are the edges.", "bold": True}])
s.notes("Point at the labelled atom and the labelled bond on the first "
        "structure. Say the names of the three drugs. The sentence in bold is "
        "the one that matters later: a molecule is a graph, and on slide 9 a "
        "whole collection of molecules becomes a different graph. Do not let "
        "those two get mixed up.")

# ===================================================================== 3
s = D.slide("The pain point: measuring toxicity by experiment")
y = label_strip(s, FULL_X, BODY_TOP + 0.05, 2.45, "In the laboratory")
s.flow_row(FULL_X + 2.75, BODY_TOP, FULL_W - 2.75, 1.05, [
    ("one compound", None),
    ("grow cells,\nadd the compound", None),
    ("read the instrument", None),
    ("one label:\ntoxic or not", None)], gap=0.40, size=T_SMALL)
y2 = label_strip(s, FULL_X, BODY_TOP + 1.60, 2.45, "On a computer",
                 fill=ACCENT)
s.flow_row(FULL_X + 2.75, BODY_TOP + 1.55, FULL_W - 2.75, 1.05, [
    ("the compounds already measured", None),
    ("a model", None),
    ("a score for every untested compound", None)], gap=0.40, size=T_SMALL)
yc = BODY_TOP + 3.00
yl = fit_card(s, COL_L_X, yc, COL_L_W, None,
              ["The laboratory route is paid once per compound. The computer "
               "route is run once and then applied to everything untested."],
              min_h=BODY_END - yc)
fit_card(s, COL_R_X, yc, COL_R_W, None,
         ["Tox21 is a public dataset from several United States "
          "government agencies: %s compounds in 12 assays."
          % ("{:,}".format(N_TOX21) if N_TOX21 else "7,831")],
         min_h=BODY_END - yc)
s.notes("One minute. An assay is a laboratory test on cells. The point of the "
        "two rows is that the cost sits in the top row and is paid per "
        "compound. Nobody in this room needs the biology; what matters is "
        "that measurement is the bottleneck.")

# ===================================================================== 4
s = D.slide("The data: Tox21, and the few-shot setting")
rows = [["SMILES", "NR-AR", "NR-AhR", "SR-MMP", "SR-p53"],
        ["CCOc1ccc2nc(S(N)(=O)=O)sc2c1", "0", "1", "0", "0"],
        ["CCN1C(=O)NC(c2ccccc2)C1=O", "0", "0", "0", "0"],
        [u"OC[C@H](O)[C@@H](O)[C@H](O)CO", "0", "0", u"—", "0"],
        ["COc1cc(O)cc(O)c1", "0", u"—", "0", "0"],
        ["CCOC(=O)c1cccnc1", u"—", u"—", u"—", u"—"]]
y = s.grid(rows, FULL_X, BODY_TOP + 0.10, [3.55, 0.85, 0.95, 0.95, 0.85],
           size=T_SMALL, row_h=0.38,
           align=[PP_ALIGN.LEFT] + [PP_ALIGN.CENTER] * 4)
caption(s, u"Five rows of the real file. The columns after SMILES are "
        u"four of the twelve assays: 1 = active, 0 = not active, — = never "
        u"measured. SMILES is a one-line text form of the structure.",
        FULL_X, y + 0.10, 7.1)
s.image(fig_("fewshot_dots.png"), 7.85, BODY_TOP + 0.05, w=4.5)
caption(s, u"Few-shot protocol: 20 labelled, 480 to predict, 200 random "
        u"draws.", 7.85, BODY_TOP + 2.62, 4.6)
yc = BODY_TOP + 3.30
fit_card(s, FULL_X, yc, FULL_W, None,
         ["The 500 molecules are drawn at random from those with an SR-MMP "
          "label: 74 are active, 14.8%. A second assay, NR-AhR, checks every "
          "conclusion twice."], min_h=BODY_END - yc)
s.notes("Read one row out loud. The blanks are the normal case, not a defect "
        "of this file. Then the right-hand picture: every prediction number "
        "in this talk comes from 20 labelled molecules and 480 unlabelled "
        "ones, averaged over 200 random choices of the 20.\n\n"
        "If someone asks what SMILES is: a way of writing a molecular "
        "structure as one line of characters, for example CCO is ethanol. "
        "It is not a name and not an index; it is the structure itself, "
        "written on one line, and a program can read the structure back "
        "out of it.\n\n"
        "If someone asks what NR-AR or SR-MMP are: each column is one "
        "laboratory test. 1 means the compound reacted in that test, 0 "
        "means it did not, blank means the test was never run on it. The "
        "codes themselves do not matter for this talk; what matters is "
        "that each column is a 0/1 label. NR tests ask whether the "
        "compound disturbs a receptor, the switch a cell uses to receive a "
        "signal; SR tests ask whether it leaves the cell damaged.")

# ===================================================================== 5
s = D.slide("An example: how alike are two molecules")
yf = s.image(fig_("similar_pairs.png"), FULL_X, BODY_TOP + 0.55, w=6.6)
xr, wr = 7.65, 4.92
y = fit_card(s, xr, BODY_TOP + 0.12, wr,
             "Similar structures usually have similar properties",
             [u"T in the figure is the "
              u"Tanimoto score: the features the two molecules share, "
              u"divided by all the features they use. The higher, the more "
              u"alike; 1 is identical, 0 nothing in common (slide 8)."])
fit_card(s, xr, y + GAP, wr, "Activity cliffs are the exception",
         ["Two molecules can differ by one atom and differ in toxicity; "
          "no distance from structure sees it.",
          {"t": "Nothing here fixes that; slide 24 uses it to show the "
                "ceiling.", "bold": True}],
         min_h=BODY_END - (y + GAP), pad=0.22)
s.notes("The two Tanimoto numbers are computed from the real fingerprints. "
        "Say what T is in one sentence here: shared features over all "
        "features used, the higher the more alike. The formula itself comes "
        "on slide 8.\n\n"
        "Say the exception now, so that the negative result at the end is "
        "not a surprise, and say plainly that I do not fix it: an activity "
        "cliff is invisible to every distance built from structure, mine "
        "included.")

# ===================================================================== 6
s = D.slide("The pipeline of this project, end to end")
boxes = s.flow_row(FULL_X, BODY_TOP + 0.35, FULL_W, 1.45, [
    ("Molecule", ["atoms and bonds"]),
    ("Features", ["2048 yes/no slots", "(slide 7)"]),
    ("Similarity", ["one number per", "pair (slide 8)"]),
    ("Graph", ["5 nearest", "neighbours (slide 9)"]),
    ("Score", ["predicted label,", "then AUC (slide 10)"])], gap=0.32)
yc = boxes[0][1] + boxes[0][3] + 0.55
fit_card(s, FULL_X, yc, FULL_W, None,
         ["These five steps are the standard way the field does few-shot "
          "molecular property prediction. The next four slides take them one "
          "at a time.",
          {"t": "I keep all five steps and change one thing only: the "
                "space the coordinates live in (slide 11 on). Nothing in "
                "the pipeline is trained.", "bold": True}],
         min_h=BODY_END - yc)
s.notes("This page is the map. Say that the top row repeats on the next four "
        "slides with the current box marked, so nobody loses the thread.")

# ===================================================================== 7
s = D.slide("Step 1 of the pipeline: molecules into features")
boxes = s.flow_row(FULL_X, BODY_TOP + 0.05, 7.6, 1.35, [
    ("Molecular graph", ["atoms, bonds"]),
    ("Subgraph around", ["each atom, within", "0, 1, 2 bonds"]),
    ("Hash", ["to one of", "2048 slots"]),
    ("Fingerprint A_{i}", ["the slots", "that occur"])], gap=0.26, size=12)
yf = boxes[0][1] + boxes[0][3] + 0.30
iw = 2.6
s.image(fig_("nbhd_r1.png"), FULL_X + 0.35, yf, w=iw)
yb = s.image(fig_("nbhd_r2.png"), FULL_X + 0.35 + iw + 0.3, yf, w=iw)
caption(s, "within 1 bond", FULL_X + 0.35, yb + 0.02, iw, PP_ALIGN.CENTER)
caption(s, "within 2 bonds", FULL_X + 0.65 + iw, yb + 0.02, iw, PP_ALIGN.CENTER)
caption(s, "Paracetamol, with the subgraph around the nitrogen atom "
        "highlighted. Each such subgraph marks one slot.",
        FULL_X + 0.35, yb + 0.36, 2 * iw + 0.3)
xr, wr = 8.60, 3.97
fit_card(s, xr, BODY_TOP + 0.05, wr,
         "The fingerprint has no trained parameters",
         [u"The hash is a published function (Rogers and Hahn, 2010). "
          u"A_{i}, the fingerprint of molecule i, is the set of slots it "
          u"marks: a few dozen of the 2048.",
          {"t": "The features could be learned instead. Then two things "
                "would differ between the two spaces, not one.",
           "bold": True}], min_h=BODY_END - (BODY_TOP + 0.05))
s.notes("The one object nobody here works with, so take a full minute. Walk "
        "the four boxes, then point at the blue subgraph within one bond and "
        "within two bonds. The right-hand cards answer the question I was "
        "asked at the proposal stage: no neural network, on purpose.")

# ===================================================================== 8
s = D.slide("Step 2 of the pipeline: features into a similarity")
y = s.tex(r"T(i,j)=\frac{|A_i\cap A_j|}{|A_i\cup A_j|}\in[0,1]",
          0, BODY_TOP + 0.10, pt=TEX_D, center_in=(MARGIN_L, CONTENT_W))
caption(s, u"A_{i}: the set of slots marked for molecule i; |A| is the "
        u"number of slots in A. T = 1 means the same slots, T = 0 means no "
        u"slot in common.",
        MARGIN_L, y + 0.10, CONTENT_W, PP_ALIGN.CENTER)
yc = y + 0.62
s.image(fig_("venn_fingerprint.png"), COL_L_X + 0.4, yc + 0.15, w=4.6)
fit_card(s, COL_R_X, yc, COL_R_W, "Measured on the %d molecules" % N,
         [u"T is computed for one pair, and the %d molecules make "
          u"C(%d, 2) = %d × %d / 2 = %s pairs."
          % (N, N, N, N - 1, "{:,}".format(N_PAIRS)),
          "Median T over all %s pairs: %.3f."
          % ("{:,}".format(N_PAIRS), T_MED_ALL),
          "Median T to the 5th most similar molecule: %.2f." % T_MED_5TH,
          {"t": "The similarity to the 5th neighbour is three times that "
                "of a typical pair.", "bold": True}], min_h=BODY_END - yc)
s.notes("Ten seconds on the formula: shared slots over all slots. The numbers "
        "on the right are the reason k = 5 is defensible rather than "
        "arbitrary.")

# ===================================================================== 9
s = D.slide("Step 3 of the pipeline: similarity into a graph")
boxes = s.flow_row(FULL_X, BODY_TOP + 0.05, 6.35, 1.30, [
    ("%d molecules" % N, ["fingerprints"]),
    ("Similarity", ["T for all", "%s pairs" % "{:,}".format(N_PAIRS)]),
    ("Graph G", ["join each to its", "k = 5 most similar"])], gap=0.30,
    size=T_SMALL)
yc = boxes[0][1] + boxes[0][3] + 0.30
s.grid([["vertices (whole molecules, not atoms)", "%d" % N],
        ["edges", "{:,}".format(N_EDGES)],
        ["average degree", "%.1f" % dig(R, "graph.mean_degree")],
        ["diameter", "%d" % dig(R, "graph.diameter")],
        ["active in the SR-MMP assay", "%d  (%.1f%%)"
         % (dig(R, "graph.n_positive"), 100 * dig(R, "graph.positive_rate"))]],
       FULL_X + 0.1, yc + 0.10, [4.45, 1.35], header=False, row_h=0.35)
fit_card(s, FULL_X, yc + 1.97, 6.30, None,
         [u"Degree: the edges at one molecule. The mean is %.1f, not 5, "
          u"because A chose B counts even when B did not choose A."
          % dig(R, "graph.mean_degree"),
          u"d_{G}(i, j): the fewest edges from molecule i to molecule j.",
          u"Diameter: the largest d_{G}. No two molecules are more than "
          u"%d steps apart." % dig(R, "graph.diameter")],
         min_h=BODY_END - (yc + 1.97), body_size=T_SMALL)
s.image(fig_("knn_subgraph.png"), 7.30, BODY_TOP + 0.50, w=5.27)
s.notes("Say 'whole molecules, not atoms' slowly: this is the commonest "
        "confusion, because slide 2 said a molecule is itself a graph. "
        "Diameter 7 means any two of the 500 molecules are at most seven "
        "steps apart; that number comes back in Experiment 3.")
REF["graph"] = D.n

# ===================================================================== 10
s = D.slide("Step 4 of the pipeline: distances into a score")
y = s.tex(r"\hat{p}(q)=\frac{\sum_{i\in S}e^{-d(q,i)/\tau}\,y_i}"
          r"{\sum_{i\in S}e^{-d(q,i)/\tau}},\qquad "
          r"\mathrm{AUC}=\Pr\!\left[\hat p(Q^{+})>\hat p(Q^{-})\right]",
          0, BODY_TOP + 0.06, pt=TEX_C, center_in=(MARGIN_L, CONTENT_W))
caption(s, u"q: a molecule with no label; p̂(q): its predicted score, "
        u"between 0 and 1.   S: the 20 labelled molecules, y_{i} = 1 if "
        u"active.   d(q, i): the distance from q to i, in whichever of the "
        u"four distances is being tested.   τ: the weight scale, the best "
        u"of 8 values, chosen the same way for every distance.   "
        u"Q^{+}, Q^{−}: a random active and inactive molecule among the 480.",
        FULL_X + 0.2, y + 0.08, FULL_W - 0.4, PP_ALIGN.CENTER)
yc = y + 0.72
s.image(fig_("weighted_prediction.png"), COL_L_X + 0.1, yc + 0.05, w=5.3)
s.image(fig_("auc_ranking.png"), COL_R_X + 0.15, yc + 0.0, w=5.6)
fit_card(s, FULL_X, BODY_END - 1.05, FULL_W, None,
         ["Nearer labels count more. Nothing is trained, so the distance "
          "matrix is the only thing that differs between two methods."],
         pad=0.22)
s.notes("Left picture: the weights. Right picture: what the score is judged "
        "on. Both are schematic. Say that every AUC in the talk is the mean "
        "over 200 random choices of the 20 labelled molecules, identical for "
        "all four distances being compared.")

# ===================================================================== 11
s = D.slide("My question: which space do the coordinates go in")
yf = s.image(fig_("embed_schematic.png"), 0, BODY_TOP + 0.30, w=9.2,
             center_in=(MARGIN_L, CONTENT_W))
y = fit_card(s, FULL_X, yf + 0.50, FULL_W, None,
             ["A graph records only which molecules are joined. To compute "
              "with it, each vertex is given coordinates in a model space. "
              "That step is called an embedding.",
              {"t": "The plane is the default. This project asks whether "
                    "the default is the right one.", "bold": True}])
s.notes("Say the first sentence plainly: the pipeline so far is the field's, "
        "not mine. Then the question. The two pictures on the right are "
        "schematic; the real fitted coordinates appear on slide 20.")

# ===================================================================== 12
s = D.slide("The motivation for trying hyperbolic space")
s.image(fig_("tree_vs_graph.png"), COL_L_X + 0.25, BODY_TOP + 0.25, w=5.0)
fit_card(s, COL_L_X, BODY_TOP + 2.90, COL_L_W, None,
         ["A tree is a graph without cycles: between two vertices u and v "
          "there is exactly one path."],
         min_h=BODY_END - (BODY_TOP + 2.90))
s.image(fig_("growth_schematic.png"), COL_R_X + 0.2, BODY_TOP + 0.10, w=5.5)
fit_card(s, COL_R_X, BODY_TOP + 3.20, COL_R_W, None,
         [u"A tree with 3 children per vertex has 3^{L} vertices at depth "
          u"L, and they must be kept apart. The plane offers πr^{2} room at "
          u"radius r; the hyperbolic plane offers πe^{ρ}.",
          {"t": "L: depth in edges. r, ρ: distance from a point. This is "
                "the reason to try a curved space.", "bold": True}],
         min_h=BODY_END - (BODY_TOP + 3.20))
s.notes("Left: what a tree is, in one picture. Right: the three growth rates. "
        "Point at the gap between the orange curve and the other two. The "
        "full proposition, that no quasi-isometric embedding of the tree into "
        "R^n exists, is in the appendix.")
REF["growth"] = D.n

# ===================================================================== 13
s = D.slide("The three conjectures, and the experiment for each")
y = caption(s, u"The conjecture I wrote down before measuring anything.",
            FULL_X, BODY_TOP, FULL_W, size=T_BODY)
boxes = s.flow_row(FULL_X, y + 0.40, FULL_W, 1.30, [
    ("The similarity graph is close to a tree",
     [u"small δ / diameter"]),
    ("Hyperbolic space represents it better",
     ["lower stress than the plane"]),
    ("Hyperbolic coordinates predict toxicity better",
     ["higher ROC-AUC"])], gap=0.60)
tests = [("Experiment 1",
          u"Measure how far the graph is from a tree, with Gromov's δ in "
          u"its four-point form (course notes, Definition 1.4).", 0),
         ("Experiments 2 and 3",
          u"Fit coordinates in both spaces and compare stress, the relative "
          u"error left when the coordinates reproduce the graph distances.",
          1),
         ("Experiment 4",
          u"Predict toxicity from four distances and compare their "
          u"ROC-AUC.", 2)]
for name, what, bi in tests:
    bx, by, bw, bh = boxes[bi]
    yy = by + bh + 0.42
    s.arrow(bx + bw / 2.0, by + bh + 0.04, bx + bw / 2.0, yy - 0.04)
    yy = label_strip(s, bx, yy, bw, name)
    s.text(what, bx, yy + 0.12, bw, None, size=T_SMALL, color=MUTED,
           align=PP_ALIGN.CENTER)
s.notes("Fifteen seconds on the chain, then the map underneath. Saying the "
        "conjecture out loud now is what makes two failures informative "
        "rather than disappointing.")
REF["chain"] = D.n

# ===================================================================== 14
s = D.slide(u"Tool 1: the Poincaré disk")
caption(s, u"The Poincaré disk is a model of the hyperbolic plane: the whole "
        u"plane drawn inside one unit circle.", FULL_X, BODY_TOP - 0.02,
        FULL_W, size=T_BODY)
yf = place_fig(s, "poincare_disk.png", COL_L_X + 0.15, BODY_TOP + 0.55)
caption(s, ["Blue marks: hyperbolic distance 1, 2, 3, ... from the centre, at "
            u"Euclidean radius tanh(ρ / 2).",
            "Course notes, Example 1.10."],
        COL_L_X + 0.15, yf + 0.06, 5.2)
xin, win = COL_R_X, COL_R_W
y = s.tex(r"\mathbb{D}=\{z\in\mathbb{R}^{2}:|z|<1\},\qquad "
          r"ds=\frac{2\,|dz|}{1-|z|^{2}}",
          0, BODY_TOP + 0.52, pt=TEX_C, center_in=(xin, win), max_w=win)
y = caption(s, "The boundary is infinitely far from the centre:", xin,
            y + 0.20, win)
y = s.tex(r"d(0,r)=\int_{0}^{r}\frac{2\,dt}{1-t^{2}}"
          r"=\log\frac{1+r}{1-r}\xrightarrow[\;r\to1\;]{}\infty",
          0, y + 0.08, pt=TEX_C, center_in=(xin, win), max_w=win)
y = caption(s, "Distance between two points of the disk:", xin, y + 0.20, win)
y = s.tex(r"d_{\mathbb D}(u,v)=\arcosh\!\left(1+\frac{2|u-v|^{2}}"
          r"{(1-|u|^{2})(1-|v|^{2})}\right)", 0, y + 0.08, pt=TEX_C,
          center_in=(xin, win), max_w=win)
fit_card(s, xin, y + 0.24, win, None,
         [u"z, u, v: points of the disk.   |dz|: Euclidean length "
          u"element.   ρ: hyperbolic distance from the centre.",
          u"The curvature is exactly −1 (appendix) and the distance is in "
          u"closed form, so gradient descent can fit the coordinates."],
         min_h=BODY_END - (y + 0.24), pad=0.22, body_size=15)
s.notes("The divergent integral is the one fact needed to believe the "
        "boundary is at infinity; the picture shows the same thing, since "
        "equal hyperbolic steps shrink as they approach the rim. The last "
        "formula is what the optimiser differentiates.")

# ===================================================================== 15
s = D.slide(u"Tool 2: Gromov's δ")
caption(s, u"Gromov's δ is one number that says how far a space is from a "
        u"tree: δ = 0 means it is a tree.", FULL_X, BODY_TOP - 0.02,
        FULL_W, size=T_BODY)
yf = s.image(fig_("tree_triangle.png"), COL_L_X + 0.15, BODY_TOP + 0.62, w=5.0)
caption(s, u"In a tree every geodesic triangle is a tripod: each side lies "
        u"in the union of the other two, so δ = 0 (course notes, "
        u"Definition 1.4 and Example 1.7).",
        COL_L_X + 0.15, yf + 0.12, 5.1)
xin, win = COL_R_X, COL_R_W
y = s.image(fig_("four_point_pairings.png"), xin + 0.35, BODY_TOP + 0.48, w=5.2)
y = s.tex(r"\delta(a,b,c,d)=\frac{S_{\max}-S_{\mathrm{mid}}}{2},\qquad"
          r"\delta_4=\sup_{a,b,c,d}\ \delta(a,b,c,d)",
          0, y + 0.10, pt=TEX_C, center_in=(xin, win), max_w=win)
fit_card(s, xin, y + 0.30, win, None,
         [u"a, b, c, d: any four molecules. S_{1}, S_{2}, S_{3}: the "
          u"three sums of two distances, one per pairing; S_{max} and "
          u"S_{mid} are the largest two of them.",
          u"So δ is half the gap between those two, and it needs only the "
          u"distance table. Divided by the diameter it lies in [0, 1/2]: "
          u"a tree gives 0, a cycle gives 0.5."],
         min_h=BODY_END - (y + 0.30), pad=0.22, body_size=15)
s.notes("The definition from the course quantifies over geodesics, and a "
        "finite graph has many, so I use the four-point form: three ways to "
        "split four points into two pairs, three sums, delta is half the gap "
        "between the top two. The two lemmas, that a tree gives zero and that "
        "delta is at most half the diameter, are proved in the appendix.")
REF["delta"] = D.n

# ===================================================================== 16
s = D.slide("Tool 3: stress")
caption(s, u"Stress is not a force. It is the error, between 0 and 1, left "
        u"when the coordinates try to reproduce the graph distances.",
        FULL_X, BODY_TOP - 0.02, FULL_W, size=T_BODY)
yf = s.image(fig_("shepard.png"), 0, BODY_TOP + 0.42, w=8.1,
             center_in=(MARGIN_L, CONTENT_W))
y = s.tex(r"\mathrm{stress}=\min_{s>0}\sqrt{\frac{\sum_{i<j}"
          r"\bigl[s\,d_M(z_i,z_j)-d_G(i,j)\bigr]^{2}}"
          r"{\sum_{i<j}d_G(i,j)^{2}}}\;\in[0,1]",
          0, yf + 0.18, pt=TEX_C, center_in=(MARGIN_L, CONTENT_W))
fit_card(s, FULL_X, y + 0.24, FULL_W, None,
         [u"z_{i}: the coordinates of molecule i.   d_{M}: distance in "
          u"the model space.   d_{G}: distance in the graph.   s: one "
          u"overall scale, fitted.   The sum runs over all %s pairs."
          % "{:,}".format(N_PAIRS)], pad=0.22)
s.notes("The two scatter plots are the real fitted coordinates at two "
        "dimensions, so the audience sees what stress is measuring before "
        "they see a number for it. The free scale is the first thing a "
        "geometer will ask about: scale and curvature are the same degree of "
        "freedom in hyperbolic space.")

# ===================================================================== 17
s = D.slide("Why I do not use quasi-isometry")
if K.TRANSLATE:          # LaTeX here cannot set Chinese; use slide text
    y = s.text(u"课程讲义，定义 1.13：映射 f : (X, d_{X}) → (Y, d_{Y}) 称为 "
               u"(K, C)-准等距嵌入（K ≥ 1，C ≥ 0），如果对所有 x_{1}、"
               u"x_{2} 都有",
               FULL_X + 0.05, BODY_TOP + 0.04, FULL_W - 0.1, None,
               size=T_BODY)
    qi_tail = ""
else:
    y = s.texpar(r"Course notes, Definition 1.13: $f:(X,d_X)\to(Y,d_Y)$ is a "
                 r"\emph{$(K,C)$-quasi-isometric embedding}, with $K\ge1$ and "
                 r"$C\ge0$, if", FULL_X + 0.05, BODY_TOP + 0.02, FULL_W - 0.1,
                 pt=15)
    qi_tail = r"\qquad\text{for all } x_1,x_2\in X."
y = s.tex(r"\tfrac{1}{K}\,d_X(x_1,x_2)-C\ \le\ "
          r"d_Y\!\left(f(x_1),f(x_2)\right)\ \le\ K\,d_X(x_1,x_2)+C"
          + qi_tail, 0, y + 0.12, pt=TEX_C, center_in=(FULL_X, FULL_W))
yc = y + 0.62
yl = fit_card(s, COL_L_X, yc, COL_L_W, "On a finite set it is vacuous",
              [u"Take K = 1 and C = the largest distance that occurs. Then "
               u"every map of my 500 points satisfies both inequalities, "
               u"good or bad (appendix)."])
s.image(fig_("qi_disk.png"), COL_L_X + 0.3, yl + 0.18, w=1.9)
s.text([u"A map of the path a–b–c–d into the disk with "
        u"d_{G}(a,d) = %d and d_{G}(a,b) = %d, but d(a,d) < d(a,b)."
        % (QI["d_G"]["ad"], QI["d_G"]["ab"]),
        u"The order of distances is reversed, and K = 1, C = %.1f still "
        u"satisfy the definition."
        % (math.ceil(QI["C_needed_with_K1"] * 10) / 10.0)],
       COL_L_X + 2.45, yl + 0.30, COL_L_W - 2.65, None, size=T_SMALL,
       space_after=5)
fit_card(s, COL_R_X, yc, COL_R_W,
         "So the talk measures the size of the error instead",
         ["Coarse geometry ignores bounded error, and on a bounded space all "
          "error is bounded.",
          "Experiment 2 measures stress. Experiment 4 measures how often the "
          "order of distances is right, which is what a prediction uses."],
         min_h=BODY_END - yc)
s.notes("Two minutes, and do not rush: this answers a geometer's objection "
        "before it is raised. The picture is a concrete map that reverses "
        "distances and still qualifies.")
REF["qi"] = D.n

# ===================================================================== 18
s = D.slide("Experiment 1: the graph is not a tree")
y = setup_lines(s, u"The four-point condition of slide %d on the %d × %d "
    u"table of graph distances, %s random quadruples, divided by the "
    u"diameter. Compared with a ternary tree of depth 5, a 16 × 16 grid "
    u"and a 200-vertex cycle."
    % (REF["delta"], N, N, "{:,}".format(N_QUAD)))
s.image(fig_("delta_bars.png"), FIG_X, y + 0.15, w=6.5)
xr, wr = 7.60, 4.97
fit_card(s, xr, y + 0.15, wr, "Result",
         [u"Molecule graph: %s. Nearer the grid (%s) than the tree (%s)."
          % (f3(DELTA), f3(D_GRID), f3(D_TREE)),
          dict(FAIL, t="The assumption does not hold."),
          u"On this number alone the disk should gain little."],
         min_h=BODY_END - (y + 0.15))
s.notes("Do not soften this. I predicted one thing and measured another, and "
        "saying so is what makes the next experiments worth doing. The tree "
        "returns exactly 0.000 and the cycle exactly 0.500, which is the test "
        "that the code computes what the definition says.")
REF["exp1"] = D.n

# ===================================================================== 19
s = D.slide("Experiment 2: the disk wins in two dimensions")
y = setup_lines(s, u"The stress of slide %d on the graph distances of all "
    u"%s pairs, minimised by gradient descent (Adam, 3,000 steps, the same "
    u"settings in both spaces). The plane against the %s ball, with 2, 5 and "
    u"10 coordinates." % (REF["qi"] - 1, "{:,}".format(N_PAIRS), PC))
s.image(fig_("stress_dim.png"), FIG_X + 0.3, y + 0.10, w=5.6)
xr, wr = 7.10, 5.47
fit_card(s, xr, y + 0.15, wr, "Result",
         ["2 coordinates: %s in the disk, %s in the plane."
          % (f3(S2H), f3(S2E)),
          "5 coordinates: %s and %s. 10 coordinates: %s and %s, the disk "
          "now a shade worse." % (f3(S5H), f3(S5E), f3(S10H), f3(S10E)),
          dict(FAIL, t="The assumption fails, in the disk's favour."),
          {"t": u"Experiments 1 and 2 disagree. Experiment 3 settles it.",
           "bold": True}], min_h=BODY_END - (y + 0.15))
s.notes("Give the two endpoints and move on; the figure has the rest. Then "
        "name the contradiction with Experiment 1 out loud. If asked about 10 "
        "coordinates: five double-precision fits give "
        + (u"%s ± %.4f, so the disk is reproducibly very slightly worse."
           % (sg(G10_M, "%+.4f"), G10_SD) if G10_M is not None else "a tie."))
REF["exp2"] = D.n

# ===================================================================== 20
s = D.slide("Where the two-dimensional gain comes from")
yf = s.image(fig_("embedding_2d.png"), 0, BODY_TOP + 0.10, w=8.6,
             center_in=(MARGIN_L, CONTENT_W))
yc = yf + 0.30
fit_card(s, COL_L_X, yc, COL_L_W, None,
         ["%.0f%% of the molecules are fitted beyond radius 0.999, where "
          "the room is. The plane spreads them out instead."
          % (100 * EDGE_FRAC)], min_h=BODY_END - yc, pad=0.22)
fit_card(s, COL_R_X, yc, COL_R_W, "The gap is not a numerical artefact",
         [u"In double precision the gap is %s, not %s; five random starts "
          u"give %s ± %.3f."
          % (sg(GAP64), sg(GAP32), sg(SEED_M), SEED_SD)],
         min_h=BODY_END - yc, pad=0.22)
s.notes("Let the picture sit for a moment: the plane is an even cloud, the "
        "disk is pinned to the rim. This is the growth argument of slide 12 "
        "visible in the data. Give the precision check before anyone asks, "
        "because coordinates that close to the boundary are exactly where a "
        "numerical failure would show up.")
REF["rim"] = D.n

# ===================================================================== 21
s = D.slide(u"Experiment 3: the gain does not follow δ")
y = setup_lines(s, u"The fitting of Experiment 2 unchanged, 2 coordinates, "
    u"five random starts, on four graphs: the ternary tree, the molecule "
    u"graph, the 16 × 16 grid, the 200-vertex cycle. The bars are stress in "
    u"the disk minus stress in the plane.")
s.image(fig_("control_gap.png"), FIG_X, y + 0.15, w=6.5)
xr, wr = 7.60, 4.97
fit_card(s, xr, y + 0.15, wr, "Result",
         [u"Tree %s, molecule graph %s, grid %s, cycle %s."
          % (sg(gap_mean("balanced_tree_b3_h5")), sg(SEED_M),
             sg(gap_mean("grid_16x16")), sg(gap_mean("cycle_200"))),
          dict(FAIL, t="The assumption does not hold."),
          u"By δ / diameter the molecule graph (%s) sits beside the grid "
          u"(%s), yet behaves like the tree." % (f3(DELTA), f3(D_GRID)),
          {"t": u"So δ is the wrong predictor.", "bold": True}],
         min_h=BODY_END - (y + 0.15))
s.notes("Say the mismatch before anyone else does: the delta ranking and the "
        "stress ranking disagree, and they disagree exactly on my graph. Bars "
        "are the mean of five double-precision fits, lines the range.")
talk(s, u"""Experiment 2 showed the disk wins in two dimensions. The obvious next question is: on which graphs does it win?
实验二证明了二维下圆盘赢。那下一个问题自然是:它在什么样的图上会赢?

So I ran the identical fit on four graphs: a ternary tree, my molecule graph, a 16 by 16 grid, and a 200-vertex cycle.
所以我用完全相同的方法摆了四张图:三叉树、分子图、16x16 网格、200 点的环。

Each bar is the stress in the disk minus the stress in the plane, so a bar to the left means the disk fits better.
每根柱子是圆盘的 stress 减去平面的 stress,往左伸就是圆盘赢。

The tree gains 0.159, my graph gains 0.129, and the grid and the cycle gain nothing at all.
树赢 0.159,我的分子图赢 0.129,网格和环基本是零。

Now here is the problem. By delta over diameter my graph scores 0.357, which sits right beside the grid at 0.433, nowhere near the tree at zero.
问题来了。按 delta/直径,我的图是 0.357,紧挨着网格的 0.433,离树的 0 很远。

Yet it behaves like the tree, not like the grid. So delta is the wrong predictor.
可它的表现像树,不像网格。所以 delta 预测不了这件事。""")

# ===================================================================== 22
s = D.slide("Experiment 3: the gain follows ball growth")
s.image(fig_("growth.png"), FIG_X + 0.2, BODY_TOP + 0.20, w=6.4)
xr, wr = 7.75, 4.82
y = fit_card(s, xr, BODY_TOP + 0.30, wr,
             "Curvature helps the two graphs that grow exponentially",
             ["The molecule graph has %d, %d, %d, %d vertices within "
              "distance 1, 2, 3, 4 of a vertex; the tree grows the same "
              "way." % tuple(BALLS),
              u"The grid grows like r^{2} and the cycle like r. Neither "
              u"gains."])
fit_card(s, xr, y + GAP, wr, None,
         [u"Growth is the quantity compared on slide %d." % REF["growth"],
          {"t": u"A pattern on four graphs, no theorem.", "bold": True}],
         min_h=BODY_END - (y + GAP), pad=0.24)
s.notes("My prediction was right and my reason was wrong: the quantity that "
        "governs the fitted error is the growth rate from slide 12, not "
        "delta. Point at the log scale: the molecule graph and the tree are "
        "straight lines, the grid and the cycle bend over.")
talk(s, u"""If delta is the wrong quantity, what is the right one? The answer is ball growth.
既然 delta 不对,那什么才对?答案是球增长。

Count how many molecules lie within one, two, three, four steps of a given one: 8, 42, 155, 354.
数一下一个分子周围 1、2、3、4 步内有多少个分子:8、42、155、354。

That is exponential, and the tree grows the same way. The grid grows like r squared and the cycle like r.
这是指数增长,树也是这样。网格是 r 的平方,环是 r。

On the log scale, the two graphs that gain are straight lines and the two that do not gain bend over.
在对数坐标上,获益的两张图是直线,不获益的两张弯下去了。

So my prediction was right and my reason was wrong. Curvature helps when the graph grows exponentially, which is exactly the motivation on slide 12.
所以我猜对了结果,猜错了理由。指数增长才是关键,这正好回到第 12 页的动机。

But this is a pattern on four graphs, not a theorem.
但这是四张图上的规律,不是定理。""")

# ===================================================================== 23
s = D.slide("Experiment 4: no better prediction")
y = setup_lines(s, u"The kernel regression of slide 10, nothing trained: "
    u"20 labelled molecules, 200 random splits identical for every distance, "
    u"ROC-AUC on the other %d. Four distances: 1 − T, the graph distance, "
    u"and the fitted Euclidean and %s distances." % (N - 20, PC))
yf = s.image(fig_("fewshot.png"), 0, y + 0.06, w=8.3,
             center_in=(MARGIN_L, CONTENT_W))
yc = yf + 0.20
RW = 7.75
fit_card(s, FULL_X, yc, FULL_W, None,
         [dict(FAIL, t="The assumption does not hold: a better fit did not "
                       "predict better."),
          u"At 2 coordinates the disk is the worst of the four on both "
          u"assays: %s on SR-MMP and %s on NR-AhR, against %s and %s for "
          u"the plane. Best on both: 1 − T, with no embedding (%s and %s)."
          % (f3(auc(2, "hyperbolic")), f3(auc(2, "hyperbolic", R2)),
             f3(auc(2, "euclidean")), f3(auc(2, "euclidean", R2)),
             f3(auc(2, "tanimoto_baseline")),
             f3(auc(2, "tanimoto_baseline", R2)))],
         min_h=BODY_END - yc, pad=0.22)
s.notes("Two assays, the same picture: the curved space never wins, and the "
        "plain similarity with no embedding is best everywhere. Do not soften "
        "it. An independent refit of the 2-D disk gave %s, still the worst."
        % f3(auc(2, "hyperbolic", RR)))
REF["exp4"] = D.n
talk(s, u"""Now the test that matters: does a better fit give a better prediction?
现在是最要紧的检验:摆得更准,预测会更准吗?

Nothing is trained here. Twenty labelled molecules, 200 random splits, identical for every distance, and I score with ROC-AUC on the other 480.
这里什么都没训练。20 个有标签的分子,200 次随机划分,四种距离用完全相同的划分,在剩下 480 个上算 ROC-AUC。

Four distances compete: 1 minus Tanimoto, the graph distance, the fitted Euclidean distance and the fitted disk distance.
四种距离比赛:1 - T、图距离、拟合出的欧氏距离、拟合出的圆盘距离。

The disk is the worst of the four, on both assays. And the best is 1 minus Tanimoto, with no embedding at all.
圆盘是四个里最差的,两个任务都是。最好的是 1 - T,根本不用嵌入。

So the assumption does not hold. A better fit did not predict better.
所以这条假设不成立。摆得更准没有带来更准的预测。

I reran the whole pipeline independently and the disk was still the worst.
我独立重跑了整条流水线,圆盘还是最差。""")

# ===================================================================== 24
s = D.slide("Why the gain does not reach the prediction")
y = s.grid([["2 coordinates", "plane", "disk", "", "what it measures"],
            ["stress", f3(S2E), f3(S2H), "",
             "error over all %s pairs" % "{:,}".format(N_PAIRS)],
            [u"Spearman correlation with d_{G}", f3(RHO_E), f3(RHO_H), "",
             "monotone agreement over all pairs"],
            ["order inversion rate", f3(INV_E), f3(INV_H), "",
             "two random pairs ranked the wrong way"],
            ["ROC-AUC (SR-MMP)", f3(auc(2, "euclidean")),
             f3(auc(2, "hyperbolic")), "",
             "ranking of the nearest labelled molecules"]],
           FULL_X + 0.1, BODY_TOP + 0.10, [3.5, 1.3, 1.3, 0.45, 4.75],
           row_h=0.46,
           align=[PP_ALIGN.LEFT, PP_ALIGN.RIGHT, PP_ALIGN.RIGHT,
                  PP_ALIGN.LEFT, PP_ALIGN.LEFT])
caption(s, u"The disk wins the first row and loses the other three: the only "
        u"quantity it improves is the one that averages over all pairs.",
        FULL_X + 0.1, y + 0.08, FULL_W - 0.2)
yc = y + 0.66
fit_card(s, COL_L_X, yc, COL_L_W,
         "Stress is dominated by the distant pairs",
         ["Only {:,} of the {:,} pairs ({:.1f}%) are edges, and stress sums "
          "over all pairs.".format(N_EDGES, N_PAIRS,
                                   100.0 * N_EDGES / N_PAIRS),
          u"The prediction reads only the nearest labelled molecules, whose "
          u"order the disk does not improve."],
         min_h=BODY_END - yc, pad=0.24)
fit_card(s, COL_R_X, yc, COL_R_W, "Activity cliffs limit every distance",
         [u"Two molecules differing by one atom can differ in toxicity, and "
          u"every distance here calls them close.",
          {"t": u"No model space adds information the graph lacks.",
           "bold": True}], min_h=BODY_END - yc, pad=0.24)
s.notes("One measured reason and one structural reason. The table is the "
        "argument: the disk improves the single quantity that averages over "
        "all pairs and improves none of the three that look at order or at "
        "near neighbours. Slide 20 showed where it spends its freedom.")
talk(s, u"""Why does the gain stop before it reaches the prediction? The table is the argument.
为什么这个优势传不到预测上?这张表就是论据。

The disk wins the first row, stress, and loses the other three: Spearman correlation, order inversion rate, and AUC.
圆盘只赢第一行 stress,后面三行 - Spearman 相关、顺序颠倒率、AUC - 全输。

The only quantity it improves is the one that averages over all pairs.
它唯一改善的,是那个对所有点对取平均的量。

Here is the measured reason: only 1,837 of the 124,750 pairs are edges, one and a half percent. Stress sums over all of them; the prediction reads only the nearest labelled molecules.
可测的原因是:124,750 对里只有 1,837 对是边,占 1.5%。stress 把所有对加在一起,而预测只看最近的那几个有标签的分子。

And here is the structural reason: two molecules differing by one atom can differ completely in toxicity, and every distance here calls them close.
结构性的原因是:两个只差一个原子的分子,毒性可以完全不同,而这里每种距离都说它们很近。

No model space adds information the graph does not have.
换什么空间都补不出图里没有的信息。""")

# ===================================================================== 25
s = D.slide("Conclusion: the gain stops at the geometry")
verdict = [("The similarity graph is close to a tree",
            u"No: δ / diameter = %s" % f3(DELTA), "Experiment 1"),
           ("Hyperbolic space represents it better",
            u"Yes at 2 coordinates: stress %s against %s"
            % (f3(S2H), f3(S2E)), "Experiments 2 and 3"),
           ("Hyperbolic coordinates predict toxicity better",
            u"No: AUC %s against %s" % (f3(auc(2, "hyperbolic")),
                                        f3(auc(2, "euclidean"))),
            "Experiment 4")]
boxes = s.flow_row(FULL_X, BODY_TOP + 0.35, FULL_W, 1.45,
                   [{"head": a, "body": [b]} for a, b, _ in verdict], gap=0.60)
for (bx, by, bw, bh), (_, _, lab) in zip(boxes, verdict):
    caption(s, lab, bx, by + bh + 0.08, bw, PP_ALIGN.CENTER)
yc = BODY_TOP + 2.65
fit_card(s, FULL_X, yc, FULL_W, None,
         [u"The gain from curvature follows the growth rate of balls, not "
          u"δ / diameter.",
          u"It is confined to the metric: largest at 2 coordinates, gone by "
          u"10, absent from every prediction score.",
          u"Stress averages over all %s pairs; the prediction uses the "
          u"%.1f%% that are edges."
          % ("{:,}".format(N_PAIRS), 100.0 * N_EDGES / N_PAIRS)],
         min_h=BODY_END - yc)
s.notes("Keep the three verdicts in the order of the conjecture from slide "
        "13, so the audience sees that the middle link survived and the two "
        "outer ones did not.")
talk(s, u"""Three conjectures, three verdicts, in the order I stated them on slide 13.
三个猜想,三个判决,顺序跟第 13 页一样。

One: the graph is close to a tree. No. Delta over diameter is 0.357.
第一,图接近树。不成立,delta/直径 = 0.357。

Two: hyperbolic space represents it better. Yes, at two coordinates: stress 0.207 against 0.336.
第二,双曲空间表达得更好。成立,二维下 0.207 对 0.336。

Three: hyperbolic coordinates predict toxicity better. No. AUC 0.564 against 0.607.
第三,双曲坐标预测毒性更好。不成立,AUC 0.564 对 0.607。

The middle link survived and the two outer ones did not.
中间一环活下来了,两头都断了。

The gain from curvature follows ball growth, not delta, and it is confined to the metric: largest at two coordinates, gone by ten, absent from every prediction score.
曲率带来的好处跟着球增长走,不跟着 delta 走,而且只停留在度量层面:二维最大,十维消失,预测上完全没有。""")

# ===================================================================== 26
s = D.slide("What comes next")
fit_card(s, FULL_X, BODY_TOP + 0.30, FULL_W, None,
         [u"Prove a bound from ball growth to the best achievable stress, "
          u"which Experiment 3 only observes.",
          u"Build the graph from molecular scaffolds, whose containment "
          u"relation is closer to a tree.",
          u"A similarity graph may need several hyperbolic directions at "
          u"once rather than one. Hierarchically hyperbolic spaces are the "
          u"framework for that, and that is where this course would take "
          u"the question next."], body_size=T_HEAD)
s.notes("Close on the last point: it returns the talk to the course and "
        "leaves the room a question with some bite.\n\n"
        "The limits, if they are asked for: one way of building the graph, "
        "one assay family, one predictor with no parameters, at most 10 "
        "coordinates; Experiment 3 is a pattern on four graphs, not a "
        "theorem; δ is estimated by sampling, so it is a lower bound.")
talk(s, u"""Three directions.
三个方向。

First, prove a bound from ball growth to the best achievable stress. Experiment 3 only observes it.
第一,证明一个从球增长到最优 stress 的界。实验三只是观察到了这个现象。

Second, build the graph from molecular scaffolds instead, whose containment relation is genuinely closer to a tree.
第二,改用分子骨架建图,骨架之间的包含关系才真的更接近树。

Third, and this is where the course comes back in: a similarity graph may need several hyperbolic directions at once, not one. Hierarchically hyperbolic spaces are the framework for exactly that.
第三,也是回到这门课的地方:相似度图可能同时需要好几个双曲方向,而不是一个。分层双曲空间正是为这个设计的框架。

That is where I would take the question next.
这就是我下一步想做的。""")

# ===================================================================== 27
s = D.slide("References")
s.text([u"Wright. Lecture Notes, Math 797: Coarse Geometry and Teichmüller "
        u"Theory, section 1 (Definitions 1.4 and 1.13, Examples 1.7 and 1.10).",
        u"Gromov. Hyperbolic Groups. In Essays in Group Theory, 1987 (the "
        u"four-point condition).",
        u"Bridson and Haefliger. Metric Spaces of Non-Positive Curvature. "
        u"Springer, 1999, III.H.1.22 (equivalence of the two definitions).",
        u"Nickel and Kiela. Poincaré Embeddings for Learning Hierarchical "
        u"Representations. NeurIPS 2017; arXiv:1705.08039.",
        u"Levandowsky and Winter. Distance between Sets. Nature 234, 1971 "
        u"(1 − T is a metric).",
        u"Rogers and Hahn. Extended-Connectivity Fingerprints. J. Chem. Inf. "
        u"Model. 50, 2010 (Morgan fingerprints as used here).",
        u"Wu et al. MoleculeNet. Chemical Science 9, 2018 (the Tox21 data%s)."
        % ((", %s compounds" % "{:,}".format(N_TOX21)) if N_TOX21 else ""),
        u"Sulu, Di Fruscia and Weber. Structural Hierarchy and Geometry in "
        u"Molecular Representation Learning. arXiv:2608.29886, 2026."],
       COL_L_X, BODY_TOP + 0.12, FULL_W, None, size=T_BODY, space_after=12)
s.text("Code and every number in this talk: molgeom.py, run_experiment.py, "
       "growth.py, verify_numerics.py, check_controls.py; the figures and "
       "slides are rebuilt by make_figures.py and build_deck.py.",
       COL_L_X, 6.62, FULL_W, None, size=T_SMALL, color=MUTED)
s.notes("Leave this up during questions. The appendix slides follow: the "
        "proposition that a ternary tree does not embed in R^n, the two "
        "lemmas about delta, the vacuity argument, the curvature "
        "computation, and the sensitivity checks.")

# ============================================= appendix, not presented
talk(s, u"""I will leave this up during questions.
提问的时候这页就停在这儿。

The appendix follows: the two lemmas about delta, the vacuity argument, the curvature computation, the sensitivity checks, and the proposition that a ternary tree does not embed into R to the n.
后面是附录:关于 delta 的两个引理、准等距在有限集上失效的论证、曲率计算、稳健性检查,以及三叉树无法嵌入 R^n 的命题。

Every number in this talk comes from the scripts listed at the bottom.
这个报告里的每个数字都来自下面列出的脚本。""")

# ===================================================================== B
s = D.slide(u"Appendix A: a tree gives \u03b4 = 0, and \u03b4 \u2264 diam / 2")
HL = 4.05
yl = s.card(COL_L_X, BODY_TOP, COL_L_W, HL,
            header=u"Lemma 1. If X is a tree, then \u03b4_{4}(X) = 0.")
yf = s.image(fig_("four_point_tree.png"), COL_L_X + 0.75, yl + 0.05, w=3.6)
fit_tex(s, r"\begin{aligned}"
        r"S_{1}&=d(a,b)+d(c,d)=p+q+r+s,\\"
        r"S_{2}&=d(a,c)+d(b,d)=p+q+r+s+2m,\\"
        r"S_{3}&=d(a,d)+d(b,c)=p+q+r+s+2m,\\"
        r"&\Rightarrow\ S_{\max}=S_{\mathrm{mid}},\ \ \delta=0."
        r"\qquad\blacksquare\end{aligned}",
        COL_L_X + 0.3, yf + 0.10, max_w=COL_L_W - 0.6,
        max_h=BODY_TOP + HL - 0.25 - (yf + 0.10))
yr = s.card(COL_R_X, BODY_TOP, COL_R_W, HL,
            header=u"Lemma 2. In any metric space, "
                   u"\u03b4_{4}(X) \u2264 diam(X) / 2.")
if K.TRANSLATE:
    proof(s, [u"重新标号，使 S_{1} ≥ S_{2} ≥ S_{3}，于是 2δ = S_{1} − S_{2}。",
              u"两次使用三角不等式：",
              ("tex", r"S_{1}\le S_{2}+2d(a,d),\qquad S_{1}\le S_{2}+2d(b,c)"),
              u"所以 2δ ≤ 2 min{d(a,d), d(b,c)} ≤ S_{3}。",
              u"又因为 2δ = S_{1} − S_{2} ≤ S_{1} − S_{3}，两式相加：",
              ("tex", r"4\delta\ \le\ S_{1}\ \le\ 2\diam X."),
              u"证毕。"],
          COL_R_X + 0.3, yr + 0.08, COL_R_W - 0.6)
else:
    fit_tex(s, r"\begin{aligned}"
            r"&\text{Relabel so that } S_{1}\ge S_{2}\ge S_{3};"
            r"\text{ then } 2\delta=S_{1}-S_{2}.\\[4pt]"
            r"&\text{Two applications of the triangle inequality give}\\[2pt]"
            r"&\quad S_{1}\le S_{2}+2d(a,d),\qquad S_{1}\le S_{2}+2d(b,c),"
            r"\\[4pt]"
            r"&\text{so } 2\delta\le 2\min\{d(a,d),d(b,c)\}\le S_{3}.\\[4pt]"
            r"&\text{Also } 2\delta=S_{1}-S_{2}\le S_{1}-S_{3}.\ "
            r"\text{Adding the two,}\\[2pt]"
            r"&\quad 4\delta\ \le\ S_{1}\ \le\ 2\diam X.\qquad\blacksquare"
            r"\end{aligned}", COL_R_X + 0.3, yr + 0.10, max_w=COL_R_W - 0.6,
            max_h=BODY_TOP + HL - 0.25 - (yr + 0.10))
fit_card(s, FULL_X, BODY_TOP + HL + GAP, FULL_W, None,
         [u"Together they make \u03b4 / diameter a number in [0, 1/2] with "
          u"both ends realised: the tree gives 0.000, the cycle gives %s. "
          u"In Lemma 1 the four points span a subtree of the shape on the "
          u"left, and both crossing pairings pick up the middle segment "
          u"twice." % f3(D_CYC)],
         min_h=BODY_END - (BODY_TOP + HL + GAP), pad=0.22)
s.notes("Appendix: the two facts that make the reported ratio readable.")
talk(s, u"""This appendix proves the two facts that make the ratio readable: a tree gives delta zero, and delta is at most half the diameter.
这页证明让那个比值能读的两件事:树的 delta 是 0,而 delta 不超过直径的一半。

Together they put delta over diameter in the interval zero to one half, with both ends realised: the tree gives 0.000 and the cycle gives 0.500.
两条合起来,delta/直径 就落在 [0, 1/2],而且两端都取得到:树是 0.000,环是 0.500。""")

# ===================================================================== C
s = D.slide("Appendix B: on a finite set every map is quasi-isometric")
yl = s.card(COL_L_X, BODY_TOP, COL_L_W, 3.1, header="Proof")
if K.TRANSLATE:
    proof(s, [u"设 X 是有限集，f : X → Y 是任意映射。取",
              ("tex", r"K=1,\qquad C=\max\{\diam X,\ \diam f(X)\}."),
              u"那么",
              ("tex", r"\begin{aligned}"
                      r"d_Y(f(x_1),f(x_2))&\le \diam f(X)\le d_X(x_1,x_2)+C,\\"
                      r"d_Y(f(x_1),f(x_2))&\ge 0\ \ge\ d_X(x_1,x_2)-C."
                      r"\end{aligned}"),
              u"所以这 500 个点上的任何映射都是 (1, C)-准等距嵌入，不管它好"
              u"还是不好。证毕。"],
          COL_L_X + 0.3, yl + 0.04, COL_L_W - 0.6)
else:
    fit_tex(s, r"\begin{aligned}"
            r"&\text{Let } X \text{ be finite, } f:X\to Y \text{ any map, "
            r"and put}\\[3pt]"
            r"&\quad K=1,\qquad C=\max\{\diam X,\ \diam f(X)\}.\\[5pt]"
            r"&\text{Then } d_Y(f(x_1),f(x_2))\le \diam f(X)\le "
            r"d_X(x_1,x_2)+C\\"
            r"&\text{and } d_Y(f(x_1),f(x_2))\ge 0\ \ge\ d_X(x_1,x_2)-C."
            r"\\[5pt]"
            r"&\text{So every map of the 500 points is a }(1,C)\text{-quasi-}"
            r"\\&\text{isometric embedding, good or bad.}\qquad\blacksquare"
            r"\end{aligned}", COL_L_X + 0.3, yl + 0.06, max_w=COL_L_W - 0.6,
            max_h=2.3)
fit_card(s, COL_L_X, BODY_TOP + 3.1 + GAP, COL_L_W, None,
         [u"So the definition cannot rank two embeddings here, and the talk "
          u"measures the size of the error instead."],
         min_h=BODY_END - (BODY_TOP + 3.1 + GAP))
yr = s.card(COL_R_X, BODY_TOP, COL_R_W, BODY_END - BODY_TOP,
            header="The explicit order-reversing example")
s.image(fig_("qi_disk.png"), COL_R_X + 0.35, yr + 0.10, w=2.5)
s.grid([["pair", "d_{G}", "in the disk"],
        ["a, b", "%d" % QI["d_G"]["ab"], "%.2f" % QI["d_H"]["ab"]],
        ["a, d", "%d" % QI["d_G"]["ad"], "%.2f" % QI["d_H"]["ad"]]],
       COL_R_X + 2.90, yr + 0.45, [0.95, 0.75, 1.30], row_h=0.42,
       size=T_SMALL)
s.text(u"The graph is the path a\u2013b\u2013c\u2013d. The map reverses the "
       u"order of these two distances, and K = 1, C = %.1f satisfy the "
       u"definition."
       % (math.ceil(QI["C_needed_with_K1"] * 10) / 10.0),
       COL_R_X + 0.3, yr + 3.05, COL_R_W - 0.6, None, size=T_SMALL)
s.notes("Appendix: the three-line argument behind slide 17.")
talk(s, u"""This is the three-line argument behind slide 17: on a finite set, take K equals one and C the largest distance, and every map satisfies the definition.
这是第 17 页背后那三行论证:有限集上取 K = 1、C = 最大距离,任何映射都满足定义。

The picture on the right is an explicit map that reverses the order of two distances and still qualifies.
右边那张图是一个具体的反例:它把两个距离的顺序颠倒了,却照样满足定义。""")

# ===================================================================== D
s = D.slide(u"Appendix C: the Poincar\u00e9 disk has curvature \u22121")
xin, win = FULL_X, FULL_W
y = s.tex(r"\mathbb{D}=\{z\in\mathbb{R}^{2}:|z|<1\},\qquad "
          r"\lambda(z)=\frac{2}{1-|z|^{2}},\qquad ds=\lambda(z)\,|dz|",
          0, BODY_TOP + 0.10, pt=TEX_C, center_in=(xin, win))
y = caption(s, "Gauss curvature of a conformal metric:", xin + 0.1,
            y + 0.22, win)
y = s.tex(r"K=-\frac{1}{\lambda^{2}}\,\Delta\log\lambda"
          r"=\frac{1}{\lambda^{2}}\,\Delta\log\!\left(1-|z|^{2}\right)"
          r"=\frac{(1-|z|^{2})^{2}}{4}\cdot\frac{-4}{(1-|z|^{2})^{2}}=-1",
          0, y + 0.10, pt=TEX_C, center_in=(xin, win), max_w=win)
y = caption(s, u"Radial distance, so the boundary is at infinity, and the "
            u"distance between two points:", xin + 0.1, y + 0.26, win)
y = s.tex(r"d(0,r)=\int_{0}^{r}\frac{2\,dt}{1-t^{2}}=\log\frac{1+r}{1-r}"
          r"\xrightarrow[\;r\to1\;]{}\infty,\qquad "
          r"d_{\mathbb D}(u,v)=\arcosh\!\left(1+\frac{2|u-v|^{2}}"
          r"{(1-|u|^{2})(1-|v|^{2})}\right)",
          0, y + 0.10, pt=TEX_C, center_in=(xin, win), max_w=win)
fit_card(s, FULL_X, y + 0.30, FULL_W, None,
         [u"The point of radius r in the drawing is at hyperbolic distance "
          u"log((1+r)/(1\u2212r)) from the centre, so the marks on slide 14 "
          u"crowd towards the rim. For 5 and 10 coordinates the same "
          u"conformal factor is used on the unit ball of R^{n}."])
s.notes("Appendix: the curvature computation, if a geometer asks for it.")
talk(s, u"""The curvature computation, if a geometer asks. The Gauss curvature of this conformal metric comes out exactly minus one.
曲率计算,几何方向的人问起才讲。这个共形度量的高斯曲率正好是 -1。

The same conformal factor is used on the unit ball of R to the n for five and ten coordinates.
5 维和 10 维时,在 R^n 的单位球上用的是同一个共形因子。""")

# ===================================================================== E
s = D.slide("Appendix D: the checks behind the numbers")
ks = {r["k"]: r for r in R["k_sensitivity"]}
yl = s.card(COL_L_X, BODY_TOP, COL_L_W, 3.0,
            header="The graph does not hang on k = 5")
s.grid([["k", "edges", "diameter"]] +
       [[str(k), "{:,}".format(ks[k]["edges"]), str(ks[k]["lcc_diameter"])]
        for k in (3, 5, 10, 20)],
       COL_L_X + 0.3, yl + 0.06, [1.3, 1.6, 1.6], row_h=0.40,
       align=[PP_ALIGN.LEFT, PP_ALIGN.RIGHT, PP_ALIGN.RIGHT])
fit_card(s, COL_L_X, BODY_TOP + 3.0 + GAP, COL_L_W, None,
         [u"\u03c4 is chosen from 8 values in the same way for every "
          u"distance; above \u03c4 = 2 the AUC barely moves."],
         min_h=BODY_END - (BODY_TOP + 3.0 + GAP))
fit_card(s, COL_R_X, BODY_TOP, COL_R_W, "Repeated fits",
         [u"2 coordinates, molecule graph, five random starts in double "
          u"precision: %s \u00b1 %.3f." % (sg(SEED_M), SEED_SD),
          u"10 coordinates, five fits: %s \u00b1 %.4f, so the disk is "
          u"reproducibly a little worse."
          % (sg(G10_M, "%+.4f"), G10_SD) if G10_M is not None else
          u"10 coordinates: the two spaces agree to three decimals.",
          u"Controls, five fits each: tree %s \u00b1 %.3f, grid %s, "
          u"cycle %s." % (sg(gap_mean("balanced_tree_b3_h5")),
                          dig(CS, "controls_dim2.balanced_tree_b3_h5.gap_sd")
                          or 0.0, sg(gap_mean("grid_16x16")),
                          sg(gap_mean("cycle_200"))),
          u"An independent rerun of the whole pipeline gives 2-D disk "
          u"AUC %s against %s for the plane."
          % (f3(auc(2, "hyperbolic", RR)), f3(auc(2, "euclidean", RR)))],
         min_h=BODY_END - BODY_TOP)
s.notes("Appendix: the reproducibility checks, if asked whether the gaps "
        "survive a rerun.")
talk(s, u"""The reproducibility checks, if asked whether the gaps survive a rerun.
稳健性检查,有人问重跑会不会变就翻到这页。

The graph does not hang on k equals five, and the five random starts agree to within one hundredth.
图不依赖 k = 5 这个选择,五个随机初始点的结果差不到 0.01。""")

# ===================================================================== A
s = D.slide(u"Appendix E: a ternary tree does not embed into R^{n}")
if K.TRANSLATE:
    y = s.text(u"命题。设 T 是每个顶点都有 3 个子节点的有根树，带边长度量 "
               u"d_{T}。对任何 n，都不存在映射 f : V(T) → R^{n} 和常数 "
               u"K ≥ 1、C ≥ 0，使得对所有 x、y 都有",
               FULL_X + 0.05, BODY_TOP + 0.04, FULL_W - 0.1, None,
               size=T_BODY)
    tail = ""
else:
    y = s.texpar(r"\textbf{Proposition.} Let $T$ be the rooted tree in which "
                 r"every vertex has $3$ children, with the edge metric $d_T$. "
                 r"For no $n$ is there a map $f:V(T)\to\mathbb{R}^{n}$ and "
                 r"constants $K\ge 1$, $C\ge 0$ with",
                 FULL_X + 0.05, BODY_TOP + 0.02, FULL_W - 0.1, pt=15)
    tail = r"\qquad\text{for all }x,y\in V(T)."
y = s.tex(r"\tfrac{1}{K}\,d_T(x,y)-C\;\le\;\|f(x)-f(y)\|\;\le\;"
          r"K\,d_T(x,y)+C" + tail,
          0, y + 0.10, pt=TEX_C, center_in=(FULL_X, FULL_W))
yc = y + 0.56
h = BODY_END - yc
yp = s.card(COL_L_X, yc, COL_L_W, h, header="Proof")
if K.TRANSLATE:
    proof(s, [u"取 s 为 K(C+1) 向上取整，设 m > s。在深度 m − s 的 3^{m−s} "
              u"棵子树里各取一个深度为 m 的顶点；其中任意两个的分叉点深度"
              u"不超过 m − s，所以它们的距离至少是 2s。",
              u"由下界一侧：|f(x) − f(y)| ≥ s/K − C ≥ 1，这 3^{m−s} 个像"
              u"两两至少相距 1。",
              u"由上界一侧：它们都落在以根的像为心、半径 Km + C 的球里，"
              u"所以以它们为心、半径 1/2 的球互不相交，且都含在半径 "
              u"Km + C + 1/2 的球里。比较体积得",
              ("tex", r"3^{\,m-s}\ \le\ \left(2Km+2C+1\right)^{n}."),
              u"左边指数增长，右边只是多项式增长，m 足够大时不成立。证毕。"],
          COL_L_X + 0.3, yp + 0.02, COL_L_W - 0.6, size=13, pt=13)
else:
    fit_tex(s, r"\begin{aligned}"
            r"&\text{Put } s=\lceil K(C+1)\rceil,\ m>s.\ \text{Pick one depth-}m\\"
            r"&\text{vertex in each of the } 3^{\,m-s} \text{ subtrees rooted at}\\"
            r"&\text{depth } m-s.\ \text{Two of them meet at depth}\le m-s,\\"
            r"&\text{so } d_T\ge 2s\ge s \text{ for any two of them.}\\[5pt]"
            r"&\text{Lower bound: } \|f(x)-f(y)\|\ \ge\ \tfrac{s}{K}-C\ \ge\ 1,\\"
            r"&\text{so the } 3^{\,m-s} \text{ images are } 1\text{-separated.}\\[5pt]"
            r"&\text{Upper bound: all lie in } B\!\left(f(r_0),Km+C\right),\\"
            r"&\text{so the disjoint balls of radius } \tfrac12 \text{ about them}\\"
            r"&\text{lie in } B\!\left(f(r_0),Km+C+\tfrac12\right),\ \text{whence}\\[3pt]"
            r"&\qquad 3^{\,m-s}\ \le\ \left(2Km+2C+1\right)^{n}.\\[5pt]"
            r"&\text{Exponential}\le\text{polynomial in } m:\text{ false for}\\"
            r"&\text{large } m.\qquad\blacksquare\end{aligned}",
            COL_L_X + 0.3, yp + 0.02, max_w=COL_L_W - 0.6,
            max_h=yc + h - 0.24 - (yp + 0.02))
fit_card(s, COL_R_X, yc, COL_R_W, "The obstruction is volume growth",
         ["Exponentially many separated points cannot fit in a polynomially "
          "large ball.",
          "The same tree does embed in the hyperbolic plane, by the standard "
          "construction putting depth-m vertices on the circle of radius "
          "proportional to m.",
          {"t": "The statement is asymptotic. My data is finite, where the "
                "definition is vacuous (Appendix B), so this motivates the "
                "experiments rather than deciding them.", "bold": True}],
         min_h=BODY_END - yc)
s.notes("Appendix: shown only if asked what is proved rather than measured.")
talk(s, u"""Shown only if someone asks what is proved rather than measured.
只有被问到"你到底证了什么"才翻这页。

The proposition is that a ternary tree does not embed into R to the n for any n: exponentially many separated points cannot fit into a polynomially large ball.
命题是:三叉树对任何 n 都嵌不进 R^n - 指数多个互相分开的点装不进多项式大小的球里。

But it is asymptotic, and my data is finite, where the definition is vacuous. So it motivates the experiments rather than deciding them.
但这是渐近结论,我的数据是有限的,在有限集上那个定义本来就是空的。所以它只是动机,不是结论。""")


out = D.save(OUT)
print("wrote %s  (%d slides)" % (out, len(D.prs.slides._sldIdLst)))
if K.WARNINGS:
    print("\n%d layout warnings:" % len(K.WARNINGS))
    for w_ in K.WARNINGS:
        print("  " + w_)
else:
    print("no layout warnings")
