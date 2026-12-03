# Euclidean and hyperbolic embeddings of a molecular similarity graph

**Gromov δ, ball growth, and few-shot toxicity prediction on 500 Tox21 molecules**

Yiqun Yin · MATH 8720, *Curve Complex and Hierarchically Hyperbolic Spaces* (Sara Maloni)
University of Virginia · final presentation, 3 December 2026

---

## Abstract

A set of molecules becomes a finite metric space with no chemistry in the loop:
represent each molecule by the multiset of its local substructures, measure
overlap between two molecules with a Jaccard index, join each molecule to its
*k* most similar neighbours, and take the shortest-path metric of the resulting
graph. This project asks which model space those 500 vertices should be given
coordinates in — the Euclidean plane or the Poincaré disk — and whether a better
metric fit buys a better prediction.

The short answer: **curvature helps the metric and the help stops there.** A 2-D
Poincaré embedding fits the graph metric 38% better than a 2-D Euclidean one,
the advantage tracks **ball growth** rather than Gromov δ, and it reaches none of
the prediction scores. Of the three conjectures stated at the outset, the middle
one survives and the two outer ones do not.

---

## 1. The question

A graph carries no coordinates, only an incidence relation. To do anything
metric with it — nearest neighbours, interpolation, regression — one first
chooses a target space and fits coordinates into it. The choice is usually ℝⁿ by
default.

> **Which space should the coordinates of a molecular similarity graph live in?**

The course offers a specific alternative. Hyperbolic space has exponential
volume growth, so it has room that ℝⁿ does not, and a tree-like graph that
cannot be embedded into any ℝⁿ with bounded distortion embeds comfortably into
the hyperbolic plane. Appendix E of the talk proves the obstruction in the form
used here: a ternary tree admits no quasi-isometric embedding into ℝⁿ for any
*n*, because exponentially many 1-separated images cannot fit into a
polynomially large ball.

The motivating question is therefore whether a chemical similarity graph is the
kind of object for which that argument bites.

## 2. The three conjectures

Everything in the repository exists to test these three statements, in this
order. They form a chain: each is the premise of the next.

| # | Conjecture | Test | Verdict |
|---|---|---|---|
| **C1** | The similarity graph is close to a tree. | Experiment 1 — Gromov δ | **Does not hold.** δ/diam = 0.357, against 0.000 for a tree and 0.433 for a grid. |
| **C2** | Hyperbolic space represents the graph metric better than Euclidean space of the same dimension. | Experiments 2 and 3 — stress | **Holds at low dimension.** Stress 0.207 vs 0.336 at 2 coordinates; the gap closes by dimension 10. |
| **C3** | Better geometry gives better downstream prediction. | Experiment 4 — few-shot ROC-AUC | **Does not hold.** At 2 coordinates the disk is the *worst* of four distances on both assays. |

C1 fails and C2 holds anyway, which is the interesting part: the reason given for
C2 was wrong even though C2 is true. Experiment 3 locates the correct predictor.

---

## 3. Data

**Source.** Tox21, as distributed by MoleculeNet (Wu et al., *Chem. Sci.* 9,
2018). 7,831 compounds, SMILES strings plus 12 binary assay labels, many of them
missing. Downloaded once to `data/tox21.csv.gz` by `molgeom.download_tox21`.

**Assays used.** The 12 columns are separate biological endpoints, not a single
"toxic / non-toxic" flag, so one column must be named before any class balance
can be quoted.

| assay | meaning | role here |
|---|---|---|
| `SR-MMP` | stress response, mitochondrial membrane potential | primary task |
| `NR-AhR` | nuclear receptor, aryl hydrocarbon receptor | independent replication |

An **active** label is the positive class throughout: label 1 means the compound
disrupts that endpoint, label 0 means it does not.

**Sample.** 500 compounds drawn without replacement from the rows with a
non-missing label for the task, `numpy` default RNG, seed 0, then re-sorted into
file order. 74 actives for SR-MMP (14.8%). The class imbalance is the reason
every score below is ROC-AUC and never accuracy — a constant predictor already
reaches 85% accuracy.

---

## 4. Pipeline

Four deterministic steps turn a SMILES string into a point of a metric space.
No neural network, no trained featuriser: a learned featuriser would make two
things differ between the two model spaces instead of one.

```
SMILES ──► fingerprint A_i ──► similarity T(i,j) ──► graph G ──► metric d_G
```

**Step 1 — fingerprint.** Morgan / ECFP, radius 2, folded into 2,048 bits
(Rogers and Hahn, 2010). Each bit is a slot; a molecule marks the slot of every
connected subgraph within 2 bonds of each of its atoms. Typically a few dozen of
the 2,048 slots are marked. The hash is a published function, not fitted.

**Step 2 — similarity.** Tanimoto (Jaccard) coefficient on the bit sets:

```
T(i,j) = |A_i ∩ A_j| / |A_i ∪ A_j|  ∈  [0,1]
```

over all C(500,2) = 124,750 pairs. Median T over all pairs is 0.075; the median
T to a molecule's 5th most similar neighbour is 0.23, three times higher. That
ratio is what makes k = 5 defensible rather than arbitrary.

**Step 3 — graph.** Join each molecule to its k = 5 most similar neighbours and
symmetrise. The selection is directed but an edge is undirected, so an edge
exists whenever *either* endpoint chose the other; degree is therefore at least
5 and the mean is higher.

| quantity | value |
|---|---|
| vertices (whole molecules, not atoms) | 500 |
| edges | 1,837 (1.5% of all pairs) |
| degree — min / median / mean / max | 5 / 6 / 7.35 / 21 |
| diameter | 7 |
| connected components | 1 |
| actives (SR-MMP) | 74 (14.8%) |

`d_G(i,j)` is the number of edges on a shortest path. The choice k = 5 is not
load-bearing: k = 3, 5, 10, 20 all give a single connected component, with
diameters 12, 7, 5, 4 (`results/results_SR-MMP.json → k_sensitivity`).

**Step 4 — prediction.** Nadaraya–Watson kernel regression on whatever distance
is under test, with no trained parameters at all:

```
ŷ(i) = Σ_{j ∈ L} exp(−d(i,j)/τ) · y_j  /  Σ_{j ∈ L} exp(−d(i,j)/τ)
```

where *L* is the labelled set. τ is selected from 8 values by the same procedure
for every distance, so the comparison is between geometries and nothing else.

---

## 5. Definitions

Three definitions, each chosen because it produces a number that can be computed
from a 500 × 500 distance table.

### 5.1 The Poincaré disk — the model space

Not a score: the arena. "Fit coordinates in hyperbolic space" is not executable
until a concrete model is chosen.

```
𝔻 = { z ∈ ℝ² : |z| < 1 },        ds = 2|dz| / (1 − |z|²)

d(0,r) = ∫₀ʳ 2 dt/(1−t²) = log((1+r)/(1−r)) ──► ∞   as r → 1

d_𝔻(u,v) = arcosh( 1 + 2|u−v|² / ((1−|u|²)(1−|v|²)) )
```

The divergent integral is the whole argument that the boundary is at infinity:
the bounded picture contains an unbounded geometry. The Gauss curvature of this
conformal metric is exactly −1 (Appendix C of the talk). The closed-form,
differentiable distance is what makes gradient descent possible; for 5 and 10
coordinates the same conformal factor is used on the unit ball of ℝⁿ.

### 5.2 Gromov δ — how far the graph is from a tree

Definition 1.4 of the course notes quantifies over all geodesic triangles, which
a distance table cannot supply. The equivalent **four-point condition** needs
only the table (Bridson–Haefliger III.H.1.22). For four points form the three
pair sums

```
S₁ = d(a,b)+d(c,d),  S₂ = d(a,c)+d(b,d),  S₃ = d(a,d)+d(b,c)

δ₄(a,b,c,d) = (S_max − S_mid) / 2,       δ = sup over all quadruples
```

A tree gives δ₄ = 0 for every quadruple, and δ ≤ diam/2 in any metric space
(both proved in Appendix A of the talk). Dividing by the diameter therefore puts
δ/diam in [0, ½] with both ends attained, which is what makes graphs of
different sizes comparable.

δ is estimated as the maximum over 296,346 random quadruples out of the
C(500,4) ≈ 2.57 × 10⁹ available, so the reported value is a **lower bound** on
the true δ. Since the claim being tested is that the graph is *far* from a tree,
a lower bound is the right side of the inequality to be on.

### 5.3 Stress — how well one embedding reproduces the metric

```
stress = min_{s>0} sqrt( Σ_{i<j} [ s·d_M(z_i,z_j) − d_G(i,j) ]² / Σ_{i<j} d_G(i,j)² )  ∈ [0,1]
```

`z_i` are the fitted coordinates, `d_M` the distance in the model space, `d_G`
the graph distance, and `s` a single global scale fitted along with everything
else, so the comparison is of shape and not of units. The sum runs over all
124,750 pairs. Zero is a perfect reproduction.

### 5.4 Why not quasi-isometry

The natural instrument from the course is Definition 1.13: *f* is a
(K,C)-quasi-isometric embedding if

```
(1/K)·d_X(x₁,x₂) − C  ≤  d_Y(f(x₁),f(x₂))  ≤  K·d_X(x₁,x₂) + C
```

**On a finite set this is vacuous.** Take K = 1 and C = the largest distance that
occurs; then both inequalities hold for every map, good or bad, including one
that collapses all 500 points together. `results/qi_example.json` holds an
explicit witness: the path a–b–c–d mapped into the disk with d_G(a,d) = 3 and
d_G(a,b) = 1, but d_𝔻(a,d) = 0.41 < d_𝔻(a,b) = 2.20 — the order of the two
distances is reversed, and K = 1, C = 2.60 still satisfy the definition.

A definition that cannot separate those two embeddings cannot rank anything
here. So this project measures the **size** of the error (stress) and the
**correctness of the order** (inversion rate, Spearman, AUC) instead, and claims
nothing about quasi-isometry on finite data.

---

## 6. Experiments

All fits: Adam, 3,000 epochs, identical settings and identical initialisation
procedure for both model spaces. Only the distance function differs.

### Experiment 1 — the graph is not a tree

*Definition.* Compute δ/diam for the molecule graph and for three control
graphs whose geometry is known.

| graph | δ/diam | diameter |
|---|---|---|
| ternary tree, depth 5 | 0.000 | 10 |
| **molecule graph** | **0.357** | 7 |
| 16 × 16 grid | 0.433 | 30 |
| 200-vertex cycle | 0.500 | 100 |

*Result.* **C1 does not hold.** On this scale the molecule graph sits beside the
grid, not beside the tree.

*Analysis.* The failure is not marginal, and it is not an artefact of the
sampling estimate — a lower bound of 0.357 cannot be reconciled with a
tree-like 0. Whatever advantage hyperbolic space may have here, the stated
reason for expecting it is wrong.

### Experiment 2 — the disk wins in two dimensions

*Definition.* Minimise stress for both model spaces at 2, 5 and 10 coordinates.

| coordinates | plane | disk | disk − plane |
|---|---|---|---|
| 2 | 0.336 | **0.207** | −0.130 |
| 5 | 0.181 | **0.157** | −0.024 |
| 10 | 0.127 | 0.128 | +0.0001 |

*Result.* **C2 holds, and in the direction predicted** — a 38% reduction at 2
coordinates — even though its stated premise C1 is false. The advantage decays
with dimension and is gone by 10.

*Analysis.* Where does the 2-D gain come from? 64.6% of the fitted molecules sit
beyond radius 0.999 of the disk, pinned to the rim, while the Euclidean fit
spreads them in an even cloud. Near the boundary the disk has exponentially more
room, and the optimiser finds it. Coordinates that close to the boundary are
exactly where floating-point failure would show up, so the fit was repeated in
double precision: the gap is −0.1293 in float64 against −0.1296 in float32, and
five random restarts give **−0.129 ± 0.009**. The effect is real and stable.

### Experiment 3 — the gain follows ball growth, not δ

*Definition.* Repeat the Experiment 2 fit, unchanged, on four graphs, and report
stress(disk) − stress(plane) at 2 coordinates, as the mean of five float64
restarts.

| graph | δ/diam | ball growth | disk − plane |
|---|---|---|---|
| ternary tree | 0.000 | exponential | **−0.159 ± 0.014** |
| **molecule graph** | **0.357** | **exponential** | **−0.129 ± 0.009** |
| 16 × 16 grid | 0.433 | ~ r² | +0.002 ± 0.001 |
| 200-vertex cycle | 0.500 | ~ r | +0.004 ± 0.001 |

Ball sizes at radius 1–4, averaged over all starting vertices:

| graph | r=1 | r=2 | r=3 | r=4 |
|---|---|---|---|---|
| molecule graph | 8.3 | 41.6 | 155.0 | 354.3 |
| ternary tree | 3.0 | 7.0 | 12.9 | 24.4 |
| 16 × 16 grid | 4.8 | 11.8 | 21.6 | 33.7 |
| 200-vertex cycle | 3.0 | 5.0 | 7.0 | 9.0 |

*Result.* The δ ordering and the stress ordering disagree, and they disagree
precisely on the molecule graph: δ puts it next to the grid, stress puts it next
to the tree. **δ is the wrong predictor.** The quantity that sorts the four
graphs correctly is the growth rate of balls — on a log scale the two graphs
that gain are straight lines and the two that do not bend over.

*Analysis.* This repairs the motivation rather than the conclusion. The chain
"tree-like ⟹ hyperbolic helps" was never valid in either direction — a path is a
tree and grows linearly, and this graph grows exponentially without being
tree-like. The operative hypothesis of §1 was always exponential growth; δ was a
proxy for it, and a poor one. **This is a pattern across four graphs, not a
theorem**; proving a bound from growth rate to achievable stress is the first
item under "what comes next".

### Experiment 4 — no better prediction

*Definition.* Few-shot Tox21 prediction, nothing trained. The support set is 20
labelled molecules — 10 actives and 10 inactives — drawn afresh for each of 200
random splits, held identical across all four distances; ROC-AUC is scored on
the remaining 480. Four distances compete: 1 − T (no embedding at all), d_G, the
fitted Euclidean distance, and the fitted disk distance.

ROC-AUC, mean over 200 splits:

| distance | SR-MMP, 2-D | SR-MMP, 5-D | SR-MMP, 10-D | NR-AhR, 2-D |
|---|---|---|---|---|
| 1 − T (no embedding) | **0.674** | **0.674** | **0.674** | **0.740** |
| graph distance d_G | 0.645 | 0.645 | 0.645 | 0.665 |
| Euclidean | 0.607 | 0.664 | 0.660 | 0.640 |
| Poincaré disk | 0.564 | 0.663 | 0.660 | 0.609 |

*Result.* **C3 does not hold.** At 2 coordinates — exactly where the metric
advantage is largest — the disk is the worst of the four, on both assays. At 5
and 10 the two spaces tie. The best distance on both assays is plain 1 − T, with
no embedding at all. An independent rerun of the whole pipeline put the 2-D disk
at 0.590, still last.

*Analysis.* Two reasons, one measured and one structural.

**Measured.** The disk improves the one quantity that averages over all pairs
and improves none of the three that look at order or at near neighbours:

| 2 coordinates | plane | disk | what it measures |
|---|---|---|---|
| stress | 0.336 | **0.207** | error over all 124,750 pairs |
| Spearman ρ with d_G | **0.620** | 0.588 | monotone agreement over all pairs |
| order inversion rate | **0.207** | 0.224 | two random pairs ranked the wrong way |
| ROC-AUC (SR-MMP) | **0.607** | 0.564 | ranking of the nearest labelled molecules |

Only 1,837 of the 124,750 pairs are edges — 1.5%. Stress sums over all of them,
so it is dominated by distant pairs; the kernel regression reads only the
nearest labelled molecules, whose order the disk does not improve. The disk
spends its freedom on exactly the pairs the prediction never looks at.

**Structural.** Activity cliffs: two molecules differing by one atom can differ
completely in toxicity, and every distance here calls them close. No change of
model space can add information that the graph does not contain.

---

## 7. Conclusion

The gain from curvature follows the growth rate of balls, not δ/diam, and it is
confined to the metric: largest at 2 coordinates, gone by 10, absent from every
prediction score. C1 and C3 fail; C2 survives, for a reason other than the one
given for it.

The honest reading is that this is a **negative result with a located cause**.
The embedding is not a bottleneck that better geometry can widen — the
information the prediction needs is missing from the graph before any space is
chosen.

**What comes next**

1. Prove a bound from ball growth to the best achievable stress. Experiment 3
   only observes the relationship.
2. Build the graph from molecular scaffolds instead, whose containment relation
   is genuinely closer to a tree.
3. A similarity graph may need several hyperbolic directions at once rather than
   one. Hierarchically hyperbolic spaces are the framework for that, and that is
   where this course would take the question next.

---

## 8. Repository layout

### Deliverables

| file | what it is |
|---|---|
| `MATH8720_Final_Talk_v3.pptx` | the talk: 27 slides plus 5 appendix slides, speaker notes throughout, and a bilingual speaking script on slides 21–32 |
| `MATH8720_Final_Talk_v3_zh.pptx` | the same deck in Chinese, generated from the same script |
| `lecture-notes.md` | the written notes: derivations, proofs the talk states without proof, full experimental configuration |
| `math-deep-dive.md` | every formula in the deck explained symbol by symbol |
| `talk-outline-v4.md` | page-by-page outline of the current deck |
| `talk-outline.md` | the earlier outline, superseded, kept for the number-source table |

### Code

| file | what it does |
|---|---|
| `molgeom.py` | library: Tox21 loading, Morgan fingerprints, Tanimoto, kNN graph, Gromov δ, Euclidean and Poincaré fits, stress, few-shot regression |
| `run_experiment.py` | the main experiment, one assay per run |
| `growth.py` | ball-growth profiles for the molecule graph and the three controls |
| `verify_numerics.py` | float64 re-fit and 5-seed sweep — checks the 2-D result is not a float32 artefact |
| `check_controls.py` | float64 re-fit of the control graphs, five restarts, for the Experiment 3 error bars |
| `probe_data.py` | one-off: class balance of all twelve Tox21 assays |
| `make_figures.py` | every figure, drawn at its exact on-slide size; `MF_LANG=zh` for the Chinese labels |
| `deckkit.py` | slide toolkit: one type scale, PIL-measured layout, flow-chart boxes, overflow warnings, CJK line breaking |
| `texmath.py` | displayed mathematics rendered by real LaTeX (pdflatex + pdftocairo), cached by hash |
| `build_deck.py` | builds the whole deck from `results/*.json` and `fig/`; `DECK_LANG=zh` for the Chinese deck |
| `collect_strings.py` | dumps every string the deck emits, in slide order, to find untranslated text |
| `render.ps1` | exports every slide to PNG through PowerPoint COM, for visual QA |
| `qa/audit_fonts.py`, `qa/check_overflow.py` | font and bounding-box audits of the built deck |
| `zh.json` | 269 translation entries: slide text, speaker notes, reference glosses |

### Data and results

| path | contents |
|---|---|
| `data/tox21.csv.gz` | the MoleculeNet Tox21 table, 7,831 compounds |
| `results/results_<assay>.json` | every number in the talk: graph statistics, δ, stress, few-shot AUC |
| `results/coords_<assay>.npz` | fitted coordinates, the similarity matrix and the graph distance matrix, so figures and numbers can be checked without refitting |
| `results/growth.json` | ball-size profiles |
| `results/controls_seeds.json` | the five-restart control fits behind the Experiment 3 error bars |
| `results/numerics_check.json` | float32 vs float64 and the 5-seed sweep |
| `results/qi_example.json` | the explicit order-reversing quasi-isometry witness |
| `results/rerun/` | an independent second SR-MMP run, same settings |

### Not in the repository

All generated; `.gitignore` keeps them out.

| path | rebuild with |
|---|---|
| `fig/`, `fig_zh/` | `python make_figures.py`, `MF_LANG=zh python make_figures.py` |
| `math_png/`, `tex_png/` | rendered on demand by `texmath.py` / `mathimg.py` |
| `final_png/`, `final_png_zh/` | `powershell -File render.ps1` |
| `data/tox21.csv` | extracted from the `.gz` on first run |
| `strings.json` | `python collect_strings.py` |
| `old/` | superseded decks, local only |

---

## 9. Environment

Developed and run on Windows 11, CPU only. No GPU is required: the largest fit
is 500 points in 10 dimensions.

| | version |
|---|---|
| Python | 3.8.0 |
| numpy | 1.23.0 |
| scipy | 1.10.1 |
| networkx | 3.1 |
| pandas | 2.0.2 |
| scikit-learn | 1.2.2 |
| matplotlib | 3.7.1 |
| torch | 2.0.1+cpu |
| rdkit | 2022.09.5 |
| python-pptx | 1.0.2 |
| Pillow | 9.5.0 |

Two optional external tools, needed only to rebuild the slides, not to reproduce
any number:

- **pdfTeX / TeX Live 2024** — `texmath.py` renders displayed mathematics with
  `pdflatex` + `pdftocairo`. Note that `mathtools` must *not* be loaded: in this
  `standalone` + `\color` setup it makes `pdflatex` abort on a prime or an
  `\operatorname` inside an `aligned` environment.
- **PowerPoint** (COM) — used by `render.ps1` only, to export slides to PNG for
  visual QA.

```powershell
pip install numpy scipy networkx pandas scikit-learn matplotlib torch rdkit-pypi python-pptx Pillow
```

## 10. Reproducing everything

```powershell
python run_experiment.py --task SR-MMP --n 500 --dims 2,5,10 --epochs 3000 --repeats 200
```

```powershell
python run_experiment.py --task NR-AhR --n 500 --dims 2,5,10 --epochs 3000 --repeats 200
```

```powershell
python growth.py; python verify_numerics.py; python check_controls.py
```

```powershell
python make_figures.py; python build_deck.py
```

```powershell
$env:MF_LANG="zh"; python make_figures.py; $env:DECK_LANG="zh"; python build_deck.py
```

```powershell
powershell -ExecutionPolicy Bypass -File .\render.ps1
```

Approximate running times: `run_experiment.py` 6 minutes per assay,
`verify_numerics.py` 12 minutes, `check_controls.py` 25 minutes (float64, five
restarts each). Everything else is seconds.

`build_deck.py` reads the JSON, so re-running an experiment and rebuilding keeps
the slides in sync. It prints a warning, with the exact overflow in inches, for
any text that would not fit its box; a clean build reports `no layout warnings`.

---

## 11. Reproducibility and limitations

**Every number on a slide is read from `results/`.** Nothing is typed by hand;
`build_deck.py` formats the JSON.

**The fits are not bit-reproducible.** Two runs with the same seed agree exactly
on the graph, on δ and on the few-shot splits, but the embedding fits land in
slightly different local minima. That is why Experiment 3 reports the mean and
spread of five float64 restarts rather than one number, and why the independent
rerun is kept in `results/rerun/` and quoted alongside the first.

Known limitations, stated as they are in the talk:

- One way of building the graph (Morgan radius 2, 2,048 bits, k = 5), one assay
  family, one parameter-free predictor, at most 10 coordinates.
- Experiment 3 is a pattern across four graphs, not a theorem.
- δ is estimated by sampling, so the reported value is a lower bound.
- A few optimal temperatures in the few-shot sweep land on the upper edge of the
  τ grid (τ = 10). The AUC curve is flat for τ ≥ 2, so the conclusion is
  unaffected, but extending the grid would close the question.
- `lecture-notes.md` still numbers its sections against an earlier 32-slide
  deck; the content and numbers are current, the cross-references are not.

---

## References

1. Wright. *Lecture Notes, Math 797: Coarse Geometry and Teichmüller Theory*,
   §1 — Definitions 1.4 and 1.13, Examples 1.7 and 1.10.
2. Gromov. *Hyperbolic Groups*. In **Essays in Group Theory**, 1987 — the
   four-point condition.
3. Bridson and Haefliger. *Metric Spaces of Non-Positive Curvature*. Springer,
   1999, III.H.1.22 — equivalence of the two definitions of δ-hyperbolicity.
4. Nickel and Kiela. *Poincaré Embeddings for Learning Hierarchical
   Representations*. NeurIPS 2017; arXiv:1705.08039.
5. Levandowsky and Winter. *Distance between Sets*. **Nature** 234, 1971 —
   1 − T is a metric.
6. Rogers and Hahn. *Extended-Connectivity Fingerprints*. **J. Chem. Inf.
   Model.** 50, 2010 — Morgan fingerprints as used here.
7. Wu et al. *MoleculeNet: A Benchmark for Molecular Machine Learning*.
   **Chemical Science** 9, 2018 — the Tox21 data, 7,831 compounds.
8. Sulu, Di Fruscia and Weber. *Structural Hierarchy and Geometry in Molecular
   Representation Learning*. arXiv:2608.29886, 2026.
