# Do molecules live in hyperbolic space?

Final project for MATH 8720 (*Curve Complex and Hierarchically Hyperbolic
Spaces*, Sara Maloni) at UVA. Talk given 3 December 2026.

**Short answer: a bit, and it doesn't help.**

---

## What this is about

A graph is just a list of who is connected to whom. It has no coordinates. If
you want to do anything with distances — nearest neighbours, averaging,
prediction — you first have to put the vertices somewhere. Almost everyone puts
them in $\mathbb{R}^n$ without thinking about it.

Hyperbolic space is the obvious alternative. It has way more room than
$\mathbb{R}^n$: the area of a ball grows exponentially with the radius instead
of polynomially. Trees need that kind of room, which is why a tree fits into the
hyperbolic plane but not into any $\mathbb{R}^n$.

So the question is: **is a graph of chemical similarity tree-like enough for
this to matter?**

I built such a graph out of 500 molecules, measured it, and tried both spaces.

---

## How the graph gets built

No chemistry knowledge needed, and no neural network — four fixed steps:

1. **Molecule → bit set.** Chop each molecule into all its little pieces (every
   subgraph within 2 bonds of an atom), hash each piece into one of 2048 slots.
   A molecule is now just the set of slots it lit up, usually a few dozen.

2. **Two bit sets → a number.** Tanimoto similarity, which is just Jaccard:
   shared slots divided by total slots. 1 = identical pieces, 0 = nothing in
   common.

3. **Numbers → a graph.** Connect each molecule to its 5 most similar ones.
   Distance = how many hops apart two molecules are.

4. **Graph → a prediction.** Kernel regression: to guess whether a molecule is
   toxic, take a weighted average of the labels of the molecules near it.
   Nothing is trained, there are no parameters.

The graph that comes out: 500 vertices, 1837 edges, average degree 7.3,
diameter 7. (Degree is more than 5 because the edge still exists if A picked B
but B didn't pick A.)

---

## Three guesses and what happened

I wrote these down before running anything. Two of them were wrong.

### Guess 1: the graph is close to a tree ❌

Gromov's $\delta$ measures how far a space is from being a tree. Divide it by
the diameter and you get a number between 0 and 1/2, where a tree is 0.

| | $\delta$ / diameter |
|---|---|
| tree | 0.000 |
| **molecule graph** | **0.357** |
| 16×16 grid | 0.433 |
| 200-cycle | 0.500 |

Not close to a tree at all. It sits next to the grid. So the reason I had for
expecting hyperbolic space to help was just wrong.

### Guess 2: hyperbolic space fits the graph better anyway ✅

Fit coordinates in both spaces, score them by *stress* — basically "how badly do
the coordinate distances disagree with the hop counts", 0 is perfect.

| coordinates | plane | disk | |
|---|---|---|---|
| 2 | 0.336 | **0.207** | disk wins by 38% |
| 5 | 0.181 | **0.157** | disk still ahead |
| 10 | 0.127 | 0.128 | tie |

So the disk does win — just not for the reason I thought. Give it 10 dimensions
and the advantage is gone, because by then flat space has enough room anyway.

**Where does the 2D win come from?** 65% of the molecules get pushed out past
radius 0.999, right up against the edge of the disk, where there's exponentially
much room. The flat version just spreads them in an even blob.

### What actually predicts the win: ball growth, not $\delta$

I ran the identical fit on four graphs:

| graph | $\delta$/diam | how balls grow | disk − plane |
|---|---|---|---|
| tree | 0.000 | exponential | **−0.159** |
| **molecule graph** | **0.357** | **exponential** | **−0.129** |
| grid | 0.433 | like $r^2$ | +0.002 |
| cycle | 0.500 | like $r$ | +0.004 |

(Negative = disk wins.)

Look at the first and last columns: they disagree, and they disagree *exactly*
on my graph. $\delta$ says it's grid-like; the actual result says it behaves like
the tree.

The thing that sorts all four correctly is **how fast balls grow**. My graph has
8, 42, 155, 354 molecules within 1, 2, 3, 4 hops — exponential, same as the tree.
The grid and cycle grow polynomially and get nothing.

Which makes sense in hindsight. "Tree-like" was never the right idea anyway — a
path is a tree and grows linearly. Exponential growth was always the real
hypothesis; $\delta$ was a bad stand-in for it.

This is a pattern across four graphs, not a theorem. Proving it would be the
next thing to do.

### Guess 3: better geometry → better prediction ❌

This is the one I cared about. Answer: no, and it's not even close.

Few-shot toxicity prediction, nothing trained. 20 labelled molecules (10 toxic,
10 not), 200 random splits, same splits for every distance, score by ROC-AUC on
the other 480.

| distance | SR-MMP (2D) | 5D | 10D | NR-AhR (2D) |
|---|---|---|---|---|
| plain Tanimoto, no embedding | **0.674** | **0.674** | **0.674** | **0.740** |
| graph hops | 0.645 | 0.645 | 0.645 | 0.665 |
| Euclidean | 0.607 | 0.664 | 0.660 | 0.640 |
| Poincaré disk | 0.564 | 0.663 | 0.660 | 0.609 |

At 2D — exactly where the disk fits the metric best — it's the **worst** of the
four. On both assays. And the winner is the raw similarity with no embedding at
all.

---

## Why the win doesn't reach the prediction

Two reasons.

**The measurable one.** The disk only improves the score that averages over
everything:

| 2 coordinates | plane | disk | what it looks at |
|---|---|---|---|
| stress | 0.336 | **0.207** | all 124,750 pairs |
| Spearman with hop distance | **0.620** | 0.588 | all pairs, but order only |
| order inversion rate | **0.207** | 0.224 | does it rank two pairs correctly |
| ROC-AUC | **0.607** | 0.564 | the nearest labelled molecules |

Only 1837 of the 124,750 pairs are actual edges — 1.5%. Stress adds up all of
them, so it's dominated by far-apart pairs. The prediction only ever looks at
the few nearest neighbours. **The disk spends its freedom on the pairs nobody
reads.**

**The structural one.** Activity cliffs: change one atom and a molecule can go
from harmless to toxic. Every distance here calls those two molecules nearly
identical. Changing the space you draw the graph in doesn't add information the
graph never had.

---

## So what

Curvature helps the geometry and the help stops there. It follows ball growth,
not $\delta$; it's biggest at 2 coordinates, gone by 10, and it never shows up
in a prediction score.

The embedding was not the bottleneck. The information the prediction needs is
already missing before you pick a space.

Three things I'd do next:

1. Actually prove the ball-growth → stress bound. Right now I only observe it.
2. Build the graph from molecular scaffolds instead — those nest inside each
   other, so that graph really might be tree-like.
3. One hyperbolic direction may not be enough for a similarity graph; you might
   need several at once. That's what hierarchically hyperbolic spaces are for,
   which is where the course picks the question back up.

---

## Write-ups

| file | what's in it |
|---|---|
| [`writeups/supplement.pdf`](writeups/supplement.pdf) | the proofs the talk skipped: $\delta=0$ for trees and $\delta \le \mathrm{diam}/2$, why quasi-isometry is useless on a finite set, curvature of the Poincaré metric $=-1$, and why a ternary tree doesn't fit in $\mathbb{R}^n$ |
| [`writeups/exercise1.pdf`](writeups/exercise1.pdf) | course exercise: the wedge of two hyperbolic spaces is hyperbolic |
| `lecture-notes.md` | longer written version of the talk |
| `math-deep-dive.md` | every formula from the slides, explained symbol by symbol (in Chinese) |
| `MATH8720_Final_Talk_v3.pptx` | the slides (speaker notes on every one) |
| `MATH8720_Final_Talk_v3_zh.pptx` | same slides in Chinese, built from the same script |

## One thing worth knowing about quasi-isometry

The natural tool from the course is a quasi-isometric embedding: distances are
preserved up to a factor $K$ and an additive constant $C$. It's useless here, and
not because my data is bad — because the data is **finite**.

Take $K=1$ and $C$ = the largest distance that shows up. Then *every* map
satisfies the definition, including the one that dumps all 500 points on top of
each other. There's a worked example in the supplement where the map actually
reverses the order of two distances and still qualifies.

That's why I measure the size of the error and whether the order is right,
instead of quoting a theorem that says nothing about 500 points.

---

## Code

| file | what it does |
|---|---|
| `molgeom.py` | the library: fingerprints, Tanimoto, kNN graph, $\delta$, both embeddings, stress, few-shot |
| `run_experiment.py` | the main run, one assay at a time |
| `growth.py` | counts how balls grow |
| `verify_numerics.py` | redo the fit in float64 + 5 seeds, to check 2D isn't a rounding artefact |
| `check_controls.py` | same for the tree/grid/cycle, gives the error bars |
| `make_figures.py` | all the figures, each drawn at its exact size on the slide |
| `build_deck.py` + `deckkit.py` + `texmath.py` | builds the slides straight from `results/*.json` |
| `render.ps1` | dumps the slides to PNG for eyeballing |

Everything on a slide is read from a file. Nothing is typed in by hand.

## Data and results

- `data/tox21.csv.gz` — Tox21 from MoleculeNet, 7831 compounds. I use SR-MMP as
  the main task and NR-AhR as a check. "Active" in an assay = the toxic label.
- `results/` — all the output, including the fitted coordinates
  (`coords_*.npz`), so you can check any number without refitting anything.
- `results/rerun/` — a second independent run, kept because the fits aren't
  bit-for-bit reproducible.

Not in the repo (all generated): `fig/`, `fig_zh/`, `tex_png/`, `math_png/`,
`final_png*/`, `strings.json`, `old/`. Rebuild with `make_figures.py` and
`render.ps1`.

## Running it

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

About 6 minutes per assay, 12 for `verify_numerics.py`, 25 for
`check_controls.py`. Everything else is seconds.

You need: `numpy scipy networkx pandas scikit-learn matplotlib torch rdkit-pypi
python-pptx Pillow`. CPU is fine — the biggest thing here is 500 points in 10
dimensions. LaTeX and PowerPoint are only needed if you want to rebuild the
slides, not to reproduce any number.

## Things that are wrong with this

- One way of building the graph, one family of assays, one predictor with no
  parameters, 10 dimensions at most.
- The ball-growth result is a pattern on four graphs. Not proved.
- $\delta$ comes from sampling 296,346 quadruples out of 2.6 billion, so it's a
  lower bound. Fine for showing the graph is *far* from a tree, not fine for
  anything else.
- The fits land in slightly different local minima every run. That's why the
  control numbers are means of 5 restarts with a spread, and why the second run
  is kept.

## References

- Wright, *Lecture Notes, Math 797: Coarse Geometry and Teichmüller Theory* —
  the course's main reference (Definitions 1.4 and 1.13)
- Gromov, *Hyperbolic Groups*, 1987 — the four-point condition
- Bridson & Haefliger, *Metric Spaces of Non-Positive Curvature*, III.H.1.22 —
  the two definitions of $\delta$ agree
- Nickel & Kiela, *Poincaré Embeddings*, NeurIPS 2017 — where the fitting method
  comes from
- Rogers & Hahn, *Extended-Connectivity Fingerprints*, 2010 — the fingerprints
- Wu et al., *MoleculeNet*, 2018 — the Tox21 data
