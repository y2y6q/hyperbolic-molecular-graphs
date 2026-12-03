# MATH 8720 final project

**Euclidean and hyperbolic embeddings of a molecular similarity graph**
*Metric fit, ball growth and few-shot toxicity prediction on 500 Tox21 molecules*

Yiqun Yin · MATH 8720, *Curve Complex and Hierarchically Hyperbolic Spaces* (Sara Maloni)
Presentation: **Thursday 3 December 2026, 9–11am, Kerchof 111**, ~50 minutes.

---

## The result in four lines

1. The molecule similarity graph is not close to a tree: `delta/diam = 0.357`
   (tree 0.000, grid 0.433, cycle 0.500).
2. A 2-D Poincaré embedding nevertheless fits its metric 38% better than a 2-D
   Euclidean one (stress 0.207 vs 0.336). The gap closes by dimension 10.
3. Across four graphs that advantage tracks **ball growth**, not delta: the disk
   helps the tree (−0.159 ± 0.014) and the molecule graph (−0.129 ± 0.009), and
   not the grid (+0.002) or the cycle (+0.004). Five float64 fits each.
4. None of it reaches the chemistry. In few-shot Tox21 prediction the disk is
   *worse* at 2 coordinates (0.564 vs 0.607 on SR-MMP, 0.609 vs 0.640 on
   NR-AhR), ties at 5 and 10, and plain Tanimoto beats every embedding on both
   assays.

---

## Deliverables

| file | what it is |
|---|---|
| `MATH8720_Final_Talk_v3.pptx` | **the talk**, 27 slides plus 5 appendix slides, speaker notes on every slide |
| `MATH8720_Final_Talk_v3_zh.pptx` | the same deck in Chinese: `MF_LANG=zh python make_figures.py` then `DECK_LANG=zh python build_deck.py`; slide strings in `zh.json`, figure labels in the `ZH` table of `make_figures.py` |
| `lecture-notes.md` | the written notes Sara requires (half of the 60% presentation grade) |
| `talk-outline-v4.md` | **current** page-by-page outline (27 pages + appendix) |
| `talk-outline.md` | the earlier v3 outline, superseded |
| `math-deep-dive.md` | every formula explained symbol by symbol |

## Code

| file | what it does |
|---|---|
| `molgeom.py` | library: fingerprints, Tanimoto, kNN graph, Gromov delta, embeddings, stress, few-shot |
| `run_experiment.py` | the main experiment, one Tox21 assay per run |
| `growth.py` | ball-growth profiles for the molecule graph and the controls |
| `verify_numerics.py` | float64 re-fit and seed sweep — checks the dim-2 result is not a float32 artefact |
| `check_controls.py` | float64 re-fit of the control graphs, five random starts, for the error bars in Experiment 3 |
| `make_figures.py` | every figure in the talk, each drawn at its exact on-slide size |
| `probe_data.py` | one-off: class balance of the twelve Tox21 assays |
| `deckkit.py` | slide toolkit: one type scale, measured layout, flow-chart boxes, overflow warnings |
| `texmath.py` | renders the displayed mathematics with real LaTeX (pdflatex + amsmath), cached by hash |
| `build_deck.py` | builds the whole deck from `results/*.json` and `fig/` |
| `render.ps1` | exports every slide to PNG through PowerPoint, for visual QA |
| `qa/audit_fonts.py`, `qa/check_overflow.py` | font and bounding-box audits of the built deck |

## Data and output

| folder | contents |
|---|---|
| `data/` | Tox21 csv, downloaded on first run |
| `results/` | all experiment output as JSON, plus `coords_<assay>.npz` and run logs |
| `results/rerun/` | a second SR-MMP run with identical settings, kept as a reproducibility check |
| `fig/` | figures used in the deck |
| `fig_zh/` | the same figures with Chinese labels |
| `math_png/`, `tex_png/` | rendered mathematics, cached by hash |
| `final_png/`, `final_png_zh/` | the decks rendered to images, for visual QA |

---

## What is not in the repository

These are all generated, and `.gitignore` keeps them out:

| folder | rebuild it with |
|---|---|
| `fig/`, `fig_zh/` | `python make_figures.py`, `MF_LANG=zh python make_figures.py` |
| `math_png/`, `tex_png/` | rendered on demand by `texmath.py` / `mathimg.py` |
| `final_png/`, `final_png_zh/` | `powershell -File render.ps1` |
| `data/tox21.csv` | extracted from `data/tox21.csv.gz` on first run |
| `strings.json` | `python collect_strings.py` |
| `old/` | superseded decks (v1, v2, skeleton), kept locally only |

`results/` **is** committed, figures and slides included, so every number in the
deck can be checked without refitting anything.

---

## Reproducing everything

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
powershell -ExecutionPolicy Bypass -File .\render.ps1
```

`run_experiment.py` takes about 6 minutes per assay, `verify_numerics.py` about
12 and `check_controls.py` about 25 (float64, five seeds each). Everything else
is seconds. `build_deck.py` reads the JSON, so re-running an experiment and
rebuilding keeps the slides in sync, and it prints a warning for any text that
would overflow its box.

Requirements: `rdkit-pypi`, `torch`, `numpy`, `scipy`, `networkx`, `scikit-learn`,
`pandas`, `matplotlib`, `python-pptx`, `Pillow`. PowerPoint is used (via COM)
only by `render.ps1`, for the QA images.

## Two things worth knowing about the numbers

**Every slide number is read from `results/`.** Nothing in the deck is typed by
hand; `build_deck.py` reads the JSON and formats it. `talk-outline.md` has the
full number-source table.

**The fits are not bit-reproducible.** Two runs of `run_experiment.py` with the
same seed agree exactly on the graph, on delta and on the few-shot splits, but
the float32 embedding fits land in slightly different local minima — on the
cycle, the single-run gap moved from +0.005 to +0.044 between runs. That is why
Experiment 3 reports the mean and range of five float64 fits instead of one
number, and why slide 22 quotes the second run's 2-D disk AUC alongside the
first.

## Still open

- DOI for Ju et al. 2023 (not on arXiv; PubMed 37037059 is behind a cookie gate).
- A few optimal temperatures in the few-shot sweep land on the grid's upper edge
  (tau = 10). The AUC curve is flat for tau ≥ 2, so the conclusion is
  unaffected, but extending the grid to 25/50/100 would close the question.
- `lecture-notes.md` still numbers its sections against the 32-slide v2 deck;
  the content and numbers are current, the cross-references are not.
