# -*- coding: utf-8 -*-
"""
Are the control-graph gaps (hyperbolic stress - Euclidean stress, dim 2)
stable from one fit to the next?

Two runs of run_experiment.py with the same seed gave the cycle graph a gap
of +0.005 and +0.044: the optimisation is not bit-for-bit deterministic on
CPU, and the hyperbolic fit of the cycle lands in different local minima.
This script refits every control graph, and the molecule graph at dim 10,
in float64 from five random starts, and reports mean and standard deviation.

    python check_controls.py        -> results/controls_seeds.json
"""

from __future__ import print_function

import json
import numpy as np

import molgeom as M
from verify_numerics import fit64

SEEDS = (0, 1, 2, 3, 4)


def gap_stats(d, dim):
    rows = {}
    for sd in SEEDS:
        e, _ = fit64(d, "euclidean", dim, seed=sd)
        h, _ = fit64(d, "hyperbolic", dim, seed=sd)
        rows[sd] = {"euclidean": e, "hyperbolic": h, "gap": h - e}
        print("    seed %d  euc %.4f  hyp %.4f  gap %+.4f" % (sd, e, h, h - e), flush=True)
    g = np.array([rows[s]["gap"] for s in SEEDS])
    return {"seeds": rows, "gap_mean": float(g.mean()), "gap_sd": float(g.std(ddof=1)),
            "gap_min": float(g.min()), "gap_max": float(g.max())}


def main():
    out = {"controls_dim2": {}, "molecule_dim10": None}

    for name, cg in M.control_graphs().items():
        dc, _ = M.all_pairs_hops(cg)
        if dc.shape[0] > 400:          # same subsample as run_experiment.py
            keep = np.sort(np.random.default_rng(0).choice(dc.shape[0], 400, replace=False))
            dc = dc[np.ix_(keep, keep)]
        print("%s (%d vertices), dim 2" % (name, dc.shape[0]), flush=True)
        out["controls_dim2"][name] = gap_stats(dc, 2)
        s = out["controls_dim2"][name]
        print("  gap %+.4f +- %.4f\n" % (s["gap_mean"], s["gap_sd"]), flush=True)

    # molecule graph, same construction as verify_numerics.py
    csv = M.download_tox21("data")
    df = M.load_tox21(csv)
    sub = df[["smiles", "SR-MMP"]].dropna()
    rng = np.random.default_rng(0)
    sub = sub.iloc[np.sort(rng.choice(len(sub), 500, replace=False))].reset_index(drop=True)
    fps, ok = M.morgan_fingerprints(sub["smiles"].tolist())
    sim = M.tanimoto_matrix(fps)
    gl = M.largest_component(M.knn_graph(sim, k=5))
    d_graph, _ = M.all_pairs_hops(gl)
    print("molecule graph (%d vertices), dim 10" % d_graph.shape[0], flush=True)
    out["molecule_dim10"] = gap_stats(d_graph, 10)
    s = out["molecule_dim10"]
    print("  gap %+.4f +- %.4f" % (s["gap_mean"], s["gap_sd"]), flush=True)

    json.dump(M.json_safe(out), open("results/controls_seeds.json", "w"), indent=2)
    print("\n-> results/controls_seeds.json")


if __name__ == "__main__":
    main()
