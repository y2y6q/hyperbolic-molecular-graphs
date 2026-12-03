# -*- coding: utf-8 -*-
"""
Ball-growth profiles.

delta/diam says how tree-like a metric is in the four-point sense, but on a
graph of small diameter it is a coarse statistic.  The quantity that actually
drives the Euclidean-vs-hyperbolic comparison is how fast |B_r| grows:

    R^2   gives polynomial room   (|B_r| ~ r^2)
    H^2   gives exponential room  (|B_r| ~ e^r)
    a tree needs exponential room

So we measure, for each graph, the mean ball size |B_r| and fit a growth rate
on the usable range of r.
"""

from __future__ import print_function

import json
import numpy as np
import networkx as nx

import molgeom as M


def growth_profile(d):
    """Mean |B_r| over all centres, plus a fitted exponential base."""
    n = d.shape[0]
    diam = int(d[np.isfinite(d)].max())
    sizes = []
    for r in range(0, diam + 1):
        sizes.append(float((d <= r).sum(axis=1).mean()))
    sizes = np.array(sizes)

    # Fit log|B_r| = a + r*log(base) on the range where the ball has not yet
    # saturated (cap at 50% of the graph) and r >= 1.
    usable = [r for r in range(1, diam + 1) if sizes[r] < 0.5 * n]
    if len(usable) >= 2:
        rr = np.array(usable, dtype=float)
        base = float(np.exp(np.polyfit(rr, np.log(sizes[usable]), 1)[0]))
        # polynomial exponent for comparison: log|B_r| = a + p*log r
        p = float(np.polyfit(np.log(rr), np.log(sizes[usable]), 1)[0])
    else:
        base, p = float("nan"), float("nan")
    return {
        "n": n, "diameter": diam,
        "ball_sizes": sizes.tolist(),
        "fit_range": usable,
        "exp_base": base,
        "poly_exponent": p,
    }


def main():
    out = {}

    # molecule graph, rebuilt exactly as in run_experiment.py
    csv = M.download_tox21("data")
    df = M.load_tox21(csv)
    sub = df[["smiles", "SR-MMP"]].dropna()
    rng = np.random.default_rng(0)
    idx = rng.choice(len(sub), 500, replace=False)
    sub = sub.iloc[np.sort(idx)].reset_index(drop=True)
    fps, ok = M.morgan_fingerprints(sub["smiles"].tolist())
    sim = M.tanimoto_matrix(fps)
    gl = M.largest_component(M.knn_graph(sim, k=5))
    d_mol, _ = M.all_pairs_hops(gl)
    out["molecule_graph"] = growth_profile(d_mol)

    # a random graph with the same n and mean degree, as a second control
    n = d_mol.shape[0]
    deg = 2.0 * gl.number_of_edges() / n
    er = nx.gnp_random_graph(n, deg / (n - 1.0), seed=0)
    er = M.largest_component(er)
    d_er, _ = M.all_pairs_hops(er)
    out["random_graph_same_degree"] = growth_profile(d_er)

    for name, cg in M.control_graphs().items():
        dc, _ = M.all_pairs_hops(cg)
        out[name] = growth_profile(dc)

    print("%-28s %5s %5s %9s %9s" % ("graph", "n", "diam", "exp base", "poly exp"))
    for k, v in out.items():
        print("%-28s %5d %5d %9.2f %9.2f"
              % (k, v["n"], v["diameter"], v["exp_base"], v["poly_exponent"]))
        print("    |B_r| =", " ".join("%.0f" % x for x in v["ball_sizes"][:9]))

    with open("results/growth.json", "w") as f:
        json.dump(M.json_safe(out), f, indent=2)
    print("\n-> results/growth.json")


if __name__ == "__main__":
    main()
