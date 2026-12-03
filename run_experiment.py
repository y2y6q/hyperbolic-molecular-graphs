# -*- coding: utf-8 -*-
"""
Main experiment for the MATH 8720 talk.

  A. graph construction and its sensitivity to k
  B. Gromov delta of the molecule similarity graph vs control graphs
  C. Euclidean vs Poincare distance fitting (stress, Spearman, distortion)
  D. few-shot Tox21 prediction from embedding distances

Usage:  python run_experiment.py [--task SR-MMP] [--n 500] [--quick]
"""

from __future__ import print_function

import argparse
import json
import os
import time

import numpy as np
import networkx as nx

import molgeom as M


def build_graph_for_subset(smiles, k, seed):
    fps, ok = M.morgan_fingerprints(smiles)
    sim = M.tanimoto_matrix(fps)
    g = M.knn_graph(sim, k=k)
    return fps, sim, g, ok


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--task", default="SR-MMP")
    ap.add_argument("--n", type=int, default=500)
    ap.add_argument("--k", type=int, default=5)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--epochs", type=int, default=3000)
    ap.add_argument("--dims", default="2,5,10")
    ap.add_argument("--repeats", type=int, default=200)
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--out", default="results")
    args = ap.parse_args()

    if args.quick:
        args.epochs = 400
        args.repeats = 40
        args.dims = "2"

    dims = [int(x) for x in args.dims.split(",")]
    if not os.path.isdir(args.out):
        os.makedirs(args.out)

    t0 = time.time()
    results = {"config": vars(args)}

    # ---------------------------------------------------------------- data
    csv = M.download_tox21("data")
    df = M.load_tox21(csv)
    sub = df[["smiles", args.task]].dropna()
    rng = np.random.default_rng(args.seed)
    idx = rng.choice(len(sub), min(args.n, len(sub)), replace=False)
    sub = sub.iloc[np.sort(idx)].reset_index(drop=True)
    smiles = sub["smiles"].tolist()
    y_all = sub[args.task].to_numpy().astype(int)
    print("task %s: %d molecules sampled, %d positive (%.1f%%)"
          % (args.task, len(y_all), y_all.sum(), 100.0 * y_all.mean()))

    # ------------------------------------------------- A. effect of k
    print("\n[A] effect of k on graph structure")
    fps, ok = M.morgan_fingerprints(smiles)
    y_all = y_all[ok]
    sim = M.tanimoto_matrix(fps)
    k_table = []
    for k in [3, 5, 10, 20]:
        g = M.knn_graph(sim, k=k)
        comps = list(nx.connected_components(g))
        lcc = max(comps, key=len)
        row = {
            "k": k, "nodes": g.number_of_nodes(), "edges": g.number_of_edges(),
            "components": len(comps), "lcc_size": len(lcc),
            "lcc_frac": len(lcc) / float(g.number_of_nodes()),
        }
        gl = g.subgraph(lcc)
        row["lcc_diameter"] = int(nx.diameter(gl))
        k_table.append(row)
        print("  k=%-3d nodes=%d edges=%d comps=%d lcc=%d (%.0f%%) diam=%d"
              % (k, row["nodes"], row["edges"], row["components"],
                 row["lcc_size"], 100 * row["lcc_frac"], row["lcc_diameter"]))
    results["k_sensitivity"] = k_table

    # ---------------------------------------- working graph at chosen k
    g = M.knn_graph(sim, k=args.k)
    gl = M.largest_component(g)
    d_graph, nodes = M.all_pairs_hops(gl)
    y = y_all[np.array(nodes)]
    sim_sub = sim[np.ix_(nodes, nodes)]
    n = len(nodes)
    print("\nworking graph: %d nodes, %d edges, diameter %d, %d positive (%.1f%%)"
          % (n, gl.number_of_edges(), int(d_graph.max()), y.sum(), 100.0 * y.mean()))
    results["graph"] = {
        "k": args.k, "n_nodes": n, "n_edges": gl.number_of_edges(),
        "diameter": int(d_graph.max()), "n_positive": int(y.sum()),
        "positive_rate": float(y.mean()),
        "mean_degree": float(2.0 * gl.number_of_edges() / n),
    }

    # ------------------------------------------- B. Gromov delta
    print("\n[B] Gromov four-point delta")
    delta_mol = M.gromov_delta(d_graph, n_samples=300000, seed=args.seed)
    print("  molecule graph : delta_max=%.2f  diam=%.0f  delta/diam=%.3f  frac(delta=0)=%.2f"
          % (delta_mol["delta_max"], delta_mol["diameter"],
             delta_mol["delta_over_diam"], delta_mol["frac_zero"]))
    results["delta"] = {"molecule_graph": delta_mol, "controls": {}}

    for name, cg in M.control_graphs().items():
        dc, _ = M.all_pairs_hops(cg)
        dd = M.gromov_delta(dc, n_samples=200000, seed=args.seed)
        results["delta"]["controls"][name] = dd
        print("  %-20s delta_max=%.2f  diam=%.0f  delta/diam=%.3f"
              % (name, dd["delta_max"], dd["diameter"], dd["delta_over_diam"]))

    # ------------------------------- C. embeddings on the molecule graph
    print("\n[C] distance fitting")
    results["embeddings"] = {}
    coords_store = {}
    for dim in dims:
        results["embeddings"][dim] = {}
        for geom in ["euclidean", "hyperbolic"]:
            fit = M.fit_embedding(d_graph, geom, dim=dim, n_pairs=None,
                                  epochs=args.epochs, seed=args.seed)
            dm = M.pairwise_model_distances(fit["coords"], geom)
            dist = M.distortion_stats(dm, d_graph, fit["scale"])
            inv = M.order_inversion_rate(fit["scale"] * dm, d_graph, seed=args.seed)
            rec = {
                "stress": fit["stress"], "spearman": fit["spearman"],
                "scale": fit["scale"], "distortion": dist,
                "order_inversion_rate": inv,
            }
            results["embeddings"][dim][geom] = rec
            coords_store[(dim, geom)] = (fit["coords"], dm, fit["scale"])
            print("  dim=%-3d %-11s stress=%.4f  spearman=%.3f  K(C=0)=%.2f  inversions=%.3f"
                  % (dim, geom, rec["stress"], rec["spearman"],
                     dist["K_with_C0"], inv))

    # ------------------------- C2. same comparison on the control graphs
    print("\n[C2] distance fitting on control graphs (dim=2)")
    results["control_embeddings"] = {}
    for name, cg in M.control_graphs().items():
        dc, _ = M.all_pairs_hops(cg)
        if dc.shape[0] > 400:
            keep = np.sort(np.random.default_rng(0).choice(dc.shape[0], 400, replace=False))
            dc = dc[np.ix_(keep, keep)]
        row = {}
        for geom in ["euclidean", "hyperbolic"]:
            fit = M.fit_embedding(dc, geom, dim=2, n_pairs=None,
                                  epochs=args.epochs, seed=args.seed)
            row[geom] = {"stress": fit["stress"], "spearman": fit["spearman"]}
        row["hyp_minus_euc"] = row["hyperbolic"]["stress"] - row["euclidean"]["stress"]
        results["control_embeddings"][name] = row
        print("  %-20s euc=%.4f  hyp=%.4f  (hyp-euc=%+.4f)"
              % (name, row["euclidean"]["stress"], row["hyperbolic"]["stress"],
                 row["hyp_minus_euc"]))

    # ------------------------------------------- D. few-shot prediction
    print("\n[D] few-shot %s prediction" % args.task)
    results["fewshot"] = {}
    taus = [0.05, 0.1, 0.25, 0.5, 1.0, 2.0, 5.0, 10.0]

    def norm(D):
        iu, ju = np.triu_indices(D.shape[0], k=1)
        return D / max(D[iu, ju].mean(), 1e-12)

    for dim in dims:
        dmats = {
            "graph_shortest_path": norm(d_graph),
            "tanimoto_baseline": norm(1.0 - sim_sub),
        }
        for geom in ["euclidean", "hyperbolic"]:
            _, dm, scale = coords_store[(dim, geom)]
            dmats[geom] = norm(scale * dm)

        for n_shot in ([5, 10] if not args.quick else [10]):
            n_pos = min(n_shot, int(y.sum()) - 2)
            summ = M.few_shot_eval(dmats, y, n_pos, n_shot, taus,
                                   n_repeats=args.repeats, seed=args.seed)
            key = "dim%d_shot%d" % (dim, n_shot)
            results["fewshot"][key] = summ
            print("  dim=%d  %d+%d shot" % (dim, n_pos, n_shot))
            for name in ["tanimoto_baseline", "graph_shortest_path", "euclidean", "hyperbolic"]:
                b = summ[name]["best"]
                print("      %-21s AUC %.3f +- %.3f   AP %.3f   (tau=%s)"
                      % (name, b["auc_mean"], b["auc_std"], b["ap_mean"],
                         summ[name]["best_tau"]))

    # ------------------------------------------------------------- save
    np.savez_compressed(
        os.path.join(args.out, "coords_%s.npz" % args.task),
        **{("%s_dim%d" % (g_, d_)): c_ for (d_, g_), (c_, _, _) in coords_store.items()},
        d_graph=d_graph, y=y, sim=sim_sub, nodes=np.array(nodes))

    with open(os.path.join(args.out, "results_%s.json" % args.task), "w") as f:
        json.dump(M.json_safe(results), f, indent=2)

    print("\ndone in %.1f s -> %s" % (time.time() - t0, args.out))


if __name__ == "__main__":
    main()
