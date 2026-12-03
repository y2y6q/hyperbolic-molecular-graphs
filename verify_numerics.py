# -*- coding: utf-8 -*-
"""
Is the dimension-2 hyperbolic advantage real, or an artefact of float32 near
the boundary of the Poincare ball?

At dim 2 the fitted points crowd the boundary (median ||z|| = 0.9996), where
1 - ||z||^2 is about 1e-3 and float32 has little room left.  This script
re-fits in float64 with a much tighter clamp and compares.
"""

from __future__ import print_function

import json
import numpy as np
import torch

import molgeom as M


def fit64(d_graph_np, geometry, dim, epochs=3000, lr=0.05, seed=0, eps=1e-15):
    torch.manual_seed(seed)
    n = d_graph_np.shape[0]
    iu, ju = np.triu_indices(n, k=1)
    idx_i = torch.as_tensor(iu, dtype=torch.long)
    idx_j = torch.as_tensor(ju, dtype=torch.long)
    dg = torch.as_tensor(d_graph_np[iu, ju], dtype=torch.float64)

    v = (torch.randn(n, dim, generator=torch.Generator().manual_seed(seed),
                     dtype=torch.float64) * 0.05).requires_grad_(True)
    opt = torch.optim.Adam([v], lr=lr)

    def dists(v):
        if geometry == "hyperbolic":
            nrm = v.norm(dim=-1, keepdim=True).clamp(min=eps)
            z = v * (torch.tanh(nrm) / nrm)
            u, w = z[idx_i], z[idx_j]
            su = (u * u).sum(-1).clamp(max=1 - eps)
            sw = (w * w).sum(-1).clamp(max=1 - eps)
            x = 1 + 2 * ((u - w) ** 2).sum(-1) / ((1 - su) * (1 - sw)).clamp(min=eps)
            return torch.acosh(x.clamp(min=1 + eps)), z
        return (v[idx_i] - v[idx_j]).norm(dim=-1), v

    def stress(dm):
        s = (dm * dg).sum() / (dm * dm).sum().clamp(min=1e-30)
        return torch.sqrt((((s.clamp(min=1e-30)) * dm - dg) ** 2).sum()
                          / (dg * dg).sum())

    for _ in range(epochs):
        opt.zero_grad()
        dm, _ = dists(v)
        loss = stress(dm)
        loss.backward()
        opt.step()

    with torch.no_grad():
        dm, z = dists(v)
        st = float(stress(dm))
        nrm = z.norm(dim=-1).numpy()
    return st, nrm


def main():
    csv = M.download_tox21("data")
    df = M.load_tox21(csv)
    sub = df[["smiles", "SR-MMP"]].dropna()
    rng = np.random.default_rng(0)
    sub = sub.iloc[np.sort(rng.choice(len(sub), 500, replace=False))].reset_index(drop=True)
    fps, ok = M.morgan_fingerprints(sub["smiles"].tolist())
    sim = M.tanimoto_matrix(fps)
    gl = M.largest_component(M.knn_graph(sim, k=5))
    d_graph, _ = M.all_pairs_hops(gl)

    ref = json.load(open("results/results_SR-MMP.json"))
    out = {}
    print("%-5s %-11s %9s %9s %9s" % ("dim", "geometry", "fp32", "fp64", "delta"))
    for dim in (2, 5, 10):
        row = {}
        for geom in ("euclidean", "hyperbolic"):
            a = ref["embeddings"][str(dim)][geom]["stress"]
            b, nrm = fit64(d_graph, geom, dim)
            row[geom] = {"fp32": a, "fp64": b}
            if geom == "hyperbolic":
                row["max_norm_fp64"] = float(nrm.max())
                row["med_norm_fp64"] = float(np.median(nrm))
            print("%-5d %-11s %9.4f %9.4f %+9.4f" % (dim, geom, a, b, b - a))
        row["gap_fp64"] = row["hyperbolic"]["fp64"] - row["euclidean"]["fp64"]
        row["gap_fp32"] = row["hyperbolic"]["fp32"] - row["euclidean"]["fp32"]
        print("      gap (hyp-euc):  fp32 %+0.4f   fp64 %+0.4f"
              % (row["gap_fp32"], row["gap_fp64"]))
        out[dim] = row

    # several seeds at dim 2, the only risky case
    print("\ndim 2, five seeds, float64:")
    seeds = {}
    for sd in range(5):
        e, _ = fit64(d_graph, "euclidean", 2, seed=sd)
        h, nrm = fit64(d_graph, "hyperbolic", 2, seed=sd)
        seeds[sd] = {"euclidean": e, "hyperbolic": h, "gap": h - e,
                     "med_norm": float(np.median(nrm))}
        print("  seed %d  euc %.4f  hyp %.4f  gap %+0.4f   median||z|| %.6f"
              % (sd, e, h, h - e, np.median(nrm)))
    gaps = [seeds[s]["gap"] for s in seeds]
    print("  gap mean %+0.4f  sd %.4f" % (np.mean(gaps), np.std(gaps)))

    json.dump(M.json_safe({"by_dim": out, "dim2_seeds": seeds}),
              open("results/numerics_check.json", "w"), indent=2)
    print("\n-> results/numerics_check.json")


if __name__ == "__main__":
    main()
