# -*- coding: utf-8 -*-
"""
molgeom.py -- Euclidean vs hyperbolic embeddings of molecular similarity graphs.

Pipeline (mirrors the four steps of the MATH 8720 talk):
  Step 1  build a label-free molecule similarity graph, measure Gromov delta
  Step 2  fit 2-D Euclidean and 2-D Poincare coordinates to graph distances
  Step 3  quantify distortion (the quasi-isometry constants are vacuous on a
          finite set, so we report numerical distortion instead)
  Step 4  few-shot property prediction from embedding distances

No labels are used anywhere in steps 1-3.
"""

from __future__ import print_function

import os
import gzip
import json
import math
import urllib.request

import numpy as np
import networkx as nx
import torch

TOX21_URL = "https://deepchemdata.s3-us-west-1.amazonaws.com/datasets/tox21.csv.gz"

TOX21_TASKS = [
    "NR-AR", "NR-AR-LBD", "NR-AhR", "NR-Aromatase", "NR-ER", "NR-ER-LBD",
    "NR-PPAR-gamma", "SR-ARE", "SR-ATAD5", "SR-HSE", "SR-MMP", "SR-p53",
]


# --------------------------------------------------------------------------
# Step 0: data
# --------------------------------------------------------------------------

def download_tox21(cache_dir):
    """Fetch the MoleculeNet Tox21 csv (gzipped) once and cache it."""
    if not os.path.isdir(cache_dir):
        os.makedirs(cache_dir)
    gz_path = os.path.join(cache_dir, "tox21.csv.gz")
    csv_path = os.path.join(cache_dir, "tox21.csv")
    if not os.path.exists(csv_path):
        if not os.path.exists(gz_path):
            print("downloading Tox21 ...")
            urllib.request.urlretrieve(TOX21_URL, gz_path)
        with gzip.open(gz_path, "rb") as fin:
            raw = fin.read()
        with open(csv_path, "wb") as fout:
            fout.write(raw)
    return csv_path


def load_tox21(csv_path):
    import pandas as pd
    return pd.read_csv(csv_path)


def morgan_fingerprints(smiles_list, radius=2, n_bits=2048):
    """Morgan (ECFP-like) fingerprints as a boolean matrix. Returns (fps, ok_mask)."""
    from rdkit import Chem, RDLogger
    from rdkit.Chem import AllChem
    RDLogger.DisableLog("rdApp.*")

    rows = []
    ok = []
    for smi in smiles_list:
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            ok.append(False)
            continue
        bv = AllChem.GetMorganFingerprintAsBitVect(mol, radius, nBits=n_bits)
        arr = np.zeros((n_bits,), dtype=np.uint8)
        from rdkit import DataStructs
        DataStructs.ConvertToNumpyArray(bv, arr)
        rows.append(arr.astype(bool))
        ok.append(True)
    return np.array(rows, dtype=bool), np.array(ok, dtype=bool)


def tanimoto_matrix(fps):
    """Pairwise Tanimoto similarity for a boolean fingerprint matrix."""
    x = fps.astype(np.float32)
    inter = x @ x.T
    pop = x.sum(axis=1)
    union = pop[:, None] + pop[None, :] - inter
    union[union == 0] = 1.0
    sim = inter / union
    np.fill_diagonal(sim, 1.0)
    return sim


# --------------------------------------------------------------------------
# Step 1: relation graph and Gromov delta
# --------------------------------------------------------------------------

def knn_graph(sim, k=5):
    """Undirected k-nearest-neighbour graph from a similarity matrix."""
    n = sim.shape[0]
    g = nx.Graph()
    g.add_nodes_from(range(n))
    s = sim.copy()
    np.fill_diagonal(s, -1.0)
    for i in range(n):
        nbrs = np.argpartition(-s[i], k)[:k]
        for j in nbrs:
            if i != j:
                g.add_edge(int(i), int(j), weight=float(sim[i, j]))
    return g


def largest_component(g):
    nodes = max(nx.connected_components(g), key=len)
    return g.subgraph(nodes).copy()


def all_pairs_hops(g):
    """Unweighted shortest-path distance matrix; every edge has length 1."""
    nodes = sorted(g.nodes())
    index = {u: i for i, u in enumerate(nodes)}
    n = len(nodes)
    d = np.full((n, n), np.inf, dtype=np.float64)
    for u, lengths in nx.all_pairs_shortest_path_length(g):
        iu = index[u]
        for v, L in lengths.items():
            d[iu, index[v]] = float(L)
    return d, nodes


def gromov_delta(d, n_samples=200000, seed=0):
    """
    Four-point condition.  For a,b,c,d form the three pair sums

        S1 = d(a,b)+d(c,d),  S2 = d(a,c)+d(b,d),  S3 = d(a,d)+d(b,c)

    and set delta_4 = (S_max - S_mid)/2.  A tree has delta_4 = 0 always.
    Returns the sampled maximum, some quantiles, and delta / diameter.
    """
    rng = np.random.default_rng(seed)
    n = d.shape[0]
    a = rng.integers(0, n, n_samples)
    b = rng.integers(0, n, n_samples)
    c = rng.integers(0, n, n_samples)
    e = rng.integers(0, n, n_samples)
    keep = (a != b) & (a != c) & (a != e) & (b != c) & (b != e) & (c != e)
    a, b, c, e = a[keep], b[keep], c[keep], e[keep]

    s1 = d[a, b] + d[c, e]
    s2 = d[a, c] + d[b, e]
    s3 = d[a, e] + d[b, c]
    stacked = np.sort(np.stack([s1, s2, s3], axis=1), axis=1)
    delta4 = (stacked[:, 2] - stacked[:, 1]) / 2.0

    diam = float(d[np.isfinite(d)].max())
    return {
        "n_quadruples": int(len(delta4)),
        "delta_max": float(delta4.max()),
        "delta_mean": float(delta4.mean()),
        "delta_p99": float(np.quantile(delta4, 0.99)),
        "delta_p999": float(np.quantile(delta4, 0.999)),
        "diameter": diam,
        "delta_over_diam": float(delta4.max() / diam) if diam > 0 else float("nan"),
        "frac_zero": float((delta4 == 0).mean()),
    }


# --------------------------------------------------------------------------
# Step 2 / 3: embeddings and distortion
# --------------------------------------------------------------------------

def _poincare_distance(z, idx_i, idx_j, eps=1e-7):
    """d_H(u,v) = arcosh(1 + 2|u-v|^2 / ((1-|u|^2)(1-|v|^2)))."""
    u = z[idx_i]
    v = z[idx_j]
    sq_u = (u * u).sum(-1).clamp(max=1 - eps)
    sq_v = (v * v).sum(-1).clamp(max=1 - eps)
    sq_uv = ((u - v) ** 2).sum(-1)
    x = 1 + 2 * sq_uv / ((1 - sq_u) * (1 - sq_v)).clamp(min=eps)
    return torch.acosh(x.clamp(min=1 + eps))


def _to_ball(v, eps=1e-6):
    """Diffeomorphism R^d -> open unit ball, so the constraint |z|<1 is free."""
    norm = v.norm(dim=-1, keepdim=True).clamp(min=eps)
    return v * (torch.tanh(norm) / norm)


def _euclidean_distance(z, idx_i, idx_j):
    return (z[idx_i] - z[idx_j]).norm(dim=-1)


def _scaled_stress(d_model, d_graph):
    """
    Stress = min_{s>0} sqrt( sum (s*d_M - d_G)^2 / sum d_G^2 ).
    The optimal scale has a closed form, so we fold it in and the objective
    becomes scale invariant -- which is what makes the two geometries
    comparable at all.
    """
    denom = (d_model * d_model).sum().clamp(min=1e-12)
    s = (d_model * d_graph).sum() / denom
    s = s.clamp(min=1e-8)
    num = ((s * d_model - d_graph) ** 2).sum()
    den = (d_graph * d_graph).sum().clamp(min=1e-12)
    return torch.sqrt(num / den), s


def fit_embedding(d_graph_np, geometry, dim=2, n_pairs=200000, epochs=3000,
                  lr=0.05, seed=0, verbose=False):
    """
    Fit coordinates so that model distances match graph shortest-path
    distances.  Both geometries see the same pairs, the same dimension and
    the same optimisation budget.
    """
    torch.manual_seed(seed)
    rng = np.random.default_rng(seed)
    n = d_graph_np.shape[0]

    iu, ju = np.triu_indices(n, k=1)
    total = len(iu)
    if n_pairs is not None and n_pairs < total:
        sel = rng.choice(total, n_pairs, replace=False)
        iu, ju = iu[sel], ju[sel]

    idx_i = torch.as_tensor(iu, dtype=torch.long)
    idx_j = torch.as_tensor(ju, dtype=torch.long)
    d_graph = torch.as_tensor(d_graph_np[iu, ju], dtype=torch.float32)

    v = torch.randn(n, dim, generator=torch.Generator().manual_seed(seed)) * 0.05
    v.requires_grad_(True)
    opt = torch.optim.Adam([v], lr=lr)

    history = []
    for ep in range(epochs):
        opt.zero_grad()
        if geometry == "hyperbolic":
            z = _to_ball(v)
            dm = _poincare_distance(z, idx_i, idx_j)
        elif geometry == "euclidean":
            dm = _euclidean_distance(v, idx_i, idx_j)
        else:
            raise ValueError(geometry)
        loss, _ = _scaled_stress(dm, d_graph)
        loss.backward()
        opt.step()
        if ep % 200 == 0 or ep == epochs - 1:
            history.append((ep, float(loss)))
            if verbose:
                print("  %-11s ep %4d  stress %.4f" % (geometry, ep, float(loss)))

    with torch.no_grad():
        if geometry == "hyperbolic":
            z = _to_ball(v)
            dm = _poincare_distance(z, idx_i, idx_j)
            coords = z.numpy()
        else:
            dm = _euclidean_distance(v, idx_i, idx_j)
            coords = v.numpy()
        stress, scale = _scaled_stress(dm, d_graph)

    from scipy.stats import spearmanr
    rho = float(spearmanr(dm.numpy(), d_graph.numpy()).correlation)

    return {
        "geometry": geometry,
        "dim": dim,
        "coords": coords,
        "stress": float(stress),
        "scale": float(scale),
        "spearman": rho,
        "n_pairs": int(len(iu)),
        "history": history,
    }


def pairwise_model_distances(coords, geometry):
    z = torch.as_tensor(coords, dtype=torch.float32)
    n = z.shape[0]
    ii, jj = np.meshgrid(np.arange(n), np.arange(n), indexing="ij")
    idx_i = torch.as_tensor(ii.ravel(), dtype=torch.long)
    idx_j = torch.as_tensor(jj.ravel(), dtype=torch.long)
    with torch.no_grad():
        if geometry == "hyperbolic":
            d = _poincare_distance(z, idx_i, idx_j)
        else:
            d = _euclidean_distance(z, idx_i, idx_j)
    return d.numpy().reshape(n, n)


def distortion_stats(d_model, d_graph, scale):
    """
    Multiplicative distortion of the scaled embedding.  A quasi-isometric
    embedding asks for  (1/K) d_G - C <= d_M <= K d_G + C.  On a finite set
    that is satisfiable by brute force, so we report the realised ratios
    instead: expansion, contraction, and the smallest K that works with C=0.
    """
    n = d_model.shape[0]
    iu, ju = np.triu_indices(n, k=1)
    dm = scale * d_model[iu, ju]
    dg = d_graph[iu, ju]
    good = dg > 0
    ratio = dm[good] / dg[good]
    return {
        "max_expansion": float(ratio.max()),
        "max_contraction": float(1.0 / ratio.min()) if ratio.min() > 0 else float("inf"),
        "K_with_C0": float(max(ratio.max(), 1.0 / ratio.min())) if ratio.min() > 0 else float("inf"),
        "ratio_mean": float(ratio.mean()),
        "ratio_p05": float(np.quantile(ratio, 0.05)),
        "ratio_p95": float(np.quantile(ratio, 0.95)),
        "frac_order_inversions": None,
    }


def order_inversion_rate(d_model, d_graph, n_samples=200000, seed=0):
    """
    How often does the embedding reverse the order of two graph distances?
    This is the quantitative version of the Step-3 counterexample slide.
    """
    rng = np.random.default_rng(seed)
    n = d_graph.shape[0]
    a = rng.integers(0, n, n_samples)
    b = rng.integers(0, n, n_samples)
    c = rng.integers(0, n, n_samples)
    e = rng.integers(0, n, n_samples)
    keep = (a != b) & (c != e)
    a, b, c, e = a[keep], b[keep], c[keep], e[keep]
    dg1, dg2 = d_graph[a, b], d_graph[c, e]
    dm1, dm2 = d_model[a, b], d_model[c, e]
    strict = dg1 != dg2
    inverted = (np.sign(dg1 - dg2) != np.sign(dm1 - dm2)) & strict
    return float(inverted.sum()) / float(strict.sum())


# --------------------------------------------------------------------------
# Step 4: few-shot prediction
# --------------------------------------------------------------------------

def softmax_predict(d_query_support, y_support, tau):
    """
    p_hat(q) = sum_i exp(-d(z_q,z_i)/tau) y_i / sum_i exp(-d(z_q,z_i)/tau)

    Nadaraya-Watson kernel regression with an exponential kernel.  Kept
    deliberately simple so that differences come from the geometry and not
    from model capacity.
    """
    logits = -d_query_support / tau
    logits = logits - logits.max(axis=1, keepdims=True)
    w = np.exp(logits)
    w_sum = w.sum(axis=1, keepdims=True)
    w_sum[w_sum == 0] = 1e-12
    return (w * y_support[None, :]).sum(axis=1) / w_sum[:, 0]


def few_shot_eval(dist_matrices, y, n_support_pos, n_support_neg, taus,
                  n_repeats=200, seed=0):
    """
    Identical support/query splits for every metric.  Returns ROC-AUC and
    average precision, mean and std over repeats, for the best tau per metric.
    """
    from sklearn.metrics import roc_auc_score, average_precision_score

    rng = np.random.default_rng(seed)
    pos = np.where(y == 1)[0]
    neg = np.where(y == 0)[0]

    out = {name: {t: {"auc": [], "ap": []} for t in taus} for name in dist_matrices}

    for _ in range(n_repeats):
        sp = rng.choice(pos, n_support_pos, replace=False)
        sn = rng.choice(neg, n_support_neg, replace=False)
        support = np.concatenate([sp, sn])
        mask = np.ones(len(y), dtype=bool)
        mask[support] = False
        query = np.where(mask)[0]
        y_s = y[support].astype(float)
        y_q = y[query]
        if y_q.sum() == 0 or y_q.sum() == len(y_q):
            continue
        for name, D in dist_matrices.items():
            dqs = D[np.ix_(query, support)]
            for t in taus:
                p = softmax_predict(dqs, y_s, t)
                out[name][t]["auc"].append(roc_auc_score(y_q, p))
                out[name][t]["ap"].append(average_precision_score(y_q, p))

    summary = {}
    for name in out:
        per_tau = {}
        for t in taus:
            aucs = np.array(out[name][t]["auc"])
            aps = np.array(out[name][t]["ap"])
            per_tau[t] = {
                "auc_mean": float(aucs.mean()), "auc_std": float(aucs.std()),
                "ap_mean": float(aps.mean()), "ap_std": float(aps.std()),
                "n": int(len(aucs)),
            }
        best_t = max(per_tau, key=lambda t: per_tau[t]["auc_mean"])
        summary[name] = {"per_tau": per_tau, "best_tau": best_t, "best": per_tau[best_t]}
    return summary


# --------------------------------------------------------------------------
# Control graphs
# --------------------------------------------------------------------------

def control_graphs():
    """A tree (delta = 0), a cycle and a grid (both far from tree-like)."""
    return {
        "balanced_tree_b3_h5": nx.balanced_tree(3, 5),
        "cycle_200": nx.cycle_graph(200),
        "grid_16x16": nx.convert_node_labels_to_integers(nx.grid_2d_graph(16, 16)),
    }


def json_safe(obj):
    if isinstance(obj, dict):
        return {str(k): json_safe(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [json_safe(v) for v in obj]
    if isinstance(obj, (np.floating, np.integer)):
        return obj.item()
    if isinstance(obj, np.ndarray):
        return obj.tolist()
    if isinstance(obj, float) and (math.isnan(obj) or math.isinf(obj)):
        return None
    return obj
