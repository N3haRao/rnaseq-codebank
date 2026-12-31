"""RNA velocity with scVelo for the scrna module (called by SC11_velocity.R).

    python velocity.py --cells cells.csv --velocyto <dir with one folder per sample> --out <dir> [--mode stochastic]

cells.csv: the final cells (cell, sample, barcode, group, cell_type, umap_1, umap_2, emb_1 ... emb_k).
Each sample folder: STARsolo Velocyto output (features.tsv, barcodes.tsv, spliced.mtx, unspliced.mtx, ambiguous.mtx;
genes in rows, barcodes in columns). Only the cells of cells.csv are used; the embedding (Harmony or PCA) and the
UMAP come from the R steps, so the arrows are drawn on the same map as the rest of the results.
"""
import argparse
import json
import os
import warnings

import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp

warnings.filterwarnings("ignore")


def read_sample(d):
    feats = pd.read_csv(os.path.join(d, "features.tsv"), sep="\t", header=None)
    bcs = pd.read_csv(os.path.join(d, "barcodes.tsv"), sep="\t", header=None)[0].astype(str).str.replace("-1$", "", regex=True)
    lay = {}
    for k in ("spliced", "unspliced", "ambiguous"):
        p = os.path.join(d, f"{k}.mtx")
        if os.path.exists(p):
            lay[k] = sp.csr_matrix(scipy.io.mmread(p).T)          # cells x genes
    names = feats[1].astype(str) if feats.shape[1] > 1 else feats[0].astype(str)
    return lay, bcs.to_numpy(), feats[0].astype(str).to_numpy(), names.to_numpy()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cells", required=True)
    ap.add_argument("--velocyto", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--mode", default="stochastic")
    ap.add_argument("--n_top_genes", type=int, default=2000)
    ap.add_argument("--min_shared_counts", type=int, default=20)
    ap.add_argument("--seed", type=int, default=42)
    a = ap.parse_args()
    import anndata as ad
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import scvelo as scv

    # scVelo 0.3.x with numpy >= 2.3: leastsq_generalized assigns a 1-element array to one element of gamma, which
    # numpy now refuses ("setting an array element with a sequence"). Same arithmetic, taking the single value out.
    import importlib
    import inspect
    _opt = importlib.import_module("scvelo.tools.optimization")
    _tv = importlib.import_module("scvelo.tools.velocity")
    _bad = "gamma[i] = np.linalg.pinv(A.T.dot(A)).dot(A.T.dot(y[:, i]))"
    _src = inspect.getsource(_opt.leastsq_generalized)
    if _bad in _src:
        exec(_src.replace(_bad, "gamma[i] = np.ravel(np.linalg.pinv(A.T.dot(A)).dot(A.T.dot(y[:, i])))[0]"), _opt.__dict__)
        _tv.leastsq_generalized = _opt.leastsq_generalized
    np.random.seed(a.seed)
    os.makedirs(a.out, exist_ok=True)
    cells = pd.read_csv(a.cells)
    parts, qc = [], []
    for s, g in cells.groupby("sample", sort=False):
        d = os.path.join(a.velocyto, str(s))
        if not os.path.isdir(d):
            raise SystemExit(f"No spliced/unspliced counts for sample {s} in {a.velocyto}")
        lay, bcs, ids, names = read_sample(d)
        idx = pd.Series(np.arange(len(bcs)), index=bcs)
        keep = g[g["barcode"].isin(idx.index)]
        if len(keep) < 0.5 * len(g):
            raise SystemExit(f"Sample {s}: only {len(keep)} of {len(g)} cells found in the spliced/unspliced counts (barcodes differ?)")
        rows = idx.loc[keep["barcode"]].to_numpy()
        X = {k: v[rows] for k, v in lay.items()}
        A = ad.AnnData(X=X["spliced"].copy(), layers=X)
        A.obs_names = keep["cell"].to_numpy()
        A.var_names = pd.Index(names).astype(str)
        A.var["gene_id"] = ids
        A.var_names_make_unique()
        tot = {k: float(v.sum()) for k, v in X.items()}
        qc.append({"sample": s, "cells": len(keep), "spliced": tot.get("spliced", 0), "unspliced": tot.get("unspliced", 0),
                   "ambiguous": tot.get("ambiguous", 0),
                   "unspliced_fraction": tot.get("unspliced", 0) / max(1.0, tot.get("spliced", 0) + tot.get("unspliced", 0))})
        parts.append(A)
    A = ad.concat(parts, join="outer", merge="same")
    obs = cells.set_index("cell").loc[A.obs_names]
    for c in ("sample", "group", "cell_type"):
        A.obs[c] = obs[c].astype(str).to_numpy()
    A.obsm["X_umap"] = obs[["umap_1", "umap_2"]].to_numpy()
    emb = [c for c in obs.columns if c.startswith("emb_")]
    A.obsm["X_emb"] = obs[emb].to_numpy()
    pd.DataFrame(qc).to_csv(os.path.join(a.out, "spliced_unspliced_per_sample.csv"), index=False)

    # scVelo 0.3: filter and normalise the spliced / unspliced counts, then keep the most variable genes (scanpy)
    import scanpy as sc
    scv.pp.filter_and_normalize(A, min_shared_counts=a.min_shared_counts)
    sc.pp.log1p(A)
    if A.n_vars > a.n_top_genes:
        sc.pp.highly_variable_genes(A, n_top_genes=a.n_top_genes)
        A = A[:, A.var["highly_variable"].to_numpy()].copy()
    scv.pp.moments(A, n_neighbors=30, use_rep="X_emb")
    if a.mode == "dynamical":
        scv.tl.recover_dynamics(A, n_jobs=1)
        scv.tl.velocity(A, mode="dynamical")
    else:
        scv.tl.velocity(A, mode=a.mode)
    scv.tl.velocity_graph(A, n_jobs=1)
    scv.tl.velocity_pseudotime(A)
    scv.tl.velocity_confidence(A)
    if a.mode == "dynamical":
        scv.tl.latent_time(A)

    vg = A.var["velocity_genes"].fillna(False).astype(bool) if "velocity_genes" in A.var else pd.Series(True, index=A.var_names)
    vgenes = set(A.var_names[vg.to_numpy()])
    genes = A.var_names                                  # every gene fitted; is_velocity_gene marks scVelo's selection
    V = A.layers["velocity"]
    V = np.asarray(V.toarray() if sp.issparse(V) else V)
    gi = [A.var_names.get_loc(g) for g in genes]
    # per gene and cell type: mean velocity (positive = being switched on, negative = being switched off)
    rows = []
    for ct in sorted(A.obs["cell_type"].unique()):
        m = (A.obs["cell_type"] == ct).to_numpy()
        mv = np.nanmean(V[m][:, gi], axis=0)
        for g, v in zip(genes, mv):
            rows.append({"cell_type": ct, "gene": g, "mean_velocity": float(v), "is_velocity_gene": g in vgenes})
    T = pd.DataFrame(rows)
    fit = A.var.loc[genes, [c for c in ("fit_gamma", "fit_r2", "fit_likelihood", "velocity_r2", "velocity_gamma") if c in A.var.columns]]
    T = T.merge(fit.reset_index().rename(columns={"index": "gene"}), on="gene", how="left")
    T.to_csv(os.path.join(a.out, "velocity_per_gene_and_cell_type.csv"), index=False)
    # genes that drive the velocity in each cell type (scVelo's rank test)
    try:
        scv.tl.rank_velocity_genes(A, groupby="cell_type", min_corr=0.3)
        R = pd.DataFrame(A.uns["rank_velocity_genes"]["names"]).head(20)
        R.to_csv(os.path.join(a.out, "top_velocity_genes.csv"), index=False)
    except Exception as e:  # noqa: BLE001
        print(f"rank_velocity_genes skipped: {e}")
    keep_cols = ["sample", "group", "cell_type", "velocity_pseudotime", "velocity_length", "velocity_confidence"] + \
                (["latent_time"] if "latent_time" in A.obs else [])
    A.obs[keep_cols].rename_axis("cell").to_csv(os.path.join(a.out, "cells_velocity.csv.gz"))
    # pseudotime per sample and cell type (samples are the replicates for any comparison of groups)
    P = A.obs.groupby(["sample", "group", "cell_type"], observed=True)["velocity_pseudotime"].mean().reset_index()
    P.to_csv(os.path.join(a.out, "pseudotime_per_sample.csv"), index=False)

    for col, fn in (("cell_type", "velocity_stream_cell_types.png"), ("group", "velocity_stream_groups.png")):
        fig, ax = plt.subplots(figsize=(7, 6))
        scv.pl.velocity_embedding_stream(A, basis="umap", color=col, ax=ax, show=False, legend_loc="right margin", title="")
        fig.savefig(os.path.join(a.out, fn), dpi=150, bbox_inches="tight")
        plt.close(fig)
    fig, ax = plt.subplots(figsize=(7, 6))
    scv.pl.scatter(A, basis="umap", color="velocity_pseudotime", cmap="viridis", ax=ax, show=False, title="velocity pseudotime")
    fig.savefig(os.path.join(a.out, "velocity_pseudotime.png"), dpi=150, bbox_inches="tight")
    plt.close(fig)
    summ = {"mode": a.mode, "cells": int(A.n_obs), "genes_used": int(A.n_vars), "velocity_genes": int(len(vgenes)),
            "unspliced_fraction": float(np.mean([q["unspliced_fraction"] for q in qc])),
            "mean_confidence": float(np.nanmean(A.obs["velocity_confidence"])), "scvelo": scv.__version__}
    json.dump(summ, open(os.path.join(a.out, "velocity_py.json"), "w"), indent=1)
    print(json.dumps(summ))


if __name__ == "__main__":
    main()
