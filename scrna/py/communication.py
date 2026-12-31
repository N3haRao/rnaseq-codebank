"""Cell-cell communication with LIANA for the scrna module (called by SC12_communication.R).

    python communication.py --counts counts.mtx.gz --genes genes.txt --cells cells.csv --out <dir>
        [--resource consensus] [--expr_prop 0.1] [--min_cells 10] [--pair_by donor] [--control ctrl --test stim]

1. Per group: LIANA's consensus ranking (rank_aggregate: CellPhoneDB, CellChat-like, NATMI, Connectome,
   SingleCellSignalR, log2FC scores combined) of every sender -> receiver cell-type pair and ligand -> receptor.
2. Per sample: the same, so each sample has its own interaction strength (lr_means: mean of the ligand's mean
   expression in the sender x the receptor's in the receiver, counts per 10,000), for every pair of the resource,
   and whether both are expressed in >= expr_prop of the cells of their cell type in that sample.
3. Groups compared with samples as the replicates, for interactions expressed in >= 2 samples of a group: log2 fold
   change of the strength, moderated t-test on log2(strength) (empirical-Bayes variance over all interactions, as
   limma; paired when --pair_by names complete pairs), BH FDR.
   Strengths are continuous in every sample: an interaction near the expression threshold is not switched to 0.
"""
import argparse
import gzip
import json
import os
import warnings

import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp
from scipy import stats

warnings.filterwarnings("ignore")


def bh(p):
    p = np.asarray(p, float)
    q = np.full_like(p, np.nan)
    ok = np.isfinite(p)
    n = ok.sum()
    if n:
        o = np.argsort(p[ok])
        r = p[ok][o] * n / np.arange(1, n + 1)
        r = np.minimum.accumulate(r[::-1])[::-1]
        qq = np.empty(n)
        qq[o] = np.minimum(r, 1)
        q[ok] = qq
    return q


def _trigamma_inv(x):
    """Inverse of the trigamma function (Newton's method, as limma's trigammaInverse)."""
    from scipy.special import polygamma
    x = float(x)
    if x > 1e7:
        return 1 / np.sqrt(x)
    if x < 1e-6:
        return 1 / x
    y = 0.5 + 1 / x
    for _ in range(50):
        tri = float(polygamma(1, y))
        dif = tri * (1 - tri / x) / float(polygamma(2, y))
        y += dif
        if -dif / y < 1e-8:
            break
    return y


def moderated_t(D):
    """One-sample moderated t-test per row of D (interactions x replicates: differences or values), with the
    variance shrunk towards a common prior estimated from all rows (Smyth 2004, limma's eBayes)."""
    from scipy.special import digamma, polygamma
    D = np.asarray(D, float)
    n = np.sum(np.isfinite(D), axis=1)
    m = np.nanmean(D, axis=1)
    s2 = np.nanvar(D, axis=1, ddof=1)
    d = n - 1.0
    ok = (d > 0) & np.isfinite(s2) & (s2 > 0)
    z = np.log(s2[ok])
    e = z - digamma(d[ok] / 2) + np.log(d[ok] / 2)
    emean = e.mean()
    evar = e.var(ddof=1) - np.mean(polygamma(1, d[ok] / 2)) if ok.sum() > 2 else 0.0
    if evar > 0:
        d0 = 2 * _trigamma_inv(evar)
        s02 = np.exp(emean + digamma(d0 / 2) - np.log(d0 / 2))
    else:
        d0, s02 = np.inf, np.exp(emean)
    s2t = np.where(np.isfinite(d0), (d0 * s02 + d * np.nan_to_num(s2)) / (d0 + d), s02)
    t = m / np.sqrt(s2t / n)
    df = d + (d0 if np.isfinite(d0) else 1e6)
    p = 2 * stats.t.sf(np.abs(t), df)
    p[n < 2] = np.nan
    return p, float(d0), float(s02)


def moderated_t2(X1, X0):
    """Two-group moderated t-test (pooled variance shrunk as above)."""
    X1, X0 = np.asarray(X1, float), np.asarray(X0, float)
    n1, n0 = X1.shape[1], X0.shape[1]
    m = X1.mean(axis=1) - X0.mean(axis=1)
    s2 = (((X1 - X1.mean(axis=1, keepdims=True)) ** 2).sum(axis=1) + ((X0 - X0.mean(axis=1, keepdims=True)) ** 2).sum(axis=1)) / (n1 + n0 - 2)
    # reuse the one-sample machinery on the pooled variance
    from scipy.special import digamma, polygamma
    d = float(n1 + n0 - 2)
    ok = s2 > 0
    e = np.log(s2[ok]) - digamma(d / 2) + np.log(d / 2)
    evar = e.var(ddof=1) - float(polygamma(1, d / 2)) if ok.sum() > 2 else 0.0
    if evar > 0:
        d0 = 2 * _trigamma_inv(evar); s02 = np.exp(e.mean() + digamma(d0 / 2) - np.log(d0 / 2))
        s2t = (d0 * s02 + d * s2) / (d0 + d); df = d + d0
    else:
        s02 = np.exp(e.mean()); s2t = np.full_like(s2, s02); df = 1e6
    t = m / np.sqrt(s2t * (1 / n1 + 1 / n0))
    return 2 * stats.t.sf(np.abs(t), df)


def main():
    ap = argparse.ArgumentParser()
    for k in ("counts", "genes", "cells", "out"):
        ap.add_argument("--" + k, required=True)
    ap.add_argument("--resource", default="consensus")
    ap.add_argument("--expr_prop", type=float, default=0.1)
    ap.add_argument("--min_cells", type=int, default=10)
    ap.add_argument("--pair_by", default="")
    ap.add_argument("--control", required=True)
    ap.add_argument("--test", required=True)
    ap.add_argument("--fdr", type=float, default=0.05)
    a = ap.parse_args()
    import anndata as ad
    import liana as li
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import scanpy as sc

    os.makedirs(a.out, exist_ok=True)
    # a resource name of LIANA, or a CSV file of ligand-receptor pairs (columns ligand, receptor; complexes as A_B)
    res_kw = {"resource_name": a.resource}
    if os.path.isfile(a.resource):
        rdf = pd.read_csv(a.resource)
        rdf.columns = [c.lower() for c in rdf.columns]
        res_kw = {"resource": rdf[["ligand", "receptor"]].astype(str)}
    with gzip.open(a.counts, "rb") as f:
        X = sp.csr_matrix(scipy.io.mmread(f).T)                      # cells x genes
    genes = [l.strip() for l in open(a.genes)]
    cells = pd.read_csv(a.cells)
    A = ad.AnnData(X=X.astype(np.float32))
    A.var_names = pd.Index(genes)
    A.var_names_make_unique()
    A.obs_names = cells["cell"].astype(str).to_numpy()
    for c in cells.columns:
        if c != "cell" and not c.startswith("emb_"):
            A.obs[c] = cells[c].astype(str).to_numpy() if c not in ("umap_1", "umap_2") else cells[c].to_numpy()
    sc.pp.normalize_total(A, target_sum=1e4)
    A.layers["cp10k"] = A.X.copy()           # strengths per sample are computed on this scale (a 4x ligand reads as 4x)
    sc.pp.log1p(A)                           # LIANA's consensus ranking uses log-normalised values
    A = A[A.obs["group"].isin([a.control, a.test])].copy()

    # too few of the resource's genes in the data (another species, or gene IDs instead of symbols): stop with a reason
    res_df = res_kw["resource"] if "resource" in res_kw else li.rs.select_resource(a.resource)
    rg = {g for c in pd.concat([res_df["ligand"], res_df["receptor"]]) for g in str(c).split("_")}
    covered = len(rg & set(A.var_names)) / max(1, len(rg))
    n_pairs = sum(all(g in set(A.var_names) for g in str(l).split("_")) and all(g in set(A.var_names) for g in str(r).split("_"))
                  for l, r in zip(res_df["ligand"], res_df["receptor"]))
    if n_pairs < 5:
        why = (f"only {n_pairs} ligand-receptor pairs of the resource ({a.resource if not os.path.isfile(a.resource) else os.path.basename(a.resource)}) "
               f"have both genes in the data ({100 * covered:.0f}% of its genes): gene symbols of another species, or gene IDs?")
        json.dump({"skipped": why}, open(os.path.join(a.out, "communication_py.json"), "w"))
        print(why)
        return
    # 1. per group
    per_group = []
    for g in (a.control, a.test):
        B = A[A.obs["group"] == g].copy()
        n = B.obs["cell_type"].value_counts()
        B = B[B.obs["cell_type"].isin(n[n >= a.min_cells].index)].copy()
        li.mt.rank_aggregate(B, groupby="cell_type", **res_kw, expr_prop=a.expr_prop, use_raw=False,
                             verbose=False, key_added="liana_res")
        r = B.uns["liana_res"].copy()
        r.insert(0, "group", g)
        per_group.append(r)
    G = pd.concat(per_group, ignore_index=True)
    G.to_csv(os.path.join(a.out, "interactions_per_group.csv.gz"), index=False)

    # 2. per sample: for every pair of the resource and every sender -> receiver, the strength (mean ligand expression
    #    in the sender x mean receptor expression in the receiver, counts per 10,000; complexes: their lowest subunit) and
    #    whether both are expressed in >= expr_prop of the cells. Computed directly, so it is a real value in every
    #    sample (LIANA's own per-sample scores give filtered pairs a placeholder).
    if "resource" in res_kw:
        resource = res_kw["resource"]
    else:
        resource = li.rs.select_resource(a.resource)
    resource = resource[["ligand", "receptor"]].drop_duplicates()
    genes_needed = {g for c in pd.concat([resource["ligand"], resource["receptor"]]) for g in str(c).split("_")}
    gidx = {g: i for i, g in enumerate(A.var_names) if g in genes_needed}
    resource = resource[[all(g in gidx for g in str(l).split("_")) and all(g in gidx for g in str(r).split("_"))
                         for l, r in zip(resource["ligand"], resource["receptor"])]]

    def cplx(T, c):
        return T[:, [gidx[g] for g in str(c).split("_")]].min(axis=1)

    rows = []
    Xc = A.layers["cp10k"]
    Xc = Xc.tocsc() if sp.issparse(Xc) else sp.csc_matrix(Xc)
    for s, idx in A.obs.groupby("sample", observed=True).groups.items():
        sel = A.obs_names.get_indexer(idx)
        ob = A.obs.iloc[sel]
        n = ob["cell_type"].value_counts()
        cts = sorted(n[n >= a.min_cells].index)
        if len(cts) < 2:
            continue
        M = np.zeros((len(cts), A.n_vars)); Pp = np.zeros((len(cts), A.n_vars))
        for k, ct in enumerate(cts):
            rr = sel[(ob["cell_type"] == ct).to_numpy()]
            sub = Xc[rr]
            M[k] = np.asarray(sub.mean(axis=0)).ravel()
            Pp[k] = np.asarray((sub > 0).mean(axis=0)).ravel()
        for lg, rc in zip(resource["ligand"], resource["receptor"]):
            lm, rm, lp, rp = cplx(M, lg), cplx(M, rc), cplx(Pp, lg), cplx(Pp, rc)
            st = np.outer(lm, rm)
            ex = np.outer(lp >= a.expr_prop, rp >= a.expr_prop)
            for u, so in enumerate(cts):
                for v, ta in enumerate(cts):
                    rows.append((so, ta, lg, rc, st[u, v], bool(ex[u, v]), s, ob["group"].iloc[0],
                                 ob[a.pair_by].iloc[0] if a.pair_by and a.pair_by in ob else None))
    S = pd.DataFrame(rows, columns=["source", "target", "ligand_complex", "receptor_complex", "expr_prod", "expressed",
                                    "sample", "group", "pair"])
    S.to_csv(os.path.join(a.out, "interactions_per_sample.csv.gz"), index=False)

    # 3. groups compared (samples = replicates) on the strength: ligand mean in the sender x receptor mean in the
    #    receiver (expr_prod), for interactions expressed in >= 2 samples of at least one group
    key = ["source", "target", "ligand_complex", "receptor_complex"]
    W = S.pivot_table(index=key, columns="sample", values="expr_prod", aggfunc="first")
    E = S.pivot_table(index=key, columns="sample", values="expressed", aggfunc="first").reindex(W.index).fillna(False).astype(bool)
    W = W.fillna(0.0)
    samp = S.drop_duplicates("sample").set_index("sample")
    ctl = [s for s in W.columns if samp.loc[s, "group"] == a.control]
    tst = [s for s in W.columns if samp.loc[s, "group"] == a.test]
    paired = False
    pairs = []
    if a.pair_by and "pair" in samp.columns:
        pc = samp.loc[ctl, "pair"]; pt = samp.loc[tst, "pair"]
        common = sorted(set(pc) & set(pt))
        if len(common) >= 2 and len(common) == len(ctl) == len(tst):
            paired = True
            pairs = [(pc[pc == p].index[0], pt[pt == p].index[0]) for p in common]
    present = (E[ctl].sum(axis=1) >= 2) | (E[tst].sum(axis=1) >= 2)
    W, E = W[present], E[present]
    if len(W) == 0 or len(ctl) < 2 or len(tst) < 2:
        R = W.index.to_frame(index=False)
        R.to_csv(os.path.join(a.out, "interactions_differential.csv"), index=False)
        json.dump({"liana": li.__version__, "resource": a.resource if not os.path.isfile(a.resource) else os.path.basename(a.resource),
                   "test": "none", "samples": {a.control: len(ctl), a.test: len(tst)}, "interactions_tested": 0, "significant": 0,
                   "up": 0, "down": 0, "note": "Groups not compared: fewer than 2 samples per group, or no interaction expressed in 2 samples."},
                  open(os.path.join(a.out, "communication_py.json"), "w"), indent=1)
        return
    pos = W.to_numpy()[W.to_numpy() > 0]
    eps = float(np.quantile(pos, 0.01)) if len(pos) else 1e-3
    L = np.log2(W + eps)
    with np.errstate(all="ignore"):
        if paired:
            D = np.column_stack([L[t].to_numpy() - L[c].to_numpy() for c, t in pairs])
            p, _, _ = moderated_t(D)
        else:
            p = moderated_t2(L[tst].to_numpy(), L[ctl].to_numpy())
    mc, mt = W[ctl].mean(axis=1), W[tst].mean(axis=1)
    R = W.index.to_frame(index=False)
    R["strength_" + a.control] = mc.to_numpy()
    R["strength_" + a.test] = mt.to_numpy()
    R["log2fc"] = (L[tst].mean(axis=1) - L[ctl].mean(axis=1)).to_numpy()
    R["expressed_samples_" + a.control] = E[ctl].sum(axis=1).to_numpy()
    R["expressed_samples_" + a.test] = E[tst].sum(axis=1).to_numpy()
    R["p"] = p
    R["fdr"] = bh(p)
    R["significant"] = R["fdr"] < a.fdr
    # consensus rank of the interaction in each group (lower = stronger, more specific)
    for g in (a.control, a.test):
        rk = G[G["group"] == g].set_index(key)["magnitude_rank"]
        rk = rk[~rk.index.duplicated()]
        R["magnitude_rank_" + g] = rk.reindex(pd.MultiIndex.from_frame(R[key])).to_numpy()
    R = R.sort_values(["fdr", "p"])
    R.to_csv(os.path.join(a.out, "interactions_differential.csv"), index=False)

    # figures: top interactions per group (dot plot of strength), and the largest changes
    top = G.sort_values("magnitude_rank").groupby("group").head(15)
    lab = (top["source"] + " -> " + top["target"] + ": " + top["ligand_complex"] + " - " + top["receptor_complex"])
    fig, ax = plt.subplots(figsize=(8, 0.3 * lab.nunique() + 1.5))
    order = {l: i for i, l in enumerate(dict.fromkeys(lab))}
    gx = {a.control: 0, a.test: 1}
    sz = -np.log10(top["magnitude_rank"].clip(lower=1e-10))
    ax.scatter(top["group"].map(gx), lab.map(order), s=20 + 25 * sz, c=top["lr_means"], cmap="viridis")
    ax.set_xticks([0, 1]); ax.set_xticklabels([a.control, a.test]); ax.set_xlim(-0.5, 1.5)
    ax.set_yticks(range(len(order))); ax.set_yticklabels(list(order)); ax.invert_yaxis()
    ax.set_title("Strongest interactions per group (colour: strength, size: consensus rank)")
    fig.tight_layout(); fig.savefig(os.path.join(a.out, "top_interactions.png"), dpi=150); plt.close(fig)
    Rt = R.dropna(subset=["p"]).head(20)
    if len(Rt):
        fig, ax = plt.subplots(figsize=(8, 0.3 * len(Rt) + 1.5))
        lab2 = Rt["source"] + " -> " + Rt["target"] + ": " + Rt["ligand_complex"] + " - " + Rt["receptor_complex"]
        for i, (v, sig) in enumerate(zip(Rt["log2fc"], Rt["significant"])):
            ax.barh(i, v, color="#D55E00" if v > 0 else "#0072B2", alpha=1.0 if sig else 0.4)
        ax.set_yticks(range(len(Rt))); ax.set_yticklabels(lab2); ax.invert_yaxis(); ax.axvline(0, color="grey", lw=0.8)
        ax.set_xlabel(f"log2 fold change of strength, {a.test} vs {a.control} (solid: FDR < {a.fdr})")
        fig.tight_layout(); fig.savefig(os.path.join(a.out, "interaction_changes.png"), dpi=150); plt.close(fig)
    summ = {"liana": li.__version__, "resource": a.resource if not os.path.isfile(a.resource) else os.path.basename(a.resource), "test": "paired moderated t-test" if paired else "moderated t-test",
            "samples": {a.control: len(ctl), a.test: len(tst)}, "interactions_tested": int(len(R)),
            "significant": int(R["significant"].sum()),
            "up": int((R["significant"] & (R["log2fc"] > 0)).sum()), "down": int((R["significant"] & (R["log2fc"] < 0)).sum())}
    json.dump(summ, open(os.path.join(a.out, "communication_py.json"), "w"), indent=1)
    print(json.dumps(summ))


if __name__ == "__main__":
    main()
