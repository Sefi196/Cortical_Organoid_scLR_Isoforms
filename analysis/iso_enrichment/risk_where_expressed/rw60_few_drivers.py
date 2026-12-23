"""
rw60 - are the Fig 5C scDRS cell-type profiles driven by a few risk isoforms / genes? (2026-10-30)
Isoform run only (rw38 WEIGHTED=1 sets and weights), scored
as rw38 (normalize_total 1e4 + log1p, covariates const + n_genes, 20 x 20 mean/var bins, weight_opt "vs") with N_CTRL control sets; group z
per cell type from the q95 test as scDRS (rw58 checks this against scdrs_group_results). Reference = the full sets at the same N_CTRL.
  top cell types  each disorder's three highest-z cell types in the full run
  contribution    scDRS's per-cell score is a weighted sum over the set's isoforms (v_g x corrected expression); an isoform's contribution
                  to the lean = v_g x (mean corrected expression in the top three cell types - mean in all other cells). Used only to
                  RANK isoforms; the test is the rescoring below.
  drop top k      remove the k isoforms with the largest contribution (k = 10, 50) and rescore: mean z of the three top cell types and
                  r with the full 17-cell-type profile. If a few isoforms drove the lean it disappears at k = 10.
  gene halves     N_SPLIT random splits of the disorder's risk GENES into two halves (all risk isoforms of a gene go together); each
                  half scored separately: r between the halves' profiles, r of each half with the full profile, mean z of the top three
                  cell types in each half. A lean carried by a few genes would show in one half only.
Outputs: output/risk_where_expressed/rw60_top_contributors.csv (top 50 per disorder), rw60_few_drivers.csv. ~30 min:
  TQDM_DISABLE=1 py_env_scdrs/bin/python -I analysis/iso_enrichment/risk_where_expressed/rw60_few_drivers.py
"""
import os, time
import numpy as np
import pandas as pd
import scipy.sparse as sp
import anndata as ad
import scanpy as sc
import scdrs

RW = "output/risk_where_expressed"
DIS = ["SCZ", "BD", "MDD", "ASD", "ADHD"]
CT = ["aRG (cycling)", "aRG", "CH", "oRG", "IPs", "Progenitors neurons", "Preplate/Subplate Neurons", "Newborn DL PNs", "DL PNs",
      "CFuPNs", "Newborn CPNs", "CPNs", "IN progenitors", "Immature IN", "oRG/Astroglia", "Astroglia", "Oligo progenitors"]
# RW60_V2=1 (2026-12-18, Fig 5 rebuild without Walker 2019): the scdrs_v2 input (SCZ weights without Walker) and the 17 cell types of
# the 9 revised broad groups now shown in Fig 5C (cortical hem out, newborn CFuPNs in). Old outputs kept as *_withWalker.
if os.environ.get("RW60_V2") == "1":
    CT = ["aRG (cycling)", "aRG", "oRG", "IPs", "Preplate/Subplate Neurons", "Newborn DL PNs", "DL PNs", "Newborn CFuPNs", "CFuPNs",
          "Progenitors neurons", "Newborn CPNs", "CPNs", "IN progenitors", "Immature IN", "oRG/Astroglia", "Astroglia", "Oligo progenitors"]
N_CTRL = int(os.environ.get("N_CTRL", "200"))
N_SPLIT = int(os.environ.get("N_SPLIT", "5"))
KS = [10, 50]
t0 = time.time()

IN = os.path.join(RW, "scdrs_v2/input" if os.environ.get("RW60_V2") == "1" else "scdrs/input")
feats = [f for f in open(os.path.join(IN, "features.txt")).read().split("\n") if f]
obs = pd.read_csv(os.path.join(IN, "obs.csv")).set_index("cell")
x = np.fromfile(os.path.join(IN, "x.float64"), dtype=np.float64)
i = np.fromfile(os.path.join(IN, "i.int32"), dtype=np.int32)
p = np.fromfile(os.path.join(IN, "p.float64"), dtype=np.float64).astype(np.int64)
adata = ad.AnnData(X=sp.csc_matrix((x, i, p), shape=(len(feats), obs.shape[0])).T.tocsr(), obs=obs, var=pd.DataFrame(index=feats))
sets = pd.read_csv(os.path.join(IN, "gene_sets_weighted.tsv"), sep="\t")
sets = sets[sets["set"].isin(DIS) & sets["feature"].isin(feats)].copy()
sets["gene"] = sets["feature"].str.replace(r"^[^-]+-", "", regex=True)
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)
cov = pd.DataFrame({"const": 1.0, "n_genes": adata.obs["n_genes"].astype(float)}, index=adata.obs_names)
scdrs.preprocess(adata, cov=cov, n_mean_bin=20, n_var_bin=20, copy=False)
print(f"preprocessed ({time.time() - t0:.0f} s)", flush=True)
ct = adata.obs["celltype"].values
ct_idx = [np.flatnonzero(ct == c) for c in CT]
P = adata.uns["SCDRS_PARAM"]
cov_mat = P["COV_MAT"].loc[adata.obs_names, list(P["COV_MAT"])].to_numpy()


def profile(s):
    df = scdrs.score_cell(adata, list(s["feature"]), gene_weight=list(s["weight"].astype(float)), ctrl_match_key="mean_var",
                          n_ctrl=N_CTRL, weight_opt="vs", return_ctrl_raw_score=False, return_ctrl_norm_score=True, verbose=False)
    ns = df["norm_score"].to_numpy()
    C = df[[c for c in df.columns if c.startswith("ctrl_norm_score_")]].to_numpy()
    z = []
    for j in ct_idx:
        qc = np.quantile(C[j], 0.95, axis=0)
        z.append((np.quantile(ns[j], 0.95) - qc.mean()) / qc.std())
    return np.array(z)


def contribution(s, top_mask):
    g = list(s["feature"])
    v = 1 / np.sqrt(P["GENE_STATS"].loc[g, "var_tech"].to_numpy() + 1e-2) * s["weight"].to_numpy(dtype=float)
    v = v / v.sum()
    X = adata[:, g].X
    beta = P["COV_BETA"].loc[g, list(P["COV_MAT"])].to_numpy()          # corrected = X + cov_mat @ beta.T (+ gene mean, cancels)
    m_top = np.asarray(X[top_mask].mean(axis=0)).ravel() + cov_mat[top_mask].mean(axis=0) @ beta.T
    m_rest = np.asarray(X[~top_mask].mean(axis=0)).ravel() + cov_mat[~top_mask].mean(axis=0) @ beta.T
    return v * (m_top - m_rest)


rng = np.random.default_rng(60)
rows, contrib_rows = [], []
for d in DIS:
    s = sets[sets["set"] == d].reset_index(drop=True)
    z_full = profile(s)
    top3 = np.argsort(-z_full)[:3]
    top_mask = np.isin(ct, [CT[k] for k in top3])
    c = contribution(s, top_mask)
    order = np.argsort(-c)
    pos = c[c > 0].sum()
    cr = s.iloc[order[:50]][["feature", "gene", "weight"]].assign(set=d, rank=np.arange(1, 51), contribution=c[order[:50]],
                                                                  share_of_positive=c[order[:50]] / pos)
    contrib_rows.append(cr)
    base = dict(set=d, n_isoforms=len(s), n_genes=s["gene"].nunique(), top3=" | ".join(CT[k] for k in top3),
                top3_z_full=float(z_full[top3].mean()))
    rows.append(dict(base, test="full", k=0, split=None, top3_z=float(z_full[top3].mean()), r_full=1.0, r_halves=None,
                     top_celltype=CT[int(np.argmax(z_full))], share_top_k=None))
    for k in KS:
        z = profile(s.drop(index=order[:k]))
        rows.append(dict(base, test="drop_top", k=k, split=None, top3_z=float(z[top3].mean()), r_full=float(np.corrcoef(z, z_full)[0, 1]),
                         r_halves=None, top_celltype=CT[int(np.argmax(z))], share_top_k=float(c[order[:k]].sum() / pos)))
    genes = s["gene"].unique()
    for k in range(N_SPLIT):
        perm = rng.permutation(genes)
        halves = [set(perm[: len(perm) // 2]), set(perm[len(perm) // 2:])]
        zh = [profile(s[s["gene"].isin(h)]) for h in halves]
        rh = float(np.corrcoef(zh[0], zh[1])[0, 1])
        for a in (0, 1):
            rows.append(dict(base, test="gene_half", k=None, split=k, top3_z=float(zh[a][top3].mean()),
                             r_full=float(np.corrcoef(zh[a], z_full)[0, 1]), r_halves=rh, top_celltype=CT[int(np.argmax(zh[a]))],
                             share_top_k=None))
    print(f"{d} done ({time.time() - t0:.0f} s)", flush=True)
    pd.DataFrame(rows).to_csv(os.path.join(RW, "rw60_few_drivers.csv"), index=False)
    pd.concat(contrib_rows).to_csv(os.path.join(RW, "rw60_top_contributors.csv"), index=False)

R = pd.DataFrame(rows)
pd.set_option("display.width", 220)
print(R[R["test"] != "gene_half"][["set", "test", "k", "top3", "top3_z", "r_full", "top_celltype", "share_top_k"]].round(2).to_string(index=False))
H = R[R["test"] == "gene_half"].groupby("set").agg(r_halves_median=("r_halves", "median"), r_halves_min=("r_halves", "min"),
                                                  r_full_median=("r_full", "median"), top3_z_median=("top3_z", "median"),
                                                  top3_z_min=("top3_z", "min"),
                                                  same_top_celltype=("top_celltype", lambda v: ", ".join(sorted(set(v)))))
print(H.round(2).loc[DIS].to_string())
C = pd.concat(contrib_rows)
print(C[C["rank"] <= 10].groupby("set")["gene"].apply(lambda v: ", ".join(v)).loc[DIS].to_string())
print(f"done ({time.time() - t0:.0f} s)")
