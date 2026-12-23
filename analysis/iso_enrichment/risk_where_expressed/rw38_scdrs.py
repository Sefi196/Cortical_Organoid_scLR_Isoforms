"""
rw38 - scDRS (single-cell disease relevance score; Zhang et al. 2022, Nat Genet; scdrs 1.0.2) for the risk isoform lists
(2026-10-28).

Input from rw38a_export_for_scdrs.R (output/risk_where_expressed/scdrs/input/): raw iso counts of all 9,613 cells (isoforms detected
in >= 10 cells), cell annotations, and the lists (complete risk lists + SFARI canonical isoforms as positive control).
  normalise  scanpy normalize_total(1e4) + log1p (scDRS recommendation)
  covariates const + n_genes (isoforms detected per cell). Organoid is NOT regressed out: cell types are stage-specific, so removing
             organoid would remove the biology being tested ([[age-confound-not-a-caveat]]).
  score      scdrs.preprocess (20 mean x 20 variance bins) -> scdrs.score_cell with unit weights, weight_opt "vs", 1,000 control
             sets matched on mean and variance (scDRS defaults)
  groups     scdrs.method.downstream_group_analysis on cell type, lineage and age: association (MC z / p: are the group's cells
             higher than with control sets) and heterogeneity
Outputs: output/risk_where_expressed/scdrs/{SET}_cell_scores.csv.gz, {SET}_ctrl_norm_scores.npy (cells x controls, float32, cell order
= obs.csv), scdrs_group_results.csv. Groupings also include urd_segment when rw38d has added it to obs.csv.
Run from the project root:  TQDM_DISABLE=1 py_env_scdrs/bin/python -I analysis/iso_enrichment/risk_where_expressed/rw38_scdrs.py   (~10-20 min)
Fig 5 rebuild (2026-12-10, no Walker + 9 broad groups; SCZ rescored, the other four regrouped from the Nov-2 10,000-control run, ~1 h):
  SCDRS_DIR=output/risk_where_expressed/scdrs_v2 WEIGHTED=1 N_CTRL=10000 REUSE_DIR=output/risk_where_expressed/scdrs/weighted_ctrl10000 \
  REUSE_SETS=BD,MDD,ASD,ADHD TQDM_DISABLE=1 py_env_scdrs/bin/python -I analysis/iso_enrichment/risk_where_expressed/rw38_scdrs.py
"""
import os, time
import numpy as np
import pandas as pd
import scipy.sparse as sp
import anndata as ad
import scanpy as sc
import scdrs

ROOT = os.getcwd()


def bh(p):
    """Benjamini-Hochberg q-values."""
    p = np.asarray(p, dtype=float); n = len(p); o = np.argsort(p)
    q = np.empty(n); q[o] = np.minimum.accumulate((p[o] * n / np.arange(1, n + 1))[::-1])[::-1]
    return np.minimum(q, 1.0)


# SCDRS_DIR (2026-10-29, rw52): run the same pipeline on another input folder, e.g. the gene-level export of rw52a
# (output/risk_where_expressed/scdrs_gene); default = the isoform run
D = os.path.join(ROOT, os.environ.get("SCDRS_DIR", "output/risk_where_expressed/scdrs"))
IN = os.path.join(D, "input")
SETS = ["SCZ", "BD", "MDD", "ASD", "ADHD", "SFARI"]
GROUPS = ["celltype", "lineage", "time_point"]
t0 = time.time()
# Control norm scores are saved per set (ctrl_norm_scores.npy, float32 cells x controls) so later regroupings need no rerun
# (2026-10-29: the first runs kept only the cell scores, so grouping by URD segment needed a full rerun).

features = open(os.path.join(IN, "features.txt")).read().split("\n")
features = [f for f in features if f]
obs = pd.read_csv(os.path.join(IN, "obs.csv")).set_index("cell")
if "urd_segment" in obs.columns:   # rw38d: URD tree segment (Fig 3 scope, conf >= 0.4); other cells = "out_of_scope"
    GROUPS.append("urd_segment")
if "broad_group" in obs.columns:   # rw38e (2026-12-10): the 9 revised broad cell types (code/broad_celltype_groups.R) + "Other"
    GROUPS.append("broad_group")
# GROUPS_ONLY (2026-12-10): restrict the group analysis, e.g. GROUPS_ONLY=broad_group,time_point (Fig 5 C-E need only these; the full
# set of ~50 groups took ~1.9 h per disorder). SKIP_HETERO=1: skip the Geary's C heterogeneity test (hetero_* = NaN); association is unchanged.
if os.environ.get("GROUPS_ONLY"):
    GROUPS = [g for g in os.environ["GROUPS_ONLY"].split(",") if g]
if os.environ.get("SKIP_HETERO") == "1":
    def _no_hetero(adata, df_reg, groupby, **kw):
        return pd.DataFrame({"pval": np.nan, "zsc": np.nan}, index=sorted(set(df_reg[groupby])))
    scdrs.method.test_gearysc = _no_hetero
x = np.fromfile(os.path.join(IN, "x.float64"), dtype=np.float64)
i = np.fromfile(os.path.join(IN, "i.int32"), dtype=np.int32)
p = np.fromfile(os.path.join(IN, "p.float64"), dtype=np.float64).astype(np.int64)
X = sp.csc_matrix((x, i, p), shape=(len(features), obs.shape[0])).T.tocsr()   # cells x isoforms
adata = ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=features))
for g in GROUPS:
    adata.obs[g] = adata.obs[g].astype("category")
SMOKE = os.environ.get("SMOKE") == "1"   # quick end-to-end check: 2,000 cells, 20 control sets, SCZ + ASD only (~2 min)
N_CTRL = 20 if SMOKE else int(os.environ.get("N_CTRL", "1000"))   # N_CTRL (2026-11-02): 10,000 lowers the Monte Carlo P floor to 1e-4
if SMOKE:
    rng = np.random.default_rng(1)
    adata = adata[np.sort(rng.choice(adata.n_obs, 2000, replace=False))].copy()
    SETS = ["SCZ", "ASD"]
    D = os.path.join(D, "smoke"); os.makedirs(D, exist_ok=True)
print(f"AnnData {adata.n_obs} cells x {adata.n_vars} isoforms ({time.time() - t0:.0f} s)", flush=True)

sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)
# kNN graph: needed only by scDRS's heterogeneity test (the association test does not use it). PCA on the 5,000 most variable
# isoforms of the log-normalised data, 30 PCs, 15 neighbours; computed before scdrs.preprocess.
tmp = adata.copy()
sc.pp.highly_variable_genes(tmp, n_top_genes=5000)
tmp = tmp[:, tmp.var["highly_variable"]].copy()
sc.pp.scale(tmp, max_value=10)
sc.pp.pca(tmp, n_comps=30)
# Built with scikit-learn directly: scanpy 1.11.5 sc.pp.neighbors fails on this dataset ("csr_array has no attribute getnnz")
# whatever the scipy / scikit-learn versions. Symmetric binary 15-NN graph (scipy csr_matrix) = what the heterogeneity test needs.
from sklearn.neighbors import kneighbors_graph
conn = kneighbors_graph(tmp.obsm["X_pca"], n_neighbors=15, mode="connectivity", include_self=False)
dist = kneighbors_graph(tmp.obsm["X_pca"], n_neighbors=15, mode="distance", include_self=False)
adata.obsp["connectivities"] = sp.csr_matrix(conn.maximum(conn.T))
adata.obsp["distances"] = sp.csr_matrix(dist)
adata.uns["neighbors"] = {"connectivities_key": "connectivities", "distances_key": "distances",
                          "params": {"n_neighbors": 15, "method": "sklearn", "n_pcs": 30}}
del tmp, conn, dist
print(f"kNN graph built ({time.time() - t0:.0f} s)", flush=True)
if os.environ.get("GRAPH_ONLY") == "1":
    raise SystemExit(0)
cov = pd.DataFrame(index=adata.obs_names)
cov["const"] = 1.0
cov["n_genes"] = adata.obs["n_genes"].astype(float)
scdrs.preprocess(adata, cov=cov, n_mean_bin=20, n_var_bin=20, copy=False)
print(f"preprocessed ({time.time() - t0:.0f} s)", flush=True)

sets = pd.read_csv(os.path.join(IN, "gene_sets.tsv"), sep="\t")
WEIGHTED = os.environ.get("WEIGHTED") == "1"   # weights = genetic evidence per isoform (rw38c: max |Z|, capped at 10); disorders only
if WEIGHTED:
    sets = pd.read_csv(os.path.join(IN, "gene_sets_weighted.tsv"), sep="\t")
    WITH_SFARI = os.environ.get("WITH_SFARI") == "1"   # 2026-11-02: SFARI score-1 canonical isoforms as a unit-weighted positive control
    if WITH_SFARI:
        sf = pd.read_csv(os.path.join(IN, "gene_sets.tsv"), sep="\t")
        sets = pd.concat([sets, sf.loc[sf["set"] == "SFARI", ["set", "feature"]].assign(weight=1.0)], ignore_index=True)
    else:
        SETS = [x for x in SETS if x != "SFARI"]
    D = os.path.join(D, "weighted" + (f"_ctrl{N_CTRL}" if N_CTRL != 1000 else "")); os.makedirs(D, exist_ok=True)
elif os.environ.get("UNWEIGHTED_SUBDIR") == "1":   # 2026-12-18: unweighted check of the weighted Fig 5C run (every risk isoform weight 1),
    D = os.path.join(D, f"unweighted_ctrl{N_CTRL}"); os.makedirs(D, exist_ok=True)   # in its own folder
ONLY = [x for x in os.environ.get("SETS", "").split(",") if x]   # e.g. SETS=SFARI (2026-10-29: SFARI control scores for rw44)
if ONLY:
    SETS = [x for x in SETS if x in ONLY]
# REUSE_DIR + REUSE_SETS (2026-12-10, rw38e): sets whose isoforms and weights did not change are NOT rescored; their saved cell scores
# ({set}_cell_scores.csv.gz) and control scores ({set}_ctrl_norm_scores.npy, rows = cells in the csv order) are read back from REUSE_DIR
# and only the group analysis is run (new groupings, e.g. broad_group). rw38e checks that these sets are identical to the old run's.
REUSE_DIR = os.environ.get("REUSE_DIR", "")
REUSE_SETS = [x for x in os.environ.get("REUSE_SETS", "").split(",") if x]
out = []
for s in SETS:
    ss = sets.loc[(sets["set"] == s) & sets["feature"].isin(adata.var_names)]
    genes = ss["feature"].tolist()
    gw = ss["weight"].astype(float).tolist() if WEIGHTED else [1.0] * len(genes)
    if s in REUSE_SETS:
        df = pd.read_csv(os.path.join(ROOT, REUSE_DIR, f"{s}_cell_scores.csv.gz"), index_col=0)
        ctrl = np.load(os.path.join(ROOT, REUSE_DIR, f"{s}_ctrl_norm_scores.npy"))
        assert ctrl.shape == (df.shape[0], N_CTRL) and set(df.index) == set(adata.obs_names), "reused scores do not match"
        df = pd.concat([df, pd.DataFrame(ctrl, index=df.index, columns=[f"ctrl_norm_score_{k}" for k in range(N_CTRL)])], axis=1)
        del ctrl
        print(f"{s}: scores reused from {REUSE_DIR}", flush=True)
    else:
        df = scdrs.score_cell(adata, genes, gene_weight=gw, ctrl_match_key="mean_var", n_ctrl=N_CTRL,
                              weight_opt="vs", return_ctrl_raw_score=False, return_ctrl_norm_score=True, verbose=False)
        df[["raw_score", "norm_score", "mc_pval", "pval", "zscore"]].to_csv(os.path.join(D, f"{s}_cell_scores.csv.gz"))
        ctrl_cols = [c for c in df.columns if c.startswith("ctrl_norm_score_")]
        np.save(os.path.join(D, f"{s}_ctrl_norm_scores.npy"), df[ctrl_cols].to_numpy(dtype=np.float32))
    res = scdrs.method.downstream_group_analysis(adata=adata, df_full_score=df, group_cols=GROUPS)
    for g, r in res.items():
        r = r.copy()
        r.insert(0, "group", r.index)
        r.insert(0, "grouping", g)
        r.insert(0, "set", s)
        r.insert(3, "n_isoforms", len(genes))
        out.append(r)
    print(f"{s}: {len(genes)} isoforms; cells with FDR < 0.1: {(bh(df['pval'].values) < 0.1).sum()} "
          f"({time.time() - t0:.0f} s)", flush=True)

R = pd.concat(out, ignore_index=True)
R.to_csv(os.path.join(D, "scdrs_group_results.csv" if not ONLY else f"scdrs_group_results_{'_'.join(SETS)}.csv"), index=False)
print(R.loc[R["grouping"] == "celltype", ["set", "group", "n_cell", "assoc_mcz", "assoc_mcp", "hetero_mcp"]].to_string(), flush=True)
print(f"done ({time.time() - t0:.0f} s)")
