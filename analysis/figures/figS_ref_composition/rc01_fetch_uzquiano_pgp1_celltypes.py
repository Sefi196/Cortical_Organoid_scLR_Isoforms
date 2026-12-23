#!/usr/bin/env python3
"""
rc01 - per-cell cell types of the PGP1 organoids in Uzquiano et al. 2022 (Cell; Single Cell Portal SCP1756), 3 and 6 months.
(2026-12-11; supplementary comparison of our long-read cell types with published PGP1 short-read organoids.)

The study-wide metadata (meta_all.txt, downloaded by the user into data/external/uzquiano/) has cell line (donor_id) and organoid
(biosample_id) but NO cell type. The cell type ('CellType') is a cluster-scoped annotation of the per-time-point cluster files; it is
read here from the portal's public visualisation API (no login needed; subsample=all, otherwise the API returns a 100,000-cell sample).
Output: data/external/uzquiano/uzquiano_PGP1_3m_6m_celltypes.tsv  (cell, age, donor_id, organoid, celltype)
Run from the project root: python3 analysis/figures/figS_ref_composition/rc01_fetch_uzquiano_pgp1_celltypes.py  (~2 min)
"""
import csv, json, urllib.parse, urllib.request, collections, os

META = "data/external/uzquiano/meta_all uz.txt"
OUT = "data/external/uzquiano/uzquiano_PGP1_3m_6m_celltypes.tsv"
API = "https://singlecell.broadinstitute.org/single_cell/api/v1/studies/SCP1756/clusters/{}" \
      "?annotation_name=CellType&annotation_type=group&annotation_scope=cluster&fields=cells,annotation&subsample=all"
CLUSTERS = {"3 months": "3month scRNA-seq", "6 months": "6month scRNA-seq"}

meta = {}
with open(META, newline="") as fh:
    r = csv.reader(fh, delimiter="\t"); hdr = next(r); next(r); ix = {k: i for i, k in enumerate(hdr)}
    for x in r:
        meta[x[ix["NAME"]]] = (x[ix["donor_id"]], x[ix["biosample_id"]])

rows = []
for age, cl in CLUSTERS.items():
    req = urllib.request.Request(API.format(urllib.parse.quote(cl)), headers={"Accept": "*/*", "User-Agent": "curl/7.76.1"})  # 406 otherwise
    with urllib.request.urlopen(req, timeout=600) as resp:
        d = json.load(resp)["data"]
    cells, ann = d["cells"], d["annotations"]
    assert len(cells) == len(ann) and all(c in meta for c in cells), "cluster cells missing from meta_all"
    keep = [(c, a) for c, a in zip(cells, ann) if meta[c][0].startswith("PGP1")]
    print(f"{age}: {len(cells)} cells in '{cl}', {len(keep)} PGP1; organoids:",
          sorted(collections.Counter(meta[c][1] for c, _ in keep).items()))
    rows += [(c, age, meta[c][0], meta[c][1], a) for c, a in keep]

os.makedirs(os.path.dirname(OUT), exist_ok=True)
with open(OUT, "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t"); w.writerow(["cell", "age", "donor_id", "organoid", "celltype"]); w.writerows(rows)
print("wrote", OUT, len(rows), "cells")
