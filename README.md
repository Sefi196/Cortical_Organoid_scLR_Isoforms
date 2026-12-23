# Code for "Unlocking isoform programs underlying brain development and psychiatric disease with long-read scRNA-seq"

Scripts behind every figure and supplementary table of the paper (Prawer, Garone et al.), and the source of the
**code workbook**, a website that shows, panel by panel, the code and the output it made.

- **Code workbook:** <https://sefi196.github.io/Cortical_Organoid_scLR_Isoforms/>
- **Raw reads:** ENA [PRJEB132764](https://www.ebi.ac.uk/ena/browser/view/PRJEB132764)
- **Processed data:** Zenodo [doi:10.5281/zenodo.25550285](https://doi.org/10.5281/zenodo.25550285) (gene and isoform counts, cell table, isoform table, GTF)
- **Interactive atlas:** [LongViewSC](https://longviewsc.researchsoftware.unimelb.edu.au/)

## What is here

| Folder | Contents |
|---|---|
| `analysis/`, `code/`, `manuscript/` | The scripts and Quarto notebooks, at the paths the workbook shows |
| `output/uzquiano_label_transfer_no_mt_iso/…/scripts/` | Scripts kept next to their results (tradeSeq association tests, temporal modules, sister isoforms) |
| `tradeSeq_CFuPN_CPN_Astroglia_GlialPrec_all_isoforms.R` (+ `.slurm`) | The tradeSeq fit along the four lineages of the reference tree |
| `workbook/` | Source of the code workbook (Quarto) |
| `renv.lock` | R 4.5.0 and package versions (Bioconductor 3.22) |
| `envs/` | Python package lists for the scDRS, RSeQC, PyMOL and PDF environments |

## Running the code

Every script runs from the project folder: the folder that holds `analysis/`, `code/`, `data/` and `output/`.

```bash
git clone https://github.com/Sefi196/Cortical_Organoid_scLR_Isoforms.git
cd Cortical_Organoid_scLR_Isoforms
Rscript -e 'renv::restore()'                       # R packages
python3 -m venv py_env_scdrs && py_env_scdrs/bin/pip install -r envs/py_env_scdrs_requirements.txt   # likewise for the other envs
```

Each workbook page lists its run order. The workbook's home page lists which public file each step starts from.
Files that are not in this repository go here:

| File | Where it goes |
|---|---|
| FLAMES v2 output for the ENA reads (run as in the Methods) | `data/flames_output/` |
| GENCODE v47 annotation (`gencode.v47.annotation.gtf`) | `data/ref_files/` |
| GRCh38 analysis-set genome (`hg38.analysisSet.fa`) | `data/ref_files/` |
| Reference URD tree of Uzquiano et al. 2022 (`Atlas_Uzquiano2022_URD_Object_Fig6.rds`) | `data/atlas/` |

Two steps need a computing cluster: tradeSeq (32 CPUs, 800 GB memory, several days) and DTUrtle (32 CPUs, 320 GB memory).
Their job files are included; set your own account and partition.

## Licence

The code is released under the MIT licence (see `LICENSE`). The data are on ENA and Zenodo under their own terms.
