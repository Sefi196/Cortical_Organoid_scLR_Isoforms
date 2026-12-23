#!/usr/bin/env python3
# Writes workbook/_quarto.yml: the same look as the project's original Quarto site (default theme, dark top bar with one
# menu per section, docked sidebar), listing only the pages that exist. Run from workbook/.
import os
REPO_URL = open("repo_url.txt").read().strip()   # the code repository (also linked on the home page)
SECTIONS = [
 ("Data processing", [("proc_reads_to_counts.qmd", "Reads to counts (BLAZE, FLAMES)"), ("proc_qc.qmd", "Quality control"),
   ("proc_integration.qmd", "Integration"), ("proc_annotation.qmd", "Clustering and annotation"),
   ("proc_final_objects.qmd", "Isoform assay and final objects")]),
 ("Figure 1", [("fig1_cell_types.qmd", "Cell types at each time point"), ("fig1_replicates.qmd", "Replicate organoids"),
   ("fig1_published_data.qmd", "Comparison with published data"), ("fig1_sequencing.qmd", "Sequencing depth and detection")]),
 ("Figure 2", [("fig2_landscape.qmd", "Genes, isoforms and novel isoforms"), ("fig2_markers.qmd", "Markers at gene and isoform level"),
   ("fig2_differences.qmd", "DGE, DTE and DTU")]),
 ("Figure 3", [("fig3_tree.qmd", "Cells on the reference tree"), ("fig3_modules.qmd", "Isoforms along lineages"),
   ("fig3_sisters.qmd", "Sister isoforms")]),
 ("Figure 4", [("fig4_specificity.qmd", "Relative specificity"), ("fig4_examples.qmd", "Examples")]),
 ("Figure 5", [("fig5_atlas.qmd", "Risk isoforms in the atlas"), ("fig5_scdrs.qmd", "Disorder scores by cell type"),
   ("fig5_switches.qmd", "Risk isoforms that switch")]),
]
L = ["project:", "  type: website", "  output-dir: docs", "", "website:", '  title: "Cortical organoid isoform atlas"', "  page-navigation: true",
     "", "  navbar:", "    background: dark", "    right:", "      - icon: github", f"        href: {REPO_URL}", '        aria-label: "Code on GitHub"',
     "    left:", '      - href: index.qmd', '        text: "Home"']
for sec, pages in SECTIONS:
    pages = [p for p in pages if os.path.exists(p[0])]
    if not pages: continue
    L += [f'      - text: "{sec}"', "        menu:"] + [f'          - href: {f}\n            text: "{t}"' for f, t in pages]
L += ["", "  sidebar:", "    style: docked", "    search: true", "    pinned: true", "    collapse-level: 1", "    contents:",
      "      - href: index.qmd", '        text: "Home"']
for sec, pages in SECTIONS:
    pages = [p for p in pages if os.path.exists(p[0])]
    if not pages: continue
    L += [f'      - section: "{sec}"', "        contents:"] + [f'          - href: {f}\n            text: "{t}"' for f, t in pages]
L += ["", "format:", "  html:", "    theme: default", "    css: styles.css", "    toc: true", '    toc-title: "On this page"',
      "    code-overflow: scroll", "    code-copy: true", "", "execute:", "  echo: false", "  warning: false", "  message: false", "  freeze: false", ""]
open("_quarto.yml", "w").write("\n".join(L))
print("wrote _quarto.yml:", sum(os.path.exists(p[0]) for s in SECTIONS for p in s[1]), "pages")
