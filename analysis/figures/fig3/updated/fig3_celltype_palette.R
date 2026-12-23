# Shared cell-type groups + colours for Fig. 3C (Sankey), Fig. 3D / Fig. S9 (cell-state bars) and Fig. S8A (cell types on the tree).
# 2026-12-16: *PN ("Progenitors neurons" in the data, shown as "Projection neurons") moved from the grey progenitor block to the
# blue deep-layer (CFuPN) block, as in the broad groups (Fig. S2B, code/broad_celltype_groups.R). Each cell type keeps one shade of its
# lineage colour (grey = progenitors, blue = CFuPN, green = CPN, red = astroglia, purple = oligodendrocyte progenitors). Before this file
# each script carried its own copy of the old 5/5/2/2/1 palette (copies in backup_2026-12-16/).
FIG3_CT_GROUPS <- list(
  "Progenitors"        = c("aRG (cycling)", "aRG", "oRG", "IPs"),
  "CFuPN lineage"      = c("Progenitors neurons", "CFuPNs", "Newborn CFuPNs", "DL PNs", "Newborn DL PNs", "Preplate/Subplate Neurons"),
  "CPN lineage"        = c("CPNs", "Newborn CPNs"),
  "Astroglial lineage" = c("Astroglia", "oRG/Astroglia", "Oligo progenitors")
)
# light ends darkened 2026-12-16 (old: #D9D9D9, #AFD1E8, #B7E0B4, #F2A6A6) so the palest types stay visible as dots on white (Fig. S8A)
FIG3_CT_COL <- setNames(c(colorRampPalette(c("#B8B8B8", "#4D4D4D"))(4), colorRampPalette(c("#8DBDE0", "#2C6FA0"))(6),
                          colorRampPalette(c("#8FCC8B", "#3C8A3C"))(2), colorRampPalette(c("#EA8585", "#B71414"))(2), "#984EA3"),
                        unlist(FIG3_CT_GROUPS, use.names = FALSE))
# display names (data labels unchanged): as Fig. S2A (analysis/figures/figS2_S3/build_figS3_by_timepoint.R)
FIG3_CT_LAB <- c("Progenitors neurons" = "Projection neurons", "Preplate/Subplate Neurons" = "Preplate/subplate neurons")
fig3_ct_lab <- function(x) ifelse(x %in% names(FIG3_CT_LAB), FIG3_CT_LAB[x], x)
