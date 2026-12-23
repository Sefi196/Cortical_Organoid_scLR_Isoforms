# =============================================================================
# Broad cell-type groups, revised for the reviewer response (2026-12-09).
# Replaces the 7-group `lineage_map` of setup.r (Progenitors / Neural_Progenitors / Deep_layer / Upper_layer / Interneurons /
# Astroglia / Oligo + Other) for every analysis that is moved over to the new groups. Fig 1F is the first (analysis/figures/fig1/).
#
# Changes from the old map:
#   - the old Neural_Progenitors group is split into oRG and IP;
#   - "Progenitors neurons" (*PN) moves from Neural_Progenitors to the deep-layer PN group;
#   - preplate/subplate neurons leave Other and form their own group;
#   - subcortical progenitors (old map: with aRG) are now Other, with Cajal-Retzius, cortical hem, neural crest and unknown cells.
# Interneurons are kept as their own group.
#
# Usage:  source("code/broad_celltype_groups.R"); md$broad <- broad_group(md$celltype)
# =============================================================================

BROAD_MAP <- c(
  "aRG"                           = "aRG",
  "aRG (cycling)"                 = "aRG",
  "oRG"                           = "oRG",
  "IPs"                           = "IP",
  "Preplate/Subplate Neurons"     = "Preplate",
  "Newborn DL PNs"                = "DL_PN",
  "DL PNs"                        = "DL_PN",
  "Progenitors neurons"           = "DL_PN",     # *PN, displayed "Projection neurons"
  "Newborn CFuPNs"                = "DL_PN",
  "CFuPNs"                        = "DL_PN",
  "Newborn CPNs"                  = "UL_PN",
  "CPNs"                          = "UL_PN",
  "IN progenitors"                = "IN",
  "Immature IN"                   = "IN",
  "oRG/Astroglia"                 = "Astroglia",
  "Astroglia"                     = "Astroglia",
  "Oligo progenitors"             = "OPC"
)

# cell types deliberately left out of the broad groups (excluded from broad-cell-type analyses, as "Other" was before)
BROAD_EXCLUDED <- c("Subcortical progenitors", "Cajal-Retzius", "CH", "pre-delaminating Neural Crest", "Unknown")

BROAD_ORDER <- c("aRG", "oRG", "IP", "Preplate", "DL_PN", "UL_PN", "IN", "Astroglia", "OPC")

BROAD_LAB <- c(aRG = "aRG", oRG = "oRG", IP = "IP", Preplate = "Preplate/subplate neurons", DL_PN = "Deep-layer PNs",
               UL_PN = "Upper-layer PNs", IN = "Interneurons", Astroglia = "Astroglia", OPC = "OPC")

# group colours: same families as the Fig 1 cell-type palette (old lineage_colours where a group kept its meaning); every pair, Other
# included, >= 22.6 CIEDE2000 apart (old Astroglia vs Oligo were near-identical greens, preplate sienna so it is not confused with DL amber)
BROAD_COLS <- c(aRG = "#00A6FF", oRG = "#00BFC4", IP = "#3F51B5", Preplate = "#A0522D", DL_PN = "#C79800", UL_PN = "#F8766D",
                IN = "#B385FF", Astroglia = "#00BD5C", OPC = "#1B7837", Other = "#8C8C8C")

stopifnot(setequal(unique(BROAD_MAP), BROAD_ORDER), setequal(names(BROAD_LAB), BROAD_ORDER), setequal(names(BROAD_COLS), c(BROAD_ORDER, "Other")),
          length(intersect(names(BROAD_MAP), BROAD_EXCLUDED)) == 0)

# celltype -> broad group key; excluded cell types -> "Other"; anything unrecognised is an error, so a renamed label can't slip through
broad_group <- function(celltype) {
  ct <- as.character(celltype)
  bad <- setdiff(unique(ct), c(names(BROAD_MAP), BROAD_EXCLUDED))
  if (length(bad) > 0) stop("cell types not in BROAD_MAP or BROAD_EXCLUDED: ", paste(bad, collapse = ", "))
  out <- unname(BROAD_MAP[ct]); out[ct %in% BROAD_EXCLUDED] <- "Other"; out
}
