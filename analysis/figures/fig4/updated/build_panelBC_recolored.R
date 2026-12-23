# Fig. 4 Panels B and C — recoloured to match Panel A and the isoform tree dot plots.
#
# The original create_figure4_updated.R colours Panel A's specificity tails with tableau10
# blue (constitutive)/grey (tracks gene)/red (lineage-specific), but then colours Panel B
# (canonical status) with an unrelated black/grey scale and Panel C (biotype) with a loud
# 8-colour tableau10 rainbow — neither ties back to A, and neither matches the warm OrRd
# gradient + blue/red classification colours used throughout the fig4 isoform tree figures
# (build_gene_showcase.R and friends). This script harmonizes both:
#   - adds the SAME light blue/grey/red row-zone shading behind each specificity_group row
#     that Panel A uses for its three tail zones, so a reader sees the connection immediately
#   - recolours canonical status (Panel B, an ordinal "how standard is this isoform" scale)
#     with the same warm OrRd sequence used for expression in the tree dot plots
#   - recolours biotype (Panel C, categorical, more levels) with a muted palette built from
#     hues already used elsewhere in this figure set (tree classification blue/purple/teal),
#     instead of an unrelated bright rainbow
#
# Self-contained: reloads the same small RDS inputs create_figure4_updated.R uses (not the
# heavy Seurat/URD objects), replicates its Panel A/B/C filtering logic exactly, and writes to
# NEW filenames in the same folder — does not modify, overwrite, or delete
# create_figure4_updated.R or any of its existing outputs.

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  library(scales)
})

ROOT_DIR <- "."
OUT_DIR_FIG4 <- file.path(ROOT_DIR, "analysis/figures/fig4/updated")
dir.create(OUT_DIR_FIG4, recursive = TRUE, showWarnings = FALSE)

NO_MT_ATLAS_RDS <- file.path(ROOT_DIR, "output/uzquiano_label_transfer_no_mt_iso/atlas_phase2_no_mt_iso_renormalized.rds")
CANONICAL_ANNOT_RDS <- file.path(ROOT_DIR, "data/isoform_df_ensembl_canonical_no_MT.rds")

atlas_fig4 <- readRDS(NO_MT_ATLAS_RDS)
isoform_annot <- readRDS(CANONICAL_ANNOT_RDS)

BASE_FAMILY <- "Arial"
BASE_SIZE <- 10
BAR_LW <- 0.25
BAR_WIDTH <- 0.68
PCT_DETECTING_MIN <- 5
MEAN_EXPR_DETECTING_MIN <- 0.2
SPEC_ADV_THRESHOLD <- 0.2

# ── Same tail colours as Panel A (tableau10 blue/red) — the whole point is matching them. ──
TAIL_BLUE <- "#4E79A7"
TAIL_RED  <- "#E15759"
TAIL_GREY <- "grey78"

# Same warm sequential family used for expression throughout the tree dot plots
# (build_gene_showcase.R's EXPR_PALETTE is the 5-stop version of this same OrRd ramp).
EXPR_PALETTE <- c("#FFF7EC", "#FDD49E", "#FC8D59", "#D7301F", "#7F0000")

tint <- function(hex, frac) colorRampPalette(c("white", hex))(101)[round(frac * 100) + 1]

# ── Replicate Panel A/B/C's filtering + grouping exactly ───────────────────────────────────
advantage_df <- atlas_fig4 |>
  filter(pct_detecting >= PCT_DETECTING_MIN, mean_expr_detecting >= MEAN_EXPR_DETECTING_MIN,
         !is.na(specificity_advantage)) |>
  mutate(
    specificity_group = case_when(
      specificity_advantage <= -SPEC_ADV_THRESHOLD ~ "Constitutive\n(left tail)",
      specificity_advantage >= SPEC_ADV_THRESHOLD ~ "Lineage-specific\n(right tail)",
      TRUE ~ "Tracks gene"
    ),
    specificity_group = factor(specificity_group,
                                levels = c("Constitutive\n(left tail)", "Tracks gene", "Lineage-specific\n(right tail)"))
  )

annot <- advantage_df |>
  left_join(isoform_annot |> select(feature, is_canonical, biotype_group), by = c("transcript_id" = "feature")) |>
  mutate(
    canonical_group = case_when(
      is_canonical == TRUE ~ "Canonical",
      is_canonical == FALSE ~ "Non-canonical",
      TRUE ~ "Unannotated"
    ),
    canonical_group = factor(canonical_group, levels = c("Canonical", "Non-canonical", "Unannotated")),
    biotype_group = coalesce(biotype_group, "Unannotated")
  )

# ── New colour scheme ───────────────────────────────────────────────────────────────────────
# Canonical status is a "how standard is this isoform" ordinal scale — mapped onto the SAME
# warm ramp as expression (dark = canonical/most prototypical, pale = unannotated), directly
# echoing the tree dot plots' colour language.
canonical_cols_new <- c(
  "Canonical" = EXPR_PALETTE[4], "Non-canonical" = EXPR_PALETTE[3], "Unannotated" = EXPR_PALETTE[2]
)

# Biotype is categorical, not ordinal, so it keeps distinguishable hues — but pulled from the
# same muted palette already used for tree/segment classification elsewhere in this figure set
# (blue = build_gene_showcase.R's "constitutive" blue, purple/teal = fig3 sankey's segment
# colours) rather than an unrelated bright rainbow. "Protein coding" (the dominant category)
# gets the same warm red-orange as "high expression" in the tree dot plots.
biotype_cols_new <- c(
  "Protein coding"  = EXPR_PALETTE[4],
  "Retained intron" = EXPR_PALETTE[3],
  "lncRNA"          = "#8859A3",
  "NMD"             = "#2A9D8F",
  "Novel"           = "#3B6EA8",
  "Pseudogene"      = "#B0A99F",
  "Unannotated"     = "#D9D9D9",
  "Other"           = "#8C8C8C"
)
biotype_order <- annot |> count(biotype_group, sort = TRUE) |> pull(biotype_group)
biotype_order <- intersect(biotype_order, names(biotype_cols_new))
annot <- annot |> mutate(biotype_group = ifelse(biotype_group %in% names(biotype_cols_new), biotype_group, "Other"))

theme_fig4 <- function() {
  theme_classic(base_size = BASE_SIZE, base_family = BASE_FAMILY) +
    theme(
      plot.title = element_text(face = "bold", size = 11, hjust = 0),
      plot.subtitle = element_text(size = 8.5, colour = "grey35", hjust = 0),
      axis.title = element_text(colour = "grey20"),
      axis.text = element_text(colour = "grey25"),
      axis.line = element_line(linewidth = 0.3, colour = "black"),
      axis.ticks = element_line(linewidth = 0.25, colour = "black"),
      legend.position = "top",
      legend.title = element_blank(),
      legend.key.size = unit(0.35, "cm"),
      plot.margin = margin(8, 8, 8, 8)
    )
}

# Row-zone shading matching Panel A's three tail-zone backgrounds, placed behind the bars via
# a fixed-height rect per specificity_group row (y is a discrete axis, so each row spans
# [row_index - 0.5, row_index + 0.5]).
row_zone_df <- tibble::tibble(
  specificity_group = levels(annot$specificity_group),
  fill = c(tint(TAIL_BLUE, 0.12), "grey97", tint(TAIL_RED, 0.12))
) |> mutate(specificity_group = factor(specificity_group, levels = levels(annot$specificity_group)),
            ymin = as.numeric(specificity_group) - 0.5, ymax = as.numeric(specificity_group) + 0.5)

zone_layer <- geom_rect(data = row_zone_df, aes(ymin = ymin, ymax = ymax, fill = fill),
                         xmin = -Inf, xmax = Inf, inherit.aes = FALSE)

# ── Panel B: canonical status ───────────────────────────────────────────────────────────────
canonical_df <- annot |> count(specificity_group, canonical_group, name = "n") |>
  group_by(specificity_group) |> mutate(pct = 100 * n / sum(n)) |> ungroup()

panel_b <- ggplot(canonical_df, aes(y = specificity_group, x = pct, fill = canonical_group)) +
  zone_layer +
  geom_col(width = BAR_WIDTH, colour = "black", linewidth = BAR_LW) +
  geom_text(aes(label = ifelse(pct >= 4, paste0(round(pct, 1), "%"), "")),
            position = position_stack(vjust = 0.5), size = 2.8, family = BASE_FAMILY, colour = "white") +
  scale_fill_manual(values = c(canonical_cols_new, setNames(row_zone_df$fill, row_zone_df$fill)),
                     breaks = names(canonical_cols_new), drop = FALSE) +
  scale_x_continuous(name = "% of isoforms", limits = c(0, 100), breaks = seq(0, 100, 25),
                      labels = function(x) paste0(x, "%"), expand = expansion(mult = c(0, 0.01))) +
  scale_y_discrete(name = NULL) +
  labs(title = "Canonical status", subtitle = "Recoloured to match Panel A's tail colours + tree dot plot warm scale") +
  theme_fig4() +
  theme(legend.position = "top", axis.text.y = element_text(size = 8.5), plot.margin = margin(6, 8, 4, 8))

# ── Panel C: biotype composition ────────────────────────────────────────────────────────────
biotype_df <- annot |> count(specificity_group, biotype_group, name = "n") |>
  group_by(specificity_group) |> mutate(pct = 100 * n / sum(n)) |> ungroup() |>
  mutate(biotype_group = factor(biotype_group, levels = biotype_order))

panel_c <- ggplot(biotype_df, aes(y = specificity_group, x = pct, fill = biotype_group)) +
  zone_layer +
  geom_col(width = BAR_WIDTH, colour = "black", linewidth = BAR_LW) +
  geom_text(aes(label = ifelse(pct >= 5, paste0(round(pct, 1), "%"), "")),
            position = position_stack(vjust = 0.5), size = 2.4, family = BASE_FAMILY, colour = "black") +
  scale_fill_manual(values = c(biotype_cols_new, setNames(row_zone_df$fill, row_zone_df$fill)),
                     breaks = names(biotype_cols_new), drop = FALSE) +
  scale_x_continuous(name = "% of isoforms", limits = c(0, 100), breaks = seq(0, 100, 25),
                      labels = function(x) paste0(x, "%"), expand = expansion(mult = c(0, 0.01))) +
  scale_y_discrete(name = NULL) +
  labs(title = "Isoform biotype", subtitle = "Recoloured to match Panel A's tail colours + tree dot plot palette") +
  theme_fig4() +
  theme(legend.position = "top", axis.text.y = element_text(size = 8.5), plot.margin = margin(4, 8, 6, 8))

ggsave(file.path(OUT_DIR_FIG4, "fig4_panelB_canonical_status_recolored.pdf"), panel_b, width = 6.5, height = 3.6, device = cairo_pdf)
ggsave(file.path(OUT_DIR_FIG4, "fig4_panelB_canonical_status_recolored.png"), panel_b, width = 6.5, height = 3.6, dpi = 600, bg = "white")
ggsave(file.path(OUT_DIR_FIG4, "fig4_panelC_biotype_recolored.pdf"), panel_c, width = 6.5, height = 3.6, device = cairo_pdf)
ggsave(file.path(OUT_DIR_FIG4, "fig4_panelC_biotype_recolored.png"), panel_c, width = 6.5, height = 3.6, dpi = 600, bg = "white")

combined_bc <- panel_b / panel_c + plot_layout(heights = c(1, 1))
ggsave(file.path(OUT_DIR_FIG4, "fig4_panels_BC_recolored.pdf"), combined_bc, width = 6.5, height = 7.2, device = cairo_pdf)
ggsave(file.path(OUT_DIR_FIG4, "fig4_panels_BC_recolored.png"), combined_bc, width = 6.5, height = 7.2, dpi = 600, bg = "white")

message("Saved recoloured Panels B/C to: ", OUT_DIR_FIG4)
