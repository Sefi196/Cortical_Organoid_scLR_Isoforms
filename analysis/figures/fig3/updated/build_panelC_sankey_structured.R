# Fig. 3 Panel C — Sankey rebuilt a third time, now hand-laid-out (no ggalluvial/ggsankey
# auto-ordering) to match the visual language of Joglekar et al. 2024 (PMC11960787) Fig. 5F:
# boxed nodes (rounded rects, black outline), explicit visual GAPS between logical blocks of
# nodes on each axis (not one continuous stacked bar), and labels placed OUTSIDE each node
# (left column labelled to the left, right column to the right) rather than printed on top of
# the node itself — all as in that reference panel.
#
# Two things this version changes vs. build_panelC_sankey_styled.R/build_panelC_sankey_ggsankey.R
# that are NOT just re-styling:
#   1. Node order is now a fixed, hand-specified biological grouping instead of the barycenter
#      (crossing-minimising) order those two scripts computed: celltypes are grouped into
#      Progenitors -> CFuPN lineage -> CPN lineage -> Astroglial lineage (top to bottom), and
#      segments into neuronal fates -> transitional (trunk/root) -> glial fates, with OPC
#      forced to the very bottom of the whole diagram as requested.
#   2. Explicit gaps are inserted between those groups on BOTH axes (not within a group) so the
#      four/three blocks read as visually separate clusters, echoing Fig. 5F's layout.
#
# Reuses the panelC_cache.rds built by build_panelC_sankey_styled.R (same underlying per-cell
# data) — does not modify or delete either earlier script or its outputs; this is a separate
# file so all three versions can be compared.

suppressPackageStartupMessages({
  library(ggplot2)
  library(ggforce)
  library(dplyr)
  library(ggrepel)
  library(svglite)
})

ROOT_DIR <- "."
FIG3_OUT_DIR <- file.path(ROOT_DIR, "analysis/figures/fig3/updated")
CACHE_RDS <- file.path(FIG3_OUT_DIR, "panelC_cache.rds")
stopifnot(file.exists(CACHE_RDS))

SEG_CONF_THRESH <- 0.4
MIN_FLOW_FRAC <- 0.008

segment_labels <- c(
  "1" = "Astroglia", "2" = "CFuPN", "3" = "CPN", "4" = "OPC",   # 2026-12-16: was "GlialPrec"
  "5" = "Neuronal trunk", "6" = "Glial trunk", "7" = "Root"
)
# Same reference colours as build_panelC_sankey_ggsankey.R (read off Panel 3A's URD tree).
segment_palette_ref <- c(
  "Astroglia" = "#E41A1C", "CFuPN" = "#377EB8", "CPN" = "#4DAF4A", "OPC" = "#984EA3",
  "Neuronal trunk" = "#999999", "Glial trunk" = "#666666", "Root" = "#333333"
)

sankey_df <- readRDS(CACHE_RDS)
sankey_df <- sankey_df |> filter(conf >= SEG_CONF_THRESH, segment %in% names(segment_labels))
sankey_df$segment_label <- segment_labels[sankey_df$segment]

sankey_flows_all <- sankey_df |> count(celltype, segment_label, name = "n")
n_total <- sum(sankey_flows_all$n)
sankey_flows <- sankey_flows_all |> filter(n / n_total >= MIN_FLOW_FRAC)
message("Flows: ", nrow(sankey_flows_all), " -> ", nrow(sankey_flows),
        " after dropping flows under ", MIN_FLOW_FRAC * 100, "% of cells | total cells: ", n_total)

# ── Fixed biological node order (replaces barycenter ordering) ──────────────────────────────
# Each celltype/segment is assigned to one group; order within a group is developmental
# (more proliferative/immature first). Gaps are inserted only BETWEEN groups, so each group
# reads as one visually separate block, per Fig. 5F.
# 2026-12-16: groups + colours from fig3_celltype_palette.R (*PN moved to the CFuPN block, shown as "Projection neurons")
source(file.path(FIG3_OUT_DIR, "fig3_celltype_palette.R"))
celltype_groups <- FIG3_CT_GROUPS
segment_groups <- list(
  "Transitional"   = c("Root", "Neuronal trunk"),
  "Neuronal fates" = c("CFuPN", "CPN"),
  "Glial fates"    = c("Glial trunk", "Astroglia", "OPC")
)

celltype_order <- unlist(celltype_groups, use.names = FALSE)
segment_order  <- unlist(segment_groups, use.names = FALSE)
stopifnot(setequal(celltype_order, unique(sankey_flows$celltype)))
stopifnot(setequal(segment_order, unique(sankey_flows$segment_label)))

celltype_group_of <- setNames(rep(names(celltype_groups), lengths(celltype_groups)), celltype_order)
segment_group_of  <- setNames(rep(names(segment_groups), lengths(segment_groups)), segment_order)

celltype_rank <- setNames(seq_along(celltype_order), celltype_order)
segment_rank  <- setNames(seq_along(segment_order), segment_order)

# ── Node colours: celltypes are shaded by which fate group they belong to (grey = still
# multipotent/progenitor, blue = CFuPN-bound, green = CPN-bound, red/purple = glial-bound),
# echoing the segment palette itself so the correspondence between a celltype's likely fate and
# its colour is visible before you even look at where its ribbon lands. Segment nodes keep the
# exact Panel 3A tree colours.
progenitor_shades <- colorRampPalette(c("#D9D9D9", "#595959"))(length(celltype_groups[["Progenitors"]]))
cfupn_shades      <- colorRampPalette(c("#AFD1E8", "#2C6FA0"))(length(celltype_groups[["CFuPN lineage"]]))
cpn_shades        <- colorRampPalette(c("#B7E0B4", "#3C8A3C"))(length(celltype_groups[["CPN lineage"]]))
astro_shades       <- c(
  colorRampPalette(c("#F2A6A6", "#B71414"))(2),  # Astroglia, oRG/Astroglia
  "#984EA3"                                      # Oligo progenitors -> OPC (purple)
)
celltype_palette <- FIG3_CT_COL[celltype_order]   # 2026-12-16: shared palette (the shades above are the pre-2026-12-16 ones)

# ── Layout: cumulative node extents with a fixed gap inserted between groups ────────────────
GAP_FRAC <- 0.045  # gap size between celltype node-groups, as a fraction of n_total (per gap)
GAP <- GAP_FRAC * n_total
# Segment (right) side gets a break between EVERY node, not just between groups — a lighter
# gap than the celltype side's group gap so the three fate-groups still read as blocks, just
# with every individual segment (e.g. Astroglia / OPC) visibly separated too.
GAP_SEGMENT <- 0.022 * n_total

layout_nodes <- function(node_order, group_of, sizes, gap_size) {
  n <- length(node_order)
  ymin <- numeric(n); ymax <- numeric(n)
  cursor <- 0
  for (i in n:1) {
    if (i < n && group_of[node_order[i]] != group_of[node_order[i + 1]]) cursor <- cursor + gap_size
    h <- sizes[[node_order[i]]]
    ymin[i] <- cursor
    ymax[i] <- cursor + h
    cursor <- cursor + h
  }
  data.frame(node = node_order, ymin = ymin, ymax = ymax, stringsAsFactors = FALSE)
}

celltype_sizes <- sankey_flows |> group_by(celltype) |> summarise(n = sum(n), .groups = "drop") |> tibble::deframe()
segment_sizes  <- sankey_flows |> group_by(segment_label) |> summarise(n = sum(n), .groups = "drop") |> tibble::deframe()

# Segment layout uses a singleton "group" per node (every node its own group) so the
# group-boundary check in layout_nodes() fires between every consecutive pair.
segment_singleton_group <- setNames(segment_order, segment_order)

celltype_pos <- layout_nodes(celltype_order, celltype_group_of, celltype_sizes, GAP)
segment_pos  <- layout_nodes(segment_order, segment_singleton_group, segment_sizes, GAP_SEGMENT)

# ── Slice each node's block into per-flow segments, ordered by the rank of the node at the
# OTHER end (so a flow to/from an earlier-ranked node sits nearer the top of this node's block —
# the standard sankey convention for keeping ribbons from crossing more than their order forces).
allocate_slices <- function(flows_at_node, other_rank_col) {
  flows_at_node |>
    arrange(.data[[other_rank_col]]) |>
    mutate(
      cum_hi = cumsum(n),
      cum_lo = cum_hi - n
    )
}

src_slices <- sankey_flows |>
  mutate(seg_rank = segment_rank[segment_label]) |>
  group_by(celltype) |>
  group_modify(~ allocate_slices(.x, "seg_rank")) |>
  ungroup() |>
  left_join(celltype_pos, by = c("celltype" = "node")) |>
  mutate(y_top_src = ymax - cum_lo, y_bot_src = ymax - cum_hi) |>
  select(celltype, segment_label, n, y_top_src, y_bot_src)

dst_slices <- sankey_flows |>
  mutate(ct_rank = celltype_rank[celltype]) |>
  group_by(segment_label) |>
  group_modify(~ allocate_slices(.x, "ct_rank")) |>
  ungroup() |>
  left_join(segment_pos, by = c("segment_label" = "node")) |>
  mutate(y_top_dst = ymax - cum_lo, y_bot_dst = ymax - cum_hi) |>
  select(celltype, segment_label, n, y_top_dst, y_bot_dst)

flow_geom <- sankey_flows |>
  left_join(src_slices, by = c("celltype", "segment_label", "n")) |>
  left_join(dst_slices, by = c("celltype", "segment_label", "n")) |>
  mutate(fill = celltype_palette[celltype])

# ── Ribbons as manually-interpolated smooth polygons (sigmoid crossfade of the top/bottom
# boundary between the source slice and the destination slice) — full control over the curve,
# unlike ggalluvial/ggsankey's own layout engines, which is what let those get boxed in on gaps.
NODE_X_L <- 1.0
NODE_X_R <- 2.0
N_STEPS <- 60

sigmoid01 <- function(t, k = 6) {
  raw <- 1 / (1 + exp(-k * (t - 0.5)))
  (raw - raw[1]) / (raw[length(raw)] - raw[1])
}

make_ribbon <- function(y_top_src, y_bot_src, y_top_dst, y_bot_dst, flow_id, fill) {
  t <- seq(0, 1, length.out = N_STEPS)
  s <- sigmoid01(t)
  x <- NODE_X_L + (NODE_X_R - NODE_X_L) * t
  y_top <- y_top_src + (y_top_dst - y_top_src) * s
  y_bot <- y_bot_src + (y_bot_dst - y_bot_src) * s
  data.frame(
    x = c(x, rev(x)),
    y = c(y_top, rev(y_bot)),
    flow_id = flow_id,
    fill = fill
  )
}

ribbon_df <- do.call(rbind, lapply(seq_len(nrow(flow_geom)), function(i) {
  row <- flow_geom[i, ]
  make_ribbon(row$y_top_src, row$y_bot_src, row$y_top_dst, row$y_bot_dst, i, row$fill)
}))

# ── Node rectangles (rounded, via ggforce::geom_shape) ──────────────────────────────────────
NODE_WIDTH <- 0.045
celltype_rects <- celltype_pos |>
  mutate(
    xmin = NODE_X_L - NODE_WIDTH, xmax = NODE_X_L,
    fill = celltype_palette[node]
  )
segment_rects <- segment_pos |>
  mutate(
    xmin = NODE_X_R, xmax = NODE_X_R + NODE_WIDTH,
    fill = segment_palette_ref[node]
  )
node_rects <- bind_rows(celltype_rects, segment_rects)

rect_polys <- do.call(rbind, lapply(seq_len(nrow(node_rects)), function(i) {
  r <- node_rects[i, ]
  data.frame(
    x = c(r$xmin, r$xmax, r$xmax, r$xmin),
    y = c(r$ymin, r$ymin, r$ymax, r$ymax),
    node_id = i,
    fill = r$fill
  )
}))

label_df <- bind_rows(
  celltype_pos |> mutate(y = (ymin + ymax) / 2, x = NODE_X_L - NODE_WIDTH, hjust = 1,
                          side = "celltype", group = celltype_group_of[node]),
  segment_pos  |> mutate(y = (ymin + ymax) / 2, x = NODE_X_R + NODE_WIDTH, hjust = 0,
                          side = "segment", group = segment_group_of[node])
)

# Repel each GROUP of labels independently (own ylim window, capped at roughly the gap on
# either side of that group) so a label can never drift into a neighbouring group's space and
# draw a long leader line across the gap that's supposed to visually separate them — which is
# what happened when all 15/7 labels on a side were repelled together in one pass.
LABEL_SIZE <- 3.9

make_group_label_layers <- function(df, xlim_bound, pad) {
  groups <- unique(df$group)
  lapply(groups, function(g) {
    sub <- filter(df, group == g)
    ylim_bound <- c(min(sub$y) - pad, max(sub$y) + pad)
    geom_text_repel(
      data = sub, aes(x = x, y = y, label = node, hjust = hjust),
      inherit.aes = FALSE, colour = "#1A1A1A", family = "Arial", fontface = "bold", size = LABEL_SIZE,
      direction = "y", box.padding = 0.3, point.padding = 0.05, force = 2,
      min.segment.length = 0, segment.size = 0.3, segment.colour = "grey50",
      max.overlaps = Inf, seed = 42, xlim = xlim_bound, ylim = ylim_bound
    )
  })
}

celltype_label_layers <- make_group_label_layers(filter(label_df, side == "celltype"), c(NA, NODE_X_L - NODE_WIDTH), GAP * 0.45)
segment_label_layers  <- make_group_label_layers(filter(label_df, side == "segment"), c(NODE_X_R + NODE_WIDTH, NA), GAP_SEGMENT * 1.2)

panel_C <- ggplot() +
  geom_polygon(data = ribbon_df, aes(x = x, y = y, group = flow_id, fill = fill), alpha = 0.78) +
  geom_polygon(data = rect_polys, aes(x = x, y = y, group = node_id, fill = fill),
               colour = "#2B2B2B", linewidth = 0.35) +
  celltype_label_layers +
  segment_label_layers +
  scale_fill_identity() +
  scale_x_continuous(
    breaks = c(NODE_X_L - NODE_WIDTH / 2, NODE_X_R + NODE_WIDTH / 2),
    labels = c("Annotated celltype", "URD segment"),
    expand = expansion(mult = c(0.42, 0.30))
  ) +
  scale_y_continuous(expand = expansion(mult = c(0.015, 0.015))) +
  coord_cartesian(clip = "off") +
  labs(
    title = "Annotated celltypes map onto URD segment assignments",
    subtitle = sprintf(
      "Flow width proportional to cell count (n = %s in-scope cells)\nflows under %.1f%% of cells omitted; ribbons coloured by source celltype\nCelltypes: Progenitors -> CFuPN lineage -> CPN lineage -> Astroglial lineage\nSegments: transitional (Root/Neuronal trunk) -> neuronal fates -> glial fates (OPC at bottom)",
      format(n_total, big.mark = ","), MIN_FLOW_FRAC * 100
    )
  ) +
  theme_minimal(base_size = 11, base_family = "Arial") +
  theme(
    plot.background = element_rect(fill = "white", colour = NA),
    panel.background = element_rect(fill = "white", colour = NA),
    panel.grid = element_blank(),
    axis.title = element_blank(),
    axis.text.y = element_blank(),
    axis.ticks = element_blank(),
    axis.text.x = element_text(size = 12.5, face = "bold", colour = "#2C2C2C", margin = margin(t = 8)),
    plot.title = element_text(size = 14.5, face = "bold", colour = "#1A1A1A", family = "Arial", margin = margin(b = 2)),
    plot.subtitle = element_text(size = 8.0, colour = "#5A5A5A", family = "Arial", margin = margin(b = 10), lineheight = 1.15),
    plot.margin = margin(15, 55, 15, 55)
  )

# PANEL_W_MM / PANEL_H_MM (build_fig3_assembly.R, 2026-10-20): the bare panel drawn at its final size in the figure, so nothing is
# scaled down afterwards - node labels at LABEL_PT (6 pt) bold, thinner outlines, and the x range padded by the measured width of the
# longest label on each side so the labels fit inside the panel. Writes fig3_panelC_sankey_structured_final.pdf only.
if (nzchar(Sys.getenv("PANEL_W_MM"))) {
  W_MM <- as.numeric(Sys.getenv("PANEL_W_MM")); H_MM <- as.numeric(Sys.getenv("PANEL_H_MM", "80"))
  source(file.path(FIG3_OUT_DIR, "fig3_pdf_helpers.R"))
  S <- 4   # drawn S x larger (device, fonts, lines, paddings) and scaled back by Ghostscript: even letter spacing at 6 pt
  LAB_PT <- as.numeric(Sys.getenv("LABEL_PT", "6")); LABEL_SIZE <- LAB_PT * S / .pt
  # LABEL_WRAP: names longer than this many characters break at their last space
  # before the limit, so the panel can be narrow without shrinking the ribbons
  WRAP <- as.integer(Sys.getenv("LABEL_WRAP", "99"))
  wrap1 <- function(x) vapply(x, function(s) if (nchar(s) <= WRAP || !grepl(" ", s)) s else {
    sp <- gregexpr(" ", s)[[1]]; k <- max(sp[sp <= WRAP + 1], sp[1]); paste0(substr(s, 1, k - 1), "\n", substr(s, k + 1, nchar(s))) }, "")
  label_df$disp <- wrap1(fig3_ct_lab(label_df$node))
  pdf(NULL)
  lab_w <- function(s) max(vapply(s, function(x) grid::convertWidth(grid::grobWidth(grid::textGrob(x, gp = grid::gpar(
    fontsize = LAB_PT * S, fontfamily = "Arial", fontface = "bold", lineheight = 0.85))), "mm", valueOnly = TRUE), numeric(1)))
  L_MM <- lab_w(wrap1(fig3_ct_lab(celltype_order))) + 2.2 * S; R_MM <- lab_w(wrap1(segment_order)) + 2.2 * S   # device (S x) mm
  invisible(dev.off())
  M_MM <- 0.5 * S
  u <- (W_MM * S - 2 * M_MM - L_MM - R_MM) / (2 * NODE_WIDTH + NODE_X_R - NODE_X_L)   # mm per data unit
  layers_small <- function(df, xlim_bound, pad) lapply(unique(df$group), function(g) {
    sub <- filter(df, group == g)
    geom_text_repel(data = sub, aes(x = x, y = y, label = disp, hjust = hjust), inherit.aes = FALSE, colour = "#1A1A1A",
                    family = "Arial", fontface = "bold", size = LABEL_SIZE, direction = "y", lineheight = 0.85, box.padding = unit(0.35 * S, "mm"),
                    point.padding = 0, force = 2, min.segment.length = 0, segment.size = 0.2 * S, segment.colour = "grey50",
                    max.overlaps = Inf, seed = 42, xlim = xlim_bound, ylim = c(min(sub$y) - pad, max(sub$y) + pad),
                    nudge_x = if (sub$hjust[1] == 1) -0.6 * S / u else 0.6 * S / u)
  })
  panel_C_final <- ggplot() +
    geom_polygon(data = ribbon_df, aes(x = x, y = y, group = flow_id, fill = fill), alpha = 0.78) +
    geom_polygon(data = rect_polys, aes(x = x, y = y, group = node_id, fill = fill), colour = "#2B2B2B", linewidth = 0.25 * S) +
    layers_small(filter(label_df, side == "celltype"), c(NA, NODE_X_L - NODE_WIDTH), GAP * 0.45) +
    layers_small(filter(label_df, side == "segment"), c(NODE_X_R + NODE_WIDTH, NA), GAP_SEGMENT * 1.2) +
    scale_fill_identity() +
    scale_x_continuous(expand = expansion(add = c(L_MM / u, R_MM / u))) +
    scale_y_continuous(expand = expansion(mult = c(0.01, 0.01))) +
    coord_cartesian(clip = "off") +
    theme_void(base_family = "Arial") +
    theme(plot.background = element_rect(fill = "white", colour = NA), plot.margin = margin(M_MM, M_MM, M_MM, M_MM, "mm"))
  out <- file.path(FIG3_OUT_DIR, "fig3_panelC_sankey_structured_final.pdf")
  save_pdf_scaled(panel_C_final, out, W_MM, H_MM, S)
  cat(sprintf("Wrote %s (%.0f x %.0f mm; labels %.0f pt; label room %.1f | %.1f mm)\n", out, W_MM, H_MM, LAB_PT, L_MM / S, R_MM / S))
  quit(save = "no")
}

# PANEL_C_BARE=1 (used by build_fig3_assembly.R, 2026-10-13): no title/subtitle above and no column labels below (that text is
# in the figure legend). Writes only fig3_panelC_sankey_structured_bare.pdf and leaves the normal outputs untouched.
if (Sys.getenv("PANEL_C_BARE") == "1") {
  panel_C_bare <- panel_C + labs(title = NULL, subtitle = NULL) + theme(axis.text.x = element_blank())
  ggsave(file.path(FIG3_OUT_DIR, "fig3_panelC_sankey_structured_bare.pdf"), panel_C_bare, width = 7.4, height = 11.2, device = cairo_pdf)
  message("Saved bare Panel 3C sankey (no title/subtitle/column labels)")
  quit(save = "no")
}
ggsave(file.path(FIG3_OUT_DIR, "fig3_panelC_sankey_structured.pdf"), panel_C, width = 7.4, height = 11.2, device = cairo_pdf)
ggsave(file.path(FIG3_OUT_DIR, "fig3_panelC_sankey_structured.png"), panel_C, width = 7.4, height = 11.2, dpi = 600, bg = "white")
ggsave(file.path(FIG3_OUT_DIR, "fig3_panelC_sankey_structured.svg"), panel_C, width = 7.4, height = 11.2, device = svglite)

readr::write_csv(sankey_flows, file.path(FIG3_OUT_DIR, "fig3_panelC_sankey_structured_values.csv"))
message("Saved structured Panel 3C sankey to: ", FIG3_OUT_DIR)
