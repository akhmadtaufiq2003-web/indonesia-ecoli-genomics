suppressPackageStartupMessages({
  req_pkgs <- c(
    "ape", "ggplot2", "ggtree", "ggtreeExtra", "ggnewscale",
    "dplyr", "readr", "cowplot"
  )
  missing_pkgs <- req_pkgs[!vapply(req_pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing_pkgs) > 0) {
    stop(
      "Missing package(s): ", paste(missing_pkgs, collapse = ", "),
      "\nInstall first, e.g.:\n",
      "mamba install -y -n r-phylo -c conda-forge -c bioconda ",
      paste(missing_pkgs, collapse = " ")
    )
  }

  library(ape)
  library(ggplot2)
  library(ggtree)
  library(ggtreeExtra)
  library(ggnewscale)
  library(dplyr)
  library(readr)
  library(cowplot)
})

# ============================================================
# ARG PARSER
# ============================================================
args <- commandArgs(trailingOnly = TRUE)

get_arg <- function(flag, default = NULL) {
  hit <- which(args == flag)
  if (length(hit) == 0) return(default)
  if (hit[length(hit)] == length(args)) {
    stop("Flag provided without value: ", flag)
  }
  args[hit[length(hit)] + 1]
}

tree_file      <- get_arg("--tree")
meta_file      <- get_arg("--meta")
labels_file    <- get_arg("--labels", NULL)
out_prefix     <- get_arg("--out_prefix", "core_genome_phylogeny_multipanel")
top_n_st       <- as.integer(get_arg("--top_n_st", "8"))
top_n_serotype <- as.integer(get_arg("--top_n_serotype", "6"))
open_angle     <- as.numeric(get_arg("--open_angle", "28"))
tip_label_size <- as.numeric(get_arg("--tip_label_size", "1.45"))
width_out      <- as.numeric(get_arg("--width", "19"))
height_out     <- as.numeric(get_arg("--height", "13"))
dpi_out        <- as.numeric(get_arg("--dpi", "450"))

if (is.null(tree_file) || is.null(meta_file)) {
  stop("You must provide --tree and --meta")
}

# ============================================================
# INPUT
# ============================================================
tree <- read.tree(tree_file)

meta <- read_tsv(meta_file, show_col_types = FALSE)

if (!"Experiment_Accession" %in% names(meta)) {
  stop("Metadata must contain column: Experiment_Accession")
}
if (!"Master_ID" %in% names(meta)) {
  stop("Metadata must contain column: Master_ID")
}
if (!"Analysis_Group" %in% names(meta)) {
  stop("Metadata must contain column: Analysis_Group")
}
if (!"Phylogroup" %in% names(meta)) {
  stop("Metadata must contain column: Phylogroup")
}
if (!"ST" %in% names(meta)) {
  stop("Metadata must contain column: ST")
}
if (!"Serotype" %in% names(meta)) {
  stop("Metadata must contain column: Serotype")
}

meta <- meta %>%
  rename(label = Experiment_Accession) %>%
  mutate(
    ST = as.character(ST),
    Serotype = as.character(Serotype),
    PlotLabel = Master_ID
  )

stopifnot(length(tree$tip.label) == nrow(meta))
stopifnot(setequal(tree$tip.label, meta$label))

selected_ids <- character(0)
if (!is.null(labels_file) && file.exists(labels_file)) {
  selected_ids <- readLines(labels_file, warn = FALSE)
  selected_ids <- trimws(selected_ids)
  selected_ids <- selected_ids[selected_ids != ""]
  selected_ids <- unique(selected_ids)
  selected_ids <- selected_ids[selected_ids %in% meta$label]
}

# ============================================================
# HELPERS
# ============================================================
collapse_top <- function(x, n_top, other_label, missing_to = NULL) {
  x2 <- x

  if (!is.null(missing_to)) {
    x2[is.na(x2) | x2 == "" | x2 == "-"] <- missing_to
  }

  tab <- sort(table(x2), decreasing = TRUE)
  top_levels <- names(tab)[seq_len(min(n_top, length(tab)))]

  out <- ifelse(x2 %in% top_levels, x2, other_label)
  out
}

safe_st <- function(x) {
  y <- x
  y[is.na(y) | y == "" | y == "-"] <- "Unassigned"
  y
}

safe_sero <- function(x) {
  y <- x
  y[is.na(y) | y == "" | y == "-"] <- "Other / untyped"
  y
}

make_full_label <- function(master_id, st, sero) {
  st2 <- ifelse(is.na(st) | st == "" | st == "-", "NA", st)
  sero2 <- ifelse(is.na(sero) | sero == "" | sero == "-", "untyped", sero)
  paste0(master_id, " | ST", st2, " | ", sero2)
}

# ============================================================
# ANNOTATION CATEGORIES
# ============================================================
meta <- meta %>%
  mutate(
    ST_clean = safe_st(ST),
    Serotype_clean = safe_sero(Serotype)
  )

meta <- meta %>%
  mutate(
    Major_ST = collapse_top(ST_clean, top_n_st, other_label = "Other ST", missing_to = "Unassigned"),
    Major_Serotype = collapse_top(Serotype_clean, top_n_serotype, other_label = "Other / untyped", missing_to = "Other / untyped"),
    FullLabel = make_full_label(Master_ID, ST, Serotype),
    IsSelected = label %in% selected_ids
  )

# ============================================================
# PALETTES
# ============================================================
phylo_levels <- c("A", "B1", "B2", "C", "cladeI", "D", "E", "F", "G")
phylo_cols <- c(
  A = "#F8766D",
  B1 = "#D89000",
  B2 = "#A3A500",
  C = "#39B600",
  cladeI = "#00BF7D",
  D = "#00B0F6",
  E = "#619CFF",
  F = "#C77CFF",
  G = "#F564E3"
)

shape_vals <- c(
  "Bloodstream/invasive" = 16,
  "Intestinal carriage" = 17
)

st_levels <- unique(meta$Major_ST)
st_levels <- c(setdiff(sort(st_levels), c("Other ST", "Unassigned")), "Other ST", "Unassigned")
st_cols <- c(
  "Other ST" = "#D9D9D9",
  "Unassigned" = "#8E8E8E",
  "ST131" = "#C49A00",
  "ST127" = "#B79F00",
  "ST155" = "#7CAE00",
  "ST216" = "#00BA38",
  "ST2690" = "#00C1A2",
  "ST38" = "#00B6EB",
  "ST405" = "#E07B39",
  "ST48" = "#00A087"
)
missing_st_cols <- setdiff(st_levels, names(st_cols))
if (length(missing_st_cols) > 0) {
  extra_cols <- grDevices::hcl.colors(length(missing_st_cols), "Dark 3")
  names(extra_cols) <- missing_st_cols
  st_cols <- c(st_cols, extra_cols)
}
st_cols <- st_cols[st_levels]

sero_levels <- unique(meta$Major_Serotype)
sero_levels <- c(setdiff(sort(sero_levels), "Other / untyped"), "Other / untyped")
sero_cols <- c(
  "Other / untyped" = "#D9D9D9",
  "O102:H6" = "#D08C60",
  "O154:H4" = "#4AC0BD",
  "O25:H4" = "#63B35D",
  "O6:H31" = "#B9A44C",
  "O88:H16" = "#BFA5F2",
  "O9:H11" = "#6FB6E9"
)
missing_sero_cols <- setdiff(sero_levels, names(sero_cols))
if (length(missing_sero_cols) > 0) {
  extra_cols <- grDevices::hcl.colors(length(missing_sero_cols), "Set 2")
  names(extra_cols) <- missing_sero_cols
  sero_cols <- c(sero_cols, extra_cols)
}
sero_cols <- sero_cols[sero_levels]

# ============================================================
# MAIN CIRCULAR TREE
# ============================================================

p_main <- ggtree(
  tree,
  layout = "fan",
  open.angle = open_angle,
  linewidth = 0.28,
  color = "#333333"
)

# Attach metadata ONCE
p_main <- p_main %<+% meta

# ------------------------------------------------------------
# TIP LABELS — short Master_ID for all isolates
# ------------------------------------------------------------

p_main <- p_main +
  geom_tiplab(
    aes(label = PlotLabel),
    size = tip_label_size,
    offset = 0.004,
    linesize = 0.13,
    align = FALSE,
    color = "#1A1A1A"
  )

# ------------------------------------------------------------
# TIP SYMBOLS
# ------------------------------------------------------------

p_main <- p_main +
  geom_tippoint(
    aes(
      fill = Phylogroup,
      shape = Analysis_Group
    ),
    size = 1.45,
    stroke = 0.20,
    color = "#222222"
  ) +
  scale_fill_manual(
    values = phylo_cols,
    breaks = intersect(phylo_levels, unique(meta$Phylogroup)),
    drop = FALSE,
    name = "Phylogroup"
  ) +
  scale_shape_manual(
    values = shape_vals,
    drop = FALSE,
    name = "Clinical group"
  )

# ------------------------------------------------------------
# SELECTED ISOLATE HIGHLIGHT
# ------------------------------------------------------------

if (length(selected_ids) > 0) {

  p_main <- p_main +
    geom_point2(
      aes(subset = isTip & IsSelected),
      shape = 21,
      fill = "white",
      color = "#111111",
      size = 2.4,
      stroke = 0.55
    )
}

# ------------------------------------------------------------
# ST RING — use gheatmap, NOT geom_fruit
# ------------------------------------------------------------

st_track <- data.frame(
  Major_ST = meta$Major_ST,
  row.names = meta$label
)

p_main <- p_main +
  ggnewscale::new_scale_fill()

p_main <- gheatmap(
  p_main,
  st_track,
  offset = 0.014,
  width = 0.020,
  colnames = FALSE,
  color = NA
) +
  scale_fill_manual(
    values = st_cols,
    breaks = st_levels,
    drop = FALSE,
    name = "Major sequence type"
  )

# ------------------------------------------------------------
# SEROTYPE RING
# ------------------------------------------------------------

sero_track <- data.frame(
  Major_Serotype = meta$Major_Serotype,
  row.names = meta$label
)

p_main <- p_main +
  ggnewscale::new_scale_fill()

p_main <- gheatmap(
  p_main,
  sero_track,
  offset = 0.003,
  width = 0.017,
  colnames = FALSE,
  color = NA
) +
  scale_fill_manual(
    values = sero_cols,
    breaks = sero_levels,
    drop = FALSE,
    name = "Major serotype"
  )

# ------------------------------------------------------------
# TITLE / CAPTION
# ------------------------------------------------------------

p_main <- p_main +
  labs(
    title = expression(
      "Core-genome phylogeny of 189 " *
      italic("Escherichia coli") *
      " isolates"
    ),
    subtitle =
      "Panaroo core-genome alignment | IQ-TREE maximum-likelihood phylogeny",
    caption =
      "Main tree labels show Master_ID. Insets show zoomed subtrees with Master_ID, sequence type, and serotype."
  ) +
  theme(
    plot.title = element_text(
      face = "bold",
      size = 17
    ),
    plot.subtitle = element_text(
      size = 9.5,
      color = "#444444"
    ),
    plot.caption = element_text(
      size = 8,
      color = "#555555",
      hjust = 0
    ),
    legend.title = element_text(
      face = "bold",
      size = 10
    ),
    legend.text = element_text(
      size = 8
    ),
    legend.key.size = grid::unit(
      0.34,
      "cm"
    ),
    legend.spacing.y = grid::unit(
      0.06,
      "cm"
    )
  )

# ============================================================
# ZOOM PANEL FUNCTION
# ============================================================
make_zoom_panel <- function(tree, meta, ids, panel_title) {
  ids <- intersect(unique(ids), tree$tip.label)

  if (length(ids) < 2) {
    return(
      ggplot() +
        theme_void() +
        labs(title = paste0(panel_title, " (not enough tips)")) +
        theme(plot.title = element_text(face = "bold", size = 11))
    )
  }

  sub_tree <- keep.tip(tree, ids)
  sub_meta <- meta %>% filter(label %in% ids)

  p <- ggtree(sub_tree, size = 0.35) %<+% sub_meta +
    geom_tippoint(
      aes(color = Phylogroup, shape = Analysis_Group),
      size = 2.0,
      stroke = 0.2
    ) +
    geom_tiplab(
      aes(label = FullLabel),
      size = 2.45,
      align = TRUE,
      offset = 0.01,
      linesize = 0.18,
      linetype = "dotted"
    ) +
    scale_color_manual(
      values = phylo_cols,
      breaks = intersect(phylo_levels, unique(meta$Phylogroup)),
      drop = FALSE
    ) +
    scale_shape_manual(values = shape_vals, drop = FALSE) +
    labs(title = panel_title) +
    theme_tree2() +
    theme(
      legend.position = "none",
      plot.title = element_text(face = "bold", size = 11),
      axis.text = element_blank(),
      axis.title = element_blank(),
      axis.ticks = element_blank()
    )

  p
}

# ============================================================
# DEFINE ZOOM GROUPS
# ============================================================
zoom_plots <- list()

# 1. B2 / ST131
ids_b2_st131 <- meta %>%
  filter(Phylogroup == "B2", ST_clean == "131") %>%
  pull(label)

if (length(ids_b2_st131) >= 2) {
  zoom_plots[["B2 / ST131 cluster"]] <- make_zoom_panel(
    tree, meta, ids_b2_st131, "Zoom 1. B2 / ST131 cluster"
  )
}

# 2. Clade I
ids_cladeI <- meta %>%
  filter(Phylogroup == "cladeI") %>%
  pull(label)

if (length(ids_cladeI) >= 2) {
  zoom_plots[["Clade I"]] <- make_zoom_panel(
    tree, meta, ids_cladeI, "Zoom 2. Clade I"
  )
}

# 3. Selected focal isolates
if (length(selected_ids) >= 2) {
  zoom_plots[["Selected focal isolates"]] <- make_zoom_panel(
    tree, meta, selected_ids, "Zoom 3. Selected focal isolates"
  )
}

# fallback if somehow none exist
if (length(zoom_plots) == 0) {
  zoom_plots[["No zoom"]] <- ggplot() + theme_void() + labs(title = "No zoom panels available")
}

# ============================================================
# LEGEND + LAYOUT
# ============================================================
p_main_legend <- p_main + theme(
  legend.position = "right",
  legend.box = "vertical"
)

legend <- cowplot::get_legend(p_main_legend)

p_main_noleg <- p_main + theme(legend.position = "none")

right_col <- cowplot::plot_grid(
  plotlist = zoom_plots,
  ncol = 1,
  align = "v",
  rel_heights = rep(1, length(zoom_plots))
)

final_plot <- cowplot::plot_grid(
  p_main_noleg,
  right_col,
  legend,
  ncol = 3,
  rel_widths = c(2.25, 1.30, 0.70)
)

# ============================================================
# SAVE
# ============================================================
out_png <- paste0(out_prefix, ".png")
out_pdf <- paste0(out_prefix, ".pdf")

ggsave(out_png, final_plot, width = width_out, height = height_out, dpi = dpi_out, limitsize = FALSE, bg = "white")
ggsave(out_pdf, final_plot, width = width_out, height = height_out, limitsize = FALSE, bg = "white")

message("Saved:")
message("  ", out_png)
message("  ", out_pdf)
