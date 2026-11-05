#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ape)
  library(ggplot2)
  library(ggtree)
  library(ggtreeExtra)
  library(ggnewscale)
  library(dplyr)
  library(readr)
  library(stringr)
  library(scales)
})

# ============================================================
# SMALL HELPERS
# ============================================================

`%||%` <- function(a, b) {
  if (!is.null(a) && length(a) > 0 && !is.na(a) && nzchar(a)) a else b
}

parse_args <- function(x) {
  out <- list()
  i <- 1
  while (i <= length(x)) {
    key <- x[i]
    if (!startsWith(key, "--")) {
      stop("Invalid argument format: ", key)
    }
    key <- sub("^--", "", key)

    if (i == length(x) || startsWith(x[i + 1], "--")) {
      out[[key]] <- TRUE
      i <- i + 1
    } else {
      out[[key]] <- x[i + 1]
      i <- i + 2
    }
  }
  out
}

read_selected_labels <- function(path) {
  if (is.null(path) || !file.exists(path)) return(character(0))
  x <- readLines(path, warn = FALSE)
  x <- trimws(x)
  x[nzchar(x)]
}

# recursive descendant-tip finder (no extra package needed)
get_descendant_tips <- function(tree, node) {
  n_tip <- length(tree$tip.label)
  children <- tree$edge[tree$edge[, 1] == node, 2]
  out <- integer(0)

  for (ch in children) {
    if (ch <= n_tip) {
      out <- c(out, ch)
    } else {
      out <- c(out, get_descendant_tips(tree, ch))
    }
  }
  out
}

find_monophyletic_phylogroups <- function(tree, meta_df, min_n = 3) {
  groups <- sort(unique(meta_df$Phylogroup))
  res <- list()

  for (grp in groups) {
    grp_tips <- meta_df %>%
      filter(Phylogroup == grp) %>%
      pull(Experiment_Accession)

    grp_tips <- grp_tips[grp_tips %in% tree$tip.label]

    if (length(grp_tips) < min_n) next

    node <- tryCatch(getMRCA(tree, grp_tips), error = function(e) NA)
    if (is.na(node) || is.null(node)) next

    desc_idx <- get_descendant_tips(tree, node)
    desc_lab <- tree$tip.label[desc_idx]

    if (setequal(sort(desc_lab), sort(grp_tips))) {
      res[[length(res) + 1]] <- data.frame(
        Phylogroup = grp,
        node = node,
        n = length(grp_tips),
        stringsAsFactors = FALSE
      )
    }
  }

  if (length(res) == 0) return(data.frame())
  bind_rows(res)
}

make_named_palette <- function(levels_vec, special_cols = list()) {
  lev <- unique(levels_vec)
  special_names <- names(special_cols)
  normal_lev <- setdiff(lev, special_names)

  cols <- setNames(hue_pal(l = 68, c = 95)(length(normal_lev)), normal_lev)
  if (length(special_cols) > 0) {
    for (nm in names(special_cols)) cols[nm] <- special_cols[[nm]]
  }
  cols[lev]
}

# ============================================================
# ARGUMENTS
# ============================================================

args <- parse_args(commandArgs(trailingOnly = TRUE))

tree_file       <- args$tree %||% stop("Please provide --tree")
meta_file       <- args$meta %||% stop("Please provide --meta")
labels_file     <- args$labels %||% NULL
out_prefix      <- args$out_prefix %||% "core_genome_phylogeny_paper_final"

top_n_st        <- as.integer(args$top_n_st %||% 8)
top_n_serotype  <- as.integer(args$top_n_serotype %||% 6)
open_angle      <- as.numeric(args$open_angle %||% 32)

label_mode      <- tolower(args$label_mode %||% "master_id")
tip_label_size  <- as.numeric(args$tip_label_size %||% 1.45)
tip_offset      <- as.numeric(args$tip_offset %||% 0.48)
highlight_size  <- as.numeric(args$highlight_size %||% 2.3)

plot_width      <- as.numeric(args$width %||% 16)
plot_height     <- as.numeric(args$height %||% 16)
plot_dpi        <- as.numeric(args$dpi %||% 450)

png_file <- paste0(out_prefix, ".png")
pdf_file <- paste0(out_prefix, ".pdf")

# ============================================================
# READ INPUT
# ============================================================

tree <- read.tree(tree_file)
tree <- ladderize(tree, right = FALSE)

meta <- read_tsv(meta_file, show_col_types = FALSE) %>%
  mutate(
    Experiment_Accession = as.character(Experiment_Accession),
    Master_ID            = as.character(Master_ID),
    Analysis_Group       = as.character(Analysis_Group),
    Phylogroup           = as.character(Phylogroup),
    ST                   = as.character(ST),
    Serotype             = as.character(Serotype)
  )

required_cols <- c(
  "Experiment_Accession", "Master_ID", "Analysis_Group",
  "Phylogroup", "ST", "Serotype"
)

missing_cols <- setdiff(required_cols, colnames(meta))
if (length(missing_cols) > 0) {
  stop("Metadata missing required columns: ", paste(missing_cols, collapse = ", "))
}

# keep only rows present in tree
meta <- meta %>%
  filter(Experiment_Accession %in% tree$tip.label)

if (nrow(meta) != length(tree$tip.label)) {
  stop(
    "Metadata row count after matching tree tips is ", nrow(meta),
    ", but tree has ", length(tree$tip.label), " tips."
  )
}

selected_ids <- read_selected_labels(labels_file)

# fill missing Master_ID if needed
meta <- meta %>%
  mutate(
    Master_ID = if_else(is.na(Master_ID) | Master_ID == "", Experiment_Accession, Master_ID),
    ST = if_else(is.na(ST) | ST == "", "-", ST),
    Serotype = if_else(is.na(Serotype) | Serotype == "", "-", Serotype),
    Selected = Experiment_Accession %in% selected_ids
  )

# ============================================================
# DEFINE MAJOR ST / MAJOR SEROTYPE
# ============================================================

top_st <- meta %>%
  filter(ST != "-", !is.na(ST)) %>%
  count(ST, sort = TRUE) %>%
  slice_head(n = top_n_st) %>%
  pull(ST)

top_serotype <- meta %>%
  filter(Serotype != "-", !is.na(Serotype)) %>%
  count(Serotype, sort = TRUE) %>%
  slice_head(n = top_n_serotype) %>%
  pull(Serotype)

meta <- meta %>%
  mutate(
    Major_ST = case_when(
      ST == "-" ~ "Unassigned",
      ST %in% top_st ~ paste0("ST", ST),
      TRUE ~ "Other ST"
    ),
    Major_Serotype = case_when(
      Serotype == "-" ~ "Other / untyped",
      Serotype %in% top_serotype ~ Serotype,
      TRUE ~ "Other / untyped"
    )
  )

# ============================================================
# LABEL MODE
# ============================================================

meta <- meta %>%
  mutate(
    PlotLabel = case_when(
      label_mode == "accession" ~ Experiment_Accession,
      label_mode == "both" ~ paste0(Master_ID, "|", Experiment_Accession),
      TRUE ~ Master_ID
    ),
    HighlightLabel = case_when(
      Selected & ST != "-" & Serotype != "-" ~ paste0(Master_ID, " | ST", ST, " | ", Serotype),
      Selected & ST != "-" ~ paste0(Master_ID, " | ST", ST),
      Selected ~ Master_ID,
      TRUE ~ NA_character_
    )
  )

# ============================================================
# COLORS
# ============================================================

phylogroup_levels <- c("A", "B1", "B2", "C", "cladeI", "D", "E", "F", "G")
phylogroup_cols <- c(
  A       = "#E76F51",
  B1      = "#D9950F",
  B2      = "#9AA700",
  C       = "#2FB47C",
  cladeI  = "#7A7A7A",
  D       = "#3A86FF",
  E       = "#22A7F0",
  F       = "#B388EB",
  G       = "#C05ACD"
)

meta$Phylogroup <- factor(meta$Phylogroup, levels = phylogroup_levels)

clinical_levels <- c("Bloodstream/invasive", "Intestinal carriage")
clinical_shapes <- c(
  "Bloodstream/invasive" = 16,
  "Intestinal carriage"  = 17
)

st_levels <- meta %>%
  pull(Major_ST) %>%
  unique()

sero_levels <- meta %>%
  pull(Major_Serotype) %>%
  unique()

st_cols <- make_named_palette(
  st_levels,
  special_cols = list(
    "Other ST"   = "#DDDDDD",
    "Unassigned" = "#999999"
  )
)

sero_cols <- make_named_palette(
  sero_levels,
  special_cols = list(
    "Other / untyped" = "#E5E5E5"
  )
)

meta$Major_ST <- factor(meta$Major_ST, levels = names(st_cols))
meta$Major_Serotype <- factor(meta$Major_Serotype, levels = names(sero_cols))
meta$Analysis_Group <- factor(meta$Analysis_Group, levels = clinical_levels)

# ============================================================
# BUILD TREE DATA
# ============================================================

p0 <- ggtree(
  tree,
  layout = "fan",
  open.angle = open_angle,
  size = 0.28,
  color = "grey20"
)

tree_data <- p0$data

tip_df <- tree_data %>%
  filter(isTip) %>%
  select(label, x, y, angle, isTip)

tips <- tip_df %>%
  left_join(meta, by = c("label" = "Experiment_Accession"))

# sanity check
if (nrow(tips) != length(tree$tip.label)) {
  stop("Tip metadata merge failed.")
}

# ============================================================
# FIND STRICTLY MONOPHYLETIC PHYLOGROUPS FOR HIGHLIGHT
# ============================================================

mono_clades <- find_monophyletic_phylogroups(tree, meta, min_n = 3)

# ============================================================
# BASE PLOT
# ============================================================

p <- p0

# subtle phylogroup highlights (only if strictly monophyletic)
if (nrow(mono_clades) > 0) {
  for (i in seq_len(nrow(mono_clades))) {
    grp <- as.character(mono_clades$Phylogroup[i])
    node_i <- mono_clades$node[i]

    p <- p + geom_hilight(
      node = node_i,
      fill = phylogroup_cols[grp],
      alpha = 0.10,
      extend = 0.03
    )
  }
}

# tip points
p <- p +
  geom_tippoint(
    data = tips,
    aes(color = Phylogroup, shape = Analysis_Group),
    size = 1.25,
    alpha = 0.95,
    stroke = 0.15
  )

# ALL labels (shorter labels to reduce overlap)
p <- p +
  geom_tiplab2(
    data = tips,
    aes(label = PlotLabel),
    size = tip_label_size,
    offset = tip_offset,
    align = FALSE,
    linesize = 0,
    color = "grey15"
  )

# highlighted selected isolates
if (any(tips$Selected, na.rm = TRUE)) {
  p <- p +
    geom_tiplab2(
      data = tips %>% filter(Selected),
      aes(label = HighlightLabel),
      size = highlight_size,
      offset = tip_offset + 0.18,
      fontface = "bold",
      color = "black",
      align = FALSE,
      linesize = 0
    )
}

# ============================================================
# OUTER TRACKS
# ============================================================

# inner of the outer rings = major ST
p <- p +
  ggnewscale::new_scale_fill() +
  geom_fruit(
    data = tips,
    geom = geom_tile,
    mapping = aes(y = label, x = 1, fill = Major_ST),
    offset = 0.03,
    pwidth = 0.065,
    color = "white",
    size = 0.05
  ) +
  scale_fill_manual(
    values = st_cols,
    name = "Major sequence type",
    drop = FALSE
  )

# outermost = major serotype
p <- p +
  ggnewscale::new_scale_fill() +
  geom_fruit(
    data = tips,
    geom = geom_tile,
    mapping = aes(y = label, x = 1, fill = Major_Serotype),
    offset = 0.015,
    pwidth = 0.065,
    color = "white",
    size = 0.05
  ) +
  scale_fill_manual(
    values = sero_cols,
    name = "Major serotype",
    drop = FALSE
  )

# ============================================================
# TITLES / THEME / GUIDES
# ============================================================

p <- p +
  scale_color_manual(
    values = phylogroup_cols,
    name = "Phylogroup",
    drop = FALSE
  ) +
  scale_shape_manual(
    values = clinical_shapes,
    name = "Clinical group",
    drop = FALSE
  ) +
  labs(
    title = "Core-genome phylogeny of 189 Escherichia coli isolates",
    subtitle = "Panaroo core-genome alignment | IQ-TREE maximum-likelihood phylogeny",
    caption = paste(
      "Tip labels use", ifelse(label_mode == "master_id", "Master_ID", label_mode),
      "to reduce overlap.",
      "Colored sectors indicate strictly monophyletic phylogroups.",
      "Outer tracks show major sequence type and major serotype."
    )
  ) +
  theme_void() +
  theme(
    plot.title = element_text(size = 22, face = "bold", hjust = 0),
    plot.subtitle = element_text(size = 11.5, hjust = 0, colour = "grey25"),
    plot.caption = element_text(size = 9, hjust = 0, colour = "grey35"),
    legend.position = "right",
    legend.box = "vertical",
    legend.title = element_text(size = 12, face = "bold"),
    legend.text = element_text(size = 8.5),
    plot.margin = margin(12, 135, 18, 12)
  ) +
  guides(
    fill = guide_legend(order = 1, override.aes = list(color = NA)),
    color = guide_legend(order = 2, override.aes = list(size = 3)),
    shape = guide_legend(order = 3),
    `fill_ggnewscale_1` = guide_legend(order = 4),
    `fill_ggnewscale_2` = guide_legend(order = 1)
  )

# ============================================================
# EXPORT
# ============================================================

ggsave(
  filename = png_file,
  plot = p,
  width = plot_width,
  height = plot_height,
  dpi = plot_dpi,
  bg = "white",
  limitsize = FALSE
)

ggsave(
  filename = pdf_file,
  plot = p,
  width = plot_width,
  height = plot_height,
  bg = "white",
  limitsize = FALSE
)

cat("Saved:\n")
cat(" -", normalizePath(png_file), "\n")
cat(" -", normalizePath(pdf_file), "\n")
