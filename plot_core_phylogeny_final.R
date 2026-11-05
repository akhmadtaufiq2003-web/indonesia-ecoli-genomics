#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ape)
  library(ggplot2)
  library(ggtree)
  library(ggnewscale)
  library(dplyr)
  library(readr)
  library(scales)
  library(grid)
})

# ============================================================
# ARGUMENTS
# ============================================================

args <- commandArgs(trailingOnly = TRUE)

get_arg <- function(flag, default = NULL) {
  i <- match(flag, args)
  if (is.na(i) || i == length(args)) return(default)
  args[i + 1]
}

tree_file <- path.expand(get_arg(
  "--tree",
  "~/THESIS_WGS/19_pangenome_189/bactopia-runs/pangenome-20261007-212807/core-genome.treefile"
))

meta_file <- path.expand(get_arg(
  "--meta",
  "~/THESIS_WGS/00_metadata/tree_annotation_189.tsv"
))

out_prefix <- path.expand(get_arg(
  "--out_prefix",
  "~/THESIS_WGS/00_metadata/core_genome_phylogeny_FINAL"
))

top_n_st <- as.integer(get_arg("--top_n_st", 8))
top_n_serotype <- as.integer(get_arg("--top_n_serotype", 6))
open_angle <- as.numeric(get_arg("--open_angle", 18))

# ============================================================
# READ DATA
# ============================================================

tree <- read.tree(tree_file)
tree <- ladderize(tree)

meta_raw <- read_tsv(
  meta_file,
  show_col_types = FALSE
) %>%
  mutate(
    Experiment_Accession = as.character(Experiment_Accession),
    Master_ID = as.character(Master_ID),
    Analysis_Group = as.character(Analysis_Group),
    Phylogroup = as.character(Phylogroup),
    ST = as.character(ST),
    Serotype = as.character(Serotype)
  )

stopifnot(
  length(tree$tip.label) == nrow(meta_raw),
  setequal(tree$tip.label, meta_raw$Experiment_Accession)
)

# ============================================================
# TOP ST
# ============================================================

top_st <- meta_raw %>%
  filter(
    !is.na(ST),
    ST != "",
    ST != "-"
  ) %>%
  count(ST, sort = TRUE) %>%
  slice_head(n = top_n_st) %>%
  pull(ST)

# ============================================================
# TOP SEROTYPE
# ============================================================

top_serotype <- meta_raw %>%
  filter(
    !is.na(Serotype),
    Serotype != "",
    Serotype != "-"
  ) %>%
  count(Serotype, sort = TRUE) %>%
  slice_head(n = top_n_serotype) %>%
  pull(Serotype)

# ============================================================
# CLEAN METADATA
# IMPORTANT: label is the FIRST column for ggtree attachment
# ============================================================

meta <- meta_raw %>%
  transmute(
    label = Experiment_Accession,
    Master_ID = Master_ID,
    Analysis_Group = Analysis_Group,
    Phylogroup = Phylogroup,
    ST = ST,
    Serotype = Serotype,

    Major_ST = case_when(
      ST %in% top_st ~ paste0("ST", ST),
      ST == "-" | ST == "" | is.na(ST) ~ "Unassigned",
      TRUE ~ "Other ST"
    ),

    Major_Serotype = case_when(
      Serotype %in% top_serotype ~ Serotype,
      TRUE ~ "Other / untyped"
    )
  )

# ============================================================
# COLORS
# ============================================================

phylo_cols <- c(
  "A"      = "#E76F51",
  "B1"     = "#E9A23B",
  "B2"     = "#A3A832",
  "C"      = "#52B86B",
  "D"      = "#36A6C8",
  "E"      = "#608CD3",
  "F"      = "#9C6BCD",
  "G"      = "#D765A4",
  "cladeI" = "#777777"
)

unknown_phy <- setdiff(
  unique(meta$Phylogroup),
  names(phylo_cols)
)

if (length(unknown_phy) > 0) {
  extra <- hue_pal()(length(unknown_phy))
  names(extra) <- unknown_phy
  phylo_cols <- c(phylo_cols, extra)
}

clinical_shapes <- c(
  "Bloodstream/invasive" = 21,
  "Intestinal carriage" = 24
)

# ============================================================
# ST PALETTE
# ============================================================

st_main <- paste0("ST", top_st)

st_cols_main <- hue_pal(
  h = c(25, 300),
  c = 75,
  l = 58
)(length(st_main))

names(st_cols_main) <- st_main

st_cols <- c(
  st_cols_main,
  "Other ST" = "#E3E3E3",
  "Unassigned" = "#909090"
)

# ============================================================
# SEROTYPE PALETTE
# ============================================================

sero_cols_main <- hue_pal(
  h = c(170, 20),
  c = 55,
  l = 70
)(length(top_serotype))

names(sero_cols_main) <- top_serotype

sero_cols <- c(
  sero_cols_main,
  "Other / untyped" = "#ECECEC"
)

# ============================================================
# STRICTLY MONOPHYLETIC PHYLOGROUPS
# ============================================================

get_descendant_tips <- function(tree_obj, node_id) {

  edge <- tree_obj$edge
  ntip <- length(tree_obj$tip.label)

  children <- split(edge[,2], edge[,1])

  walk <- function(n) {

    if (n <= ntip) return(n)

    ch <- children[[as.character(n)]]

    if (is.null(ch)) {
      return(integer(0))
    }

    unlist(
      lapply(ch, walk),
      use.names = FALSE
    )
  }

  sort(unique(walk(node_id)))
}

find_monophyletic_node <- function(tree_obj, tips) {

  if (length(tips) < 2) {
    return(NA_integer_)
  }

  node <- getMRCA(tree_obj, tips)

  if (is.null(node) || is.na(node)) {
    return(NA_integer_)
  }

  descendants <- get_descendant_tips(
    tree_obj,
    node
  )

  expected <- sort(
    match(
      tips,
      tree_obj$tip.label
    )
  )

  if (identical(descendants, expected)) {
    return(node)
  }

  NA_integer_
}

phy_nodes <- list()

for (pg in unique(meta$Phylogroup)) {

  tips <- meta$label[
    meta$Phylogroup == pg
  ]

  node <- find_monophyletic_node(
    tree,
    tips
  )

  if (!is.na(node)) {
    phy_nodes[[pg]] <- node
  }
}

cat("\nMonophyletic phylogroups:\n")
print(names(phy_nodes))

# ============================================================
# BASE TREE
# ============================================================

p <- ggtree(
  tree,
  layout = "fan",
  open.angle = open_angle,
  linewidth = 0.30,
  color = "#333333"
)

# ============================================================
# CLADE BACKGROUND
# ============================================================

for (pg in names(phy_nodes)) {

  p <- p +
    geom_hilight(
      node = phy_nodes[[pg]],
      fill = phylo_cols[[pg]],
      alpha = 0.09,
      extend = 0.01
    )
}

# ============================================================
# ATTACH METADATA
# ============================================================

p <- p %<+% meta

# ============================================================
# TIP SYMBOLS
# ============================================================

p <- p +
  geom_tippoint(
    aes(
      shape = Analysis_Group,
      fill = Phylogroup
    ),
    size = 1.8,
    stroke = 0.25,
    color = "#222222"
  ) +

  scale_shape_manual(
    name = "Clinical group",
    values = clinical_shapes
  ) +

  scale_fill_manual(
    name = "Phylogroup",
    values = phylo_cols
  )

# ============================================================
# ALL SAMPLE LABELS
# ============================================================

p <- p +
  geom_tiplab(
    aes(label = Master_ID),
    size = 1.55,
    offset = 0.003,
    linesize = 0.18,
    align = FALSE,
    color = "#222222"
  )

# ============================================================
# ST RING
# ============================================================

st_track <- data.frame(
  Major_ST = meta$Major_ST,
  row.names = meta$label
)

p <- p +
  ggnewscale::new_scale_fill()

p <- gheatmap(
  p,
  st_track,
  offset = 0.025,
  width = 0.040,
  colnames = FALSE,
  color = NA
) +
  scale_fill_manual(
    name = "Major sequence type",
    values = st_cols,
    na.value = "#F0F0F0"
  )

# ============================================================
# SEROTYPE RING
# ============================================================

sero_track <- data.frame(
  Major_Serotype = meta$Major_Serotype,
  row.names = meta$label
)

p <- p +
  ggnewscale::new_scale_fill()

p <- gheatmap(
  p,
  sero_track,
  offset = 0.006,
  width = 0.035,
  colnames = FALSE,
  color = NA
) +
  scale_fill_manual(
    name = "Major serotype",
    values = sero_cols,
    na.value = "#F0F0F0"
  )

# ============================================================
# CLADE LABELS
# ============================================================

for (pg in names(phy_nodes)) {

  p <- p +
    geom_cladelab(
      node = phy_nodes[[pg]],
      label = pg,
      color = phylo_cols[[pg]],
      fontsize = 3.5,
      fontface = "bold",
      offset = 0.01,
      offset.text = 0.004,
      barsize = 0.35,
      align = TRUE
    )
}

# ============================================================
# FINAL THEME
# ============================================================

p <- p +
  labs(
    title = expression(
      "Core-genome phylogeny of 189 " *
      italic("Escherichia coli") *
      " isolates"
    ),

    subtitle =
      "Panaroo core-genome alignment | IQ-TREE maximum-likelihood phylogeny"
  ) +

  theme(
    legend.position = "right",

    legend.box = "vertical",

    legend.title = element_text(
      face = "bold",
      size = 10
    ),

    legend.text = element_text(
      size = 8
    ),

    legend.key.size = unit(
      0.42,
      "cm"
    ),

    plot.title = element_text(
      size = 17,
      face = "bold"
    ),

    plot.subtitle = element_text(
      size = 9.5,
      color = "#444444"
    ),

    plot.margin = margin(
      15,
      15,
      15,
      15
    )
  )

# ============================================================
# EXPORT
# ============================================================

png_file <- paste0(
  out_prefix,
  ".png"
)

pdf_file <- paste0(
  out_prefix,
  ".pdf"
)

ggsave(
  png_file,
  p,
  width = 20,
  height = 20,
  dpi = 400,
  bg = "white",
  limitsize = FALSE
)

ggsave(
  pdf_file,
  p,
  width = 20,
  height = 20,
  bg = "white",
  limitsize = FALSE
)

cat("\n=============================\n")
cat("DONE\n")
cat("=============================\n")

cat("\nPNG:\n")
cat(png_file, "\n")

cat("\nPDF:\n")
cat(pdf_file, "\n")
