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
  "~/THESIS_WGS/00_metadata/core_genome_phylogeny_MAIN_FINAL"
))

top_n_st <- as.integer(get_arg("--top_n_st", 8))
top_n_serotype <- as.integer(get_arg("--top_n_serotype", 6))
open_angle <- as.numeric(get_arg("--open_angle", 28))
tip_label_size <- as.numeric(get_arg("--tip_label_size", 1.05))
plot_width <- as.numeric(get_arg("--width", 18))
plot_height <- as.numeric(get_arg("--height", 18))
dpi <- as.numeric(get_arg("--dpi", 450))

# ============================================================
# READ TREE + METADATA
# ============================================================

tree <- read.tree(tree_file)
tree <- ladderize(tree)

meta_raw <- read_tsv(meta_file, show_col_types = FALSE) %>%
  mutate(
    Experiment_Accession = as.character(Experiment_Accession),
    Master_ID = as.character(Master_ID),
    Analysis_Group = as.character(Analysis_Group),
    Phylogroup = as.character(Phylogroup),
    ST = as.character(ST),
    Serotype = as.character(Serotype)
  )

required_cols <- c(
  "Experiment_Accession",
  "Master_ID",
  "Analysis_Group",
  "Phylogroup",
  "ST",
  "Serotype"
)

missing_cols <- setdiff(required_cols, names(meta_raw))

if (length(missing_cols) > 0) {
  stop("Missing metadata columns: ", paste(missing_cols, collapse = ", "))
}

if (
  length(tree$tip.label) != nrow(meta_raw) ||
  !setequal(tree$tip.label, meta_raw$Experiment_Accession)
) {
  stop("Tree tips and metadata do not match.")
}

# ============================================================
# MAJOR ST / SEROTYPE
# ============================================================

top_st <- meta_raw %>%
  filter(!is.na(ST), ST != "", ST != "-") %>%
  count(ST, sort = TRUE) %>%
  slice_head(n = top_n_st) %>%
  pull(ST)

top_serotype <- meta_raw %>%
  filter(!is.na(Serotype), Serotype != "", Serotype != "-") %>%
  count(Serotype, sort = TRUE) %>%
  slice_head(n = top_n_serotype) %>%
  pull(Serotype)

meta <- meta_raw %>%
  transmute(
    label = Experiment_Accession,
    Master_ID = ifelse(is.na(Master_ID) | Master_ID == "", Experiment_Accession, Master_ID),
    Analysis_Group = Analysis_Group,
    Phylogroup = Phylogroup,
    ST = ifelse(is.na(ST) | ST == "", "-", ST),
    Serotype = ifelse(is.na(Serotype) | Serotype == "", "-", Serotype),
    Major_ST = case_when(
      ST %in% top_st ~ paste0("ST", ST),
      ST == "-" ~ "Unassigned",
      TRUE ~ "Other ST"
    ),
    Major_Serotype = case_when(
      Serotype %in% top_serotype ~ Serotype,
      TRUE ~ "Other / untyped"
    )
  ) %>%
  mutate(Main_Label = Master_ID)

# ============================================================
# COLOR PALETTES
# ============================================================

phylo_order <- c("A", "B1", "B2", "C", "cladeI", "D", "E", "F", "G")

phylo_cols <- c(
  "A"      = "#D95F59",
  "B1"     = "#E39A26",
  "B2"     = "#8FA43A",
  "C"      = "#43A86B",
  "cladeI" = "#1FA89C",
  "D"      = "#2D9FC7",
  "E"      = "#587BC8",
  "F"      = "#9567C7",
  "G"      = "#C7599B"
)

unexpected_phy <- setdiff(unique(meta$Phylogroup), names(phylo_cols))
if (length(unexpected_phy) > 0) {
  extra <- hue_pal()(length(unexpected_phy))
  names(extra) <- unexpected_phy
  phylo_cols <- c(phylo_cols, extra)
}

clinical_shapes <- c(
  "Bloodstream/invasive" = 21,
  "Intestinal carriage" = 24
)

# Outer ring = ST: warm / saturated colours.
st_base <- c(
  "#C43C35", "#E76F2E", "#E9A23B", "#B48521",
  "#A23B72", "#C55AA5", "#7D4E9E", "#935116"
)
if (length(top_st) > length(st_base)) {
  st_base <- hue_pal(h = c(5, 350), c = 95, l = 55)(length(top_st))
} else {
  st_base <- st_base[seq_along(top_st)]
}
names(st_base) <- paste0("ST", top_st)

st_cols <- c(
  st_base,
  "Other ST" = "#D8D8D8",
  "Unassigned" = "#777777"
)

# Inner ring = serotype: cool colours.
sero_base <- c(
  "#1D91C0", "#41B6C4", "#7FCDBB",
  "#5E7CE2", "#8C6BB1", "#4F6D7A"
)
if (length(top_serotype) > length(sero_base)) {
  sero_base <- hue_pal(h = c(170, 280), c = 65, l = 63)(length(top_serotype))
} else {
  sero_base <- sero_base[seq_along(top_serotype)]
}
names(sero_base) <- top_serotype

sero_cols <- c(
  sero_base,
  "Other / untyped" = "#ECECEC"
)

# ============================================================
# TREE HELPERS
# ============================================================

get_descendant_tips <- function(tree_obj, node_id) {
  edge <- tree_obj$edge
  ntip <- length(tree_obj$tip.label)
  children <- split(edge[, 2], edge[, 1])

  walk <- function(n) {
    if (n <= ntip) return(n)
    ch <- children[[as.character(n)]]
    if (is.null(ch)) return(integer(0))
    unlist(lapply(ch, walk), use.names = FALSE)
  }

  sort(unique(walk(node_id)))
}

node_phylogroup <- function(tree_obj, node_id, meta_obj) {
  desc_idx <- get_descendant_tips(tree_obj, node_id)
  desc_labels <- tree_obj$tip.label[desc_idx]
  groups <- unique(meta_obj$Phylogroup[match(desc_labels, meta_obj$label)])
  groups <- groups[!is.na(groups)]
  if (length(groups) == 1) groups[[1]] else NA_character_
}

# Maximal pure clades provide coloured blocks for every phylogroup
# without forcing non-monophyletic tips into a misleading single sector.
find_maximal_pure_clades <- function(tree_obj, meta_obj) {
  ntip <- length(tree_obj$tip.label)
  internal_nodes <- seq.int(ntip + 1, ntip + tree_obj$Nnode)
  edge <- tree_obj$edge
  parent_lookup <- setNames(edge[, 1], edge[, 2])
  rows <- list()

  for (node in internal_nodes) {
    pg <- node_phylogroup(tree_obj, node, meta_obj)
    if (is.na(pg)) next

    parent <- parent_lookup[[as.character(node)]]
    parent_pg <- NA_character_

    if (!is.null(parent) && !is.na(parent) && parent > ntip) {
      parent_pg <- node_phylogroup(tree_obj, parent, meta_obj)
    }

    if (is.na(parent_pg) || parent_pg != pg) {
      n_desc <- length(get_descendant_tips(tree_obj, node))
      if (n_desc >= 2) {
        rows[[length(rows) + 1]] <- data.frame(
          node = node,
          Phylogroup = pg,
          n = n_desc,
          stringsAsFactors = FALSE
        )
      }
    }
  }

  if (length(rows) == 0) {
    return(data.frame(node = integer(), Phylogroup = character(), n = integer()))
  }

  bind_rows(rows)
}

pure_clades <- find_maximal_pure_clades(tree, meta)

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

# Stronger background blocks.
if (nrow(pure_clades) > 0) {
  for (i in seq_len(nrow(pure_clades))) {
    pg <- pure_clades$Phylogroup[i]
    p <- p + geom_hilight(
      node = pure_clades$node[i],
      fill = phylo_cols[[pg]],
      alpha = 0.14,
      extend = 0.012
    )
  }
}

# Attach metadata once.
p <- p %<+% meta

# ============================================================
# TIP SYMBOLS
# ============================================================

p <- p +
  geom_tippoint(
    aes(fill = Phylogroup, shape = Analysis_Group),
    size = 1.45,
    stroke = 0.22,
    color = "#202020"
  ) +
  scale_fill_manual(
    name = "Phylogroup",
    values = phylo_cols,
    breaks = intersect(phylo_order, unique(meta$Phylogroup)),
    drop = FALSE
  ) +
  scale_shape_manual(
    name = "Clinical group",
    values = clinical_shapes,
    drop = FALSE
  )

# ============================================================
# TIP LABELS
# All isolates are labelled exactly once.
# Alternating radial offsets reduce overlap, including outliers.
# ============================================================

tip_df <- p$data %>%
  filter(isTip) %>%
  arrange(y)

tree_xmax <- max(tip_df$x, na.rm = TRUE)
offset_near <- tree_xmax * 0.018
offset_far  <- tree_xmax * 0.052

tip_df <- tip_df %>%
  mutate(
    Label_Order = row_number(),
    Label_Offset = ifelse(Label_Order %% 2 == 0, offset_near, offset_far),
    label_x = x + Label_Offset,
    label_angle = ifelse(angle > 90 & angle < 270, angle + 180, angle),
    label_hjust = ifelse(angle > 90 & angle < 270, 1, 0)
  )

p <- p +
  geom_text(
    data = tip_df,
    aes(
      x = label_x,
      y = y,
      label = Main_Label,
      angle = label_angle,
      hjust = label_hjust
    ),
    inherit.aes = FALSE,
    size = tip_label_size,
    color = "#151515",
    check_overlap = FALSE
  )

# ============================================================
# PHYLOGROUP LABELS
# Move labels inward so they sit close to the coloured block,
# away from the annotation rings.
# ============================================================

group_positions <- p$data %>%
  filter(isTip, !is.na(Phylogroup)) %>%
  group_by(Phylogroup) %>%
  summarise(
    y = median(y),
    max_x = max(x),
    .groups = "drop"
  ) %>%
  mutate(
    x = pmax(
      tree_xmax * 0.58,
      pmin(max_x * 0.78, tree_xmax * 0.72)
    ),
    Display = ifelse(Phylogroup == "cladeI", "Clade I", Phylogroup)
  )

p <- p +
  geom_label(
    data = group_positions,
    aes(x = x, y = y, label = Display),
    inherit.aes = FALSE,
    size = 3.1,
    fontface = "bold",
    label.size = 0,
    fill = alpha("white", 0.78),
    color = "#222222",
    label.padding = unit(0.10, "lines"),
    label.r = unit(0.08, "lines")
  )

# ============================================================
# INNER RING = MAJOR SEROTYPE
# ============================================================

sero_track <- data.frame(
  Major_Serotype = meta$Major_Serotype,
  row.names = meta$label
)

p <- p + ggnewscale::new_scale_fill()

p <- gheatmap(
  p,
  sero_track,
  offset = tree_xmax * 0.012,
  width = 0.050,
  colnames = FALSE,
  color = NA
) +
  scale_fill_manual(
    name = "Major serotype",
    values = sero_cols,
    na.value = "#ECECEC"
  )

# ============================================================
# OUTER RING = MAJOR SEQUENCE TYPE
# ============================================================

st_track <- data.frame(
  Major_ST = meta$Major_ST,
  row.names = meta$label
)

p <- p + ggnewscale::new_scale_fill()

p <- gheatmap(
  p,
  st_track,
  offset = tree_xmax * 0.003,
  width = 0.060,
  colnames = FALSE,
  color = NA
) +
  scale_fill_manual(
    name = "Major sequence type",
    values = st_cols,
    na.value = "#D8D8D8"
  )

# ============================================================
# FINAL THEME — NO TITLE / SUBTITLE / CAPTION
# ============================================================

p <- p +
  theme(
    legend.position = "right",
    legend.box = "vertical",
    legend.justification = "center",
    legend.title = element_text(face = "bold", size = 10),
    legend.text = element_text(size = 8.1),
    legend.key.size = unit(0.34, "cm"),
    legend.spacing.y = unit(0.035, "cm"),
    legend.box.spacing = unit(0.02, "cm"),
    legend.box.margin = margin(0, 0, 0, -6),
    plot.margin = margin(6, 4, 6, 6)
  )

# ============================================================
# SAVE
# ============================================================

png_file <- paste0(out_prefix, ".png")
pdf_file <- paste0(out_prefix, ".pdf")

ggsave(
  png_file,
  p,
  width = plot_width,
  height = plot_height,
  dpi = dpi,
  bg = "white",
  limitsize = FALSE
)

ggsave(
  pdf_file,
  p,
  width = plot_width,
  height = plot_height,
  bg = "white",
  limitsize = FALSE
)

cat("\n============================================\n")
cat("MAIN PHYLOGENY COMPLETE\n")
cat("============================================\n")
cat("\nInner ring : Major serotype\n")
cat("Outer ring : Major sequence type\n")
cat("\nPNG:\n", png_file, "\n")
cat("\nPDF:\n", pdf_file, "\n")
