#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ape)
  library(ggplot2)
  library(ggtree)
  library(ggnewscale)
  library(dplyr)
  library(readr)
  library(tibble)
})

args <- commandArgs(trailingOnly = TRUE)

get_arg <- function(flag, default = NULL) {
  i <- match(flag, args)
  if (is.na(i) || i == length(args)) return(default)
  args[i + 1]
}

# =========================
# INPUT ARGUMENTS
# =========================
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
  "~/THESIS_WGS/00_metadata/core_genome_phylogeny_main_itolstyle_v12"
))

top_n_st <- as.integer(get_arg("--top_n_st", 8))
top_n_serotype <- as.integer(get_arg("--top_n_serotype", 6))
open_angle <- as.numeric(get_arg("--open_angle", 32))
tip_label_size <- as.numeric(get_arg("--tip_label_size", 1.85))
plot_width <- as.numeric(get_arg("--width", 18))
plot_height <- as.numeric(get_arg("--height", 18))
dpi <- as.numeric(get_arg("--dpi", 450))
suppress_d_quantile <- as.numeric(get_arg("--suppress_d_quantile", 0.40))

png_file <- paste0(out_prefix, ".png")
pdf_file <- paste0(out_prefix, ".pdf")

# =========================
# READ DATA
# =========================
tree <- read.tree(tree_file)

meta <- read_tsv(meta_file, show_col_types = FALSE) %>%
  rename(label = Experiment_Accession) %>%
  mutate(
    ST = as.character(ST),
    Serotype = as.character(Serotype),
    Phylogroup = as.character(Phylogroup),
    Analysis_Group = as.character(Analysis_Group)
  )

stopifnot(length(tree$tip.label) == nrow(meta))
stopifnot(setequal(tree$tip.label, meta$label))

meta <- meta %>%
  mutate(
    Analysis_Group = case_when(
      grepl("intestinal", Analysis_Group, ignore.case = TRUE) ~ "Intestinal carriage",
      TRUE ~ "Bloodstream/invasive"
    )
  )

# keep same order as tree
meta <- meta %>%
  mutate(label = factor(label, levels = tree$tip.label)) %>%
  arrange(label) %>%
  mutate(label = as.character(label))

# =========================
# MAJOR CATEGORIES
# =========================
top_st_values <- meta %>%
  filter(!is.na(ST), ST != "", ST != "-") %>%
  count(ST, sort = TRUE) %>%
  slice_head(n = top_n_st) %>%
  pull(ST)

top_sero_values <- meta %>%
  filter(!is.na(Serotype), Serotype != "", Serotype != "-") %>%
  count(Serotype, sort = TRUE) %>%
  slice_head(n = top_n_serotype) %>%
  pull(Serotype)

meta <- meta %>%
  mutate(
    Major_ST = case_when(
      is.na(ST) | ST == "" | ST == "-" ~ "Unassigned",
      ST %in% top_st_values ~ paste0("ST", ST),
      TRUE ~ "Other ST"
    ),
    Major_Serotype = case_when(
      is.na(Serotype) | Serotype == "" | Serotype == "-" ~ "Other / untyped",
      Serotype %in% top_sero_values ~ Serotype,
      TRUE ~ "Other / untyped"
    ),
    Phylogroup = case_when(
      Phylogroup %in% c("CladeI", "clade1", "Clade 1", "Clade I") ~ "cladeI",
      TRUE ~ Phylogroup
    )
  )

# =========================
# PALETTES
# =========================
phylo_levels <- c("A", "B1", "B2", "C", "cladeI", "D", "E", "F", "G")
phylo_pal <- c(
  A = "#E6C9C2",
  B1 = "#D9CFC5",
  B2 = "#D6D5BF",
  C = "#D2DED8",
  cladeI = "#D8E6EA",
  D = "#D5E0EA",
  E = "#DCE4F0",
  F = "#DDD7E6",
  G = "#E5DCE8"
)

st_levels <- c(
  "Other ST",
  paste0("ST", top_st_values),
  "Unassigned"
)
st_levels <- unique(st_levels)

st_base_pal <- c(
  "Other ST" = "#D9D9D9",
  "ST131" = "#8B0000",
  "ST216" = "#B22222",
  "ST48" = "#E66101",
  "ST405" = "#F46D43",
  "ST38" = "#D95F02",
  "ST2690" = "#C05A1A",
  "ST155" = "#E67300",
  "ST127" = "#F98E3D",
  "Unassigned" = "#7F7F7F"
)
st_pal <- st_base_pal[intersect(names(st_base_pal), st_levels)]
for (nm in setdiff(st_levels, names(st_pal))) {
  st_pal[nm] <- "#BDBDBD"
}
st_pal <- st_pal[st_levels]

sero_levels <- c(top_sero_values, "Other / untyped")
sero_levels <- unique(sero_levels)
sero_base_pal <- c(
  "O102:H6" = "#1F78B4",
  "O25:H4" = "#33A02C",
  "O88:H16" = "#66C2A5",
  "O154:H4" = "#8DD3C7",
  "O6:H31" = "#80B1D3",
  "O9:H11" = "#4F81BD",
  "O86:H18" = "#A6CEE3",
  "Other / untyped" = "#D9D9D9"
)
sero_pal <- sero_base_pal[intersect(names(sero_base_pal), sero_levels)]
for (nm in setdiff(sero_levels, names(sero_pal))) {
  sero_pal[nm] <- "#BFD3E6"
}
sero_pal <- sero_pal[sero_levels]

shape_pal <- c(
  "Bloodstream/invasive" = 1,
  "Intestinal carriage" = 2
)

# =========================
# TREE HELPERS
# =========================
make_children_lookup <- function(tree) {
  split(tree$edge[, 2], tree$edge[, 1])
}

get_descendants <- function(children_lookup, node) {
  kids <- children_lookup[[as.character(node)]]
  if (is.null(kids)) return(integer(0))
  out <- kids
  for (k in kids) {
    out <- c(out, get_descendants(children_lookup, k))
  }
  unique(out)
}

children_lookup <- make_children_lookup(tree)
ntip <- length(tree$tip.label)

get_monophyletic_node <- function(tree, labels_vec, children_lookup) {
  labels_vec <- intersect(labels_vec, tree$tip.label)
  if (length(labels_vec) < 2) return(NA_integer_)
  idx <- match(labels_vec, tree$tip.label)
  node <- getMRCA(tree, idx)
  if (is.null(node) || is.na(node)) return(NA_integer_)
  desc <- c(node, get_descendants(children_lookup, node))
  desc_tips <- desc[desc <= ntip]
  desc_labels <- tree$tip.label[desc_tips]
  if (setequal(desc_labels, labels_vec)) return(node)
  NA_integer_
}

highlight_df <- lapply(phylo_levels, function(pg) {
  tips <- meta %>% filter(Phylogroup == pg) %>% pull(label)
  node <- get_monophyletic_node(tree, tips, children_lookup)
  if (is.na(node)) return(NULL)
  data.frame(node = node, Phylogroup = pg)
}) %>%
  bind_rows()

# =========================
# BASE TREE
# =========================
p <- ggtree(
  tree,
  layout = "circular",
  open.angle = open_angle,
  size = 0.30
) %<+% meta

tree_xmax <- max(p$data$x, na.rm = TRUE)

# phylogroup shading (legend only; no text in plot)
if (nrow(highlight_df) > 0) {
  p <- p +
    geom_hilight(
      data = highlight_df,
      aes(node = node, fill = Phylogroup),
      alpha = 0.35,
      extend = 0.00,
      show.legend = TRUE
    ) +
    scale_fill_manual(
      name = "Phylogroup",
      values = phylo_pal[intersect(names(phylo_pal), unique(highlight_df$Phylogroup))],
      breaks = intersect(phylo_levels, unique(highlight_df$Phylogroup))
    )
}

# new scales for tip points etc
p <- p +
  ggnewscale::new_scale_color() +
  ggnewscale::new_scale_fill()

# tip coordinates
tip_df <- p$data %>%
  filter(isTip) %>%
  select(label, x, y, angle)

meta2 <- meta %>%
  left_join(tip_df, by = "label") %>%
  mutate(PlotLabel = label)

# suppress dense D outlier labels automatically
if (sum(meta2$Phylogroup == "D", na.rm = TRUE) > 0) {
  d_cut <- quantile(meta2$x[meta2$Phylogroup == "D"], probs = suppress_d_quantile, na.rm = TRUE)
  meta2 <- meta2 %>%
    mutate(
      PlotLabel = ifelse(Phylogroup == "D" & x <= d_cut, "", PlotLabel)
    )
}

# tip points
p <- p +
  geom_tippoint(
    data = meta2,
    aes(color = Phylogroup, shape = Analysis_Group),
    size = 1.45,
    stroke = 0.22,
    alpha = 0.95,
    show.legend = TRUE
  ) +
  scale_color_manual(
    values = phylo_pal,
    guide = "none"
  ) +
  scale_shape_manual(
    name = "Clinical group",
    values = shape_pal
  )

# tip labels (bigger, closer to tree)
p <- p +
  geom_tiplab(
    data = meta2 %>% filter(PlotLabel != ""),
    aes(label = PlotLabel),
    size = tip_label_size,
    align = FALSE,
    linetype = NA,
    offset = tree_xmax * 0.012,
    show.legend = FALSE
  )

# =========================
# INNER RING = SEROTYPE
# =========================
sero_track <- meta2 %>%
  select(label, Major_Serotype) %>%
  distinct() %>%
  column_to_rownames("label")

p <- gheatmap(
  p,
  sero_track,
  offset = tree_xmax * 0.028,
  width = 0.055,
  colnames = FALSE,
  color = "white"
) +
  scale_fill_manual(
    name = "Major serotype",
    values = sero_pal,
    breaks = sero_levels
  )

# =========================
# OUTER DOT RING = ST
# =========================
p <- p + ggnewscale::new_scale_fill()

tip_ring_df <- meta2 %>%
  mutate(x_dot = tree_xmax * 1.165)

p <- p +
  geom_point(
    data = tip_ring_df,
    aes(x = x_dot, y = y, fill = Major_ST),
    shape = 21,
    size = 1.55,
    stroke = 0.12,
    color = NA,
    show.legend = TRUE
  ) +
  scale_fill_manual(
    name = "Major sequence type",
    values = st_pal,
    breaks = st_levels
  )

# =========================
# THEME / LEGEND / LIMITS
# =========================
p <- p +
  theme_tree2() +
  theme(
    legend.position = c(0.04, 0.12),
    legend.justification = c(0, 0),
    legend.direction = "vertical",
    legend.box = "vertical",
    legend.title = element_text(size = 12, face = "bold"),
    legend.text = element_text(size = 10),
    plot.margin = margin(10, 10, 10, 10),
    plot.title = element_blank(),
    plot.subtitle = element_blank()
  ) +
  guides(
    fill = guide_legend(override.aes = list(alpha = 1)),
    shape = guide_legend(order = 1),
    color = "none"
  )

# increase plot breathing room but keep tree visually larger
p <- p + xlim(0, tree_xmax * 1.30)

# =========================
# SAVE
# =========================
ggsave(
  png_file,
  plot = p,
  width = plot_width,
  height = plot_height,
  dpi = dpi,
  limitsize = FALSE,
  bg = "white"
)

ggsave(
  pdf_file,
  plot = p,
  width = plot_width,
  height = plot_height,
  limitsize = FALSE,
  bg = "white"
)

cat("\n============================================\n")
cat("MAIN PHYLOGENY COMPLETE (v12)\n")
cat("============================================\n")
cat("Tree enlarged and moved closer to ring 1\n")
cat("Phylogroup labels removed from plot and moved to legend\n")
cat("Dense D outlier labels suppressed automatically\n")
cat("Inner ring : Major serotype\n")
cat("Outer dots : Major sequence type\n")
cat("\nPNG:\n ", png_file, "\n")
cat("\nPDF:\n ", pdf_file, "\n\n")
