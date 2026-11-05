#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ape)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(cowplot)
  library(ggtree)
})

ROOT <- path.expand("~/THESIS_WGS")

class_file <- file.path(
  ROOT, "22_virulencefinder_189", "consolidated",
  "virulence_molecular_classification_189.tsv"
)

meta_file <- file.path(
  ROOT, "00_metadata", "tree_annotation_189.tsv"
)

tree_file <- file.path(
  ROOT, "19_pangenome_189", "bactopia-runs",
  "pangenome-20261007-212807", "core-genome.treefile"
)

outdir <- file.path(
  ROOT, "22_virulencefinder_189", "figures"
)
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

out_pdf <- file.path(outdir, "Figure_virulence_architecture_189_v4_tree_heatmap.pdf")
out_png <- file.path(outdir, "Figure_virulence_architecture_189_v4_tree_heatmap.png")

dat <- read_tsv(class_file, show_col_types = FALSE)
meta <- read_tsv(meta_file, show_col_types = FALSE)
tr <- read.tree(tree_file)

dat <- dat %>%
  left_join(
    meta %>% select(
      Experiment_Accession,
      Phylogroup_meta = Phylogroup,
      ST_meta = ST
    ),
    by = "Experiment_Accession"
  ) %>%
  mutate(
    Phylogroup = ifelse(is.na(Phylogroup) | Phylogroup == "", Phylogroup_meta, Phylogroup),
    ST = ifelse(is.na(ST) | ST == "", ST_meta, ST)
  )

# ------------------------------------------------------------
# Palettes
# ------------------------------------------------------------

collection_palette <- c(
  "Bloodstream/invasive" = "#F8766D",
  "Bloodstream/Invasive" = "#F8766D",
  "Bloodstream" = "#F8766D",
  "Invasive" = "#F8766D",
  "Intestinal carriage" = "#00BFC4",
  "Intestinal Carriage" = "#00BFC4",
  "Carriage" = "#00BFC4"
)

phylo_palette <- c(
  "A" = "#E76F51",
  "B1" = "#F4A261",
  "B2" = "#9CA83A",
  "C" = "#52B788",
  "cladeI" = "#2A9D8F",
  "D" = "#3A86C8",
  "E" = "#5778C8",
  "F" = "#9B6DCA",
  "G" = "#D05C9D"
)

# ------------------------------------------------------------
# Curated virulence markers
# ------------------------------------------------------------

marker_map <- c(
  "papA_or_papC_present" = "papA/papC",
  "sfa_or_foc_present"   = "sfa/foc",
  "afa_or_dra_present"   = "afa/dra",
  "iutA_present"         = "iutA",
  "kpsMII_present"       = "kpsMII",
  "chuA_present"         = "chuA",
  "fyuA_present"         = "fyuA",
  "vat_present"          = "vat",
  "yfcV_present"         = "yfcV",
  "hlyF_present"         = "hlyF",
  "iss_present"          = "iss",
  "iroN_present"         = "iroN",
  "ompT_present"         = "ompT",
  "ibeA_present"         = "ibeA",
  "kpsMII_K1_present"    = "kpsMII_K1"
)

missing_cols <- setdiff(names(marker_map), colnames(dat))
if (length(missing_cols) > 0) {
  stop("Missing marker columns: ", paste(missing_cols, collapse = ", "))
}

# ------------------------------------------------------------
# Tree panel
# ------------------------------------------------------------

tree_tip_overlap <- intersect(tr$tip.label, dat$Experiment_Accession)
if (length(tree_tip_overlap) < 180) {
  stop("Tree tip labels matched only ", length(tree_tip_overlap), "/189 isolates.")
}

p_tree <- ggtree(tr, size = 0.28) +
  geom_tippoint(
    aes(color = Phylogroup),
    data = function(x) {
      x %>%
        left_join(
          dat %>% select(Experiment_Accession, Phylogroup),
          by = c("label" = "Experiment_Accession")
        )
    },
    size = 0.95,
    alpha = 0.90
  ) +
  scale_color_manual(
    values = phylo_palette,
    na.value = "grey70",
    guide = "none"
  ) +
  theme_tree2() +
  theme(
    plot.margin = margin(2, 10, 2, 2),
    axis.text.x = element_text(size = 7),
    axis.title.x = element_blank()
  )

# Major ST clade labels
major_sts <- c("ST131", "ST216", "ST48", "ST405", "ST38", "ST2690")

tree_dat <- p_tree$data

label_df <- list()

for (stx in major_sts) {
  tips <- dat %>%
    filter(ST == stx, Experiment_Accession %in% tr$tip.label) %>%
    pull(Experiment_Accession)

  if (length(tips) >= 3) {
    node <- getMRCA(tr, tips)
    if (!is.null(node) && !is.na(node)) {
      nd <- tree_dat %>% filter(node == !!node) %>% slice(1)
      if (nrow(nd) == 1) {
        label_df[[stx]] <- data.frame(
          node = node,
          x = nd$x,
          y = nd$y,
          label = paste0(stx, " (n=", length(tips), ")")
        )
      }
    }
  }
}

if (length(label_df) > 0) {
  label_df <- bind_rows(label_df)

  p_tree <- p_tree +
    geom_label(
      data = label_df,
      aes(x = x, y = y, label = label),
      inherit.aes = FALSE,
      size = 2.3,
      label.size = 0.15,
      fill = "white",
      alpha = 0.90,
      hjust = -0.05
    )
}

# ------------------------------------------------------------
# Extract actual y positions from plotted tree
# ------------------------------------------------------------

tip_positions <- p_tree$data %>%
  filter(isTip) %>%
  select(label, y) %>%
  rename(Experiment_Accession = label)

dat_y <- dat %>%
  inner_join(tip_positions, by = "Experiment_Accession")

# ------------------------------------------------------------
# Annotation strips
# ------------------------------------------------------------

strip_width <- 0.85

p_phy <- ggplot(
  dat_y,
  aes(x = 1, y = y, fill = Phylogroup)
) +
  geom_tile(width = strip_width, height = 1.0) +
  scale_fill_manual(values = phylo_palette, na.value = "grey85") +
  scale_y_continuous(expand = c(0, 0)) +
  scale_x_continuous(expand = c(0, 0)) +
  theme_void() +
  theme(
    legend.position = "none",
    plot.margin = margin(2, 1, 2, 1)
  )

p_coll <- ggplot(
  dat_y,
  aes(x = 1, y = y, fill = Analysis_Group)
) +
  geom_tile(width = strip_width, height = 1.0) +
  scale_fill_manual(values = collection_palette, drop = FALSE) +
  scale_y_continuous(expand = c(0, 0)) +
  scale_x_continuous(expand = c(0, 0)) +
  theme_void() +
  theme(
    legend.position = "none",
    plot.margin = margin(2, 1, 2, 1)
  )

# ------------------------------------------------------------
# Virulence heatmap aligned to tree y positions
# ------------------------------------------------------------

heat_long <- dat_y %>%
  select(
    Experiment_Accession,
    y,
    all_of(names(marker_map))
  ) %>%
  pivot_longer(
    cols = all_of(names(marker_map)),
    names_to = "marker_col",
    values_to = "present"
  ) %>%
  mutate(
    Marker = factor(
      marker_map[marker_col],
      levels = rev(unname(marker_map))
    ),
    present = as.integer(present)
  )

# We transpose the heatmap relative to v3:
# isolates vertically, markers horizontally.
# This directly aligns each isolate row with its tree tip.

p_heat <- ggplot(
  heat_long,
  aes(x = Marker, y = y, fill = factor(present))
) +
  geom_tile(
    width = 1.0,
    height = 1.0,
    linewidth = 0.06,
    color = "grey90"
  ) +
  scale_fill_manual(
    values = c("0" = "white", "1" = "black"),
    labels = c("Absent", "Present"),
    name = NULL
  ) +
  scale_y_continuous(expand = c(0, 0)) +
  labs(
    x = NULL,
    y = NULL
  ) +
  theme_minimal(base_size = 8.5) +
  theme(
    panel.grid = element_blank(),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      vjust = 1,
      size = 8
    ),
    legend.position = "top",
    legend.justification = "left",
    plot.margin = margin(2, 3, 2, 4)
  )

# ------------------------------------------------------------
# Small column headers for strips
# ------------------------------------------------------------

head_phy <- ggdraw() +
  draw_label(
    "Phylogroup",
    x = 0.5, y = 0.5,
    angle = 90,
    size = 7.5
  )

head_coll <- ggdraw() +
  draw_label(
    "Collection",
    x = 0.5, y = 0.5,
    angle = 90,
    size = 7.5
  )

strip_phy_panel <- plot_grid(
  head_phy,
  p_phy,
  ncol = 1,
  rel_heights = c(0.12, 0.88)
)

strip_coll_panel <- plot_grid(
  head_coll,
  p_coll,
  ncol = 1,
  rel_heights = c(0.12, 0.88)
)

# ------------------------------------------------------------
# Main combined panel
# ------------------------------------------------------------

combined <- plot_grid(
  p_tree,
  strip_phy_panel,
  strip_coll_panel,
  p_heat,
  nrow = 1,
  rel_widths = c(1.35, 0.11, 0.11, 1.45),
  align = "h",
  axis = "tb"
)

# ------------------------------------------------------------
# Bottom legend for phylogroup and collection
# ------------------------------------------------------------

phy_legend_df <- data.frame(
  Phylogroup = factor(names(phylo_palette), levels = names(phylo_palette)),
  x = seq_along(phylo_palette),
  y = 1
)

p_phy_legend <- ggplot(
  phy_legend_df,
  aes(x = x, y = y, fill = Phylogroup)
) +
  geom_tile(width = 0.55, height = 0.40) +
  geom_text(
    aes(label = Phylogroup),
    y = 0.55,
    size = 2.7
  ) +
  scale_fill_manual(values = phylo_palette, guide = "none") +
  xlim(0.5, length(phylo_palette) + 0.5) +
  ylim(0.35, 1.35) +
  theme_void()

coll_levels <- intersect(
  names(collection_palette),
  unique(dat$Analysis_Group)
)

coll_legend_df <- data.frame(
  Collection = factor(coll_levels, levels = coll_levels),
  x = seq_along(coll_levels),
  y = 1
)

p_coll_legend <- ggplot(
  coll_legend_df,
  aes(x = x, y = y, fill = Collection)
) +
  geom_tile(width = 0.55, height = 0.40) +
  geom_text(
    aes(label = Collection),
    y = 0.55,
    size = 2.7
  ) +
  scale_fill_manual(values = collection_palette, guide = "none") +
  xlim(0.5, max(2, length(coll_levels)) + 0.5) +
  ylim(0.35, 1.35) +
  theme_void()

legend_row <- plot_grid(
  p_phy_legend,
  p_coll_legend,
  nrow = 1,
  rel_widths = c(1.7, 1)
)

final_plot <- plot_grid(
  combined,
  legend_row,
  ncol = 1,
  rel_heights = c(1.0, 0.10),
  labels = c("C", ""),
  label_size = 13,
  label_fontface = "bold",
  label_x = 0
)

ggsave(
  out_pdf,
  final_plot,
  width = 15,
  height = 11,
  units = "in",
  device = cairo_pdf,
  bg = "white"
)

ggsave(
  out_png,
  final_plot,
  width = 15,
  height = 11,
  units = "in",
  dpi = 600,
  bg = "white"
)

cat("\nDONE\n")
cat("PDF:", out_pdf, "\n")
cat("PNG:", out_png, "\n")
