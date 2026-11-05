#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(ape)
  library(cowplot)
  library(scales)
})

ROOT <- path.expand("~/THESIS_WGS")

class_file <- file.path(
  ROOT, "22_virulencefinder_189", "consolidated",
  "virulence_molecular_classification_189.tsv"
)
tree_meta_file <- file.path(ROOT, "00_metadata", "tree_annotation_189.tsv")
tree_file <- file.path(
  ROOT, "19_pangenome_189", "bactopia-runs",
  "pangenome-20261007-212807", "core-genome.treefile"
)
outdir <- file.path(ROOT, "22_virulencefinder_189", "figures")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

out_pdf <- file.path(outdir, "Figure_virulence_architecture_189_v3.pdf")
out_png <- file.path(outdir, "Figure_virulence_architecture_189_v3.png")

dat <- read_tsv(class_file, show_col_types = FALSE)
meta <- read_tsv(tree_meta_file, show_col_types = FALSE)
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
marker_order <- unname(marker_map)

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

present_groups <- unique(dat$Analysis_Group)
if (all(c("Bloodstream/invasive", "Intestinal carriage") %in% present_groups)) {
  group_levels <- c("Bloodstream/invasive", "Intestinal carriage")
} else if (all(c("Bloodstream/Invasive", "Intestinal carriage") %in% present_groups)) {
  group_levels <- c("Bloodstream/Invasive", "Intestinal carriage")
} else if (all(c("Bloodstream", "Carriage") %in% present_groups)) {
  group_levels <- c("Bloodstream", "Carriage")
} else {
  group_levels <- present_groups
}

long_markers <- dat %>%
  select(
    Experiment_Accession, Analysis_Group, Phylogroup,
    all_of(names(marker_map))
  ) %>%
  pivot_longer(
    cols = all_of(names(marker_map)),
    names_to = "marker_col",
    values_to = "present"
  ) %>%
  mutate(
    Marker = factor(marker_map[marker_col], levels = marker_order),
    present = as.integer(present)
  )

# ------------------------------------------------------------
# Panel A
# ------------------------------------------------------------

prev <- long_markers %>%
  group_by(Analysis_Group, Marker) %>%
  summarise(
    n_positive = sum(present == 1, na.rm = TRUE),
    N = n(),
    prevalence = n_positive / N,
    .groups = "drop"
  ) %>%
  mutate(Analysis_Group = factor(Analysis_Group, levels = group_levels))

pA <- ggplot(prev, aes(Marker, prevalence, fill = Analysis_Group)) +
  geom_col(position = position_dodge(width = 0.78), width = 0.68) +
  geom_text(
    aes(label = paste0(n_positive, "/", N), group = Analysis_Group),
    position = position_dodge(width = 0.78),
    vjust = -0.25,
    size = 2.2
  ) +
  scale_fill_manual(values = collection_palette, drop = FALSE) +
  scale_y_continuous(
    labels = percent_format(accuracy = 1),
    breaks = seq(0, 1, 0.25),
    limits = c(0, 1.04),
    expand = expansion(mult = c(0, 0.01))
  ) +
  labs(x = NULL, y = "Prevalence", fill = NULL) +
  theme_classic(base_size = 9.5) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
    legend.position = "top",
    legend.justification = "center",
    legend.key.size = grid::unit(0.42, "cm"),
    plot.margin = margin(6, 4, 4, 4)
  )

# ------------------------------------------------------------
# Panel B
# ------------------------------------------------------------

dat_plot <- dat %>%
  mutate(Analysis_Group = factor(Analysis_Group, levels = group_levels))

pB <- ggplot(
  dat_plot,
  aes(Analysis_Group, VirulenceFinder_distinct_gene_count, fill = Analysis_Group)
) +
  geom_violin(trim = FALSE, alpha = 0.30, color = "grey35", linewidth = 0.35) +
  geom_boxplot(width = 0.18, outlier.shape = NA, alpha = 0.78, linewidth = 0.35) +
  geom_jitter(width = 0.08, size = 0.85, alpha = 0.45) +
  scale_fill_manual(values = collection_palette, drop = FALSE) +
  labs(x = NULL, y = "Distinct virulence genes per isolate") +
  theme_classic(base_size = 9.5) +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 20, hjust = 1, size = 8.5),
    plot.margin = margin(6, 6, 4, 6)
  )

# ------------------------------------------------------------
# Panel C heatmap ordered by phylogeny
# ------------------------------------------------------------

tip_order <- tr$tip.label
tip_order <- tip_order[tip_order %in% dat$Experiment_Accession]
if (length(tip_order) < 180) {
  stop("Too few tree tips matched public accessions: ", length(tip_order))
}

heat <- long_markers %>%
  filter(Experiment_Accession %in% tip_order) %>%
  mutate(
    Experiment_Accession = factor(Experiment_Accession, levels = tip_order),
    Marker = factor(as.character(Marker), levels = rev(marker_order))
  )

pHeat <- ggplot(
  heat,
  aes(Experiment_Accession, Marker, fill = factor(present))
) +
  geom_tile(linewidth = 0.08, color = "grey90") +
  scale_fill_manual(
    values = c("0" = "white", "1" = "black"),
    labels = c("Absent", "Present"),
    name = NULL
  ) +
  labs(
    x = "Isolates ordered by core-genome phylogeny",
    y = NULL
  ) +
  theme_minimal(base_size = 9) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.text.y = element_text(size = 8),
    legend.position = "top",
    legend.justification = "left",
    legend.key.size = grid::unit(0.36, "cm"),
    plot.margin = margin(1, 4, 2, 4)
  )

ann <- dat %>%
  filter(Experiment_Accession %in% tip_order) %>%
  select(Experiment_Accession, Analysis_Group, Phylogroup) %>%
  mutate(
    Experiment_Accession = factor(Experiment_Accession, levels = tip_order)
  )

pPhy <- ggplot(ann, aes(Experiment_Accession, 1, fill = Phylogroup)) +
  geom_tile() +
  scale_fill_manual(values = phylo_palette, na.value = "grey85") +
  labs(y = NULL, x = NULL) +
  theme_void() +
  theme(
    legend.position = "none",
    plot.background = element_rect(fill = "white", color = NA),
    panel.background = element_rect(fill = "white", color = NA),
    plot.margin = margin(0, 4, 0, 4)
  )

pColl <- ggplot(ann, aes(Experiment_Accession, 1, fill = Analysis_Group)) +
  geom_tile() +
  scale_fill_manual(values = collection_palette, drop = FALSE) +
  labs(y = NULL, x = NULL) +
  theme_void() +
  theme(
    legend.position = "none",
    plot.background = element_rect(fill = "white", color = NA),
    panel.background = element_rect(fill = "white", color = NA),
    plot.margin = margin(0, 4, 0, 4)
  )

# left-hand labels for the two strips
strip_label_phy <- ggdraw() +
  draw_label("Phylogroup", x = 0.98, y = 0.5, hjust = 1, size = 8) +
  theme(plot.background = element_rect(fill = "white", color = NA))

strip_label_coll <- ggdraw() +
  draw_label("Collection", x = 0.98, y = 0.5, hjust = 1, size = 8) +
  theme(plot.background = element_rect(fill = "white", color = NA))

strip_block <- plot_grid(
  plot_grid(strip_label_phy, pPhy, nrow = 1, rel_widths = c(0.075, 0.925)),
  plot_grid(strip_label_coll, pColl, nrow = 1, rel_widths = c(0.075, 0.925)),
  ncol = 1,
  rel_heights = c(1, 1)
)

# robust manual legend plot on a white background
phy_levels <- names(phylo_palette)
legend_df <- data.frame(
  label = phy_levels,
  x = seq_along(phy_levels),
  y = 1
)

pPhyLegend <- ggplot(
  legend_df,
  aes(x = x, y = y, fill = label)
) +
  geom_tile(width = 0.55, height = 0.48) +
  geom_text(
    aes(label = label),
    y = 0.56,
    size = 2.6
  ) +
  scale_fill_manual(values = phylo_palette, guide = "none") +
  xlim(0.5, length(phy_levels) + 0.5) +
  ylim(0.35, 1.35) +
  annotate(
    "text",
    x = 0.5,
    y = 1.0,
    label = "Phylogroup:",
    hjust = 0,
    size = 2.7
  ) +
  theme_void() +
  theme(
    plot.background = element_rect(fill = "white", color = NA),
    panel.background = element_rect(fill = "white", color = NA),
    plot.margin = margin(0, 6, 0, 6)
  )

panelC <- plot_grid(
  strip_block,
  pHeat,
  pPhyLegend,
  ncol = 1,
  rel_heights = c(0.55, 6.15, 0.50)
)

top_panel <- plot_grid(
  pA, pB,
  nrow = 1,
  rel_widths = c(1.75, 0.85),
  labels = c("A", "B"),
  label_size = 13,
  label_fontface = "bold",
  label_x = c(0, 0)
)

final_plot <- plot_grid(
  top_panel,
  panelC,
  ncol = 1,
  rel_heights = c(1.0, 1.30),
  labels = c("", "C"),
  label_size = 13,
  label_fontface = "bold",
  label_x = 0
)

ggsave(
  out_pdf,
  final_plot,
  width = 14,
  height = 10.2,
  units = "in",
  device = cairo_pdf,
  bg = "white"
)

ggsave(
  out_png,
  final_plot,
  width = 14,
  height = 10.2,
  units = "in",
  dpi = 600,
  bg = "white"
)

cat("\nDONE\n")
cat("PDF:", out_pdf, "\n")
cat("PNG:", out_png, "\n")
