#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ape)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(cowplot)
  library(ggtree)
  library(scales)
})

# ============================================================
# RESISTOME FIGURE — POLISHED v1
# 189 Indonesian E. coli genomes
#
# A: acquired/resistance determinant burden by collection
# B: selected AMR class prevalence by collection
# C: core-genome phylogeny + phylogroup/collection strips
#    + curated clinically informative AMR determinant heatmap
#
# Notes:
# - Ubiquitous/intrinsic determinants (acrF, emrD, blaEC, mdtM)
#   are intentionally excluded from the main heatmap.
# - BETA-LACTAM and EFFLUX are excluded from Panel B because
#   class-level prevalence is dominated by ubiquitous intrinsic
#   determinants and is less epidemiologically informative.
# - Major ST labels are shown only when the ST forms a sufficiently
#   coherent clade (MRCA purity >= 0.80).
# ============================================================

ROOT <- path.expand("~/THESIS_WGS")

HITS_FILE <- file.path(
  ROOT, "23_resistome_189",
  "amrfinderplus_AMR_hits_189_v2.tsv"
)

SUMMARY_FILE <- file.path(
  ROOT, "23_resistome_189",
  "amrfinderplus_AMR_isolate_summary_189_v2.tsv"
)

CLASS_FILE <- file.path(
  ROOT, "23_resistome_189", "exploratory_v1",
  "AMR_class_prevalence_by_collection.tsv"
)

META_FILE <- file.path(
  ROOT, "00_metadata",
  "tree_annotation_189.tsv"
)

TREE_FILE <- file.path(
  ROOT, "19_pangenome_189", "bactopia-runs",
  "pangenome-20261007-212807",
  "core-genome.treefile"
)

OUTDIR <- file.path(
  ROOT, "23_resistome_189", "figures"
)
dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)

OUT_PNG <- file.path(
  OUTDIR, "Figure_resistome_architecture_189_POLISHED_v1.png"
)

OUT_PDF <- file.path(
  OUTDIR, "Figure_resistome_architecture_189_POLISHED_v1.pdf"
)

OUT_GENE_AUDIT <- file.path(
  OUTDIR, "resistome_heatmap_gene_audit_v1.tsv"
)

OUT_ST_AUDIT <- file.path(
  OUTDIR, "resistome_major_ST_clade_audit_v1.tsv"
)

# ============================================================
# Read data
# ============================================================

hits <- read_tsv(
  HITS_FILE,
  show_col_types = FALSE
)

summ <- read_tsv(
  SUMMARY_FILE,
  show_col_types = FALSE
)

class_prev <- read_tsv(
  CLASS_FILE,
  show_col_types = FALSE
)

meta <- read_tsv(
  META_FILE,
  show_col_types = FALSE
)

tr <- read.tree(
  TREE_FILE
)

stopifnot(nrow(summ) == 189)

# Refresh metadata to ensure a single authoritative source
summ <- summ %>%
  select(
    -any_of(c(
      "Analysis_Group",
      "Phylogroup",
      "ST",
      "Serotype"
    ))
  ) %>%
  left_join(
    meta %>%
      select(
        Experiment_Accession,
        Analysis_Group,
        Phylogroup,
        ST,
        Serotype
      ),
    by = "Experiment_Accession"
  ) %>%
  mutate(
    ST_norm = toupper(trimws(as.character(ST))),
    ST_norm = gsub("^ST", "", ST_norm),
    ST_norm = gsub("\\.0$", "", ST_norm)
  )

# numeric burden variables
summ <- summ %>%
  mutate(
    AMR_total_hits = as.numeric(AMR_total_hits),
    AMR_distinct_gene_count = as.numeric(AMR_distinct_gene_count),
    AMR_distinct_class_count = as.numeric(AMR_distinct_class_count),
    AMR_distinct_subclass_count = as.numeric(AMR_distinct_subclass_count)
  )

# ============================================================
# Shared palettes / collection ordering
# ============================================================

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
  "A"      = "#E76F51",
  "B1"     = "#F4A261",
  "B2"     = "#9CA83A",
  "C"      = "#52B788",
  "cladeI" = "#2A9D8F",
  "D"      = "#3A86C8",
  "E"      = "#5778C8",
  "F"      = "#9B6DCA",
  "G"      = "#D05C9D"
)

present_groups <- unique(
  as.character(summ$Analysis_Group)
)

if (
  all(
    c(
      "Bloodstream/invasive",
      "Intestinal carriage"
    ) %in% present_groups
  )
) {
  group_levels <- c(
    "Bloodstream/invasive",
    "Intestinal carriage"
  )
} else if (
  all(
    c(
      "Bloodstream/Invasive",
      "Intestinal carriage"
    ) %in% present_groups
  )
) {
  group_levels <- c(
    "Bloodstream/Invasive",
    "Intestinal carriage"
  )
} else {
  group_levels <- present_groups
}

summ <- summ %>%
  mutate(
    Analysis_Group = factor(
      Analysis_Group,
      levels = group_levels
    )
  )

# ============================================================
# PANEL A — AMR determinant burden
# ============================================================

burden_medians <- summ %>%
  group_by(Analysis_Group) %>%
  summarise(
    median = median(
      AMR_distinct_gene_count,
      na.rm = TRUE
    ),
    .groups = "drop"
  )

pA <- ggplot(
  summ,
  aes(
    x = Analysis_Group,
    y = AMR_distinct_gene_count,
    fill = Analysis_Group
  )
) +
  geom_violin(
    trim = FALSE,
    alpha = 0.28,
    color = "grey35",
    linewidth = 0.35
  ) +
  geom_boxplot(
    width = 0.18,
    outlier.shape = NA,
    alpha = 0.82,
    linewidth = 0.36
  ) +
  geom_jitter(
    width = 0.075,
    height = 0,
    size = 0.80,
    alpha = 0.42
  ) +
  geom_text(
    data = burden_medians,
    aes(
      x = Analysis_Group,
      y = median,
      label = paste0(
        "median = ",
        median
      )
    ),
    inherit.aes = FALSE,
    nudge_x = 0.31,
    nudge_y = 0.4,
    size = 2.65,
    hjust = 0,
    color = "grey20"
  ) +
  scale_fill_manual(
    values = collection_palette,
    drop = FALSE
  ) +
  labs(
    x = NULL,
    y = "Distinct AMR determinants per isolate"
  ) +
  theme_classic(
    base_size = 9.5
  ) +
  theme(
    legend.position = "none",
    axis.text.x = element_text(
      angle = 18,
      hjust = 1,
      size = 8.1
    ),
    axis.title.y = element_text(
      size = 9
    ),
    plot.margin = margin(
      4, 5, 2, 3
    )
  )

# ============================================================
# PANEL B — clinically informative AMR classes
# ============================================================

selected_classes <- c(
  "AMINOGLYCOSIDE",
  "SULFONAMIDE",
  "TRIMETHOPRIM",
  "TETRACYCLINE",
  "QUINOLONE",
  "MACROLIDE",
  "PHENICOL",
  "FOSFOMYCIN",
  "COLISTIN"
)

class_labels <- c(
  "AMINOGLYCOSIDE" = "Aminoglycoside",
  "SULFONAMIDE" = "Sulfonamide",
  "TRIMETHOPRIM" = "Trimethoprim",
  "TETRACYCLINE" = "Tetracycline",
  "QUINOLONE" = "Quinolone",
  "MACROLIDE" = "Macrolide",
  "PHENICOL" = "Phenicol",
  "FOSFOMYCIN" = "Fosfomycin",
  "COLISTIN" = "Colistin"
)

class_plot <- class_prev %>%
  filter(
    AMR_class %in% selected_classes
  ) %>%
  mutate(
    Analysis_Group = factor(
      Analysis_Group,
      levels = group_levels
    ),
    Class = factor(
      class_labels[AMR_class],
      levels = rev(
        class_labels[selected_classes]
      )
    ),
    prevalence_pct = prevalence * 100,
    count_label = paste0(
      n_positive,
      "/",
      N
    )
  )

# Add explicit zero rows if a class is absent from one collection
class_complete <- expand_grid(
  Analysis_Group = factor(
    group_levels,
    levels = group_levels
  ),
  AMR_class = selected_classes
) %>%
  left_join(
    class_prev %>%
      mutate(
        Analysis_Group = factor(
          Analysis_Group,
          levels = group_levels
        )
      ),
    by = c(
      "Analysis_Group",
      "AMR_class"
    )
  ) %>%
  mutate(
    N = ifelse(
      is.na(N),
      ifelse(
        Analysis_Group == group_levels[1],
        sum(summ$Analysis_Group == group_levels[1]),
        sum(summ$Analysis_Group == group_levels[2])
      ),
      N
    ),
    n_positive = replace_na(
      n_positive,
      0
    ),
    prevalence = replace_na(
      prevalence,
      0
    ),
    prevalence_pct = prevalence * 100,
    Class = factor(
      class_labels[AMR_class],
      levels = rev(
        class_labels[selected_classes]
      )
    ),
    count_label = paste0(
      n_positive,
      "/",
      N
    )
  )

pB <- ggplot(
  class_complete,
  aes(
    x = prevalence_pct,
    y = Class,
    fill = Analysis_Group
  )
) +
  geom_col(
    position = position_dodge(
      width = 0.74
    ),
    width = 0.63
  ) +
  geom_text(
    aes(
      label = count_label,
      group = Analysis_Group
    ),
    position = position_dodge(
      width = 0.74
    ),
    hjust = -0.12,
    size = 2.20
  ) +
  scale_fill_manual(
    values = collection_palette,
    drop = FALSE
  ) +
  scale_x_continuous(
    labels = function(x) paste0(x, "%"),
    breaks = seq(0, 100, 25),
    limits = c(0, 90),
    expand = expansion(
      mult = c(0, 0.01)
    )
  ) +
  labs(
    x = "Isolates carrying ≥1 determinant in class",
    y = NULL,
    fill = NULL
  ) +
  theme_classic(
    base_size = 9.5
  ) +
  theme(
    legend.position = "top",
    legend.justification = "center",
    legend.key.size = grid::unit(
      0.38,
      "cm"
    ),
    legend.text = element_text(
      size = 8
    ),
    axis.text.y = element_text(
      size = 8.1
    ),
    axis.text.x = element_text(
      size = 7.8
    ),
    axis.title.x = element_text(
      size = 8.7
    ),
    plot.margin = margin(
      4, 14, 2, 4
    )
  ) +
  coord_cartesian(
    clip = "off"
  )

# ============================================================
# PANEL C — curated determinant heatmap
# ============================================================

# Main heatmap deliberately favors acquired / epidemiologically
# informative determinants and excludes ubiquitous intrinsic genes.

gene_groups <- list(
  "β-lactam" = c(
    "blaCTX-M-15",
    "blaCTX-M-27",
    "blaCTX-M-55",
    "blaTEM-1",
    "blaOXA-1",
    "blaCMY-2"
  ),
  "Quinolone" = c(
    "qnrS1",
    "aac(6')-Ib-cr5"
  ),
  "Aminoglycoside" = c(
    "aac(3)-IId",
    "aph(3'')-Ib",
    "aph(6)-Id",
    "aadA1",
    "aadA2",
    "aadA5"
  ),
  "Folate pathway" = c(
    "sul1",
    "sul2",
    "sul3",
    "dfrA14",
    "dfrA17"
  ),
  "Tetracycline" = c(
    "tet(A)",
    "tet(B)"
  ),
  "Macrolide/\nlincosamide" = c(
    "mph(A)",
    "lnu(F)"
  ),
  "Other clinically\nrelevant" = c(
    "fosA4",
    "mcr-1.1"
  )
)

gene_order <- unlist(
  gene_groups,
  use.names = FALSE
)

gene_group_lookup <- unlist(
  lapply(
    names(gene_groups),
    function(g) {
      setNames(
        rep(
          g,
          length(gene_groups[[g]])
        ),
        gene_groups[[g]]
      )
    }
  )
)

# Presence/absence from AMRFinderPlus AMR hits
gene_presence <- hits %>%
  transmute(
    Experiment_Accession,
    AMR_symbol = trimws(
      as.character(AMR_symbol)
    )
  ) %>%
  filter(
    AMR_symbol != "",
    toupper(AMR_symbol) != "NA"
  ) %>%
  distinct(
    Experiment_Accession,
    AMR_symbol
  ) %>%
  mutate(
    present = 1L
  )

observed_genes <- sort(
  unique(
    gene_presence$AMR_symbol
  )
)

gene_audit <- tibble(
  AMR_symbol = gene_order,
  Marker_group = gene_group_lookup[
    gene_order
  ],
  detected_in_dataset = gene_order %in% observed_genes
) %>%
  left_join(
    gene_presence %>%
      filter(
        AMR_symbol %in% gene_order
      ) %>%
      count(
        AMR_symbol,
        name = "n_positive"
      ),
    by = "AMR_symbol"
  ) %>%
  mutate(
    n_positive = replace_na(
      n_positive,
      0L
    ),
    prevalence = n_positive / nrow(summ)
  )

write_tsv(
  gene_audit,
  OUT_GENE_AUDIT
)

# Keep all curated markers even when rare; absent markers are omitted
# only if they are completely undetected in this dataset.
display_genes <- gene_audit %>%
  filter(
    detected_in_dataset
  ) %>%
  pull(
    AMR_symbol
  )

if (
  length(display_genes) < 15
) {
  warning(
    "Fewer than 15 curated genes were found: ",
    paste(
      display_genes,
      collapse = ", "
    )
  )
}

# ============================================================
# Tree / ST clade audit
# ============================================================

if (
  length(
    intersect(
      tr$tip.label,
      summ$Experiment_Accession
    )
  ) < 180
) {
  stop(
    "Insufficient match between tree tips and Experiment_Accession."
  )
}

desc_tips <- function(
  tree,
  node
) {

  nt <- length(
    tree$tip.label
  )

  kids <- tree$edge[
    tree$edge[, 1] == node,
    2
  ]

  if (
    length(kids) == 0
  ) {
    return(
      if (
        node <= nt
      ) node else integer(0)
    )
  }

  unique(
    unlist(
      lapply(
        kids,
        function(k) {
          if (
            k <= nt
          ) {
            k
          } else {
            desc_tips(
              tree,
              k
            )
          }
        }
      )
    )
  )
}

major_sts <- c(
  "131",
  "216",
  "48",
  "405",
  "38",
  "2690",
  "155",
  "58",
  "69"
)

st_audit <- lapply(
  major_sts,
  function(stx) {

    tips <- summ %>%
      filter(
        ST_norm == stx,
        Experiment_Accession %in% tr$tip.label
      ) %>%
      pull(
        Experiment_Accession
      )

    if (
      length(tips) < 3
    ) {
      return(
        data.frame(
          ST = paste0("ST", stx),
          n = length(tips),
          node = NA,
          descendant_n = NA,
          purity = NA,
          label = FALSE
        )
      )
    }

    node <- getMRCA(
      tr,
      tips
    )

    desc <- tr$tip.label[
      desc_tips(
        tr,
        node
      )
    ]

    purity <- length(
      intersect(
        desc,
        tips
      )
    ) / length(
      desc
    )

    data.frame(
      ST = paste0("ST", stx),
      n = length(tips),
      node = node,
      descendant_n = length(desc),
      purity = purity,
      label = purity >= 0.80
    )
  }
) %>%
  bind_rows()

write_tsv(
  st_audit,
  OUT_ST_AUDIT
)

# ============================================================
# Tree
# ============================================================

pTree <- ggtree(
  tr,
  linewidth = 0.26
)

tree_data <- pTree$data %>%
  left_join(
    summ %>%
      select(
        Experiment_Accession,
        Phylogroup
      ),
    by = c(
      "label" = "Experiment_Accession"
    )
  )

pTree$data <- tree_data

pTree <- pTree +
  geom_tippoint(
    aes(
      color = Phylogroup
    ),
    size = 0.72,
    alpha = 0.95
  ) +
  scale_color_manual(
    values = phylo_palette,
    na.value = "grey70",
    guide = "none"
  ) +
  theme_tree2() +
  theme(
    axis.text.x = element_text(
      size = 6.4
    ),
    axis.title.x = element_blank(),
    plot.margin = margin(
      2, 8, 2, 2
    )
  )

tree_xmax <- max(
  pTree$data$x,
  na.rm = TRUE
)

for (
  i in seq_len(
    nrow(
      st_audit
    )
  )
) {

  if (
    isTRUE(
      st_audit$label[i]
    )
  ) {

    pTree <- pTree +
      geom_cladelab(
        node = st_audit$node[i],
        label = st_audit$ST[i],
        align = TRUE,
        offset = tree_xmax * 0.008,
        offset.text = tree_xmax * 0.0045,
        barsize = 0.22,
        fontsize = 2.12,
        hjust = 0
      )
  }
}

# ============================================================
# Align isolate rows to tree y positions
# ============================================================

tip_pos <- pTree$data %>%
  filter(
    isTip
  ) %>%
  select(
    label,
    y
  ) %>%
  rename(
    Experiment_Accession = label
  )

dat_y <- summ %>%
  inner_join(
    tip_pos,
    by = "Experiment_Accession"
  )

ylim_common <- c(
  0.5,
  length(
    tr$tip.label
  ) + 0.5
)

# ============================================================
# Annotation strips
# ============================================================

pPhy <- ggplot(
  dat_y,
  aes(
    x = 1,
    y = y,
    fill = Phylogroup
  )
) +
  geom_tile(
    width = 1,
    height = 1
  ) +
  scale_fill_manual(
    values = phylo_palette,
    na.value = "grey85"
  ) +
  scale_y_continuous(
    limits = ylim_common,
    expand = c(0, 0)
  ) +
  scale_x_continuous(
    expand = c(0, 0)
  ) +
  theme_void() +
  theme(
    legend.position = "none",
    plot.margin = margin(
      2, 0, 2, 0
    )
  )

pColl <- ggplot(
  dat_y,
  aes(
    x = 1,
    y = y,
    fill = Analysis_Group
  )
) +
  geom_tile(
    width = 1,
    height = 1
  ) +
  scale_fill_manual(
    values = collection_palette,
    drop = FALSE
  ) +
  scale_y_continuous(
    limits = ylim_common,
    expand = c(0, 0)
  ) +
  scale_x_continuous(
    expand = c(0, 0)
  ) +
  theme_void() +
  theme(
    legend.position = "none",
    plot.margin = margin(
      2, 0, 2, 0
    )
  )

# ============================================================
# Heatmap data
# ============================================================

heat_grid <- expand_grid(
  Experiment_Accession = dat_y$Experiment_Accession,
  AMR_symbol = display_genes
) %>%
  left_join(
    gene_presence %>%
      filter(
        AMR_symbol %in% display_genes
      ),
    by = c(
      "Experiment_Accession",
      "AMR_symbol"
    )
  ) %>%
  mutate(
    present = replace_na(
      present,
      0L
    )
  ) %>%
  left_join(
    dat_y %>%
      select(
        Experiment_Accession,
        y
      ),
    by = "Experiment_Accession"
  ) %>%
  mutate(
    Marker_Group = factor(
      gene_group_lookup[
        AMR_symbol
      ],
      levels = names(
        gene_groups
      )
    ),
    AMR_symbol = factor(
      AMR_symbol,
      levels = gene_order[
        gene_order %in% display_genes
      ]
    )
  )

# italic-like gene labels are represented as plain labels in the
# raster panel for robust journal rendering.

pHeat <- ggplot(
  heat_grid,
  aes(
    x = AMR_symbol,
    y = y,
    fill = factor(
      present
    )
  )
) +
  geom_tile(
    width = 1,
    height = 1,
    linewidth = 0.045,
    color = "grey91"
  ) +
  facet_grid(
    . ~ Marker_Group,
    scales = "free_x",
    space = "free_x"
  ) +
  scale_fill_manual(
    values = c(
      "0" = "white",
      "1" = "black"
    ),
    labels = c(
      "Absent",
      "Present"
    ),
    name = NULL
  ) +
  scale_y_continuous(
    limits = ylim_common,
    expand = c(
      0,
      0
    )
  ) +
  labs(
    x = NULL,
    y = NULL
  ) +
  theme_minimal(
    base_size = 8.0
  ) +
  theme(
    panel.grid = element_blank(),
    panel.spacing.x = grid::unit(
      1.35,
      "mm"
    ),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.text.x = element_text(
      angle = 52,
      hjust = 1,
      vjust = 1,
      size = 6.75
    ),
    strip.background = element_rect(
      fill = "grey96",
      color = "grey78",
      linewidth = 0.22
    ),
    strip.text.x = element_text(
      size = 6.55,
      face = "bold",
      margin = margin(
        2, 1.5, 2, 1.5
      )
    ),
    legend.position = "top",
    legend.justification = "left",
    legend.margin = margin(
      0, 0, 1, 0
    ),
    legend.key.size = grid::unit(
      0.31,
      "cm"
    ),
    legend.text = element_text(
      size = 7.2
    ),
    plot.margin = margin(
      1, 2, 2, 4
    )
  )

# ============================================================
# Side-strip headers
# ============================================================

headPhy <- ggdraw() +
  draw_label(
    "Phylogroup",
    x = 0.5,
    y = 0.5,
    angle = 90,
    size = 6.7
  )

headColl <- ggdraw() +
  draw_label(
    "Collection",
    x = 0.5,
    y = 0.5,
    angle = 90,
    size = 6.7
  )

stripPhy <- plot_grid(
  headPhy,
  pPhy,
  ncol = 1,
  rel_heights = c(
    0.083,
    0.917
  )
)

stripColl <- plot_grid(
  headColl,
  pColl,
  ncol = 1,
  rel_heights = c(
    0.083,
    0.917
  )
)

# ============================================================
# Compact phylogroup legend
# ============================================================

legend_df <- data.frame(
  Phylogroup = factor(
    names(
      phylo_palette
    ),
    levels = names(
      phylo_palette
    )
  ),
  x = seq_along(
    phylo_palette
  ),
  y = 1
)

pPhyLegend <- ggplot(
  legend_df,
  aes(
    x = x,
    y = y,
    fill = Phylogroup
  )
) +
  geom_tile(
    width = 0.43,
    height = 0.27
  ) +
  geom_text(
    aes(
      label = Phylogroup
    ),
    y = 0.62,
    size = 2.10
  ) +
  scale_fill_manual(
    values = phylo_palette,
    guide = "none"
  ) +
  xlim(
    0.5,
    length(
      phylo_palette
    ) + 0.5
  ) +
  ylim(
    0.46,
    1.22
  ) +
  theme_void()

phyLegendTitle <- ggdraw() +
  draw_label(
    "Phylogroup",
    x = 0.98,
    y = 0.58,
    hjust = 1,
    size = 6.8,
    fontface = "bold"
  )

phyLegendRow <- plot_grid(
  phyLegendTitle,
  pPhyLegend,
  nrow = 1,
  rel_widths = c(
    0.09,
    0.91
  )
)

# ============================================================
# Assemble Panel C
# ============================================================

panelC_body <- plot_grid(
  pTree,
  stripPhy,
  stripColl,
  pHeat,
  nrow = 1,
  rel_widths = c(
    1.45,
    0.095,
    0.095,
    1.95
  ),
  align = "h",
  axis = "tb"
)

panelC <- plot_grid(
  panelC_body,
  phyLegendRow,
  ncol = 1,
  rel_heights = c(
    1.0,
    0.050
  )
)

# ============================================================
# Assemble full figure
# ============================================================

top <- plot_grid(
  pA,
  pB,
  nrow = 1,
  rel_widths = c(
    0.90,
    1.45
  ),
  labels = c(
    "A",
    "B"
  ),
  label_size = 13,
  label_fontface = "bold",
  label_x = c(
    0,
    0
  ),
  label_y = c(
    1,
    1
  )
)

final_plot <- plot_grid(
  top,
  panelC,
  ncol = 1,
  rel_heights = c(
    0.76,
    1.70
  ),
  labels = c(
    "",
    "C"
  ),
  label_size = 13,
  label_fontface = "bold",
  label_x = 0,
  label_y = 1
)

# ============================================================
# Save
# ============================================================

ggsave(
  OUT_PNG,
  final_plot,
  width = 16.5,
  height = 13.2,
  units = "in",
  dpi = 600,
  bg = "white"
)

ggsave(
  OUT_PDF,
  final_plot,
  width = 16.5,
  height = 13.2,
  units = "in",
  device = cairo_pdf,
  bg = "white"
)

cat("\nDONE\n")
cat("PNG :", OUT_PNG, "\n")
cat("PDF :", OUT_PDF, "\n")
cat("Gene audit :", OUT_GENE_AUDIT, "\n")
cat("ST audit :", OUT_ST_AUDIT, "\n")
cat("Displayed genes :", length(display_genes), "\n")
