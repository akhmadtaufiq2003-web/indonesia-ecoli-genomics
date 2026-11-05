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
# NATURE / MICROBIAL-GENOMICS STYLE RESISTOME FIGURE
# 189 Indonesian E. coli genomes
#
# A  AMR determinant burden by collection
# B  AMR class prevalence as a paired/dumbbell comparison
# C  Phylogeny + metadata tracks + burden track + ARG dot matrix
#
# Design principles:
# - restrained color palette
# - no inferential p-values in the main figure
# - minimal gridlines / minimal visual noise
# - clinically informative ARGs only
# - intrinsic / near-ubiquitous determinants excluded from main matrix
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
  OUTDIR,
  "Figure_resistome_NATURE_STYLE_v5_FINAL.png"
)

OUT_PDF <- file.path(
  OUTDIR,
  "Figure_resistome_NATURE_STYLE_v5_FINAL.pdf"
)

OUT_GENE_AUDIT <- file.path(
  OUTDIR,
  "Figure_resistome_NATURE_STYLE_v5_FINAL_gene_audit.tsv"
)

OUT_ST_AUDIT <- file.path(
  OUTDIR,
  "Figure_resistome_NATURE_STYLE_v5_FINAL_ST_audit.tsv"
)

# ============================================================
# READ DATA
# ============================================================

hits <- read_tsv(HITS_FILE, show_col_types = FALSE)
summ <- read_tsv(SUMMARY_FILE, show_col_types = FALSE)
class_prev <- read_tsv(CLASS_FILE, show_col_types = FALSE)
meta <- read_tsv(META_FILE, show_col_types = FALSE)
tr <- read.tree(TREE_FILE)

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
    ST_norm = gsub("\\.0$", "", ST_norm),
    AMR_distinct_gene_count = as.numeric(AMR_distinct_gene_count)
  )

stopifnot(nrow(summ) == 189)

# ============================================================
# PALETTES
# ============================================================

collection_palette <- c(
  "Bloodstream/invasive" = "#D95F59",
  "Bloodstream/Invasive" = "#D95F59",
  "Bloodstream" = "#D95F59",
  "Invasive" = "#D95F59",
  "Intestinal carriage" = "#2AA6A4",
  "Intestinal Carriage" = "#2AA6A4",
  "Carriage" = "#2AA6A4"
)

phylo_palette <- c(
  "A"      = "#D96B45",
  "B1"     = "#E9A04B",
  "B2"     = "#98A93A",
  "C"      = "#55AE7B",
  "cladeI" = "#2F9D8C",
  "D"      = "#3E82B8",
  "E"      = "#5874C5",
  "F"      = "#9368B8",
  "G"      = "#C85294"
)

amr_palette <- c(
  "β-lactam" = "#C94C4C",
  "Quinolone" = "#3C78B4",
  "Aminoglycoside" = "#D69A2D",
  "Folate pathway" = "#8167B1",
  "Tetracycline" = "#4C9A68",
  "Macrolide/\nLincosamide" = "#B84C8A",
  "Other" = "#318B83"
)

present_groups <- unique(as.character(summ$Analysis_Group))

if (
  all(c("Bloodstream/invasive", "Intestinal carriage") %in% present_groups)
) {
  group_levels <- c("Bloodstream/invasive", "Intestinal carriage")
} else if (
  all(c("Bloodstream/Invasive", "Intestinal carriage") %in% present_groups)
) {
  group_levels <- c("Bloodstream/Invasive", "Intestinal carriage")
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
# PANEL A — CLEAN BURDEN DISTRIBUTION
# ============================================================

burden_stats <- summ %>%
  group_by(Analysis_Group) %>%
  summarise(
    n = n(),
    median = median(AMR_distinct_gene_count, na.rm = TRUE),
    q1 = quantile(AMR_distinct_gene_count, 0.25, na.rm = TRUE),
    q3 = quantile(AMR_distinct_gene_count, 0.75, na.rm = TRUE),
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
  geom_boxplot(
    width = 0.42,
    outlier.shape = NA,
    alpha = 0.92,
    linewidth = 0.45
  ) +
  geom_jitter(
    width = 0.12,
    size = 0.85,
    alpha = 0.45,
    color = "grey20"
  ) +
  geom_text(
    data = burden_stats,
    aes(
      x = Analysis_Group,
      y = q3 + 4.2,
      label = paste0(
        "Median ",
        median,
        "\nIQR ",
        q1,
        "–",
        q3
      )
    ),
    inherit.aes = FALSE,
    size = 2.25,
    lineheight = 0.88,
    vjust = -0.60
  ) +
  scale_fill_manual(
    values = collection_palette,
    drop = FALSE
  ) +
  scale_y_continuous(
    expand = expansion(mult = c(0.04, 0.24))
  ) +
  labs(
    x = NULL,
    y = "Distinct AMR determinants per isolate"
  ) +
  theme_classic(base_size = 9.5) +
  theme(
    legend.position = "none",
    axis.text.x = element_text(
      angle = 18,
      hjust = 1,
      size = 8
    ),
    axis.title.y = element_text(
      size = 9
    ),
    plot.margin = margin(
      3, 5, 2, 3
    )
  )

# ============================================================
# PANEL B — DUMBBELL AMR CLASS PREVALENCE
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

class_complete <- expand_grid(
  Analysis_Group = group_levels,
  AMR_class = selected_classes
) %>%
  left_join(
    class_prev,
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
    n_positive = replace_na(n_positive, 0),
    prevalence = replace_na(prevalence, 0),
    pct = prevalence * 100,
    Class = class_labels[AMR_class]
  )

# order classes by max prevalence across collections
class_order <- class_complete %>%
  group_by(Class) %>%
  summarise(
    max_pct = max(pct),
    .groups = "drop"
  ) %>%
  arrange(max_pct) %>%
  pull(Class)

class_complete <- class_complete %>%
  mutate(
    Class = factor(
      Class,
      levels = class_order
    ),
    Analysis_Group = factor(
      Analysis_Group,
      levels = group_levels
    )
  )

segment_df <- class_complete %>%
  select(
    Class,
    Analysis_Group,
    pct
  ) %>%
  pivot_wider(
    names_from = Analysis_Group,
    values_from = pct
  )

names(segment_df)[2:3] <- c("g1", "g2")

pB <- ggplot() +
  geom_segment(
    data = segment_df,
    aes(
      x = g1,
      xend = g2,
      y = Class,
      yend = Class
    ),
    linewidth = 0.8,
    color = "grey78"
  ) +
  geom_point(
    data = class_complete,
    aes(
      x = pct,
      y = Class,
      fill = Analysis_Group
    ),
    shape = 21,
    size = 2.8,
    stroke = 0.32,
    color = "grey25"
  ) +
  geom_text(
    data = class_complete,
    aes(
      x = pct,
      y = Class,
      label = paste0(
        round(pct, 1),
        "%"
      ),
      group = Analysis_Group
    ),
    nudge_y = ifelse(
      class_complete$Analysis_Group == group_levels[1],
      0.22,
      -0.22
    ),
    size = 1.85,
    color = "grey35"
  ) +
  scale_fill_manual(
    values = collection_palette,
    drop = FALSE
  ) +
  scale_x_continuous(
    limits = c(0, 90),
    breaks = seq(0, 90, 30),
    labels = function(x) paste0(x, "%"),
    expand = expansion(mult = c(0.01, 0.03))
  ) +
  labs(
    x = "Prevalence",
    y = NULL,
    fill = NULL
  ) +
  theme_classic(base_size = 9.5) +
  theme(
    legend.position = "top",
    legend.justification = "center",
    legend.key.size = grid::unit(0.36, "cm"),
    legend.text = element_text(size = 7.8),
    axis.text.y = element_text(size = 8),
    axis.text.x = element_text(size = 7.6),
    plot.margin = margin(3, 8, 2, 5)
  )

# ============================================================
# CURATED ARG PANEL
# ============================================================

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
  "Macrolide/\nLincosamide" = c(
    "mph(A)",
    "lnu(F)"
  ),
  "Other" = c(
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
        rep(g, length(gene_groups[[g]])),
        gene_groups[[g]]
      )
    }
  )
)

gene_presence <- hits %>%
  transmute(
    Experiment_Accession,
    AMR_symbol = trimws(as.character(AMR_symbol))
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

gene_audit <- tibble(
  AMR_symbol = gene_order,
  AMR_group = unname(
    gene_group_lookup[gene_order]
  )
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
    n_positive = replace_na(n_positive, 0L),
    prevalence = n_positive / nrow(summ),
    detected = n_positive > 0
  )

write_tsv(
  gene_audit,
  OUT_GENE_AUDIT
)

display_genes <- gene_audit %>%
  filter(detected) %>%
  pull(AMR_symbol)

# ============================================================
# TREE + MAJOR ST AUDIT
# ============================================================

desc_tips <- function(tree, node) {
  nt <- length(tree$tip.label)
  kids <- tree$edge[
    tree$edge[, 1] == node,
    2
  ]

  if (length(kids) == 0) {
    return(
      if (node <= nt) node else integer(0)
    )
  }

  unique(
    unlist(
      lapply(
        kids,
        function(k) {
          if (k <= nt) {
            k
          } else {
            desc_tips(tree, k)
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
      pull(Experiment_Accession)

    if (length(tips) < 3) {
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

    node <- getMRCA(tr, tips)

    desc <- tr$tip.label[
      desc_tips(tr, node)
    ]

    purity <- length(
      intersect(desc, tips)
    ) / length(desc)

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
# PANEL C TREE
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
    aes(color = Phylogroup),
    size = 0.68,
    alpha = 0.95
  ) +
  scale_color_manual(
    values = phylo_palette,
    na.value = "grey70",
    guide = "none"
  ) +
  theme_tree2() +
  theme(
    axis.text.x = element_text(size = 6.3),
    axis.title.x = element_blank(),
    plot.margin = margin(2, 11, 2, 2)
  )

tree_xmax <- max(
  pTree$data$x,
  na.rm = TRUE
)

for (
  i in seq_len(nrow(st_audit))
) {
  if (isTRUE(st_audit$label[i])) {
    pTree <- pTree +
      geom_cladelab(
        node = st_audit$node[i],
        label = st_audit$ST[i],
        align = TRUE,
        offset = tree_xmax * 0.008,
        offset.text = tree_xmax * 0.004,
        barsize = 0.20,
        fontsize = 2.05,
        hjust = 0
      )
  }
}

tip_pos <- pTree$data %>%
  filter(isTip) %>%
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
  length(tr$tip.label) + 0.5
)

# ============================================================
# PANEL C METADATA TRACKS
# ============================================================

pPhy <- ggplot(
  dat_y,
  aes(
    x = 1,
    y = y,
    fill = Phylogroup
  )
) +
  geom_tile(width = 1, height = 1) +
  scale_fill_manual(
    values = phylo_palette,
    na.value = "grey85"
  ) +
  scale_y_continuous(
    limits = ylim_common,
    expand = c(0, 0)
  ) +
  theme_void() +
  theme(
    legend.position = "none"
  )

pColl <- ggplot(
  dat_y,
  aes(
    x = 1,
    y = y,
    fill = Analysis_Group
  )
) +
  geom_tile(width = 1, height = 1) +
  scale_fill_manual(
    values = collection_palette,
    drop = FALSE
  ) +
  scale_y_continuous(
    limits = ylim_common,
    expand = c(0, 0)
  ) +
  theme_void() +
  theme(
    legend.position = "none"
  )

# Burden track as a compact horizontal bar per isolate
pBurden <- ggplot(
  dat_y,
  aes(
    y = y
  )
) +
  geom_segment(
    aes(
      x = 0,
      xend = AMR_distinct_gene_count,
      yend = y
    ),
    linewidth = 0.36,
    color = "grey76"
  ) +
  geom_point(
    aes(
      x = AMR_distinct_gene_count
    ),
    size = 0.52,
    color = "grey28"
  ) +
  scale_x_continuous(
    limits = c(
      0,
      max(dat_y$AMR_distinct_gene_count, na.rm = TRUE) * 1.03
    ),
    breaks = c(
      0,
      5,
      10,
      15,
      20
    ),
    expand = c(0, 0)
  ) +
  scale_y_continuous(
    limits = ylim_common,
    expand = c(0, 0)
  ) +
  labs(
    x = "AMR burden",
    y = NULL
  ) +
  theme_classic(base_size = 7) +
  theme(
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.line.y = element_blank(),
    axis.title.x = element_text(
      size = 6.9,
      face = "bold"
    ),
    axis.text.x = element_text(
      size = 6.0
    ),
    plot.margin = margin(
      2, 2, 2, 2
    )
  )

# ============================================================
# PANEL C ARG DOT MATRIX
# ============================================================

dot_grid <- expand_grid(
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
    AMR_group = unname(
      gene_group_lookup[AMR_symbol]
    ),
    AMR_group = factor(
      AMR_group,
      levels = names(gene_groups)
    ),
    AMR_symbol = factor(
      AMR_symbol,
      levels = gene_order[
        gene_order %in% display_genes
      ]
    ),
    fill_group = ifelse(
      present == 1,
      as.character(AMR_group),
      "Absent"
    ),
    border_group = ifelse(
      present == 1,
      as.character(AMR_group),
      "Absent"
    )
  )

dot_fill_values <- c(
  "Absent" = "white",
  amr_palette
)

dot_border_values <- c(
  "Absent" = "grey90",
  amr_palette
)

pDots <- ggplot(
  dot_grid,
  aes(
    x = AMR_symbol,
    y = y
  )
) +
  geom_point(
    aes(
      fill = fill_group,
      color = border_group
    ),
    shape = 21,
    stroke = 0.28,
    size = 1.38
  ) +
  facet_grid(
    . ~ AMR_group,
    scales = "free_x",
    space = "free_x"
  ) +
  scale_fill_manual(
    values = dot_fill_values,
    guide = "none"
  ) +
  scale_color_manual(
    values = dot_border_values,
    guide = "none"
  ) +
  scale_y_continuous(
    limits = ylim_common,
    expand = c(0, 0)
  ) +
  labs(
    x = NULL,
    y = NULL
  ) +
  theme_minimal(base_size = 8) +
  theme(
    panel.grid = element_blank(),
    panel.spacing.x = grid::unit(1.3, "mm"),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.text.x = element_text(
      angle = 55,
      hjust = 1,
      vjust = 1,
      size = 6.75
    ),
    strip.background = element_rect(
      fill = "grey96",
      color = "grey82",
      linewidth = 0.18
    ),
    strip.text.x = element_text(
      face = "bold",
      size = 6.55
    ),
    plot.margin = margin(
      2, 2, 2, 4
    )
  )

# ============================================================
# ROTATED HEADERS
# ============================================================

headPhy <- ggdraw() +
  draw_label(
    "Phylogroup",
    x = 0.5,
    y = 0.5,
    angle = 90,
    size = 6.6
  )

headColl <- ggdraw() +
  draw_label(
    "Collection",
    x = 0.5,
    y = 0.5,
    angle = 90,
    size = 6.6
  )

stripPhy <- plot_grid(
  headPhy,
  pPhy,
  ncol = 1,
  rel_heights = c(
    0.08,
    0.92
  )
)

stripColl <- plot_grid(
  headColl,
  pColl,
  ncol = 1,
  rel_heights = c(
    0.08,
    0.92
  )
)

# ============================================================
# LEGENDS
# ============================================================

# Phylogroup legend
pg_df <- tibble(
  x = seq_along(phylo_palette),
  y = 1,
  pg = factor(
    names(phylo_palette),
    levels = names(phylo_palette)
  )
)

pPhyLegend <- ggplot(
  pg_df,
  aes(
    x = x,
    y = y
  )
) +
  geom_tile(
    aes(fill = pg),
    width = 0.40,
    height = 0.24
  ) +
  geom_text(
    aes(label = pg),
    y = 0.66,
    size = 2.0
  ) +
  scale_fill_manual(
    values = phylo_palette,
    guide = "none"
  ) +
  xlim(
    0.5,
    length(phylo_palette) + 0.5
  ) +
  ylim(
    0.50,
    1.18
  ) +
  theme_void()

# AMR class legend
amr_legend_df <- tibble(
  x = seq_along(amr_palette),
  y = 1,
  group = factor(
    names(amr_palette),
    levels = names(amr_palette)
  )
)

pAMRLegend <- ggplot(
  amr_legend_df,
  aes(
    x = x,
    y = y
  )
) +
  geom_point(
    aes(
      fill = group,
      color = group
    ),
    shape = 21,
    size = 2.9,
    stroke = 0.45
  ) +
  geom_text(
    aes(label = group),
    y = 0.64,
    size = 2.0
  ) +
  scale_fill_manual(
    values = amr_palette,
    guide = "none"
  ) +
  scale_color_manual(
    values = amr_palette,
    guide = "none"
  ) +
  xlim(
    0.5,
    length(amr_palette) + 0.5
  ) +
  ylim(
    0.48,
    1.20
  ) +
  theme_void()

# Presence/absence legend
presence_legend <- ggplot(
  tibble(
    x = c(1, 2),
    y = 1,
    status = c(
      "Absent",
      "Present"
    )
  ),
  aes(
    x = x,
    y = y
  )
) +
  geom_point(
    aes(fill = status),
    shape = 21,
    size = 2.9,
    stroke = 0.45,
    color = "grey35"
  ) +
  geom_text(
    aes(label = status),
    y = 0.64,
    size = 2.0
  ) +
  scale_fill_manual(
    values = c(
      "Absent" = "white",
      "Present" = "grey25"
    ),
    guide = "none"
  ) +
  xlim(0.5, 2.5) +
  ylim(0.48, 1.20) +
  theme_void()

# ============================================================
# ASSEMBLE PANEL C
# ============================================================

panelC_body <- plot_grid(
  pTree,
  stripPhy,
  stripColl,
  pBurden,
  pDots,
  nrow = 1,
  rel_widths = c(
    1.28,
    0.078,
    0.078,
    0.25,
    2.36
  ),
  align = "h",
  axis = "tb"
)

panelC_legends <- plot_grid(
  pPhyLegend,
  pAMRLegend,
  presence_legend,
  nrow = 1,
  rel_widths = c(
    1.20,
    2.65,
    0.70
  )
)

panelC <- plot_grid(
  panelC_body,
  panelC_legends,
  ncol = 1,
  rel_heights = c(
    1.0,
    0.066
  )
)

# ============================================================
# ASSEMBLE FULL FIGURE
# ============================================================

top <- plot_grid(
  pA,
  pB,
  nrow = 1,
  rel_widths = c(
    0.82,
    1.38
  ),
  labels = c(
    "A",
    "B"
  ),
  label_size = 13,
  label_fontface = "bold",
  label_x = c(-0.012, 0),
  label_y = c(1.015, 1)
)

final_plot <- plot_grid(
  top,
  panelC,
  ncol = 1,
  rel_heights = c(
    0.62,
    1.78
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
# SAVE
# ============================================================

ggsave(
  OUT_PNG,
  final_plot,
  width = 18.5,
  height = 12.0,
  units = "in",
  dpi = 600,
  bg = "white"
)

ggsave(
  OUT_PDF,
  final_plot,
  width = 18.5,
  height = 12.0,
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
