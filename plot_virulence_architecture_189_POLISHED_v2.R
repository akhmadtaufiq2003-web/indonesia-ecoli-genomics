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
# POLISHED FINAL FIGURE
# Virulence architecture of 189 E. coli isolates
# ============================================================

ROOT <- path.expand("~/THESIS_WGS")

CLASS <- file.path(
  ROOT, "22_virulencefinder_189", "consolidated",
  "virulence_molecular_classification_189.tsv"
)

META <- file.path(
  ROOT, "00_metadata", "tree_annotation_189.tsv"
)

TREE <- file.path(
  ROOT, "19_pangenome_189", "bactopia-runs",
  "pangenome-20261007-212807", "core-genome.treefile"
)

OUT <- file.path(
  ROOT, "22_virulencefinder_189", "figures"
)

dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

OUT_PNG <- file.path(
  OUT, "Figure_virulence_architecture_189_POLISHED_v2.png"
)

OUT_PDF <- file.path(
  OUT, "Figure_virulence_architecture_189_POLISHED_v2.pdf"
)

OUT_AUDIT <- file.path(
  OUT, "major_ST_clade_label_audit_polished_v2.tsv"
)

# ============================================================
# Read data
# ============================================================

dat <- read_tsv(CLASS, show_col_types = FALSE)
meta <- read_tsv(META, show_col_types = FALSE)
tr <- read.tree(TREE)

dat <- dat %>%
  left_join(
    meta %>%
      select(
        Experiment_Accession,
        Phylogroup_meta = Phylogroup,
        ST_meta = ST
      ),
    by = "Experiment_Accession"
  ) %>%
  mutate(
    Phylogroup = ifelse(
      is.na(Phylogroup) | Phylogroup == "",
      Phylogroup_meta,
      Phylogroup
    ),
    ST = ifelse(
      is.na(ST) | ST == "",
      ST_meta,
      ST
    ),
    ST_norm = toupper(trimws(as.character(ST))),
    ST_norm = gsub("^ST", "", ST_norm),
    ST_norm = gsub("\\.0$", "", ST_norm)
  )

# ============================================================
# Palettes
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

group_levels <- if (
  all(c("Bloodstream/invasive", "Intestinal carriage") %in% unique(dat$Analysis_Group))
) {
  c("Bloodstream/invasive", "Intestinal carriage")
} else {
  unique(dat$Analysis_Group)
}

# ============================================================
# Marker definitions
# ============================================================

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

marker_group_map <- c(
  "papA/papC" = "ExPEC criterion",
  "sfa/foc"   = "ExPEC criterion",
  "afa/dra"   = "ExPEC criterion",
  "iutA"      = "ExPEC criterion",
  "kpsMII"    = "ExPEC criterion",

  "chuA"      = "UPEC-associated",
  "fyuA"      = "UPEC-associated",
  "vat"       = "UPEC-associated",
  "yfcV"      = "UPEC-associated",

  "hlyF"      = "ColV/APEC-associated",
  "iss"       = "ColV/APEC-associated",
  "iroN"      = "ColV/APEC-associated",
  "ompT"      = "ColV/APEC-associated",

  "ibeA"      = "NMEC-associated",
  "kpsMII_K1" = "NMEC-associated"
)

marker_group_order <- c(
  "ExPEC criterion",
  "UPEC-associated",
  "ColV/APEC-associated",
  "NMEC-associated"
)

long_markers <- dat %>%
  select(
    Experiment_Accession,
    Analysis_Group,
    Phylogroup,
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
      levels = marker_order
    ),
    present = as.integer(present)
  )

# ============================================================
# PANEL A — prevalence
# ============================================================

prev <- long_markers %>%
  group_by(Analysis_Group, Marker) %>%
  summarise(
    n_positive = sum(present == 1, na.rm = TRUE),
    N = n(),
    prevalence = n_positive / N,
    .groups = "drop"
  ) %>%
  mutate(
    Analysis_Group = factor(
      Analysis_Group,
      levels = group_levels
    )
  )

pA <- ggplot(
  prev,
  aes(
    x = Marker,
    y = prevalence,
    fill = Analysis_Group
  )
) +
  geom_col(
    position = position_dodge(width = 0.78),
    width = 0.66
  ) +
  geom_text(
    aes(
      label = paste0(n_positive, "/", N),
      group = Analysis_Group
    ),
    position = position_dodge(width = 0.78),
    vjust = -0.30,
    size = 2.15
  ) +
  scale_fill_manual(
    values = collection_palette,
    drop = FALSE
  ) +
  scale_y_continuous(
    labels = percent_format(accuracy = 1),
    breaks = seq(0, 1, 0.25),
    limits = c(0, 1.02),
    expand = expansion(mult = c(0, 0.01))
  ) +
  labs(
    x = NULL,
    y = "Prevalence",
    fill = NULL
  ) +
  theme_classic(base_size = 9.5) +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      vjust = 1,
      size = 7.6
    ),
    axis.title.y = element_text(size = 9),
    legend.position = "top",
    legend.justification = "center",
    legend.margin = margin(0, 0, 1, 0),
    legend.box.margin = margin(0, 0, 0, 0),
    legend.key.size = grid::unit(0.38, "cm"),
    legend.text = element_text(size = 8),
    plot.margin = margin(3, 4, 2, 3)
  )

# ============================================================
# PANEL B — virulence burden
# ============================================================

dat_plot <- dat %>%
  mutate(
    Analysis_Group = factor(
      Analysis_Group,
      levels = group_levels
    )
  )

pB <- ggplot(
  dat_plot,
  aes(
    x = Analysis_Group,
    y = VirulenceFinder_distinct_gene_count,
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
    alpha = 0.80,
    linewidth = 0.35
  ) +
  geom_jitter(
    width = 0.075,
    height = 0,
    size = 0.78,
    alpha = 0.42
  ) +
  scale_fill_manual(
    values = collection_palette,
    drop = FALSE
  ) +
  labs(
    x = NULL,
    y = "Distinct virulence genes per isolate"
  ) +
  theme_classic(base_size = 9.5) +
  theme(
    legend.position = "none",
    axis.text.x = element_text(
      angle = 20,
      hjust = 1,
      size = 8.1
    ),
    axis.title.y = element_text(size = 9),
    plot.margin = margin(3, 3, 2, 5)
  )

# ============================================================
# PANEL C — phylogeny + annotations + heatmap
# ============================================================

if (
  length(intersect(tr$tip.label, dat$Experiment_Accession)) < 180
) {
  stop("Insufficient match between tree tips and Experiment_Accession.")
}

# ---------- helper: descendant tips ----------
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

# ---------- audit major ST clades ----------
major_sts <- c(
  "131",
  "216",
  "48",
  "405",
  "38",
  "2690",
  "155"
)

st_audit <- lapply(
  major_sts,
  function(stx) {

    tips <- dat %>%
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
  OUT_AUDIT
)

# ---------- tree ----------
pTree <- ggtree(
  tr,
  linewidth = 0.26
)

tree_data <- pTree$data %>%
  left_join(
    dat %>%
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
    size = 0.74,
    alpha = 0.95
  ) +
  scale_color_manual(
    values = phylo_palette,
    na.value = "grey70",
    guide = "none"
  ) +
  theme_tree2() +
  theme(
    axis.text.x = element_text(size = 6.5),
    axis.title.x = element_blank(),
    plot.margin = margin(2, 8, 2, 2)
  )

tree_xmax <- max(
  pTree$data$x,
  na.rm = TRUE
)

# label only sufficiently clonal STs
for (i in seq_len(nrow(st_audit))) {

  if (isTRUE(st_audit$label[i])) {

    pTree <- pTree +
      geom_cladelab(
        node = st_audit$node[i],
        label = paste0(
          st_audit$ST[i],
          " (n=",
          st_audit$n[i],
          ")"
        ),
        align = TRUE,
        offset = tree_xmax * 0.010,
        offset.text = tree_xmax * 0.006,
        barsize = 0.28,
        fontsize = 2.05,
        hjust = 0
      )
  }
}

# ---------- y coordinates ----------
tip_pos <- pTree$data %>%
  filter(isTip) %>%
  select(
    label,
    y
  ) %>%
  rename(
    Experiment_Accession = label
  )

dat_y <- dat %>%
  inner_join(
    tip_pos,
    by = "Experiment_Accession"
  )

ylim_common <- c(
  0.5,
  length(tr$tip.label) + 0.5
)

# ---------- annotation strips ----------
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
    plot.margin = margin(2, 0, 2, 0)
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
    plot.margin = margin(2, 0, 2, 0)
  )

# ---------- heatmap ----------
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
    Marker = marker_map[marker_col],
    Marker = factor(
      Marker,
      levels = marker_order
    ),
    Marker_Group = factor(
      marker_group_map[
        as.character(Marker)
      ],
      levels = marker_group_order
    ),
    present = as.integer(present)
  )

pHeat <- ggplot(
  heat_long,
  aes(
    x = Marker,
    y = y,
    fill = factor(present)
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
    expand = c(0, 0)
  ) +
  labs(
    x = NULL,
    y = NULL
  ) +
  theme_minimal(
    base_size = 8.1
  ) +
  theme(
    panel.grid = element_blank(),
    panel.spacing.x = grid::unit(1.5, "mm"),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),

    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      vjust = 1,
      size = 7.15
    ),

    strip.background = element_rect(
      fill = "grey96",
      color = "grey78",
      linewidth = 0.22
    ),

    strip.text.x = element_text(
      size = 6.9,
      face = "bold",
      margin = margin(
        2, 2, 2, 2
      )
    ),

    legend.position = "top",
    legend.justification = "left",
    legend.margin = margin(
      0, 0, 1, 0
    ),
    legend.key.size = grid::unit(
      0.32,
      "cm"
    ),
    legend.text = element_text(
      size = 7.3
    ),

    plot.margin = margin(
      1, 2, 2, 4
    )
  )

# ---------- strip headers ----------
headPhy <- ggdraw() +
  draw_label(
    "Phylogroup",
    x = 0.5,
    y = 0.5,
    angle = 90,
    size = 6.8
  )

headColl <- ggdraw() +
  draw_label(
    "Collection",
    x = 0.5,
    y = 0.5,
    angle = 90,
    size = 6.8
  )

stripPhy <- plot_grid(
  headPhy,
  pPhy,
  ncol = 1,
  rel_heights = c(
    0.085,
    0.915
  )
)

stripColl <- plot_grid(
  headColl,
  pColl,
  ncol = 1,
  rel_heights = c(
    0.085,
    0.915
  )
)

# ============================================================
# Compact phylogroup legend
# ============================================================

legend_df <- data.frame(
  Phylogroup = factor(
    names(phylo_palette),
    levels = names(phylo_palette)
  ),
  x = seq_along(phylo_palette),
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
    width = 0.44,
    height = 0.28
  ) +
  geom_text(
    aes(label = Phylogroup),
    y = 0.61,
    size = 2.15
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
    0.45,
    1.23
  ) +
  theme_void() +
  theme(
    plot.background = element_rect(
      fill = "white",
      color = NA
    ),
    panel.background = element_rect(
      fill = "white",
      color = NA
    ),
    plot.margin = margin(
      0, 0, 0, 0
    )
  )

# ============================================================
# Assemble panel C
# ============================================================

panelC_body <- plot_grid(
  pTree,
  stripPhy,
  stripColl,
  pHeat,
  nrow = 1,
  rel_widths = c(
    1.46,
    0.10,
    0.10,
    1.62
  ),
  align = "h",
  axis = "tb"
)

phyLegendTitle <- ggdraw() +
  draw_label(
    "Phylogroup",
    x = 0.98,
    y = 0.56,
    hjust = 1,
    size = 7.0,
    fontface = "bold"
  )

phyLegendRow <- plot_grid(
  phyLegendTitle,
  pPhyLegend,
  nrow = 1,
  rel_widths = c(0.10, 0.90)
)

panelC <- plot_grid(
  panelC_body,
  phyLegendRow,
  ncol = 1,
  rel_heights = c(
    1.0,
    0.060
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
    1.76,
    0.84
  ),
  labels = c(
    "A",
    "B"
  ),
  label_size = 13,
  label_fontface = "bold",
  label_x = c(0, 0),
  label_y = c(1, 1)
)

final_plot <- plot_grid(
  top,
  panelC,
  ncol = 1,
  rel_heights = c(
    0.78,
    1.62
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
  width = 15.5,
  height = 12.0,
  units = "in",
  dpi = 600,
  bg = "white"
)

ggsave(
  OUT_PDF,
  final_plot,
  width = 15.5,
  height = 12.0,
  units = "in",
  device = cairo_pdf,
  bg = "white"
)

cat("\nDONE\n")
cat("PNG :", OUT_PNG, "\n")
cat("PDF :", OUT_PDF, "\n")
cat("ST audit :", OUT_AUDIT, "\n")
