library(ape)
library(ggplot2)
library(ggtree)
library(dplyr)
library(readr)

root <- path.expand("~/THESIS_WGS")

tree_file <- file.path(
  root,
  "19_pangenome_189/bactopia-runs/pangenome-20261007-212807/core-genome.treefile"
)

meta_file <- file.path(
  root,
  "00_metadata/tree_annotation_189.tsv"
)

out_pdf <- file.path(
  root,
  "00_metadata/core_genome_phylogeny_v3.pdf"
)

out_png <- file.path(
  root,
  "00_metadata/core_genome_phylogeny_v3.png"
)

tree <- read.tree(tree_file)

meta <- read_tsv(
  meta_file,
  show_col_types = FALSE
) %>%
  mutate(
    ST = as.character(ST)
  )

stopifnot(length(tree$tip.label) == nrow(meta))
stopifnot(setequal(tree$tip.label, meta$Experiment_Accession))

# ============================================================
# DEFINE MAJOR STs
# ============================================================

top_st <- meta %>%
  filter(ST != "-") %>%
  count(ST, sort = TRUE) %>%
  slice_head(n = 8) %>%
  pull(ST)

meta <- meta %>%
  mutate(
    Major_ST = case_when(
      ST == "-" ~ "Unassigned",
      ST %in% top_st ~ paste0("ST", ST),
      TRUE ~ "Other ST"
    )
  )

# ============================================================
# HEATMAP METADATA
# ============================================================

ann <- meta %>%
  select(
    Experiment_Accession,
    Analysis_Group,
    Phylogroup,
    Major_ST
  )

ann_df <- as.data.frame(ann[, -1])
rownames(ann_df) <- ann$Experiment_Accession

# ============================================================
# BASE TREE
# ============================================================

p <- ggtree(
  tree,
  layout = "circular",
  linewidth = 0.28
)

# ============================================================
# ADD RINGS
# ============================================================

p2 <- gheatmap(
  p,
  ann_df,
  offset = 0.025,
  width = 0.18,
  colnames = TRUE,
  colnames_angle = 90,
  colnames_offset_y = 0.5,
  font.size = 2.8,
  hjust = 0
)

# ============================================================
# LABEL SELECTED ISOLATES
# ============================================================

selected <- meta %>%
  filter(
    Master_ID %in% c(
      "ECI_005",
      "ECI_068",
      "ECI_099",
      "ECI_154"
    )
  ) %>%
  transmute(
    label = Experiment_Accession,
    display_label = paste0(
      Master_ID,
      " | ",
      ifelse(ST == "-", "ST?", paste0("ST", ST))
    )
  )
p2 <- p2 %<+% selected +
  geom_tiplab(
    aes(label = display_label),
    size = 2.1,
    offset = 0.003,
    na.rm = TRUE
  )

# ============================================================
# FORMATTING
# ============================================================

p2 <- p2 +
  labs(
    title = expression(
      "Core-genome phylogeny of 189 " *
      italic("Escherichia coli") *
      " isolates"
    ),
    subtitle =
      "Panaroo core-genome alignment; IQ-TREE maximum-likelihood phylogeny",
    caption =
      "Outer annotation tracks: clinical group, phylogroup, and major sequence type."
  ) +
  theme(
    legend.position = "right",
    plot.title = element_text(
      face = "bold",
      size = 14
    ),
    plot.subtitle = element_text(
      size = 10
    ),
    plot.caption = element_text(
      size = 8,
      hjust = 0
    ),
    legend.title = element_text(
      face = "bold",
      size = 9
    ),
    legend.text = element_text(
      size = 7.5
    ),
    plot.margin = margin(
      10, 10, 10, 10
    )
  )

# ============================================================
# EXPORT
# ============================================================

ggsave(
  out_pdf,
  p2,
  width = 14,
  height = 12,
  limitsize = FALSE
)

ggsave(
  out_png,
  p2,
  width = 14,
  height = 12,
  dpi = 350,
  limitsize = FALSE
)

cat("\nSaved:\n")
cat(out_pdf, "\n")
cat(out_png, "\n")
