library(ape)
library(ggplot2)
library(ggtree)
library(ggtreeExtra)
library(ggnewscale)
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
  "00_metadata/core_genome_phylogeny_v2_rings.pdf"
)

out_png <- file.path(
  root,
  "00_metadata/core_genome_phylogeny_v2_rings.png"
)

# ============================================================
# READ DATA
# ============================================================

tree <- read.tree(tree_file)

meta <- read_tsv(
  meta_file,
  show_col_types = FALSE
) %>%
  rename(label = Experiment_Accession) %>%
  mutate(
    ST = as.character(ST),
    Serotype = as.character(Serotype)
  )

stopifnot(length(tree$tip.label) == nrow(meta))
stopifnot(setequal(tree$tip.label, meta$label))

# ============================================================
# MAJOR ST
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
# MAJOR SEROTYPE
# ============================================================

top_serotype <- meta %>%
  filter(
    !is.na(Serotype),
    Serotype != "-",
    !grepl("^-:", Serotype)
  ) %>%
  count(Serotype, sort = TRUE) %>%
  slice_head(n = 8) %>%
  pull(Serotype)

meta <- meta %>%
  mutate(
    Major_Serotype = case_when(
      Serotype %in% top_serotype ~ Serotype,
      TRUE ~ "Other / untyped"
    )
  )

# ============================================================
# SEPARATE DATA FRAMES FOR EACH RING
# ============================================================

ring_clinical <- meta %>%
  select(label, Analysis_Group) %>%
  mutate(ring_x = 1)

ring_phylogroup <- meta %>%
  select(label, Phylogroup) %>%
  mutate(ring_x = 1)

ring_st <- meta %>%
  select(label, Major_ST) %>%
  mutate(ring_x = 1)

ring_serotype <- meta %>%
  select(label, Major_Serotype) %>%
  mutate(ring_x = 1)

# ============================================================
# SUMMARY
# ============================================================

cat("\nMajor ST categories:\n")
print(
  meta %>%
    count(Major_ST, sort = TRUE)
)

cat("\nMajor serotype categories:\n")
print(
  meta %>%
    count(Major_Serotype, sort = TRUE)
)

# ============================================================
# BASE TREE
# ============================================================

p <- ggtree(
  tree,
  layout = "circular",
  linewidth = 0.25
)

# ============================================================
# RING 1 — CLINICAL GROUP
# ============================================================

p <- p +
  geom_fruit(
    data = ring_clinical,
    geom = geom_tile,
    mapping = aes(
      y = label,
      x = ring_x,
      fill = Analysis_Group
    ),
    offset = 0.035,
    pwidth = 0.045,
    width = 0.8
  ) +
  scale_fill_manual(
    name = "Clinical group",
    values = c(
      "Bloodstream/invasive" = "#D55E00",
      "Intestinal carriage" = "#0072B2"
    )
  )

# ============================================================
# RING 2 — PHYLOGROUP
# ============================================================

p <- p +
  ggnewscale::new_scale_fill() +
  geom_fruit(
    data = ring_phylogroup,
    geom = geom_tile,
    mapping = aes(
      y = label,
      x = ring_x,
      fill = Phylogroup
    ),
    offset = 0.008,
    pwidth = 0.045,
    width = 0.8
  ) +
  scale_fill_viridis_d(
    name = "Phylogroup",
    option = "D",
    end = 0.9
  )

# ============================================================
# RING 3 — MAJOR ST
# ============================================================

p <- p +
  ggnewscale::new_scale_fill() +
  geom_fruit(
    data = ring_st,
    geom = geom_tile,
    mapping = aes(
      y = label,
      x = ring_x,
      fill = Major_ST
    ),
    offset = 0.008,
    pwidth = 0.045,
    width = 0.8
  ) +
  scale_fill_viridis_d(
    name = "Major sequence type",
    option = "C",
    end = 0.9
  )

# ============================================================
# RING 4 — MAJOR SEROTYPE
# ============================================================

p <- p +
  ggnewscale::new_scale_fill() +
  geom_fruit(
    data = ring_serotype,
    geom = geom_tile,
    mapping = aes(
      y = label,
      x = ring_x,
      fill = Major_Serotype
    ),
    offset = 0.008,
    pwidth = 0.045,
    width = 0.8
  ) +
  scale_fill_viridis_d(
    name = "Major serotype",
    option = "A",
    end = 0.9
  )

# ============================================================
# FORMATTING
# ============================================================

p <- p +
  labs(
    title = expression(
      "Core-genome phylogeny of 189 " *
      italic("Escherichia coli") *
      " isolates"
    ),
    subtitle =
      "Panaroo core-genome alignment (≥95% isolates); IQ-TREE maximum-likelihood phylogeny",
    caption =
      "Inner to outer rings: clinical group, phylogroup, major sequence type, and major serotype."
  ) +
  theme(
    legend.position = "right",
    legend.title = element_text(
      face = "bold",
      size = 9
    ),
    legend.text = element_text(
      size = 7.5
    ),
    plot.title = element_text(
      face = "bold",
      size = 15
    ),
    plot.subtitle = element_text(
      size = 10
    ),
    plot.caption = element_text(
      size = 8,
      hjust = 0
    ),
    plot.margin = margin(
      15, 15, 15, 15
    )
  )

# ============================================================
# EXPORT
# ============================================================

ggsave(
  out_pdf,
  p,
  width = 15,
  height = 13,
  limitsize = FALSE
)

ggsave(
  out_png,
  p,
  width = 15,
  height = 13,
  dpi = 350,
  limitsize = FALSE
)

cat("\nSaved:\n")
cat(out_pdf, "\n")
cat(out_png, "\n")
