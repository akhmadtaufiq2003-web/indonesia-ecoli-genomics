library(ape)
library(ggplot2)
library(ggtree)
library(treeio)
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
  "00_metadata/core_genome_phylogeny_v1.pdf"
)

out_png <- file.path(
  root,
  "00_metadata/core_genome_phylogeny_v1.png"
)

tree <- read.tree(tree_file)

meta <- read_tsv(
  meta_file,
  show_col_types = FALSE
) %>%
  rename(label = Experiment_Accession) %>%
  mutate(
    ST = as.character(ST),
    ST_label = ifelse(ST == "-", "ST unassigned", paste0("ST", ST)),
    display_label = case_when(
      ST == "131" ~ paste0(Master_ID, " | ST131"),
      Phylogroup == "cladeI" ~ paste0(
        Master_ID, " | ", ST_label, " | ", Serotype
      ),
      TRUE ~ NA_character_
    )
  )

# Extra QC before plotting
stopifnot(length(tree$tip.label) == nrow(meta))
stopifnot(setequal(tree$tip.label, meta$label))

p <- ggtree(
  tree,
  layout = "circular",
  linewidth = 0.25
) %<+% meta +
  geom_tippoint(
    aes(
      color = Phylogroup,
      shape = Analysis_Group
    ),
    size = 2,
    alpha = 0.9
  ) +
  geom_tiplab(
    aes(label = display_label),
    size = 2.1,
    offset = 0.003,
    na.rm = TRUE
  ) +
  labs(
    title = "Core-genome phylogeny of 189 Escherichia coli isolates",
    subtitle = "Panaroo core-genome alignment; maximum-likelihood phylogeny",
    color = "Phylogroup",
    shape = "Clinical group"
  ) +
  theme(
    legend.position = "right",
    plot.title = element_text(
      face = "bold",
      size = 14
    ),
    plot.subtitle = element_text(
      size = 10
    )
  )

ggsave(
  out_pdf,
  p,
  width = 12,
  height = 12
)

ggsave(
  out_png,
  p,
  width = 12,
  height = 12,
  dpi = 300
)

cat("Saved:\n")
cat(out_pdf, "\n")
cat(out_png, "\n")
