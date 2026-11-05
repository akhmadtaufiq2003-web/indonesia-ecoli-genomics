#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ape)
  library(vegan)
  library(ggplot2)
  library(dplyr)
  library(readr)
})

args <- commandArgs(trailingOnly = TRUE)

get_arg <- function(flag, default = NULL) {
  i <- match(flag, args)
  if (!is.na(i) && i < length(args)) return(args[i + 1])
  default
}

rtab <- path.expand(get_arg(
  "--rtab",
  "~/THESIS_WGS/19_pangenome_189/bactopia-runs/pangenome-20261007-212807/panaroo/gene_presence_absence.Rtab"
))
meta_file <- path.expand(get_arg(
  "--meta",
  "~/THESIS_WGS/00_metadata/tree_annotation_189.tsv"
))
outdir <- path.expand(get_arg(
  "--outdir",
  "~/THESIS_WGS/20_accessory_genome_189"
))
perms <- as.integer(get_arg("--permutations", "9999"))
accessory_cutoff <- as.numeric(get_arg("--accessory_cutoff", "0.95"))
seed <- as.integer(get_arg("--seed", "20261011"))

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
set.seed(seed)

cat("Accessory-genome analysis\n")
cat("=========================\n")
cat("RTAB: ", rtab, "\n", sep = "")
cat("Meta: ", meta_file, "\n", sep = "")
cat("Out : ", outdir, "\n", sep = "")

if (!file.exists(rtab)) stop("RTAB file not found: ", rtab)
if (!file.exists(meta_file)) stop("Metadata file not found: ", meta_file)

# -----------------------------
# 1. Read and validate metadata
# -----------------------------
meta <- read_tsv(meta_file, show_col_types = FALSE)

required_meta <- c("Experiment_Accession", "Analysis_Group", "Phylogroup")
missing_meta <- setdiff(required_meta, names(meta))
if (length(missing_meta) > 0) {
  stop("Metadata missing required columns: ", paste(missing_meta, collapse = ", "))
}

meta <- meta %>%
  mutate(
    Experiment_Accession = as.character(Experiment_Accession),
    Analysis_Group = as.factor(Analysis_Group),
    Phylogroup = as.factor(Phylogroup)
  )

if (anyDuplicated(meta$Experiment_Accession)) {
  stop("Duplicate Experiment_Accession values in metadata.")
}

# -------------------------------------
# 2. Read Panaroo presence/absence RTAB
# -------------------------------------
pa <- read_tsv(rtab, show_col_types = FALSE)

if (ncol(pa) < 3) stop("RTAB appears malformed.")
gene_col <- names(pa)[1]
sample_cols <- names(pa)[-1]

cat("Genes in RTAB   : ", nrow(pa), "\n", sep = "")
cat("Samples in RTAB : ", length(sample_cols), "\n", sep = "")
cat("Samples in meta : ", nrow(meta), "\n", sep = "")

if (!setequal(sample_cols, meta$Experiment_Accession)) {
  only_rtab <- setdiff(sample_cols, meta$Experiment_Accession)
  only_meta <- setdiff(meta$Experiment_Accession, sample_cols)
  cat("\nSamples only in RTAB:\n")
  print(only_rtab)
  cat("\nSamples only in metadata:\n")
  print(only_meta)
  stop("Sample names do not match exactly between RTAB and metadata.")
}

# Reorder metadata to RTAB sample order.
meta <- meta[match(sample_cols, meta$Experiment_Accession), , drop = FALSE]

# Binary gene x sample matrix.
gene_ids <- as.character(pa[[gene_col]])
mat_gene_sample <- as.matrix(pa[, sample_cols, drop = FALSE])
storage.mode(mat_gene_sample) <- "numeric"
mat_gene_sample[is.na(mat_gene_sample)] <- 0
mat_gene_sample[mat_gene_sample != 0] <- 1

if (!all(mat_gene_sample %in% c(0, 1))) {
  stop("Presence/absence matrix could not be coerced to binary.")
}

# ----------------------------------------
# 3. Gene prevalence and accessory matrix
# ----------------------------------------
n_isolates <- ncol(mat_gene_sample)
gene_n <- rowSums(mat_gene_sample)
gene_prev <- gene_n / n_isolates

gene_stats <- tibble(
  Gene = gene_ids,
  Present_n = gene_n,
  Prevalence = gene_prev,
  Category = case_when(
    gene_prev >= 0.99 ~ "Core (>=99%)",
    gene_prev >= 0.95 ~ "Soft core (95-<99%)",
    gene_prev >= 0.15 ~ "Shell (15-<95%)",
    TRUE ~ "Cloud (<15%)"
  )
)

write_tsv(gene_stats, file.path(outdir, "gene_prevalence_189.tsv"))

accessory_keep <- gene_prev < accessory_cutoff & gene_n > 0
accessory_gene_sample <- mat_gene_sample[accessory_keep, , drop = FALSE]
sample_gene <- t(accessory_gene_sample)

cat("Accessory cutoff: <", accessory_cutoff * 100, "% prevalence\n")
cat("Accessory genes : ", ncol(sample_gene), "\n", sep = "")

if (ncol(sample_gene) < 2) stop("Too few accessory genes after filtering.")

# -------------------------------------
# 4. Jaccard distances across isolates
# -------------------------------------
# binary=TRUE implements binary Jaccard dissimilarity and ignores joint absences.
jaccard <- vegdist(sample_gene, method = "jaccard", binary = TRUE)

write.table(
  as.matrix(jaccard),
  file = file.path(outdir, "accessory_jaccard_distance_matrix.tsv"),
  sep = "\t", quote = FALSE, col.names = NA
)

# ------------------------
# 5. Classical PCoA
# ------------------------
# Jaccard can be non-Euclidean. add=TRUE applies the Cailliez correction.
pcoa <- cmdscale(jaccard, k = 2, eig = TRUE, add = TRUE, x.ret = TRUE)

coords <- as.data.frame(pcoa$points)
names(coords)[1:2] <- c("PCoA1", "PCoA2")
coords$Experiment_Accession <- rownames(coords)
coords <- coords %>%
  left_join(meta, by = "Experiment_Accession")

positive_eig <- pcoa$eig[pcoa$eig > 0]
pct1 <- if (length(positive_eig)) 100 * pcoa$eig[1] / sum(positive_eig) else NA_real_
pct2 <- if (length(positive_eig) > 1) 100 * pcoa$eig[2] / sum(positive_eig) else NA_real_

write_tsv(coords, file.path(outdir, "accessory_jaccard_pcoa_coordinates.tsv"))

# -------------------------------------
# 6. PERMANOVA and PERMDISP
# -------------------------------------
run_permanova <- function(group_var, label) {
  df <- meta %>% select(all_of(group_var))
  names(df) <- "Group"
  df$Group <- droplevels(as.factor(df$Group))

  ad <- adonis2(jaccard ~ Group, data = df, permutations = perms, by = "margin")

  bd <- betadisper(jaccard, group = df$Group, type = "centroid")
  pd <- permutest(bd, permutations = perms)

  ad_df <- as.data.frame(ad)
  ad_df$Term <- rownames(ad_df)
  rownames(ad_df) <- NULL
  write_tsv(ad_df, file.path(outdir, paste0("PERMANOVA_", label, ".tsv")))

  pd_tab <- as.data.frame(pd$tab)
  pd_tab$Term <- rownames(pd_tab)
  rownames(pd_tab) <- NULL
  write_tsv(pd_tab, file.path(outdir, paste0("PERMDISP_", label, ".tsv")))

  list(adonis = ad, betadisper = bd, permutest = pd)
}

res_clinical <- run_permanova("Analysis_Group", "ClinicalGroup")
res_phylo <- run_permanova("Phylogroup", "Phylogroup")


# -------------------------------------
# 7A. Publication-ready plotting palettes
# -------------------------------------
phylo_cols <- c(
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

clin_shapes <- c(
  "Bloodstream/invasive" = 16,
  "Intestinal carriage" = 17
)

# -------------------------------------
# 7. Plots: SAME coordinates, 2 framings
# -------------------------------------
theme_pub <- theme_classic(base_size = 12) +
  theme(
    legend.title = element_text(face = "bold"),
    axis.title = element_text(face = "bold"),
    plot.title = element_text(face = "bold")
  )

p_clin <- ggplot(coords, aes(PCoA1, PCoA2, shape = Analysis_Group)) +
  geom_point(size = 2.8, alpha = 0.80) +
  scale_shape_manual(values = clin_shapes, drop = FALSE) +
  labs(
    x = sprintf("PCoA1 (%.1f%%)", pct1),
    y = sprintf("PCoA2 (%.1f%%)", pct2),
    shape = "Clinical group"
  ) +
  theme_pub

p_phy <- ggplot(coords, aes(PCoA1, PCoA2, colour = Phylogroup)) +
  geom_point(size = 2.8, alpha = 0.82) +
  scale_colour_manual(values = phylo_cols, drop = FALSE) +
  labs(
    x = sprintf("PCoA1 (%.1f%%)", pct1),
    y = sprintf("PCoA2 (%.1f%%)", pct2),
    colour = "Phylogroup"
  ) +
  theme_pub

ggsave(
  file.path(outdir, "PCoA_accessory_Jaccard_clinical_group.png"),
  p_clin, width = 7.2, height = 6.2, dpi = 450
)
ggsave(
  file.path(outdir, "PCoA_accessory_Jaccard_phylogroup.png"),
  p_phy, width = 7.2, height = 6.2, dpi = 450
)
ggsave(
  file.path(outdir, "PCoA_accessory_Jaccard_clinical_group.pdf"),
  p_clin, width = 7.2, height = 6.2
)
ggsave(
  file.path(outdir, "PCoA_accessory_Jaccard_phylogroup.pdf"),
  p_phy, width = 7.2, height = 6.2
)


# -------------------------------------
# 7B. Sensitivity analysis within shared phylogroups
# -------------------------------------
# Clinical-group comparison within phylogroups that have at least 5 isolates
# in EACH clinical group. This reduces, but does not eliminate, collection-level confounding.
shared_counts <- meta %>%
  count(Phylogroup, Analysis_Group, name = "n") %>%
  tidyr::pivot_wider(names_from = Analysis_Group, values_from = n, values_fill = 0)

write_tsv(shared_counts, file.path(outdir, "clinical_counts_within_phylogroup.tsv"))

eligible_phylo <- shared_counts %>%
  filter(`Bloodstream/invasive` >= 5, `Intestinal carriage` >= 5) %>%
  pull(Phylogroup) %>%
  as.character()

sens_results <- list()

for (pg in eligible_phylo) {
  idx <- which(as.character(meta$Phylogroup) == pg)
  sub_meta <- droplevels(meta[idx, , drop = FALSE])
  sub_dist <- as.dist(as.matrix(jaccard)[idx, idx])

  ad <- adonis2(
    sub_dist ~ Analysis_Group,
    data = sub_meta,
    permutations = perms,
    by = "margin"
  )

  bd <- betadisper(sub_dist, group = sub_meta$Analysis_Group, type = "centroid")
  pd <- permutest(bd, permutations = perms)

  ad_df <- as.data.frame(ad)
  ad_df$Term <- rownames(ad_df)
  rownames(ad_df) <- NULL
  ad_df$Phylogroup <- pg
  write_tsv(ad_df, file.path(outdir, paste0("PERMANOVA_ClinicalGroup_within_", pg, ".tsv")))

  pd_df <- as.data.frame(pd$tab)
  pd_df$Term <- rownames(pd_df)
  rownames(pd_df) <- NULL
  pd_df$Phylogroup <- pg
  write_tsv(pd_df, file.path(outdir, paste0("PERMDISP_ClinicalGroup_within_", pg, ".tsv")))

  sens_results[[pg]] <- list(adonis = ad, permutest = pd)
}

# -------------------------------------
# 8. Human-readable summary
# -------------------------------------
capture.output({
  cat("ACCESSORY-GENOME JACCARD / PCoA SUMMARY\n")
  cat("=======================================\n\n")
  cat("Isolates:", n_isolates, "\n")
  cat("Total Panaroo genes:", nrow(mat_gene_sample), "\n")
  cat("Accessory genes (<", accessory_cutoff * 100, "%): ",
      ncol(sample_gene), "\n", sep = "")
  cat("PCoA1 explained positive-eigenvalue variation:", round(pct1, 3), "%\n")
  cat("PCoA2 explained positive-eigenvalue variation:", round(pct2, 3), "%\n")
  cat("Cailliez additive constant:", pcoa$ac, "\n\n")

  cat("PERMANOVA — Clinical group\n")
  print(res_clinical$adonis)
  cat("\nPERMDISP — Clinical group\n")
  print(res_clinical$permutest)

  cat("\n\nPERMANOVA — Phylogroup\n")
  print(res_phylo$adonis)
  cat("\nPERMDISP — Phylogroup\n")
  print(res_phylo$permutest)

  cat("\n\nWITHIN-PHYLOGROUP CLINICAL-GROUP SENSITIVITY ANALYSES\n")
  cat("Eligible phylogroups (>=5 isolates in each clinical group): ",
      ifelse(length(eligible_phylo), paste(eligible_phylo, collapse = ", "), "none"),
      "\n", sep = "")
  if (length(sens_results)) {
    for (pg in names(sens_results)) {
      cat("\nPhylogroup ", pg, " — PERMANOVA\n", sep = "")
      print(sens_results[[pg]]$adonis)
      cat("Phylogroup ", pg, " — PERMDISP\n", sep = "")
      print(sens_results[[pg]]$permutest)
    }
  }

  cat("\n\nINTERPRETATION CAUTION\n")
  cat("Clinical group is strongly confounded with BioProject/time/site and lineage composition.\n")
  cat("Therefore, a significant clinical-group PERMANOVA should be interpreted as collection-level\n")
  cat("accessory-genome structure, not as evidence of a causal bloodstream-vs-carriage effect.\n")
}, file = file.path(outdir, "accessory_genome_analysis_summary.txt"))

cat("\nDONE\n")
cat("Outputs written to: ", outdir, "\n", sep = "")
cat("Please upload these first:\n")
cat("  1. accessory_genome_analysis_summary.txt\n")
cat("  2. PCoA_accessory_Jaccard_clinical_group.png\n")
cat("  3. PCoA_accessory_Jaccard_phylogroup.png\n")
