library(dplyr)
library(readr)
library(tidyr)

base <- "D:/THESIS_WGS_FULL_BACKUP"

meta <- read_tsv(file.path(base, "00_metadata/tree_annotation_189.tsv"), show_col_types = FALSE)
amr <- read_tsv(file.path(base, "23_resistome_189/amrfinderplus_AMR_isolate_summary_189_v2.tsv"), show_col_types = FALSE)
mob <- read_tsv(file.path(base, "24_mobilome_189/amr_mob_linkage_v2/amr_mob_isolate_summary_189_v2.tsv"), show_col_types = FALSE)
integron <- read_tsv(file.path(base, "25_integronfinder_189/consolidated/integron_isolate_summary_189.tsv"), show_col_types = FALSE)

dat <- meta %>%
  select(Experiment_Accession, Master_ID, Analysis_Group, Phylogroup, ST) %>%
  left_join(amr %>% select(Experiment_Accession, AMR_total_hits, AMR_distinct_gene_count),
            by = "Experiment_Accession") %>%
  left_join(mob %>% select(Experiment_Accession, n_AMR_hits,
                           n_plasmid_associated_AMR_hits,
                           n_chromosome_associated_AMR_hits,
                           n_unmatched_AMR_hits),
            by = "Experiment_Accession") %>%
  left_join(integron %>% select(Experiment_Accession, Total_Structures, Integron_Positive),
            by = "Experiment_Accession") %>%
  mutate(
    Analysis_Group = factor(Analysis_Group,
                            levels = c("Intestinal carriage", "Bloodstream/invasive")),
    Phylogroup = relevel(factor(Phylogroup), ref = "A"),
    ST131 = factor(if_else(as.character(ST) == "131", "ST131", "Non-ST131"),
                   levels = c("Non-ST131", "ST131")),
    Integron_binary = if_else(Integron_Positive == "YES", 1L, 0L)
  )

extract_exposure <- function(model, model_name, effect_type) {
  s <- summary(model)$coefficients
  idx <- grep("^Analysis_Group", rownames(s))
  if (length(idx) != 1) stop(paste("Cannot identify clinical-group coefficient in", model_name))
  beta <- s[idx, "Estimate"]
  se <- s[idx, "Std. Error"]
  p <- s[idx, ncol(s)]
  data.frame(
    Model = model_name,
    Effect = effect_type,
    Estimate_log = beta,
    SE = se,
    Effect_estimate = exp(beta),
    CI95_low = exp(beta - 1.96 * se),
    CI95_high = exp(beta + 1.96 * se),
    P_value = p,
    stringsAsFactors = FALSE
  )
}

m_total <- MASS::glm.nb(AMR_total_hits ~ Analysis_Group + Phylogroup,
                        data = dat, control = glm.control(maxit = 100))
m_plasmid <- MASS::glm.nb(n_plasmid_associated_AMR_hits ~ Analysis_Group + Phylogroup,
                          data = dat, control = glm.control(maxit = 100))
m_chrom <- glm(n_chromosome_associated_AMR_hits ~ Analysis_Group + Phylogroup,
               family = poisson(link = "log"), data = dat)
m_integron_count <- glm(Total_Structures ~ Analysis_Group + Phylogroup,
                        family = poisson(link = "log"), data = dat)
m_integron_binary <- glm(Integron_binary ~ Analysis_Group + Phylogroup,
                         family = binomial(link = "logit"), data = dat)

primary_results <- bind_rows(
  extract_exposure(m_total, "Total AMR burden", "IRR"),
  extract_exposure(m_plasmid, "Plasmid-associated ARG burden", "IRR"),
  extract_exposure(m_chrom, "Chromosome-associated ARG burden", "IRR"),
  extract_exposure(m_integron_count, "Integron structure burden", "IRR"),
  extract_exposure(m_integron_binary, "Integron positivity", "OR")
) %>% mutate(Q_value_BH = p.adjust(P_value, method = "BH"))

m_total_st131 <- MASS::glm.nb(AMR_total_hits ~ Analysis_Group + Phylogroup + ST131,
                              data = dat, control = glm.control(maxit = 100))
m_plasmid_st131 <- MASS::glm.nb(n_plasmid_associated_AMR_hits ~ Analysis_Group + Phylogroup + ST131,
                                data = dat, control = glm.control(maxit = 100))
m_chrom_st131 <- glm(n_chromosome_associated_AMR_hits ~ Analysis_Group + Phylogroup + ST131,
                     family = poisson(link = "log"), data = dat)
m_integron_count_st131 <- glm(Total_Structures ~ Analysis_Group + Phylogroup + ST131,
                              family = poisson(link = "log"), data = dat)
m_integron_binary_st131 <- glm(Integron_binary ~ Analysis_Group + Phylogroup + ST131,
                               family = binomial(link = "logit"), data = dat)

st131_results <- bind_rows(
  extract_exposure(m_total_st131, "Total AMR burden + ST131", "IRR"),
  extract_exposure(m_plasmid_st131, "Plasmid-associated ARG burden + ST131", "IRR"),
  extract_exposure(m_chrom_st131, "Chromosome-associated ARG burden + ST131", "IRR"),
  extract_exposure(m_integron_count_st131, "Integron structure burden + ST131", "IRR"),
  extract_exposure(m_integron_binary_st131, "Integron positivity + ST131", "OR")
) %>% mutate(Q_value_BH = p.adjust(P_value, method = "BH"))

shared_pg <- dat %>%
  count(Phylogroup, Analysis_Group) %>%
  pivot_wider(names_from = Analysis_Group, values_from = n, values_fill = 0) %>%
  filter(`Intestinal carriage` > 0, `Bloodstream/invasive` > 0) %>%
  pull(Phylogroup) %>% as.character()

dat_shared <- dat %>%
  filter(as.character(Phylogroup) %in% shared_pg) %>%
  droplevels()

m_total_shared <- MASS::glm.nb(AMR_total_hits ~ Analysis_Group + Phylogroup,
                               data = dat_shared, control = glm.control(maxit = 100))
m_plasmid_shared <- MASS::glm.nb(n_plasmid_associated_AMR_hits ~ Analysis_Group + Phylogroup,
                                 data = dat_shared, control = glm.control(maxit = 100))
m_chrom_shared <- glm(n_chromosome_associated_AMR_hits ~ Analysis_Group + Phylogroup,
                      family = poisson(link = "log"), data = dat_shared)
m_integron_count_shared <- glm(Total_Structures ~ Analysis_Group + Phylogroup,
                               family = poisson(link = "log"), data = dat_shared)
m_integron_binary_shared <- glm(Integron_binary ~ Analysis_Group + Phylogroup,
                                family = binomial(link = "logit"), data = dat_shared)

shared_results <- bind_rows(
  extract_exposure(m_total_shared, "Total AMR burden, shared phylogroups", "IRR"),
  extract_exposure(m_plasmid_shared, "Plasmid-associated ARG burden, shared phylogroups", "IRR"),
  extract_exposure(m_chrom_shared, "Chromosome-associated ARG burden, shared phylogroups", "IRR"),
  extract_exposure(m_integron_count_shared, "Integron structure burden, shared phylogroups", "IRR"),
  extract_exposure(m_integron_binary_shared, "Integron positivity, shared phylogroups", "OR")
) %>% mutate(Q_value_BH = p.adjust(P_value, method = "BH"))

diagnostics <- data.frame(
  Outcome = c("Total AMR burden", "Plasmid-associated ARG burden",
              "Chromosome-associated ARG burden", "Integron structure burden"),
  Final_model = c("Negative binomial", "Negative binomial", "Poisson", "Poisson"),
  Dispersion = c(
    NA, NA,
    sum(residuals(m_chrom, type = "pearson")^2) / df.residual(m_chrom),
    sum(residuals(m_integron_count, type = "pearson")^2) / df.residual(m_integron_count)
  ),
  stringsAsFactors = FALSE
)

outdir <- file.path(base, "adjusted_clinical_source_analysis_FINAL")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

write_tsv(primary_results, file.path(outdir, "TABLE_adjusted_resistome_primary_FINAL.tsv"))
write_tsv(st131_results, file.path(outdir, "TABLE_adjusted_resistome_ST131_FINAL.tsv"))
write_tsv(shared_results, file.path(outdir, "TABLE_adjusted_resistome_shared_phylogroups_FINAL.tsv"))
write_tsv(diagnostics, file.path(outdir, "TABLE_final_model_specification.tsv"))
write_tsv(dat, file.path(outdir, "DATASET_adjusted_resistome_189.tsv"))

options(width = 200)
cat("\nFINAL PRIMARY PHYLOGROUP-ADJUSTED RESULTS\n")
print(primary_results, row.names = FALSE)
cat("\nFINAL ST131 SENSITIVITY ANALYSIS\n")
print(st131_results, row.names = FALSE)
cat("\nFINAL SHARED-PHYLOGROUP ANALYSIS\n")
print(shared_results, row.names = FALSE)
cat("\nFINAL MODEL SPECIFICATION\n")
print(diagnostics, row.names = FALSE)
