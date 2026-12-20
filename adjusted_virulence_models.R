library(dplyr)
library(readr)
library(tidyr)

base <- "D:/THESIS_WGS_FULL_BACKUP"

vir <- read_tsv(
  file.path(base, "22_virulencefinder_189/consolidated/virulence_molecular_classification_189.tsv"),
  show_col_types = FALSE
)

dat <- vir %>%
  mutate(
    Analysis_Group = factor(Analysis_Group,
                            levels = c("Intestinal carriage", "Bloodstream/invasive")),
    Phylogroup = relevel(factor(Phylogroup), ref = "A"),
    ST131 = factor(if_else(as.character(ST) == "131", "ST131", "Non-ST131"),
                   levels = c("Non-ST131", "ST131")),
    ExPEC_binary = if_else(ExPEC_JJ_status == "Positive", 1L, 0L),
    UPEC_binary = if_else(UPEC_HM_status == "Positive", 1L, 0L)
  )

extract_effect <- function(model, name, effect_type) {
  s <- summary(model)$coefficients
  idx <- grep("^Analysis_Group", rownames(s))
  beta <- s[idx, "Estimate"]
  se <- s[idx, "Std. Error"]
  p <- s[idx, ncol(s)]
  data.frame(
    Model = name,
    Effect = effect_type,
    Estimate_log = beta,
    SE = se,
    Effect_estimate = exp(beta),
    CI95_low = exp(beta - 1.96 * se),
    CI95_high = exp(beta + 1.96 * se),
    P_value = p
  )
}

pois_test <- glm(
  VirulenceFinder_distinct_gene_count ~ Analysis_Group + Phylogroup,
  family = poisson(link = "log"),
  data = dat
)
dispersion <- sum(residuals(pois_test, type = "pearson")^2) / df.residual(pois_test)

nb_test <- MASS::glm.nb(
  VirulenceFinder_distinct_gene_count ~ Analysis_Group + Phylogroup,
  data = dat,
  control = glm.control(maxit = 100)
)

if (dispersion > 1.5 && AIC(nb_test) + 2 < AIC(pois_test)) {
  fit_burden <- function(data, include_st131 = FALSE) {
    if (include_st131) {
      MASS::glm.nb(
        VirulenceFinder_distinct_gene_count ~ Analysis_Group + Phylogroup + ST131,
        data = data, control = glm.control(maxit = 100)
      )
    } else {
      MASS::glm.nb(
        VirulenceFinder_distinct_gene_count ~ Analysis_Group + Phylogroup,
        data = data, control = glm.control(maxit = 100)
      )
    }
  }
} else {
  fit_burden <- function(data, include_st131 = FALSE) {
    if (include_st131) {
      glm(VirulenceFinder_distinct_gene_count ~ Analysis_Group + Phylogroup + ST131,
          family = poisson(link = "log"), data = data)
    } else {
      glm(VirulenceFinder_distinct_gene_count ~ Analysis_Group + Phylogroup,
          family = poisson(link = "log"), data = data)
    }
  }
}

m_burden <- fit_burden(dat)
m_expec <- glm(ExPEC_binary ~ Analysis_Group + Phylogroup,
               family = binomial(link = "logit"), data = dat)
m_upec <- glm(UPEC_binary ~ Analysis_Group + Phylogroup,
              family = binomial(link = "logit"), data = dat)

primary <- bind_rows(
  extract_effect(m_burden, "Virulence gene burden", "IRR"),
  extract_effect(m_expec, "ExPEC positivity", "OR"),
  extract_effect(m_upec, "UPEC positivity", "OR")
) %>% mutate(Q_value_BH = p.adjust(P_value, method = "BH"))

m_burden_st <- fit_burden(dat, include_st131 = TRUE)
m_expec_st <- glm(ExPEC_binary ~ Analysis_Group + Phylogroup + ST131,
                  family = binomial(link = "logit"), data = dat)
m_upec_st <- glm(UPEC_binary ~ Analysis_Group + Phylogroup + ST131,
                 family = binomial(link = "logit"), data = dat)

st131_results <- bind_rows(
  extract_effect(m_burden_st, "Virulence gene burden + ST131", "IRR"),
  extract_effect(m_expec_st, "ExPEC positivity + ST131", "OR"),
  extract_effect(m_upec_st, "UPEC positivity + ST131", "OR")
) %>% mutate(Q_value_BH = p.adjust(P_value, method = "BH"))

shared_pg <- dat %>%
  count(Phylogroup, Analysis_Group) %>%
  pivot_wider(names_from = Analysis_Group, values_from = n, values_fill = 0) %>%
  filter(`Intestinal carriage` > 0, `Bloodstream/invasive` > 0) %>%
  pull(Phylogroup) %>% as.character()

dat_shared <- dat %>%
  filter(as.character(Phylogroup) %in% shared_pg) %>%
  droplevels()

m_burden_shared <- fit_burden(dat_shared)
m_expec_shared <- glm(ExPEC_binary ~ Analysis_Group + Phylogroup,
                      family = binomial(link = "logit"), data = dat_shared)
m_upec_shared <- glm(UPEC_binary ~ Analysis_Group + Phylogroup,
                     family = binomial(link = "logit"), data = dat_shared)

shared_results <- bind_rows(
  extract_effect(m_burden_shared, "Virulence gene burden, shared phylogroups", "IRR"),
  extract_effect(m_expec_shared, "ExPEC positivity, shared phylogroups", "OR"),
  extract_effect(m_upec_shared, "UPEC positivity, shared phylogroups", "OR")
) %>% mutate(Q_value_BH = p.adjust(P_value, method = "BH"))

outdir <- file.path(base, "adjusted_clinical_source_analysis_FINAL")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

write_tsv(primary, file.path(outdir, "TABLE_adjusted_virulence_primary_FINAL.tsv"))
write_tsv(st131_results, file.path(outdir, "TABLE_adjusted_virulence_ST131_FINAL.tsv"))
write_tsv(shared_results, file.path(outdir, "TABLE_adjusted_virulence_shared_phylogroups_FINAL.tsv"))

options(width = 200)
cat("\nPoisson dispersion =", dispersion, "\n")
cat("Poisson AIC =", AIC(pois_test), "\n")
cat("Negative-binomial AIC =", AIC(nb_test), "\n")
cat("NB theta =", nb_test$theta, "\n")
cat("\nPRIMARY PHYLOGROUP-ADJUSTED VIRULENCE\n")
print(primary, row.names = FALSE)
cat("\nST131 SENSITIVITY\n")
print(st131_results, row.names = FALSE)
cat("\nSHARED-PHYLOGROUP SENSITIVITY\n")
print(shared_results, row.names = FALSE)
