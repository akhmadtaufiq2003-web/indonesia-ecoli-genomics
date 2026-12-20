library(dplyr)
library(readr)
library(tidyr)
library(logistf)

base <- "D:/THESIS_WGS_FULL_BACKUP"

dat <- read_tsv(
  file.path(
    base,
    "22_virulencefinder_189/consolidated/virulence_molecular_classification_189.tsv"
  ),
  show_col_types = FALSE
) %>%
  mutate(
    Analysis_Group = factor(
      Analysis_Group,
      levels = c("Intestinal carriage", "Bloodstream/invasive")
    ),
    Phylogroup = factor(Phylogroup),
    Phylogroup = relevel(Phylogroup, ref = "A"),
    ST131 = factor(
      if_else(as.character(ST) == "131", "ST131", "Non-ST131"),
      levels = c("Non-ST131", "ST131")
    ),
    ExPEC_binary = if_else(ExPEC_JJ_status == "Positive", 1L, 0L),
    UPEC_binary  = if_else(UPEC_HM_status == "Positive", 1L, 0L)
  )

cat("\n========================================\n")
cat("RAW COUNTS\n")
cat("========================================\n")

cat("\nExPEC:\n")
print(table(dat$Analysis_Group, dat$ExPEC_JJ_status))

cat("\nUPEC:\n")
print(table(dat$Analysis_Group, dat$UPEC_HM_status))

cat("\nExPEC by phylogroup:\n")
print(xtabs(~ Analysis_Group + Phylogroup + ExPEC_JJ_status, data = dat))

cat("\nUPEC by phylogroup:\n")
print(xtabs(~ Analysis_Group + Phylogroup + UPEC_HM_status, data = dat))

extract_firth <- function(model, name) {
  coef_name <- grep("^Analysis_Group", names(model$coefficients), value = TRUE)

  if (length(coef_name) != 1) {
    stop(paste("Cannot identify clinical-group coefficient:", name))
  }

  beta <- model$coefficients[coef_name]
  low <- model$ci.lower[coef_name]
  high <- model$ci.upper[coef_name]
  p <- model$prob[coef_name]

  data.frame(
    Model = name,
    Effect = "OR",
    Estimate_log = beta,
    Effect_estimate = exp(beta),
    CI95_low = exp(low),
    CI95_high = exp(high),
    P_value = p,
    stringsAsFactors = FALSE
  )
}

expec_primary <- logistf(
  ExPEC_binary ~ Analysis_Group + Phylogroup,
  data = dat
)

upec_primary <- logistf(
  UPEC_binary ~ Analysis_Group + Phylogroup,
  data = dat
)

primary <- bind_rows(
  extract_firth(expec_primary, "ExPEC positivity"),
  extract_firth(upec_primary, "UPEC positivity")
) %>%
  mutate(Q_value_BH = p.adjust(P_value, method = "BH"))

expec_st131 <- logistf(
  ExPEC_binary ~ Analysis_Group + Phylogroup + ST131,
  data = dat
)

upec_st131 <- logistf(
  UPEC_binary ~ Analysis_Group + Phylogroup + ST131,
  data = dat
)

st131 <- bind_rows(
  extract_firth(expec_st131, "ExPEC positivity + ST131"),
  extract_firth(upec_st131, "UPEC positivity + ST131")
) %>%
  mutate(Q_value_BH = p.adjust(P_value, method = "BH"))

shared_pg <- dat %>%
  count(Phylogroup, Analysis_Group) %>%
  pivot_wider(
    names_from = Analysis_Group,
    values_from = n,
    values_fill = 0
  ) %>%
  filter(
    `Intestinal carriage` > 0,
    `Bloodstream/invasive` > 0
  ) %>%
  pull(Phylogroup) %>%
  as.character()

dat_shared <- dat %>%
  filter(as.character(Phylogroup) %in% shared_pg) %>%
  droplevels()

expec_shared <- logistf(
  ExPEC_binary ~ Analysis_Group + Phylogroup,
  data = dat_shared
)

upec_shared <- logistf(
  UPEC_binary ~ Analysis_Group + Phylogroup,
  data = dat_shared
)

shared <- bind_rows(
  extract_firth(expec_shared, "ExPEC positivity, shared phylogroups"),
  extract_firth(upec_shared, "UPEC positivity, shared phylogroups")
) %>%
  mutate(Q_value_BH = p.adjust(P_value, method = "BH"))

outdir <- file.path(
  base,
  "adjusted_clinical_source_analysis_FINAL"
)

dir.create(
  outdir,
  recursive = TRUE,
  showWarnings = FALSE
)

write_tsv(
  primary,
  file.path(outdir, "TABLE_adjusted_ExPEC_UPEC_Firth_primary_FINAL.tsv")
)

write_tsv(
  st131,
  file.path(outdir, "TABLE_adjusted_ExPEC_UPEC_Firth_ST131_FINAL.tsv")
)

write_tsv(
  shared,
  file.path(outdir, "TABLE_adjusted_ExPEC_UPEC_Firth_shared_phylogroups_FINAL.tsv")
)

options(width = 200)

cat("\n========================================\n")
cat("FIRTH PRIMARY RESULTS\n")
cat("========================================\n")
print(primary, row.names = FALSE)

cat("\n========================================\n")
cat("FIRTH ST131 SENSITIVITY\n")
cat("========================================\n")
print(st131, row.names = FALSE)

cat("\n========================================\n")
cat("FIRTH SHARED-PHYLOGROUP SENSITIVITY\n")
cat("========================================\n")
print(shared, row.names = FALSE)
