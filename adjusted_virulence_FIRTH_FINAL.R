library(dplyr)
library(readr)
library(tidyr)
library(logistf)

base <- "D:/THESIS_WGS_FULL_BACKUP"

dat <- read_tsv(
  file.path(base, "22_virulencefinder_189/consolidated/virulence_molecular_classification_189.tsv"),
  show_col_types = FALSE
) %>%
  mutate(
    Analysis_Group = factor(Analysis_Group,
                            levels = c("Intestinal carriage", "Bloodstream/invasive")),
    Phylogroup = relevel(factor(Phylogroup), ref = "A"),
    ST131 = factor(if_else(as.character(ST) == "131", "ST131", "Non-ST131"),
                   levels = c("Non-ST131", "ST131")),
    ExPEC_binary = if_else(ExPEC_JJ_status == "Positive", 1L, 0L),
    UPEC_binary = if_else(UPEC_HM_status == "Positive", 1L, 0L)
  )

extract_firth <- function(model, name) {
  coef_name <- grep("^Analysis_Group", names(model$coefficients), value = TRUE)
  if (length(coef_name) != 1) stop(paste("Cannot identify clinical-group coefficient:", name))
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

ctl <- logistf.control(maxit = 500, maxstep = 2)
plctl <- logistpl.control(maxit = 500)

expec_primary <- logistf(ExPEC_binary ~ Analysis_Group + Phylogroup,
                         data = dat, control = ctl, plcontrol = plctl)
upec_primary <- logistf(UPEC_binary ~ Analysis_Group + Phylogroup,
                        data = dat, control = ctl, plcontrol = plctl)

primary <- bind_rows(
  extract_firth(expec_primary, "ExPEC positivity"),
  extract_firth(upec_primary, "UPEC positivity")
) %>% mutate(Q_value_BH = p.adjust(P_value, method = "BH"))

expec_st131 <- logistf(ExPEC_binary ~ Analysis_Group + Phylogroup + ST131,
                       data = dat, control = ctl, plcontrol = plctl)
upec_st131 <- logistf(UPEC_binary ~ Analysis_Group + Phylogroup + ST131,
                      data = dat, control = ctl, plcontrol = plctl)

st131 <- bind_rows(
  extract_firth(expec_st131, "ExPEC positivity + ST131"),
  extract_firth(upec_st131, "UPEC positivity + ST131")
) %>% mutate(Q_value_BH = p.adjust(P_value, method = "BH"))

shared_pg <- dat %>%
  count(Phylogroup, Analysis_Group) %>%
  pivot_wider(names_from = Analysis_Group, values_from = n, values_fill = 0) %>%
  filter(`Intestinal carriage` > 0, `Bloodstream/invasive` > 0) %>%
  pull(Phylogroup) %>% as.character()

dat_shared <- dat %>%
  filter(as.character(Phylogroup) %in% shared_pg) %>%
  droplevels()

expec_shared <- logistf(ExPEC_binary ~ Analysis_Group + Phylogroup,
                        data = dat_shared, control = ctl, plcontrol = plctl)
upec_shared <- logistf(UPEC_binary ~ Analysis_Group + Phylogroup,
                       data = dat_shared, control = ctl, plcontrol = plctl)

shared <- bind_rows(
  extract_firth(expec_shared, "ExPEC positivity, shared phylogroups"),
  extract_firth(upec_shared, "UPEC positivity, shared phylogroups")
) %>% mutate(Q_value_BH = p.adjust(P_value, method = "BH"))

outdir <- file.path(base, "adjusted_clinical_source_analysis_FINAL")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

write_tsv(primary, file.path(outdir, "TABLE_adjusted_ExPEC_UPEC_Firth_primary_FINAL.tsv"))
write_tsv(st131, file.path(outdir, "TABLE_adjusted_ExPEC_UPEC_Firth_ST131_FINAL.tsv"))
write_tsv(shared, file.path(outdir, "TABLE_adjusted_ExPEC_UPEC_Firth_shared_phylogroups_FINAL.tsv"))

options(width = 200)
cat("\nFIRTH PRIMARY RESULTS\n")
print(primary, row.names = FALSE)
cat("\nFIRTH ST131 SENSITIVITY\n")
print(st131, row.names = FALSE)
cat("\nFIRTH SHARED-PHYLOGROUP SENSITIVITY\n")
print(shared, row.names = FALSE)
