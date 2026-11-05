#!/usr/bin/env Rscript

ROOT <- path.expand("~/THESIS_WGS")

INFILE <- file.path(
  ROOT,
  "28_integron_amr_mob_master_189",
  "integron_amr_mob_master_189.tsv"
)

OUTDIR <- file.path(
  ROOT,
  "29_integron_amr_mob_stats_189"
)

dir.create(
  OUTDIR,
  recursive = TRUE,
  showWarnings = FALSE
)

BINARY_OUT <- file.path(
  OUTDIR,
  "collection_binary_comparisons_v1.tsv"
)

COUNT_OUT <- file.path(
  OUTDIR,
  "collection_burden_comparisons_v1.tsv"
)

AUDIT_OUT <- file.path(
  OUTDIR,
  "COLLECTION_STATS_AUDIT_v1.txt"
)

df <- read.delim(
  INFILE,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

if (nrow(df) != 189) {
  stop(
    paste0(
      "Expected 189 isolates; found ",
      nrow(df)
    )
  )
}

GROUP1 <- "Bloodstream/invasive"
GROUP0 <- "Intestinal carriage"

observed_groups <- sort(unique(df$Analysis_Group))
expected_groups <- sort(c(GROUP1, GROUP0))

if (!identical(observed_groups, expected_groups)) {
  stop(
    paste(
      "Unexpected Analysis_Group values:",
      paste(observed_groups, collapse = ", ")
    )
  )
}


# ============================================================
# Helpers
# ============================================================

pct <- function(n, d) {
  if (d == 0) return(NA_real_)
  100 * n / d
}


or_ci <- function(a, b, c, d) {

  aa <- a
  bb <- b
  cc <- c
  dd <- d

  if (any(c(aa, bb, cc, dd) == 0)) {
    aa <- aa + 0.5
    bb <- bb + 0.5
    cc <- cc + 0.5
    dd <- dd + 0.5
  }

  OR <- (aa * dd) / (bb * cc)

  se <- sqrt(
    1 / aa +
    1 / bb +
    1 / cc +
    1 / dd
  )

  low <- exp(log(OR) - 1.96 * se)
  high <- exp(log(OR) + 1.96 * se)

  c(
    OR = OR,
    low = low,
    high = high
  )
}


rr_ci <- function(a, b, c, d) {

  aa <- a
  bb <- b
  cc <- c
  dd <- d

  if (aa == 0 || cc == 0) {
    aa <- aa + 0.5
    bb <- bb + 0.5
    cc <- cc + 0.5
    dd <- dd + 0.5
  }

  n1 <- aa + bb
  n0 <- cc + dd

  p1 <- aa / n1
  p0 <- cc / n0

  RR <- p1 / p0

  se <- sqrt(
    (1 / aa) - (1 / n1) +
    (1 / cc) - (1 / n0)
  )

  low <- exp(log(RR) - 1.96 * se)
  high <- exp(log(RR) + 1.96 * se)

  c(
    RR = RR,
    low = low,
    high = high
  )
}


# ============================================================
# Binary endpoints
# ============================================================

binary_vars <- c(
  Integron_Positive =
    "Any IntegronFinder structure",

  Has_Complete_Integron =
    "Complete integron",

  Has_Strict_Complete_Integron_ARG =
    ">=1 strict complete-integron ARG",

  Has_Strict_Plasmid_Associated_Integron_ARG =
    ">=1 strict plasmid-associated complete-integron ARG",

  Has_Strict_Chromosome_Associated_Integron_ARG =
    ">=1 strict chromosome-associated complete-integron ARG"
)


binary_results <- list()

for (var in names(binary_vars)) {

  label <- binary_vars[[var]]

  g1 <- df[df$Analysis_Group == GROUP1, var]
  g0 <- df[df$Analysis_Group == GROUP0, var]

  a <- sum(g1 == "YES")
  b <- sum(g1 != "YES")

  c <- sum(g0 == "YES")
  d <- sum(g0 != "YES")

  mat <- matrix(
    c(a, b, c, d),
    nrow = 2,
    byrow = TRUE
  )

  ft <- fisher.test(
    mat,
    alternative = "two.sided"
  )

  ORci <- or_ci(a, b, c, d)
  RRci <- rr_ci(a, b, c, d)

  binary_results[[length(binary_results) + 1]] <- data.frame(
    Endpoint = label,
    Variable = var,

    Bloodstream_positive_n = a,
    Bloodstream_total_n = a + b,
    Bloodstream_pct = pct(a, a + b),

    Carriage_positive_n = c,
    Carriage_total_n = c + d,
    Carriage_pct = pct(c, c + d),

    Odds_Ratio = ORci["OR"],
    OR_95CI_low = ORci["low"],
    OR_95CI_high = ORci["high"],

    Risk_Ratio = RRci["RR"],
    RR_95CI_low = RRci["low"],
    RR_95CI_high = RRci["high"],

    Fisher_p = ft$p.value,

    stringsAsFactors = FALSE
  )
}

binary_df <- do.call(
  rbind,
  binary_results
)

binary_df$BH_FDR_q <- p.adjust(
  binary_df$Fisher_p,
  method = "BH"
)


# ============================================================
# Count / burden endpoints
# ============================================================

count_vars <- c(
  AMR_Hit_Count =
    "Total AMR hit burden",

  Plasmid_Associated_ARG_Hits =
    "Plasmid-associated ARG burden",

  Chromosome_Associated_ARG_Hits =
    "Chromosome-associated ARG burden",

  Total_Integron_Structures =
    "Total IntegronFinder structure burden",

  Complete_Integron_Count =
    "Complete integron burden",

  Strict_Complete_Integron_ARG_Hits =
    "Strict complete-integron ARG burden",

  Strict_Complete_Integron_ARG_Plasmid =
    "Strict plasmid-associated complete-integron ARG burden",

  CALIN_Inside_ARG_Hits =
    "CALIN-associated ARG burden"
)


count_results <- list()

for (var in names(count_vars)) {

  label <- count_vars[[var]]

  x <- as.numeric(
    df[df$Analysis_Group == GROUP1, var]
  )

  y <- as.numeric(
    df[df$Analysis_Group == GROUP0, var]
  )

  if (any(is.na(x)) || any(is.na(y))) {
    stop(
      paste(
        "NA detected in numeric variable:",
        var
      )
    )
  }

  wt <- wilcox.test(
    x,
    y,
    alternative = "two.sided",
    exact = FALSE,
    correct = TRUE
  )

  # R wilcox.test reports W = rank sum minus n1(n1+1)/2,
  # equivalent to Mann-Whitney U for group x.
  U <- unname(wt$statistic)

  rbc <- (
    2 * U / (length(x) * length(y))
    - 1
  )

  qx <- quantile(
    x,
    probs = c(0.25, 0.75),
    names = FALSE,
    type = 7
  )

  qy <- quantile(
    y,
    probs = c(0.25, 0.75),
    names = FALSE,
    type = 7
  )

  count_results[[length(count_results) + 1]] <- data.frame(
    Endpoint = label,
    Variable = var,

    Bloodstream_n = length(x),
    Bloodstream_median = median(x),
    Bloodstream_Q1 = qx[1],
    Bloodstream_Q3 = qx[2],

    Carriage_n = length(y),
    Carriage_median = median(y),
    Carriage_Q1 = qy[1],
    Carriage_Q3 = qy[2],

    Mann_Whitney_U = U,
    Rank_Biserial_Correlation = rbc,
    Mann_Whitney_p = wt$p.value,

    stringsAsFactors = FALSE
  )
}

count_df <- do.call(
  rbind,
  count_results
)

count_df$BH_FDR_q <- p.adjust(
  count_df$Mann_Whitney_p,
  method = "BH"
)


# ============================================================
# Write outputs
# ============================================================

write.table(
  binary_df,
  file = BINARY_OUT,
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

write.table(
  count_df,
  file = COUNT_OUT,
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)


# ============================================================
# Audit
# ============================================================

sink(AUDIT_OUT)

cat(
  "COLLECTION-LEVEL INTEGRON/AMR/MOB STATISTICS AUDIT v1\n"
)

cat(
  "====================================================\n\n"
)

cat(
  "Input isolates:",
  nrow(df),
  "\n"
)

cat(
  "Bloodstream/invasive:",
  sum(df$Analysis_Group == GROUP1),
  "\n"
)

cat(
  "Intestinal carriage:",
  sum(df$Analysis_Group == GROUP0),
  "\n"
)

cat(
  "\nBinary endpoints tested:",
  nrow(binary_df),
  "\n"
)

cat(
  "Count/burden endpoints tested:",
  nrow(count_df),
  "\n"
)

cat(
  "\nIMPORTANT INTERPRETATION\n"
)

cat(
  "------------------------\n"
)

cat(
  "These are unadjusted exploratory comparisons between collection groups.\n"
)

cat(
  "Analysis_Group may be confounded by lineage, BioProject, sampling period, geography, and other study-level factors.\n"
)

cat(
  "Statistical significance must not be interpreted as evidence that bloodstream origin causes higher integron or plasmid-associated ARG burden.\n"
)

cat(
  "Adjusted and lineage-aware analyses should be considered before etiologic interpretation.\n"
)

sink()


cat("DONE\n")
cat("Binary :", BINARY_OUT, "\n")
cat("Burden :", COUNT_OUT, "\n")
cat("Audit  :", AUDIT_OUT, "\n")
