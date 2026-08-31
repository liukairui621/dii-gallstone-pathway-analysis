################################################################################
# 04_mr_analysis.R
# Reproducible two-sample and multivariable Mendelian randomization analyses.
#
# Exposure instruments are downloaded from IEU OpenGWAS and archived. Outcome
# associations are extracted from the local FinnGen R11 K11_CHOLELITH summary
# file. The script never inserts numeric results manually.
################################################################################

suppressPackageStartupMessages({
  library(TwoSampleMR)
  library(ieugwasr)
  library(data.table)
  library(dplyr)
})

set.seed(42)
options(timeout = 900)

project_dir <- Sys.getenv("DII_GALLSTONE_PROJECT_DIR", unset = path.expand("~/DII_Gallstone"))
run_dir <- file.path(project_dir, "reanalysis_20260805")
mr_dir <- file.path(run_dir, "mr")
output_dir <- file.path(run_dir, "output")
table_dir <- file.path(run_dir, "tables")
log_dir <- file.path(run_dir, "logs")
dir.create(mr_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

finngen_path <- file.path(
  project_dir, "data/mr/finngen_R11_K11_CHOLELITH.gz"
)

exposure_ids <- c(
  crp = "ieu-b-35",
  bmi = "ieu-b-40",
  triglycerides = "ieu-b-111",
  nafld = "ebi-a-GCST90091033"
)

extract_with_retry <- function(id, attempts = 4) {
  last_error <- NULL
  for (attempt in seq_len(attempts)) {
    result <- tryCatch(
      extract_instruments(
        outcomes = id,
        p1 = 5e-8,
        clump = TRUE,
        r2 = 0.001,
        kb = 10000
      ),
      error = function(e) {
        last_error <<- e
        NULL
      }
    )
    if (!is.null(result) && nrow(result) > 0) return(result)
    if (attempt < attempts) Sys.sleep(15 * attempt)
  }
  stop("Instrument extraction failed for ", id, ": ", conditionMessage(last_error))
}

cat("Extracting and archiving exposure instruments...\n")
exposures <- lapply(exposure_ids, extract_with_retry)
for (name in names(exposures)) {
  write.csv(
    exposures[[name]],
    file.path(mr_dir, paste0("instruments_", name, ".csv")),
    row.names = FALSE
  )
}

cat("Reading FinnGen outcome summary data...\n")
finngen <- fread(finngen_path)
if ("#chrom" %in% names(finngen)) setnames(finngen, "#chrom", "chrom")

format_finngen_outcome <- function(snps) {
  selected <- finngen[rsids %in% unique(snps)]
  selected <- selected[!duplicated(rsids)]
  result <- format_data(
    as.data.frame(selected),
    type = "outcome",
    snp_col = "rsids",
    beta_col = "beta",
    se_col = "sebeta",
    eaf_col = "af_alt",
    effect_allele_col = "alt",
    other_allele_col = "ref",
    pval_col = "pval",
    chr_col = "chrom",
    pos_col = "pos"
  )
  result$outcome <- "Cholelithiasis, FinnGen R11 K11_CHOLELITH"
  result
}

add_or <- function(result) {
  result$or <- exp(result$b)
  result$ci_lower <- exp(result$b - qnorm(0.975) * result$se)
  result$ci_upper <- exp(result$b + qnorm(0.975) * result$se)
  result
}

run_univariable <- function(exposure, label) {
  outcome <- format_finngen_outcome(exposure$SNP)
  harmonized <- harmonise_data(exposure, outcome, action = 2)
  harmonized$F_statistic <-
    (harmonized$beta.exposure / harmonized$se.exposure)^2
  harmonized$mr_keep <- harmonized$mr_keep &
    !is.na(harmonized$F_statistic) & harmonized$F_statistic >= 10

  methods <- if (sum(harmonized$mr_keep) >= 3) {
    c("mr_ivw", "mr_egger_regression", "mr_weighted_median")
  } else if (sum(harmonized$mr_keep) == 2) {
    "mr_ivw"
  } else {
    "mr_wald_ratio"
  }
  result <- add_or(mr(harmonized, method_list = methods))
  result$analysis <- label

  heterogeneity <- if (sum(harmonized$mr_keep) >= 3) {
    mr_heterogeneity(harmonized)
  } else {
    data.frame()
  }
  pleiotropy <- if (sum(harmonized$mr_keep) >= 3) {
    mr_pleiotropy_test(harmonized)
  } else {
    data.frame()
  }

  list(
    result = result,
    harmonized = harmonized,
    heterogeneity = heterogeneity,
    pleiotropy = pleiotropy,
    f_summary = data.frame(
      analysis = label,
      n_instruments = sum(harmonized$mr_keep),
      f_min = min(harmonized$F_statistic[harmonized$mr_keep]),
      f_median = median(harmonized$F_statistic[harmonized$mr_keep]),
      f_mean = mean(harmonized$F_statistic[harmonized$mr_keep])
    )
  )
}

cat("Running univariable MR...\n")
crp <- run_univariable(exposures$crp, "Circulating CRP")
bmi <- run_univariable(exposures$bmi, "BMI")
nafld <- run_univariable(exposures$nafld, "GWAS-defined NAFLD proxy")

cat("Running cis-CRP analysis...\n")
crp_instruments <- exposures$crp
cis_crp <- crp_instruments[
  !is.na(crp_instruments$chr.exposure) &
    crp_instruments$chr.exposure == 1 &
    crp_instruments$pos.exposure >= 159212289 &
    crp_instruments$pos.exposure <= 160214589,
  , drop = FALSE
]
cis_crp_result <- run_univariable(cis_crp, "cis-CRP")

cat("Running PNPLA3/TM6SF2 analysis...\n")
cis_nafld_assoc <- extract_outcome_data(
  snps = c("rs738409", "rs58542926"),
  outcomes = exposure_ids["nafld"],
  proxies = FALSE
)
if (is.null(cis_nafld_assoc) ||
    !all(c("rs738409", "rs58542926") %in% cis_nafld_assoc$SNP)) {
  stop(
    "Expected exact associations for PNPLA3 rs738409 and TM6SF2 ",
    "rs58542926; found: ",
    paste(cis_nafld_assoc$SNP, collapse = ", ")
  )
}
cis_nafld <- format_data(
  as.data.frame(cis_nafld_assoc),
  type = "exposure",
  snp_col = "SNP",
  beta_col = "beta.outcome",
  se_col = "se.outcome",
  effect_allele_col = "effect_allele.outcome",
  other_allele_col = "other_allele.outcome",
  eaf_col = "eaf.outcome",
  pval_col = "pval.outcome",
  chr_col = "chr.outcome",
  pos_col = "pos.outcome"
)
cis_nafld$exposure <- "GWAS-defined NAFLD proxy"
cis_nafld$id.exposure <- unname(exposure_ids["nafld"])
cis_nafld_result <- run_univariable(
  cis_nafld,
  "PNPLA3/TM6SF2 NAFLD proxy"
)

univariable_checkpoint <- bind_rows(
  crp$result,
  cis_crp_result$result,
  bmi$result,
  nafld$result,
  cis_nafld_result$result
)
write.csv(
  univariable_checkpoint,
  file.path(output_dir, "mr_univariable_results.csv"),
  row.names = FALSE
)
write.csv(
  bind_rows(crp$f_summary, bmi$f_summary, nafld$f_summary,
            cis_crp_result$f_summary, cis_nafld_result$f_summary),
  file.path(output_dir, "mr_instrument_strength.csv"),
  row.names = FALSE
)
saveRDS(
  list(
    exposure_ids = exposure_ids,
    exposures = exposures,
    crp = crp,
    cis_crp = cis_crp_result,
    bmi = bmi,
    nafld = nafld,
    cis_nafld = cis_nafld_result,
    outcome_file = finngen_path,
    analysis_date = Sys.Date()
  ),
  file.path(output_dir, "mr_univariable_checkpoint.rds"),
  compress = "xz"
)
cat("Univariable MR checkpoint saved.\n")

if (identical(Sys.getenv("STOP_AFTER_UNIVARIABLE"), "1")) {
  writeLines(
    capture.output(sessionInfo()),
    file.path(log_dir, "sessionInfo_04_univariable.txt")
  )
  cat("STOP_AFTER_UNIVARIABLE=1; ending after checkpoint.\n")
  quit(save = "no", status = 0)
}

cat("Running multivariable MR...\n")
extract_mvmr_with_retry <- function(attempts = 3) {
  last_error <- NULL
  for (attempt in seq_len(attempts)) {
    result <- tryCatch(
      mv_extract_exposures(
        id_exposure = exposure_ids[c("crp", "bmi", "triglycerides")],
        clump_r2 = 0.001,
        clump_kb = 10000,
        find_proxies = TRUE
      ),
      error = function(e) {
        last_error <<- e
        NULL
      }
    )
    if (!is.null(result) && nrow(result) > 0) return(result)
    if (attempt < attempts) {
      wait_seconds <- 60 * attempt
      cat(
        "Proxy-assisted MVMR extraction attempt ", attempt,
        " failed; retrying in ", wait_seconds, " seconds: ",
        conditionMessage(last_error), "\n", sep = ""
      )
      Sys.sleep(wait_seconds)
    }
  }
  stop(
    "Proxy-assisted MVMR extraction failed after ", attempts,
    " attempts: ", conditionMessage(last_error)
  )
}

mvmr_exposure <- extract_mvmr_with_retry()
mvmr_outcome <- format_finngen_outcome(unique(mvmr_exposure$SNP))
mvmr_harmonized <- mv_harmonise_data(mvmr_exposure, mvmr_outcome)
mvmr <- mv_multiple(mvmr_harmonized)$result
mvmr$or <- exp(mvmr$b)
mvmr$ci_lower <- exp(mvmr$b - qnorm(0.975) * mvmr$se)
mvmr$ci_upper <- exp(mvmr$b + qnorm(0.975) * mvmr$se)

cat("Running IL6R proxy analysis...\n")
il6r_crp <- extract_outcome_data(snps = "rs2228145", outcomes = exposure_ids["crp"])
il6r_outcome_row <- finngen[rsids == "rs2228145"][1]
if (nrow(il6r_outcome_row) != 1 || nrow(il6r_crp) != 1) {
  stop("Could not retrieve the IL6R proxy associations")
}
il6r_beta <- il6r_outcome_row$beta / il6r_crp$beta.outcome
il6r_se <- il6r_outcome_row$sebeta / abs(il6r_crp$beta.outcome)
il6r <- data.frame(
  analysis = "IL6R proxy",
  method = "Wald ratio",
  nsnp = 1,
  b = il6r_beta,
  se = il6r_se,
  pval = 2 * pnorm(-abs(il6r_beta / il6r_se)),
  or = exp(il6r_beta),
  ci_lower = exp(il6r_beta - qnorm(0.975) * il6r_se),
  ci_upper = exp(il6r_beta + qnorm(0.975) * il6r_se),
  stringsAsFactors = FALSE
)

univariable_results <- bind_rows(
  crp$result,
  cis_crp_result$result,
  bmi$result,
  nafld$result,
  cis_nafld_result$result
)
write.csv(
  univariable_results,
  file.path(output_dir, "mr_univariable_results.csv"),
  row.names = FALSE
)
write.csv(mvmr, file.path(output_dir, "mr_multivariable_results.csv"), row.names = FALSE)
write.csv(il6r, file.path(output_dir, "mr_il6r_result.csv"), row.names = FALSE)

write.csv(
  bind_rows(crp$f_summary, bmi$f_summary, nafld$f_summary,
            cis_crp_result$f_summary, cis_nafld_result$f_summary),
  file.path(output_dir, "mr_instrument_strength.csv"),
  row.names = FALSE
)
write.csv(
  bind_rows(crp$heterogeneity, bmi$heterogeneity, nafld$heterogeneity),
  file.path(output_dir, "mr_heterogeneity.csv"),
  row.names = FALSE
)
write.csv(
  bind_rows(crp$pleiotropy, bmi$pleiotropy, nafld$pleiotropy),
  file.path(output_dir, "mr_pleiotropy.csv"),
  row.names = FALSE
)

write.csv(crp$harmonized, file.path(mr_dir, "harmonized_crp.csv"), row.names = FALSE)
write.csv(bmi$harmonized, file.path(mr_dir, "harmonized_bmi.csv"), row.names = FALSE)
write.csv(nafld$harmonized, file.path(mr_dir, "harmonized_nafld.csv"), row.names = FALSE)
write.csv(cis_crp_result$harmonized, file.path(mr_dir, "harmonized_cis_crp.csv"), row.names = FALSE)
write.csv(cis_nafld_result$harmonized, file.path(mr_dir, "harmonized_cis_nafld.csv"), row.names = FALSE)

format_p <- function(p) {
  if (p < 0.001) "<0.001" else sprintf("%.3f", p)
}

pick_method <- function(result, method_pattern) {
  result[grepl(method_pattern, result$method, ignore.case = TRUE), ][1, ]
}

table_rows <- bind_rows(
  pick_method(crp$result, "Inverse variance weighted"),
  pick_method(crp$result, "Weighted median"),
  pick_method(cis_crp_result$result, "Inverse variance weighted"),
  pick_method(bmi$result, "Inverse variance weighted"),
  pick_method(nafld$result, "Inverse variance weighted"),
  pick_method(nafld$result, "Weighted median"),
  pick_method(cis_nafld_result$result, "Inverse variance weighted")
)
table_rows$source <- "Univariable MR"

mvmr_table <- mvmr %>%
  transmute(
    analysis = exposure,
    method = "Multivariable IVW",
    nsnp = nsnp,
    b = b,
    se = se,
    pval = pval,
    or = or,
    ci_lower = ci_lower,
    ci_upper = ci_upper,
    source = "Multivariable MR"
  )

table4 <- bind_rows(
  table_rows %>%
    transmute(
      analysis = analysis,
      method = method,
      nsnp = nsnp,
      b = b,
      se = se,
      pval = pval,
      or = or,
      ci_lower = ci_lower,
      ci_upper = ci_upper,
      source = source
    ),
  mvmr_table,
  il6r %>%
    transmute(analysis, method, nsnp, b, se, pval, or, ci_lower, ci_upper,
              source = "Single-variant proxy")
)
table4$or_95ci <- sprintf(
  "%.2f (%.2f-%.2f)", table4$or, table4$ci_lower, table4$ci_upper
)
table4$p <- vapply(table4$pval, format_p, character(1))
write.csv(table4, file.path(table_dir, "Table4_MR_results_numeric.csv"), row.names = FALSE)
write.csv(
  table4[, c("source", "analysis", "method", "nsnp", "or_95ci", "p")],
  file.path(table_dir, "Table4_MR_results_formatted.csv"),
  row.names = FALSE
)

archive <- list(
  exposure_ids = exposure_ids,
  exposures = exposures,
  crp = crp,
  cis_crp = cis_crp_result,
  bmi = bmi,
  nafld = nafld,
  cis_nafld = cis_nafld_result,
  mvmr_exposure = mvmr_exposure,
  mvmr_harmonized = mvmr_harmonized,
  mvmr = mvmr,
  il6r = il6r,
  outcome_file = finngen_path,
  analysis_date = Sys.Date()
)
saveRDS(archive, file.path(output_dir, "mr_complete_results.rds"), compress = "xz")

writeLines(capture.output(sessionInfo()), file.path(log_dir, "sessionInfo_04.txt"))

cat("MR analysis completed.\n")
print(table4[, c("source", "analysis", "method", "nsnp", "or_95ci", "p")], row.names = FALSE)
