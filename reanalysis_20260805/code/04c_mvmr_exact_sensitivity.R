################################################################################
# 04c_mvmr_exact_sensitivity.R
# Exact-SNP multivariable MR reference analysis without LD proxy substitution.
################################################################################

suppressPackageStartupMessages({
  library(TwoSampleMR)
  library(data.table)
})

set.seed(42)
options(timeout = 900)

project_dir <- Sys.getenv("DII_GALLSTONE_PROJECT_DIR", unset = path.expand("~/DII_Gallstone"))
run_dir <- file.path(project_dir, "reanalysis_20260805")
output_dir <- file.path(run_dir, "output")
log_dir <- file.path(run_dir, "logs")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)

exposure_ids <- c(
  crp = "ieu-b-35",
  bmi = "ieu-b-40",
  triglycerides = "ieu-b-111"
)

cat("Extracting exact-SNP multivariable exposure data...\n")
mvmr_exposure <- mv_extract_exposures(
  id_exposure = exposure_ids,
  clump_r2 = 0.001,
  clump_kb = 10000,
  find_proxies = FALSE
)

finngen_path <- file.path(
  project_dir, "data/mr/finngen_R11_K11_CHOLELITH.gz"
)
finngen <- fread(finngen_path)
if ("#chrom" %in% names(finngen)) setnames(finngen, "#chrom", "chrom")

selected <- finngen[rsids %in% unique(mvmr_exposure$SNP)]
selected <- selected[!duplicated(rsids)]
mvmr_outcome <- format_data(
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
mvmr_outcome$outcome <- "Cholelithiasis, FinnGen R11 K11_CHOLELITH"

mvmr_harmonized <- mv_harmonise_data(mvmr_exposure, mvmr_outcome)
mvmr_result <- mv_multiple(mvmr_harmonized)$result
mvmr_result$or <- exp(mvmr_result$b)
mvmr_result$ci_lower <- exp(mvmr_result$b - qnorm(0.975) * mvmr_result$se)
mvmr_result$ci_upper <- exp(mvmr_result$b + qnorm(0.975) * mvmr_result$se)
mvmr_result$proxy_policy <- "Exact SNPs only; no LD proxy substitution"

write.csv(
  mvmr_result,
  file.path(output_dir, "mr_multivariable_exact_sensitivity.csv"),
  row.names = FALSE
)
saveRDS(
  list(
    exposure_ids = exposure_ids,
    mvmr_exposure = mvmr_exposure,
    mvmr_outcome = mvmr_outcome,
    mvmr_harmonized = mvmr_harmonized,
    result = mvmr_result,
    outcome_file = finngen_path,
    analysis_date = Sys.Date()
  ),
  file.path(output_dir, "mr_multivariable_exact_sensitivity.rds"),
  compress = "xz"
)
writeLines(
  capture.output(sessionInfo()),
  file.path(log_dir, "sessionInfo_04c.txt")
)

cat("Exact-SNP MVMR completed.\n")
print(mvmr_result, row.names = FALSE)
