################################################################################
# 04e_mvmr_diagnostics.R
# Conditional strength, pleiotropy, and robust-method diagnostics for the
# exact-SNP multivariable MR reference analysis.
################################################################################

suppressPackageStartupMessages({
  library(MVMR)
  library(MendelianRandomization)
})

set.seed(42)

project_dir <- Sys.getenv("DII_GALLSTONE_PROJECT_DIR", unset = path.expand("~/DII_Gallstone"))
run_dir <- file.path(project_dir, "reanalysis_20260805")
output_dir <- file.path(run_dir, "output")
log_dir <- file.path(run_dir, "logs")
input_path <- file.path(
  output_dir,
  "mr_multivariable_exact_sensitivity.rds"
)

x <- readRDS(input_path)
h <- x$mvmr_harmonized
exposure_ids <- colnames(h$exposure_beta)
snps <- rownames(h$exposure_beta)

mvmr_input <- format_mvmr(
  BXGs = h$exposure_beta,
  BYG = h$outcome_beta,
  seBXGs = h$exposure_se,
  seBYG = h$outcome_se,
  RSID = snps
)

# BMI and triglyceride instruments include overlapping UK Biobank participants;
# overlap involving the CRP meta-analysis cannot be fully quantified from the
# public metadata. With no source-level cross-trait covariance estimates,
# zero covariance is an explicit approximation rather than a claim that the
# exposure GWAS samples are independent.
conditional_strength <- strength_mvmr(mvmr_input, gencov = 0)
strength_table <- data.frame(
  exposure_id = exposure_ids,
  conditional_F = as.numeric(conditional_strength[1, ]),
  covariance_assumption = "SNP-exposure covariance fixed at zero",
  stringsAsFactors = FALSE
)

pleiotropy <- pleiotropy_mvmr(mvmr_input, gencov = 0)
pleiotropy_table <- data.frame(
  Q = unname(pleiotropy$Qstat),
  df = length(snps) - length(exposure_ids) - 1,
  p_value = unname(pleiotropy$Qpval),
  covariance_assumption = "SNP-exposure covariance fixed at zero",
  stringsAsFactors = FALSE
)

mr_input <- mr_mvinput(
  bx = h$exposure_beta,
  bxse = h$exposure_se,
  by = h$outcome_beta,
  byse = h$outcome_se,
  exposure = exposure_ids,
  outcome = "Cholelithiasis",
  snps = snps
)

ivw <- mr_mvivw(mr_input, model = "default")
ivw_robust <- mr_mvivw(mr_input, model = "default", robust = TRUE)
egger <- mr_mvegger(mr_input, orientate = 3)
median <- mr_mvmedian(mr_input, iterations = 5000, seed = 42)

method_rows <- function(method, estimate, se, lower, upper, p_value) {
  data.frame(
    method = method,
    exposure_id = exposure_ids,
    nsnp = length(snps),
    b = as.numeric(estimate),
    se = as.numeric(se),
    p_value = as.numeric(p_value),
    or = exp(as.numeric(estimate)),
    ci_lower = exp(as.numeric(lower)),
    ci_upper = exp(as.numeric(upper)),
    stringsAsFactors = FALSE
  )
}

robust_results <- rbind(
  method_rows(
    "Multivariable IVW, random effects",
    ivw@Estimate, ivw@StdError, ivw@CILower, ivw@CIUpper, ivw@Pvalue
  ),
  method_rows(
    "Robust multivariable IVW, random effects",
    ivw_robust@Estimate, ivw_robust@StdError,
    ivw_robust@CILower, ivw_robust@CIUpper, ivw_robust@Pvalue
  ),
  method_rows(
    "Multivariable MR-Egger, random effects",
    egger@Estimate, egger@StdError.Est,
    egger@CILower.Est, egger@CIUpper.Est, egger@Pvalue.Est
  ),
  method_rows(
    "Multivariable median",
    median@Estimate, median@StdError,
    median@CILower, median@CIUpper, median@Pvalue
  )
)

egger_intercept <- data.frame(
  orientated_to_exposure = exposure_ids[3],
  intercept = egger@Intercept,
  se = egger@StdError.Int,
  ci_lower = egger@CILower.Int,
  ci_upper = egger@CIUpper.Int,
  p_value = egger@Pvalue.Int,
  stringsAsFactors = FALSE
)

write.csv(
  strength_table,
  file.path(output_dir, "mvmr_exact_conditional_strength.csv"),
  row.names = FALSE
)
write.csv(
  pleiotropy_table,
  file.path(output_dir, "mvmr_exact_pleiotropy.csv"),
  row.names = FALSE
)
write.csv(
  robust_results,
  file.path(output_dir, "mvmr_exact_robust_methods.csv"),
  row.names = FALSE
)
write.csv(
  egger_intercept,
  file.path(output_dir, "mvmr_exact_egger_intercept.csv"),
  row.names = FALSE
)

saveRDS(
  list(
    input_path = input_path,
    mvmr_input = mvmr_input,
    conditional_strength = conditional_strength,
    pleiotropy = pleiotropy,
    mr_input = mr_input,
    ivw = ivw,
    ivw_robust = ivw_robust,
    egger = egger,
    median = median,
    covariance_assumption = "SNP-exposure covariance fixed at zero",
    analysis_date = Sys.Date()
  ),
  file.path(output_dir, "mvmr_exact_diagnostics.rds"),
  compress = "xz"
)

writeLines(
  capture.output(sessionInfo()),
  file.path(log_dir, "sessionInfo_04e.txt")
)

cat("MVMR diagnostics completed.\n")
print(strength_table, row.names = FALSE)
print(pleiotropy_table, row.names = FALSE)
print(robust_results, row.names = FALSE)
