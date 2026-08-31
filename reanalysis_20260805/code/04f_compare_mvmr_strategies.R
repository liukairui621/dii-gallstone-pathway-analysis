################################################################################
# 04f_compare_mvmr_strategies.R
# Compare proxy-assisted and exact-SNP multivariable MR using identical
# diagnostics and robust estimators.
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

strategy_paths <- c(
  proxy_assisted = file.path(output_dir, "mr_complete_results.rds"),
  exact_snp = file.path(output_dir, "mr_multivariable_exact_sensitivity.rds")
)

method_rows <- function(strategy, exposure_ids, nsnp, method,
                        estimate, se, lower, upper, p_value) {
  data.frame(
    strategy = strategy,
    method = method,
    exposure_id = exposure_ids,
    nsnp = nsnp,
    b = as.numeric(estimate),
    se = as.numeric(se),
    p_value = as.numeric(p_value),
    or = exp(as.numeric(estimate)),
    ci_lower = exp(as.numeric(lower)),
    ci_upper = exp(as.numeric(upper)),
    stringsAsFactors = FALSE
  )
}

analyze_strategy <- function(strategy, input_path) {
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
  strength <- strength_mvmr(mvmr_input, gencov = 0)
  pleiotropy <- pleiotropy_mvmr(mvmr_input, gencov = 0)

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

  methods <- rbind(
    method_rows(
      strategy, exposure_ids, length(snps),
      "Multivariable IVW, random effects",
      ivw@Estimate, ivw@StdError, ivw@CILower, ivw@CIUpper, ivw@Pvalue
    ),
    method_rows(
      strategy, exposure_ids, length(snps),
      "Robust multivariable IVW, random effects",
      ivw_robust@Estimate, ivw_robust@StdError,
      ivw_robust@CILower, ivw_robust@CIUpper, ivw_robust@Pvalue
    ),
    method_rows(
      strategy, exposure_ids, length(snps),
      "Multivariable MR-Egger, random effects",
      egger@Estimate, egger@StdError.Est,
      egger@CILower.Est, egger@CIUpper.Est, egger@Pvalue.Est
    ),
    method_rows(
      strategy, exposure_ids, length(snps),
      "Multivariable median",
      median@Estimate, median@StdError,
      median@CILower, median@CIUpper, median@Pvalue
    )
  )

  list(
    source = x,
    harmonized = h,
    exposure_ids = exposure_ids,
    snps = snps,
    strength = data.frame(
      strategy = strategy,
      exposure_id = exposure_ids,
      conditional_F = as.numeric(strength[1, ]),
      covariance_assumption = "SNP-exposure covariance fixed at zero",
      stringsAsFactors = FALSE
    ),
    overview = data.frame(
      strategy = strategy,
      n_harmonized_snps = length(snps),
      Q = unname(pleiotropy$Qstat),
      Q_df = length(snps) - length(exposure_ids) - 1,
      Q_p_value = unname(pleiotropy$Qpval),
      Q_per_df = unname(pleiotropy$Qstat) /
        (length(snps) - length(exposure_ids) - 1),
      egger_intercept = egger@Intercept,
      egger_intercept_p = egger@Pvalue.Int,
      stringsAsFactors = FALSE
    ),
    methods = methods,
    objects = list(
      mvmr_input = mvmr_input,
      pleiotropy = pleiotropy,
      mr_input = mr_input,
      ivw = ivw,
      ivw_robust = ivw_robust,
      egger = egger,
      median = median
    )
  )
}

results <- Map(
  analyze_strategy,
  strategy = names(strategy_paths),
  input_path = unname(strategy_paths)
)
names(results) <- names(strategy_paths)

overview <- do.call(rbind, lapply(results, `[[`, "overview"))
strength <- do.call(rbind, lapply(results, `[[`, "strength"))
methods <- do.call(rbind, lapply(results, `[[`, "methods"))

proxy_snps <- results$proxy_assisted$snps
exact_snps <- results$exact_snp$snps
snp_comparison <- data.frame(
  SNP = union(proxy_snps, exact_snps),
  in_proxy_assisted = union(proxy_snps, exact_snps) %in% proxy_snps,
  in_exact_snp = union(proxy_snps, exact_snps) %in% exact_snps,
  proxy_dependent = union(proxy_snps, exact_snps) %in%
    setdiff(proxy_snps, exact_snps),
  stringsAsFactors = FALSE
)

common_snps <- intersect(proxy_snps, exact_snps)
proxy_h <- results$proxy_assisted$harmonized
exact_h <- results$exact_snp$harmonized
common_comparison <- data.frame(
  n_common_snps = length(common_snps),
  n_proxy_only_snps = length(setdiff(proxy_snps, exact_snps)),
  n_exact_only_snps = length(setdiff(exact_snps, proxy_snps)),
  max_abs_exposure_beta_difference = max(abs(
    proxy_h$exposure_beta[common_snps, , drop = FALSE] -
      exact_h$exposure_beta[common_snps, , drop = FALSE]
  )),
  max_abs_outcome_beta_difference = max(abs(
    proxy_h$outcome_beta[match(common_snps, rownames(proxy_h$exposure_beta))] -
      exact_h$outcome_beta[match(common_snps, rownames(exact_h$exposure_beta))]
  )),
  stringsAsFactors = FALSE
)

write.csv(
  overview,
  file.path(output_dir, "mvmr_strategy_comparison_overview.csv"),
  row.names = FALSE
)
write.csv(
  strength,
  file.path(output_dir, "mvmr_strategy_comparison_strength.csv"),
  row.names = FALSE
)
write.csv(
  methods,
  file.path(output_dir, "mvmr_strategy_comparison_methods.csv"),
  row.names = FALSE
)
write.csv(
  snp_comparison,
  file.path(output_dir, "mvmr_strategy_snp_comparison.csv"),
  row.names = FALSE
)
write.csv(
  common_comparison,
  file.path(output_dir, "mvmr_strategy_common_snp_audit.csv"),
  row.names = FALSE
)

saveRDS(
  list(
    strategy_paths = strategy_paths,
    results = results,
    overview = overview,
    strength = strength,
    methods = methods,
    snp_comparison = snp_comparison,
    common_comparison = common_comparison,
    covariance_assumption = "SNP-exposure covariance fixed at zero",
    analysis_date = Sys.Date()
  ),
  file.path(output_dir, "mvmr_strategy_comparison.rds"),
  compress = "xz"
)

writeLines(
  capture.output(sessionInfo()),
  file.path(log_dir, "sessionInfo_04f.txt")
)

cat("MVMR strategy comparison completed.\n")
print(overview, row.names = FALSE)
print(strength, row.names = FALSE)
print(common_comparison, row.names = FALSE)
print(methods, row.names = FALSE)
