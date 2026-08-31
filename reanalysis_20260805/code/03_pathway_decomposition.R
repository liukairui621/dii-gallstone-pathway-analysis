################################################################################
# 03_pathway_decomposition.R
# Survey-design-aware coefficient-product pathway decomposition.
#
# BMI, CAP, and ln(hs-CRP) are evaluated first in separate models and then in a
# single parallel competing model. Variance is estimated with 1,000 bootstrap
# replicate weights generated from each NHANES multistage survey design.
# Results are reported on the log-odds scale. Because the source data are
# cross-sectional and the outcome is binary, estimates are interpreted as
# descriptive indirect effects, not as identified causal mediation effects.
################################################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(survey)
})

options(survey.lonely.psu = "adjust")

project_dir <- Sys.getenv("DII_GALLSTONE_PROJECT_DIR", unset = path.expand("~/DII_Gallstone"))
run_dir <- file.path(project_dir, "reanalysis_20260805")
data_dir <- file.path(run_dir, "data_derived")
table_dir <- file.path(run_dir, "tables")
output_dir <- file.path(run_dir, "output")
log_dir <- file.path(run_dir, "logs")
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

primary <- readRDS(file.path(data_dir, "primary_analysis_cohort.rds"))
validation <- readRDS(file.path(data_dir, "validation_analysis_cohort.rds"))

covariates <- c(
  "age", "sex_f", "race_r", "education_r", "pir_r", "smoking_status",
  "alcohol_status_f", "pa_binary", "diabetes_r", "hypertension_f",
  "lipid_med_f", "estrogen_f", "energy_use"
)

make_formulas <- function() {
  adjustment <- paste(covariates, collapse = " + ")
  list(
    a_bmi = as.formula(paste("bmi ~ exposure_use +", adjustment)),
    a_cap = as.formula(paste("cap ~ exposure_use +", adjustment)),
    a_crp = as.formula(paste("ln_hscrp ~ exposure_use +", adjustment)),
    y_bmi = as.formula(paste(
      "gallstone_binary ~ exposure_use + bmi +", adjustment
    )),
    y_cap = as.formula(paste(
      "gallstone_binary ~ exposure_use + cap +", adjustment
    )),
    y_crp = as.formula(paste(
      "gallstone_binary ~ exposure_use + ln_hscrp +", adjustment
    )),
    y_parallel = as.formula(paste(
      "gallstone_binary ~ exposure_use + bmi + cap + ln_hscrp +", adjustment
    )),
    total = as.formula(paste(
      "gallstone_binary ~ exposure_use +", adjustment
    ))
  )
}

prepare_scheme <- function(data, scheme = c("day1", "two_day")) {
  scheme <- match.arg(scheme)
  data$exposure_use <- if (scheme == "day1") data$dii_day1 else data$dii_two_day
  data$energy_use <- if (scheme == "day1") data$energy_day1 else data$energy_two_day
  data$weight_use <- if (scheme == "day1") data$weight_day1 else data$weight_two_day
  flag <- if (scheme == "day1") "pathway_common_day1" else "pathway_common_two_day"
  data[data[[flag]], , drop = FALSE]
}

theta_function <- function(weights, data, formulas) {
  positive <- weights > 0
  weights <- weights / mean(weights[positive])
  data$.analysis_weight <- weights

  fit_lm <- function(formula) {
    lm(formula, data = data, weights = .analysis_weight)
  }
  fit_glm <- function(formula) {
    suppressWarnings(glm(
      formula,
      data = data,
      weights = .analysis_weight,
      family = quasibinomial()
    ))
  }

  a_bmi <- coef(fit_lm(formulas$a_bmi))["exposure_use"]
  a_cap <- coef(fit_lm(formulas$a_cap))["exposure_use"]
  a_crp <- coef(fit_lm(formulas$a_crp))["exposure_use"]

  y_bmi <- coef(fit_glm(formulas$y_bmi))
  y_cap <- coef(fit_glm(formulas$y_cap))
  y_crp <- coef(fit_glm(formulas$y_crp))
  y_parallel <- coef(fit_glm(formulas$y_parallel))
  total_model <- coef(fit_glm(formulas$total))

  total <- total_model["exposure_use"]
  direct_parallel <- y_parallel["exposure_use"]
  indirect_bmi_single <- a_bmi * y_bmi["bmi"]
  indirect_cap_single <- a_cap * y_cap["cap"]
  indirect_crp_single <- a_crp * y_crp["ln_hscrp"]
  indirect_bmi_parallel <- a_bmi * y_parallel["bmi"]
  indirect_cap_parallel <- a_cap * y_parallel["cap"]
  indirect_crp_parallel <- a_crp * y_parallel["ln_hscrp"]

  c(
    total = total,
    direct_parallel = direct_parallel,
    indirect_bmi_single = indirect_bmi_single,
    indirect_cap_single = indirect_cap_single,
    indirect_crp_single = indirect_crp_single,
    indirect_bmi_parallel = indirect_bmi_parallel,
    indirect_cap_parallel = indirect_cap_parallel,
    indirect_crp_parallel = indirect_crp_parallel,
    proportion_bmi_parallel = 100 * indirect_bmi_parallel / total,
    proportion_cap_parallel = 100 * indirect_cap_parallel / total,
    proportion_crp_parallel = 100 * indirect_crp_parallel / total
  )
}

extract_svy_term <- function(model, term, label, design_df) {
  estimate <- unname(coef(model)[term])
  standard_error <- sqrt(vcov(model)[term, term])
  critical <- qt(0.975, df = design_df)
  data.frame(
    path = label,
    term = term,
    estimate = estimate,
    standard_error = standard_error,
    ci_lower = estimate - critical * standard_error,
    ci_upper = estimate + critical * standard_error,
    p_value = 2 * pt(-abs(estimate / standard_error), df = design_df),
    stringsAsFactors = FALSE
  )
}

fit_path_models <- function(design, formulas) {
  design_df <- degf(design)
  a_bmi <- svyglm(formulas$a_bmi, design = design)
  a_cap <- svyglm(formulas$a_cap, design = design)
  a_crp <- svyglm(formulas$a_crp, design = design)
  y_parallel <- svyglm(
    formulas$y_parallel,
    design = design,
    family = quasibinomial()
  )
  total <- svyglm(
    formulas$total,
    design = design,
    family = quasibinomial()
  )

  bind_rows(
    extract_svy_term(a_bmi, "exposure_use", "DII to BMI", design_df),
    extract_svy_term(a_cap, "exposure_use", "DII to CAP", design_df),
    extract_svy_term(a_crp, "exposure_use", "DII to ln(hs-CRP)", design_df),
    extract_svy_term(
      y_parallel, "bmi", "BMI to gallstone, adjusted for CAP and CRP", design_df
    ),
    extract_svy_term(
      y_parallel, "cap", "CAP to gallstone, adjusted for BMI and CRP", design_df
    ),
    extract_svy_term(
      y_parallel, "ln_hscrp", "ln(hs-CRP) to gallstone, adjusted for BMI and CAP",
      design_df
    ),
    extract_svy_term(
      y_parallel, "exposure_use", "Direct DII association in parallel model", design_df
    ),
    extract_svy_term(total, "exposure_use", "Total DII association", design_df)
  )
}

format_p <- function(p) {
  if (is.na(p)) return(NA_character_)
  if (p < 0.001) return("<0.001")
  sprintf("%.3f", p)
}

run_pathway <- function(
    data,
    cohort_label,
    scheme = c("day1", "two_day"),
    replicates = 1000,
    seed = 42) {
  scheme <- match.arg(scheme)
  analysis_data <- prepare_scheme(data, scheme)
  formulas <- make_formulas()

  design <- svydesign(
    ids = ~psu,
    strata = ~strata,
    weights = ~weight_use,
    nest = TRUE,
    data = analysis_data
  )
  design_df <- degf(design)

  set.seed(seed)
  replicate_design <- as.svrepdesign(
    design,
    type = "bootstrap",
    replicates = replicates,
    mse = TRUE
  )
  replicate_result <- withReplicates(
    replicate_design,
    theta = theta_function,
    formulas = formulas,
    return.replicates = TRUE
  )

  estimates <- as.numeric(replicate_result$theta)
  names(estimates) <- names(replicate_result$theta)
  variance <- attr(replicate_result$theta, "var")
  standard_error <- sqrt(diag(variance))
  critical <- qt(0.975, df = design_df)

  summary <- data.frame(
    cohort = cohort_label,
    scheme = scheme,
    n = nrow(analysis_data),
    cases = sum(analysis_data$gallstone_binary == 1),
    design_df = design_df,
    bootstrap_replicates = replicates,
    statistic = sub("\\.exposure_use$", "", names(estimates)),
    estimate = estimates,
    standard_error = standard_error,
    ci_lower = estimates - critical * standard_error,
    ci_upper = estimates + critical * standard_error,
    p_value = 2 * pt(-abs(estimates / standard_error), df = design_df),
    stringsAsFactors = FALSE
  )

  path_details <- fit_path_models(design, formulas)
  path_details$cohort <- cohort_label
  path_details$scheme <- scheme
  path_details$n <- nrow(analysis_data)
  path_details$cases <- sum(analysis_data$gallstone_binary == 1)
  path_details$design_df <- design_df

  correlation <- cov2cor(as.matrix(svyvar(
    ~bmi + cap + ln_hscrp,
    design = design,
    na.rm = TRUE
  )))
  correlation_long <- as.data.frame(as.table(correlation), stringsAsFactors = FALSE)
  names(correlation_long) <- c("variable_1", "variable_2", "correlation")
  correlation_long$cohort <- cohort_label
  correlation_long$scheme <- scheme
  correlation_long$weight_method <- if (scheme == "day1") {
    "Survey-weighted with Day 1 dietary recall weight"
  } else {
    "Survey-weighted with two-day dietary recall weight"
  }

  list(
    summary = summary,
    path_details = path_details,
    correlation = correlation_long,
    replicate_estimates = replicate_result$replicates,
    metadata = list(
      cohort = cohort_label,
      scheme = scheme,
      n = nrow(analysis_data),
      cases = sum(analysis_data$gallstone_binary == 1),
      design_df = design_df,
      replicates = replicates,
      seed = seed,
      exposure = if (scheme == "day1") {
        "Day 1 DII"
      } else {
        "Mean DII among complete two-day respondents"
      },
      weight = if (scheme == "day1") {
        "Day 1 dietary sample weight"
      } else {
        "Two-day dietary sample weight"
      }
    )
  )
}

cat("Running primary Day 1 pathway analysis...\n")
primary_day1 <- run_pathway(
  primary, "NHANES 2017-March 2020", "day1", 1000, 42
)
cat("Running primary complete two-day sensitivity analysis...\n")
primary_two_day <- run_pathway(
  primary, "NHANES 2017-March 2020", "two_day", 1000, 43
)
cat("Running validation Day 1 pathway analysis...\n")
validation_day1 <- run_pathway(
  validation, "NHANES August 2021-August 2023", "day1", 1000, 44
)
cat("Running validation complete two-day sensitivity analysis...\n")
validation_two_day <- run_pathway(
  validation, "NHANES August 2021-August 2023", "two_day", 1000, 45
)

all_results <- list(
  primary_day1 = primary_day1,
  primary_two_day = primary_two_day,
  validation_day1 = validation_day1,
  validation_two_day = validation_two_day
)

all_summary <- bind_rows(lapply(all_results, `[[`, "summary"))
all_paths <- bind_rows(lapply(all_results, `[[`, "path_details"))
all_correlations <- bind_rows(lapply(all_results, `[[`, "correlation"))

write.csv(all_summary, file.path(output_dir, "pathway_all_statistics.csv"), row.names = FALSE)
write.csv(all_paths, file.path(output_dir, "pathway_component_paths.csv"), row.names = FALSE)
write.csv(all_correlations, file.path(output_dir, "mediator_correlations.csv"), row.names = FALSE)

main_statistics <- c(
  "total",
  "indirect_bmi_single",
  "indirect_cap_single",
  "indirect_crp_single",
  "indirect_bmi_parallel",
  "indirect_cap_parallel",
  "indirect_crp_parallel",
  "direct_parallel"
)
main_table <- all_summary %>%
  filter(scheme == "day1", statistic %in% main_statistics) %>%
  mutate(
    model = case_when(
      statistic == "total" ~ "Total association",
      statistic == "direct_parallel" ~ "Direct association in parallel model",
      grepl("single$", statistic) ~ "Single-candidate model",
      grepl("parallel$", statistic) ~ "Parallel competing model",
      TRUE ~ statistic
    ),
    pathway = case_when(
      grepl("bmi", statistic) ~ "BMI",
      grepl("cap", statistic) ~ "CAP",
      grepl("crp", statistic) ~ "ln(hs-CRP)",
      statistic == "total" ~ "DII total",
      statistic == "direct_parallel" ~ "DII direct",
      TRUE ~ statistic
    )
  )
write.csv(main_table, file.path(table_dir, "Table3_pathway_results_numeric.csv"), row.names = FALSE)

main_formatted <- main_table %>%
  mutate(
    indirect_effect_95ci = sprintf(
      "%.4f (%.4f to %.4f)", estimate, ci_lower, ci_upper
    ),
    p = vapply(p_value, format_p, character(1))
  ) %>%
  select(cohort, model, pathway, n, cases, indirect_effect_95ci, p)
write.csv(main_formatted, file.path(table_dir, "Table3_pathway_results_formatted.csv"), row.names = FALSE)

sensitivity_table <- all_summary %>%
  filter(
    scheme == "two_day",
    statistic %in% c(
      "total", "indirect_bmi_parallel", "indirect_cap_parallel",
      "indirect_crp_parallel"
    )
  )
write.csv(sensitivity_table, file.path(table_dir, "Supplementary_Table_two_day_pathway.csv"), row.names = FALSE)

replicate_archive <- lapply(all_results, function(result) {
  list(
    summary = result$summary,
    path_details = result$path_details,
    correlation = result$correlation,
    replicate_estimates = result$replicate_estimates,
    metadata = result$metadata
  )
})
saveRDS(
  replicate_archive,
  file.path(output_dir, "pathway_replicate_results.rds"),
  compress = "xz"
)

writeLines(capture.output(sessionInfo()), file.path(log_dir, "sessionInfo_03.txt"))

cat("\nPrimary and validation Day 1 results:\n")
print(main_formatted, row.names = FALSE)
cat("\nComplete two-day sensitivity results:\n")
print(sensitivity_table, row.names = FALSE)
