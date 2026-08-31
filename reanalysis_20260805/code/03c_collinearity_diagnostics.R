################################################################################
# 03c_collinearity_diagnostics.R
# Survey-weighted correlation and collinearity diagnostics for the candidate
# pathway variables in both NHANES cycles.
################################################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(survey)
})

options(survey.lonely.psu = "adjust")

project_dir <- Sys.getenv("DII_GALLSTONE_PROJECT_DIR", unset = path.expand("~/DII_Gallstone"))
run_dir <- file.path(project_dir, "reanalysis_20260805")
data_dir <- file.path(run_dir, "data_derived")
output_dir <- file.path(run_dir, "output")
table_dir <- file.path(run_dir, "tables")
log_dir <- file.path(run_dir, "logs")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)

primary <- readRDS(file.path(data_dir, "primary_analysis_cohort.rds"))
validation <- readRDS(file.path(data_dir, "validation_analysis_cohort.rds"))

covariates <- c(
  "age", "sex_f", "race_r", "education_r", "pir_r", "smoking_status",
  "alcohol_status_f", "pa_binary", "diabetes_r", "hypertension_f",
  "lipid_med_f", "estrogen_f", "energy_use"
)
core_variables <- c("exposure_use", "bmi", "cap", "ln_hscrp")
mediators <- c("bmi", "cap", "ln_hscrp")

prepare_scheme <- function(data, scheme = c("day1", "two_day")) {
  scheme <- match.arg(scheme)
  data$exposure_use <- if (scheme == "day1") data$dii_day1 else data$dii_two_day
  data$energy_use <- if (scheme == "day1") data$energy_day1 else data$energy_two_day
  data$weight_use <- if (scheme == "day1") data$weight_day1 else data$weight_two_day
  flag <- if (scheme == "day1") "pathway_common_day1" else "pathway_common_two_day"
  data[data[[flag]], , drop = FALSE]
}

weighted_vif <- function(data, target, adjustment_variables) {
  rhs <- setdiff(adjustment_variables, target)
  formula <- reformulate(rhs, response = target)
  fit <- lm(formula, data = data, weights = weight_use)
  r_squared <- summary(fit)$r.squared
  data.frame(
    variable = target,
    r_squared_from_other_predictors = r_squared,
    vif = 1 / (1 - r_squared),
    tolerance = 1 - r_squared,
    stringsAsFactors = FALSE
  )
}

condition_index_table <- function(correlation_matrix, block) {
  eigenvalues <- eigen(correlation_matrix, symmetric = TRUE, only.values = TRUE)$values
  eigenvalues[eigenvalues < .Machine$double.eps] <- .Machine$double.eps
  condition_indices <- sqrt(max(eigenvalues) / eigenvalues)
  data.frame(
    block = block,
    dimension = seq_along(eigenvalues),
    eigenvalue = eigenvalues,
    condition_index = condition_indices,
    maximum_condition_index = max(condition_indices),
    stringsAsFactors = FALSE
  )
}

analyze_collinearity <- function(data, cohort, scheme) {
  analysis_data <- prepare_scheme(data, scheme)
  design <- svydesign(
    ids = ~psu,
    strata = ~strata,
    weights = ~weight_use,
    nest = TRUE,
    data = analysis_data
  )

  mediator_covariance <- as.matrix(svyvar(
    ~bmi + cap + ln_hscrp,
    design = design,
    na.rm = TRUE
  ))
  core_covariance <- as.matrix(svyvar(
    ~exposure_use + bmi + cap + ln_hscrp,
    design = design,
    na.rm = TRUE
  ))
  mediator_correlation <- cov2cor(mediator_covariance)
  core_correlation <- cov2cor(core_covariance)

  correlation_long <- as.data.frame(
    as.table(mediator_correlation),
    stringsAsFactors = FALSE
  )
  names(correlation_long) <- c("variable_1", "variable_2", "correlation")

  vif_adjustment <- c(core_variables, covariates)
  vif_results <- bind_rows(lapply(
    core_variables,
    weighted_vif,
    data = analysis_data,
    adjustment_variables = vif_adjustment
  ))

  condition_results <- bind_rows(
    condition_index_table(mediator_correlation, "BMI, CAP, and ln(hs-CRP)"),
    condition_index_table(core_correlation, "DII, BMI, CAP, and ln(hs-CRP)")
  )

  add_metadata <- function(x) {
    x$cohort <- cohort
    x$scheme <- scheme
    x$n <- nrow(analysis_data)
    x$cases <- sum(analysis_data$gallstone_binary == 1)
    x$design_df <- degf(design)
    x$weight <- if (scheme == "day1") {
      "Day 1 dietary recall weight"
    } else {
      "Two-day dietary recall weight"
    }
    x
  }

  list(
    correlation = add_metadata(correlation_long),
    vif = add_metadata(vif_results),
    condition = add_metadata(condition_results)
  )
}

analyses <- list(
  primary_day1 = analyze_collinearity(
    primary, "NHANES 2017-March 2020", "day1"
  ),
  primary_two_day = analyze_collinearity(
    primary, "NHANES 2017-March 2020", "two_day"
  ),
  validation_day1 = analyze_collinearity(
    validation, "NHANES August 2021-August 2023", "day1"
  ),
  validation_two_day = analyze_collinearity(
    validation, "NHANES August 2021-August 2023", "two_day"
  )
)

correlations <- bind_rows(lapply(analyses, `[[`, "correlation"))
vif <- bind_rows(lapply(analyses, `[[`, "vif"))
condition_indices <- bind_rows(lapply(analyses, `[[`, "condition"))

write.csv(
  correlations,
  file.path(output_dir, "mediator_weighted_correlations.csv"),
  row.names = FALSE
)
write.csv(
  vif,
  file.path(output_dir, "mediator_weighted_vif.csv"),
  row.names = FALSE
)
write.csv(
  condition_indices,
  file.path(output_dir, "mediator_condition_indices.csv"),
  row.names = FALSE
)

day1_correlations <- correlations %>%
  filter(scheme == "day1", variable_1 != variable_2) %>%
  mutate(pair = ifelse(variable_1 < variable_2,
                       paste(variable_1, variable_2, sep = "-"),
                       paste(variable_2, variable_1, sep = "-"))) %>%
  distinct(cohort, pair, .keep_all = TRUE) %>%
  select(cohort, n, cases, pair, correlation)

day1_vif <- vif %>%
  filter(scheme == "day1", variable %in% mediators) %>%
  select(cohort, n, cases, variable, vif, tolerance)

day1_condition <- condition_indices %>%
  filter(scheme == "day1") %>%
  group_by(cohort, block, n, cases) %>%
  summarise(
    maximum_condition_index = max(condition_index),
    .groups = "drop"
  )

supplementary <- bind_rows(
  day1_correlations %>%
    transmute(
      cohort, n, cases,
      diagnostic = "Survey-weighted correlation",
      variable_or_block = pair,
      estimate = correlation
    ),
  day1_vif %>%
    transmute(
      cohort, n, cases,
      diagnostic = "Weighted VIF",
      variable_or_block = variable,
      estimate = vif
    ),
  day1_condition %>%
    transmute(
      cohort, n, cases,
      diagnostic = "Maximum condition index",
      variable_or_block = block,
      estimate = maximum_condition_index
    )
)

write.csv(
  supplementary,
  file.path(table_dir, "Supplementary_Table_collinearity_diagnostics.csv"),
  row.names = FALSE
)

writeLines(
  capture.output(sessionInfo()),
  file.path(log_dir, "sessionInfo_03c.txt")
)

cat("Survey-weighted collinearity diagnostics completed.\n")
print(supplementary, row.names = FALSE)
