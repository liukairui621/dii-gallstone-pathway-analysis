################################################################################
# 02_descriptive_association.R
# Survey-weighted baseline characteristics, DII-gallstone association models,
# restricted cubic spline, and subgroup analyses for both NHANES cycles.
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

base_covariates <- c(
  "age", "sex_f", "race_r", "education_r", "pir_r", "smoking_status",
  "alcohol_status_f", "pa_binary", "diabetes_r", "hypertension_f",
  "lipid_med_f", "estrogen_f", "energy_day1"
)
full_covariates <- c(base_covariates[1:12], "bmi", "energy_day1")

make_design <- function(data, subset_flag = NULL, weight = "weight_day1") {
  if (!is.null(subset_flag)) {
    data <- data[data[[subset_flag]], , drop = FALSE]
  }
  svydesign(
    ids = ~psu,
    strata = ~strata,
    weights = as.formula(paste0("~", weight)),
    nest = TRUE,
    data = data
  )
}

format_p <- function(p) {
  if (is.na(p)) return(NA_character_)
  if (p < 0.001) return("<0.001")
  sprintf("%.3f", p)
}

extract_term <- function(model, term, design_df, cohort, model_name, exposure_label) {
  beta <- unname(coef(model)[term])
  standard_error <- sqrt(vcov(model)[term, term])
  critical <- qt(0.975, df = design_df)
  statistic <- beta / standard_error
  data.frame(
    cohort = cohort,
    model = model_name,
    exposure = exposure_label,
    term = term,
    n = nrow(model$model),
    cases = sum(model$y > 0, na.rm = TRUE),
    design_df = design_df,
    log_or = beta,
    standard_error = standard_error,
    or = exp(beta),
    ci_lower = exp(beta - critical * standard_error),
    ci_upper = exp(beta + critical * standard_error),
    p_value = 2 * pt(-abs(statistic), df = design_df),
    stringsAsFactors = FALSE
  )
}

weighted_cutpoints <- function(design, variable, probabilities) {
  result <- svyquantile(
    as.formula(paste0("~", variable)),
    design,
    quantiles = probabilities,
    na.rm = TRUE,
    ci = FALSE
  )
  as.numeric(result[[1]])
}

fit_association_models <- function(data, cohort_label) {
  d1 <- make_design(data, "association_model1")
  d2 <- make_design(data, "association_model2")
  d3 <- make_design(data, "association_model3")

  m1 <- svyglm(
    gallstone_binary ~ dii_day1,
    design = d1,
    family = quasibinomial()
  )
  m2 <- svyglm(
    gallstone_binary ~ dii_day1 + age + sex_f + race_r,
    design = d2,
    family = quasibinomial()
  )
  m3_formula <- as.formula(paste(
    "gallstone_binary ~ dii_day1 +",
    paste(full_covariates, collapse = " + ")
  ))
  m3 <- svyglm(m3_formula, design = d3, family = quasibinomial())

  continuous <- bind_rows(
    extract_term(m1, "dii_day1", degf(d1), cohort_label, "Model 1", "DII per 1-unit increase"),
    extract_term(m2, "dii_day1", degf(d2), cohort_label, "Model 2", "DII per 1-unit increase"),
    extract_term(m3, "dii_day1", degf(d3), cohort_label, "Model 3", "DII per 1-unit increase")
  )

  tertile_cutpoints <- weighted_cutpoints(d1, "dii_day1", c(1 / 3, 2 / 3))
  data$dii_tertile <- cut(
    data$dii_day1,
    breaks = c(-Inf, tertile_cutpoints, Inf),
    labels = c("T1", "T2", "T3"),
    include.lowest = TRUE
  )
  data$dii_tertile_score <- as.numeric(data$dii_tertile)

  td1 <- make_design(data, "association_model1")
  td2 <- make_design(data, "association_model2")
  td3 <- make_design(data, "association_model3")

  t1 <- svyglm(gallstone_binary ~ dii_tertile, design = td1, family = quasibinomial())
  t2 <- svyglm(
    gallstone_binary ~ dii_tertile + age + sex_f + race_r,
    design = td2,
    family = quasibinomial()
  )
  t3 <- svyglm(
    as.formula(paste(
      "gallstone_binary ~ dii_tertile +",
      paste(full_covariates, collapse = " + ")
    )),
    design = td3,
    family = quasibinomial()
  )

  trend1 <- svyglm(
    gallstone_binary ~ dii_tertile_score,
    design = td1,
    family = quasibinomial()
  )
  trend2 <- svyglm(
    gallstone_binary ~ dii_tertile_score + age + sex_f + race_r,
    design = td2,
    family = quasibinomial()
  )
  trend3 <- svyglm(
    as.formula(paste(
      "gallstone_binary ~ dii_tertile_score +",
      paste(full_covariates, collapse = " + ")
    )),
    design = td3,
    family = quasibinomial()
  )

  tertile_rows <- list()
  row_index <- 1L
  for (specification in list(
    list(model = t1, trend = trend1, design = td1, name = "Model 1"),
    list(model = t2, trend = trend2, design = td2, name = "Model 2"),
    list(model = t3, trend = trend3, design = td3, name = "Model 3")
  )) {
    for (term in c("dii_tertileT2", "dii_tertileT3")) {
      tertile_rows[[row_index]] <- extract_term(
        specification$model,
        term,
        degf(specification$design),
        cohort_label,
        specification$name,
        paste0(sub("dii_tertile", "", term), " vs T1")
      )
      row_index <- row_index + 1L
    }
    trend_row <- extract_term(
      specification$trend,
      "dii_tertile_score",
      degf(specification$design),
      cohort_label,
      specification$name,
      "P for trend"
    )
    trend_row$or <- NA_real_
    trend_row$ci_lower <- NA_real_
    trend_row$ci_upper <- NA_real_
    tertile_rows[[row_index]] <- trend_row
    row_index <- row_index + 1L
  }

  list(
    continuous = continuous,
    tertiles = bind_rows(tertile_rows),
    cutpoints = data.frame(
      cohort = cohort_label,
      lower_cutpoint = tertile_cutpoints[1],
      upper_cutpoint = tertile_cutpoints[2]
    ),
    model3_data = td3$variables,
    model3_design = td3,
    model3 = m3
  )
}

association_primary <- fit_association_models(primary, "NHANES 2017-March 2020")
association_validation <- fit_association_models(validation, "NHANES August 2021-August 2023")

association_results <- bind_rows(
  association_primary$continuous,
  association_validation$continuous,
  association_primary$tertiles,
  association_validation$tertiles
)
write.csv(association_results, file.path(table_dir, "Table2_association_results_numeric.csv"), row.names = FALSE)
write.csv(
  bind_rows(association_primary$cutpoints, association_validation$cutpoints),
  file.path(output_dir, "dii_weighted_tertile_cutpoints.csv"),
  row.names = FALSE
)

association_formatted <- association_results %>%
  mutate(
    estimate_95ci = ifelse(
      is.na(or),
      "-",
      sprintf("%.2f (%.2f-%.2f)", or, ci_lower, ci_upper)
    ),
    p = vapply(p_value, format_p, character(1))
  ) %>%
  select(cohort, model, exposure, n, cases, estimate_95ci, p)
write.csv(association_formatted, file.path(table_dir, "Table2_association_results_formatted.csv"), row.names = FALSE)

################################################################################
# Baseline characteristics in the primary common pathway sample
################################################################################

baseline_data <- primary[primary$pathway_common_day1, , drop = FALSE]
baseline_data$gallstone_group <- factor(
  baseline_data$gallstone_binary,
  levels = c(0, 1),
  labels = c("No gallstone disease", "Gallstone disease")
)
baseline_data$bmi_category <- cut(
  baseline_data$bmi,
  breaks = c(-Inf, 25, 30, Inf),
  labels = c("<25", "25-<30", ">=30"),
  right = FALSE
)
baseline_data$cap_263 <- factor(
  ifelse(baseline_data$cap >= 263, "Yes", "No"),
  levels = c("No", "Yes")
)
baseline_data$cap_300 <- factor(
  ifelse(baseline_data$cap >= 300, "Yes", "No"),
  levels = c("No", "Yes")
)
baseline_data$crp_gt10 <- factor(
  ifelse(baseline_data$hscrp > 10, "Yes", "No"),
  levels = c("No", "Yes")
)

baseline_design <- svydesign(
  ids = ~psu,
  strata = ~strata,
  weights = ~weight_day1,
  nest = TRUE,
  data = baseline_data
)

weighted_mean_format <- function(design, variable) {
  result <- svymean(as.formula(paste0("~", variable)), design, na.rm = TRUE)
  sprintf("%.2f (%.2f)", coef(result)[1], SE(result)[1])
}

weighted_median_format <- function(design, variable) {
  result <- svyquantile(
    as.formula(paste0("~", variable)),
    design,
    quantiles = c(0.25, 0.5, 0.75),
    na.rm = TRUE,
    ci = FALSE
  )
  value <- as.numeric(result[[1]])
  sprintf("%.2f [%.2f, %.2f]", value[2], value[1], value[3])
}

continuous_rows <- function(variable, label, distribution = c("mean", "median")) {
  distribution <- match.arg(distribution)
  formatter <- if (distribution == "mean") weighted_mean_format else weighted_median_format
  overall <- formatter(baseline_design, variable)
  no_design <- subset(baseline_design, gallstone_binary == 0)
  yes_design <- subset(baseline_design, gallstone_binary == 1)
  no_value <- formatter(no_design, variable)
  yes_value <- formatter(yes_design, variable)
  p_value <- if (distribution == "mean") {
    svyttest(
      as.formula(paste0(variable, " ~ gallstone_group")),
      baseline_design
    )$p.value
  } else {
    svyranktest(
      as.formula(paste0(variable, " ~ gallstone_group")),
      baseline_design,
      test = "wilcoxon"
    )$p.value
  }
  data.frame(
    characteristic = label,
    category = "",
    overall = overall,
    no_gallstone = no_value,
    gallstone = yes_value,
    p_value = p_value,
    stringsAsFactors = FALSE
  )
}

categorical_rows <- function(variable, label) {
  x <- baseline_data[[variable]]
  levels_to_show <- levels(factor(x))
  overall_table <- prop.table(svytable(
    as.formula(paste0("~", variable)), baseline_design
  )) * 100
  no_design <- subset(baseline_design, gallstone_binary == 0)
  yes_design <- subset(baseline_design, gallstone_binary == 1)
  no_table <- prop.table(svytable(as.formula(paste0("~", variable)), no_design)) * 100
  yes_table <- prop.table(svytable(as.formula(paste0("~", variable)), yes_design)) * 100
  p_value <- tryCatch(
    svychisq(
      as.formula(paste0("~", variable, " + gallstone_group")),
      baseline_design,
      statistic = "F"
    )$p.value,
    error = function(e) NA_real_
  )

  bind_rows(lapply(seq_along(levels_to_show), function(i) {
    level <- levels_to_show[i]
    data.frame(
      characteristic = if (i == 1) label else "",
      category = level,
      overall = sprintf("%.1f", unname(overall_table[level])),
      no_gallstone = sprintf("%.1f", unname(no_table[level])),
      gallstone = sprintf("%.1f", unname(yes_table[level])),
      p_value = if (i == 1) p_value else NA_real_,
      stringsAsFactors = FALSE
    )
  }))
}

baseline_table <- bind_rows(
  continuous_rows("age", "Age, years", "mean"),
  categorical_rows("sex_f", "Sex, weighted %"),
  categorical_rows("race_r", "Race/ethnicity, weighted %"),
  categorical_rows("education_r", "Education, weighted %"),
  categorical_rows("pir_r", "Poverty-income ratio, weighted %"),
  continuous_rows("bmi", "Body mass index, kg/m^2", "mean"),
  categorical_rows("bmi_category", "Body mass index category, weighted %"),
  continuous_rows("dii_day1", "Dietary Inflammatory Index", "mean"),
  continuous_rows("energy_day1", "Energy intake, kcal/day", "mean"),
  categorical_rows("smoking_status", "Smoking status, weighted %"),
  categorical_rows("alcohol_status_f", "Alcohol use, weighted %"),
  categorical_rows("pa_binary", "Physical activity, weighted %"),
  categorical_rows("diabetes_r", "Diabetes status, weighted %"),
  categorical_rows("hypertension_f", "Hypertension, weighted %"),
  categorical_rows("lipid_med_f", "Lipid-lowering medication, weighted %"),
  categorical_rows("estrogen_f", "Estrogen use, weighted %"),
  continuous_rows("cap", "Controlled attenuation parameter, dB/m", "median"),
  categorical_rows("cap_263", "CAP >=263 dB/m, weighted %"),
  categorical_rows("cap_300", "CAP >=300 dB/m, weighted %"),
  continuous_rows("hscrp", "High-sensitivity CRP, mg/L", "median"),
  categorical_rows("crp_gt10", "High-sensitivity CRP >10 mg/L, weighted %")
)
baseline_table$p <- vapply(baseline_table$p_value, format_p, character(1))
write.csv(baseline_table, file.path(table_dir, "Table1_baseline_characteristics.csv"), row.names = FALSE)

################################################################################
# Restricted cubic spline in the primary adjusted-model sample
################################################################################

rcs_basis <- function(x, knots) {
  t1 <- knots[1]
  t2 <- knots[2]
  t3 <- knots[3]
  positive_cube <- function(value) pmax(value, 0)^3
  (
    positive_cube(x - t1) -
      positive_cube(x - t2) * (t3 - t1) / (t3 - t2) +
      positive_cube(x - t3) * (t2 - t1) / (t3 - t2)
  ) / (t3 - t1)^2
}

rcs_data <- association_primary$model3_design$variables
rcs_design_linear <- association_primary$model3_design
knots <- weighted_cutpoints(rcs_design_linear, "dii_day1", c(0.10, 0.50, 0.90))
rcs_data$dii_rcs_nonlin <- rcs_basis(rcs_data$dii_day1, knots)
rcs_design <- svydesign(
  ids = ~psu,
  strata = ~strata,
  weights = ~weight_day1,
  nest = TRUE,
  data = rcs_data
)
rcs_formula <- as.formula(paste(
  "gallstone_binary ~ dii_day1 + dii_rcs_nonlin +",
  paste(full_covariates, collapse = " + ")
))
rcs_model <- svyglm(rcs_formula, design = rcs_design, family = quasibinomial())
rcs_df <- degf(rcs_design)
nonlinear_beta <- coef(rcs_model)["dii_rcs_nonlin"]
nonlinear_se <- sqrt(vcov(rcs_model)["dii_rcs_nonlin", "dii_rcs_nonlin"])
nonlinear_p <- 2 * pt(-abs(nonlinear_beta / nonlinear_se), df = rcs_df)

grid <- seq(
  weighted_cutpoints(rcs_design, "dii_day1", 0.01),
  weighted_cutpoints(rcs_design, "dii_day1", 0.99),
  length.out = 200
)
reference <- knots[2]
contrast <- cbind(
  dii_day1 = grid - reference,
  dii_rcs_nonlin = rcs_basis(grid, knots) - rcs_basis(reference, knots)
)
beta <- coef(rcs_model)[c("dii_day1", "dii_rcs_nonlin")]
variance <- vcov(rcs_model)[c("dii_day1", "dii_rcs_nonlin"), c("dii_day1", "dii_rcs_nonlin")]
log_or <- as.numeric(contrast %*% beta)
standard_error <- sqrt(rowSums((contrast %*% variance) * contrast))
critical <- qt(0.975, df = rcs_df)
rcs_curve <- data.frame(
  dii = grid,
  or = exp(log_or),
  ci_lower = exp(log_or - critical * standard_error),
  ci_upper = exp(log_or + critical * standard_error),
  reference = reference,
  knot_10 = knots[1],
  knot_50 = knots[2],
  knot_90 = knots[3],
  p_nonlinearity = nonlinear_p
)
write.csv(rcs_curve, file.path(output_dir, "primary_rcs_curve.csv"), row.names = FALSE)

################################################################################
# Subgroup analyses in the primary adjusted-model sample
################################################################################

subgroup_data <- association_primary$model3_data
subgroup_data$age_group <- factor(
  ifelse(subgroup_data$age < 60, "<60 years", ">=60 years"),
  levels = c("<60 years", ">=60 years")
)
subgroup_data$bmi_group <- cut(
  subgroup_data$bmi,
  breaks = c(-Inf, 25, 30, Inf),
  labels = c("<25 kg/m^2", "25-<30 kg/m^2", ">=30 kg/m^2"),
  right = FALSE
)

subgroup_specifications <- list(
  Sex = list(variable = "sex_f", remove = "sex_f"),
  Age = list(variable = "age_group", remove = character(0)),
  BMI = list(variable = "bmi_group", remove = "bmi"),
  Diabetes = list(variable = "diabetes_r", remove = "diabetes_r")
)

fit_subgroup <- function(data, label, variable, remove) {
  covariates <- setdiff(full_covariates, c(variable, remove))
  interaction_formula <- as.formula(paste(
    "gallstone_binary ~ dii_day1 *", variable, "+",
    paste(covariates, collapse = " + ")
  ))
  design <- svydesign(
    ids = ~psu,
    strata = ~strata,
    weights = ~weight_day1,
    nest = TRUE,
    data = data
  )
  interaction_model <- svyglm(
    interaction_formula,
    design = design,
    family = quasibinomial()
  )
  interaction_terms <- grep(
    paste0("dii_day1:", variable, "|", variable, ".*:dii_day1"),
    names(coef(interaction_model)),
    value = TRUE
  )
  interaction_test <- if (length(interaction_terms) > 0) {
    regTermTest(
      interaction_model,
      as.formula(paste0("~dii_day1:", variable)),
      df = degf(design)
    )$p
  } else {
    NA_real_
  }

  levels_to_fit <- levels(factor(data[[variable]]))
  bind_rows(lapply(levels_to_fit, function(level) {
    subset_data <- data[!is.na(data[[variable]]) & data[[variable]] == level, , drop = FALSE]
    usable_covariates <- covariates[vapply(covariates, function(covariate) {
      value <- subset_data[[covariate]]
      length(unique(value[!is.na(value)])) >= 2
    }, logical(1))]
    subset_design <- svydesign(
      ids = ~psu,
      strata = ~strata,
      weights = ~weight_day1,
      nest = TRUE,
      data = subset_data
    )
    formula <- as.formula(paste(
      "gallstone_binary ~ dii_day1 +",
      paste(usable_covariates, collapse = " + ")
    ))
    model <- svyglm(formula, design = subset_design, family = quasibinomial())
    result <- extract_term(
      model, "dii_day1", degf(subset_design),
      "NHANES 2017-March 2020", "Subgroup", level
    )
    result$subgroup <- label
    result$level <- level
    result$p_interaction <- interaction_test
    result
  }))
}

subgroup_results <- bind_rows(lapply(names(subgroup_specifications), function(label) {
  specification <- subgroup_specifications[[label]]
  fit_subgroup(
    subgroup_data,
    label,
    specification$variable,
    specification$remove
  )
}))
write.csv(subgroup_results, file.path(output_dir, "primary_subgroup_results.csv"), row.names = FALSE)

################################################################################
# Weighted prevalence and source metadata
################################################################################

prevalence_rows <- bind_rows(lapply(list(primary = primary, validation = validation), function(data) {
  eligible_design <- make_design(data, "association_model1")
  pathway_design <- make_design(data, "pathway_common_day1")
  eligible_prevalence <- svymean(~gallstone_binary, eligible_design)
  pathway_prevalence <- svymean(~gallstone_binary, pathway_design)
  data.frame(
    cohort = unique(data$cohort),
    sample = c("Association-eligible", "Common pathway"),
    n = c(sum(data$association_model1), sum(data$pathway_common_day1)),
    cases = c(
      sum(data$gallstone_binary[data$association_model1] == 1),
      sum(data$gallstone_binary[data$pathway_common_day1] == 1)
    ),
    weighted_prevalence = c(coef(eligible_prevalence), coef(pathway_prevalence)),
    standard_error = c(SE(eligible_prevalence), SE(pathway_prevalence)),
    design_df = c(degf(eligible_design), degf(pathway_design)),
    stringsAsFactors = FALSE
  )
}))
write.csv(prevalence_rows, file.path(output_dir, "weighted_gallstone_prevalence.csv"), row.names = FALSE)

saveRDS(
  list(
    association_results = association_results,
    prevalence = prevalence_rows,
    rcs_knots = knots,
    rcs_nonlinearity_p = nonlinear_p,
    subgroup_results = subgroup_results
  ),
  file.path(output_dir, "descriptive_association_summary.rds")
)

writeLines(capture.output(sessionInfo()), file.path(log_dir, "sessionInfo_02.txt"))

cat("Association analysis completed.\n")
print(association_formatted[association_formatted$exposure == "DII per 1-unit increase", ], row.names = FALSE)
cat("\nRCS nonlinearity p:", nonlinear_p, "\n")
cat("\nWeighted prevalence:\n")
print(prevalence_rows, row.names = FALSE)
