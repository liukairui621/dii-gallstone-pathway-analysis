################################################################################
# 00_freeze_audit.R
# Freeze and audit the source fields required for the complete reanalysis.
# This script is read-only with respect to all legacy source files.
################################################################################

suppressPackageStartupMessages({
  library(dplyr)
})

project_dir <- Sys.getenv("DII_GALLSTONE_PROJECT_DIR", unset = path.expand("~/DII_Gallstone"))
run_dir <- file.path(project_dir, "reanalysis_20260805")
output_dir <- file.path(run_dir, "audit")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

primary_path <- file.path(project_dir, "data/clean/nhanes_analysis_final_v2.rds")
validation_path <- file.path(
  project_dir, "data/validation_2123/nhanes_2123_analysis.rds"
)
validation_raw_dir <- file.path(project_dir, "data/validation_2123/raw")

primary <- readRDS(primary_path)
validation <- readRDS(validation_path)
dr1_validation <- readRDS(file.path(validation_raw_dir, "DR1TOT_L.rds"))
dr2_validation <- readRDS(file.path(validation_raw_dir, "DR2TOT_L.rds"))

write_names <- function(data, cohort) {
  info <- data.frame(
    cohort = cohort,
    variable = names(data),
    class = vapply(data, function(x) paste(class(x), collapse = ";"), character(1)),
    n_missing = vapply(data, function(x) sum(is.na(x)), integer(1)),
    n_unique = vapply(data, function(x) length(unique(x)), integer(1)),
    stringsAsFactors = FALSE
  )
  write.csv(
    info,
    file.path(output_dir, paste0("variables_", cohort, ".csv")),
    row.names = FALSE
  )
  info
}

primary_info <- write_names(primary, "primary")
validation_info <- write_names(validation, "validation")

candidate_vars <- c(
  "id", "SEQN", "age", "sex", "sex_f", "race_r", "education_r",
  "INDFMPIR", "pir_r", "smoking_status", "alcohol_status_f", "pa_binary",
  "diabetes_r", "hypertension_f", "statin_f", "estrogen_f", "bmi", "cap",
  "cap_complete", "hscrp", "ln_hscrp", "gallstone_binary", "dii_avg",
  "dii_day1", "dii_day2", "DR1TKCAL", "DR2TKCAL", "total_energy",
  "weight_mec", "WTMECPRP", "WTDRD1PP.x", "WTDRD1PP.y",
  "WTDR2DPP.x", "WTDR2DPP.y", "psu", "strata", "SDMVPSU", "SDMVSTRA"
)

audit_vars <- function(data, cohort) {
  rows <- lapply(intersect(candidate_vars, names(data)), function(v) {
    x <- data[[v]]
    data.frame(
      cohort = cohort,
      variable = v,
      class = paste(class(x), collapse = ";"),
      n = length(x),
      n_missing = sum(is.na(x)),
      n_zero = if (is.numeric(x)) sum(x == 0, na.rm = TRUE) else NA_integer_,
      min = if (is.numeric(x)) suppressWarnings(min(x, na.rm = TRUE)) else NA_real_,
      max = if (is.numeric(x)) suppressWarnings(max(x, na.rm = TRUE)) else NA_real_,
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

variable_audit <- bind_rows(
  audit_vars(primary, "primary"),
  audit_vars(validation, "validation")
)
write.csv(variable_audit, file.path(output_dir, "candidate_variable_audit.csv"), row.names = FALSE)

factor_levels <- function(data, cohort) {
  rows <- lapply(names(data), function(v) {
    x <- data[[v]]
    if (!(is.factor(x) || is.character(x))) return(NULL)
    tab <- sort(table(x, useNA = "ifany"), decreasing = TRUE)
    data.frame(
      cohort = cohort,
      variable = v,
      level = names(tab),
      n = as.integer(tab),
      stringsAsFactors = FALSE
    )
  })
  bind_rows(rows)
}

factor_audit <- bind_rows(
  factor_levels(primary[, intersect(candidate_vars, names(primary)), drop = FALSE], "primary"),
  factor_levels(validation[, intersect(candidate_vars, names(validation)), drop = FALSE], "validation")
)
write.csv(factor_audit, file.path(output_dir, "factor_level_audit.csv"), row.names = FALSE)

validation_id <- if ("id" %in% names(validation)) "id" else "SEQN"
dr1_weight <- dr1_validation %>%
  transmute(
    id = SEQN,
    validation_wt_day1 = as.numeric(WTDRD1),
    validation_dr1_energy_raw = as.numeric(DR1TKCAL)
  )
dr2_weight <- dr2_validation %>%
  transmute(
    id = SEQN,
    validation_wt_two_day = as.numeric(WTDR2D),
    validation_dr2_energy_raw = as.numeric(DR2TKCAL)
  )

validation_weight_check <- validation %>%
  mutate(id_join = as.numeric(.data[[validation_id]])) %>%
  left_join(dr1_weight, by = c("id_join" = "id")) %>%
  left_join(dr2_weight, by = c("id_join" = "id"))

weight_merge_summary <- data.frame(
  cohort = "validation",
  n = nrow(validation_weight_check),
  n_day1_weight_present = sum(
    !is.na(validation_weight_check$validation_wt_day1) &
      validation_weight_check$validation_wt_day1 > 0
  ),
  n_two_day_weight_present = sum(
    !is.na(validation_weight_check$validation_wt_two_day) &
      validation_weight_check$validation_wt_two_day > 0
  ),
  day1_energy_match = sum(
    abs(validation_weight_check$DR1TKCAL -
          validation_weight_check$validation_dr1_energy_raw) < 1e-8,
    na.rm = TRUE
  ),
  day2_energy_match = sum(
    abs(validation_weight_check$DR2TKCAL -
          validation_weight_check$validation_dr2_energy_raw) < 1e-8,
    na.rm = TRUE
  )
)
write.csv(
  weight_merge_summary,
  file.path(output_dir, "validation_dietary_weight_merge.csv"),
  row.names = FALSE
)

required_base <- c(
  "gallstone_binary", "age", "sex_f", "race_r", "education_r", "pir_r",
  "smoking_status", "alcohol_status_f", "pa_binary", "diabetes_r",
  "hypertension_f", "statin_f", "estrogen_f", "bmi", "cap", "ln_hscrp",
  "dii_day1", "DR1TKCAL", "psu", "strata", "cap_complete"
)

sample_audit <- function(data, cohort, weight_var, two_day_weight_var = NULL) {
  missing_vars <- setdiff(required_base, names(data))
  if (length(missing_vars) > 0) {
    return(data.frame(
      cohort = cohort,
      definition = "missing required variables",
      n = NA_integer_,
      gallstone_cases = NA_integer_,
      details = paste(missing_vars, collapse = ";"),
      stringsAsFactors = FALSE
    ))
  }

  required_day1 <- c(required_base, weight_var)
  keep_day1 <- complete.cases(data[, required_day1, drop = FALSE]) &
    data$cap_complete == 1 & data[[weight_var]] > 0

  rows <- list(data.frame(
    cohort = cohort,
    definition = "CAP-complete common sample, Day 1 exposure and weight",
    n = sum(keep_day1),
    gallstone_cases = sum(data$gallstone_binary[keep_day1] == 1),
    details = weight_var,
    stringsAsFactors = FALSE
  ))

  if (!is.null(two_day_weight_var) && all(c("dii_day2", "DR2TKCAL", two_day_weight_var) %in% names(data))) {
    required_two <- c(required_base, "dii_day2", "DR2TKCAL", two_day_weight_var)
    keep_two <- complete.cases(data[, required_two, drop = FALSE]) &
      data$cap_complete == 1 & data[[two_day_weight_var]] > 0
    rows[[2]] <- data.frame(
      cohort = cohort,
      definition = "CAP-complete common sample, complete two-day exposure and weight",
      n = sum(keep_two),
      gallstone_cases = sum(data$gallstone_binary[keep_two] == 1),
      details = two_day_weight_var,
      stringsAsFactors = FALSE
    )
  }
  bind_rows(rows)
}

primary_sample_audit <- sample_audit(
  primary,
  "primary",
  "WTDRD1PP.x",
  "WTDR2DPP.x"
)

validation_for_sample <- validation_weight_check
validation_for_sample$validation_wt_day1 <- validation_for_sample$validation_wt_day1
validation_for_sample$validation_wt_two_day <- validation_for_sample$validation_wt_two_day

validation_sample_audit <- sample_audit(
  validation_for_sample,
  "validation",
  "validation_wt_day1",
  "validation_wt_two_day"
)

sample_summary <- bind_rows(primary_sample_audit, validation_sample_audit)
write.csv(sample_summary, file.path(output_dir, "frozen_sample_audit.csv"), row.names = FALSE)

hashes <- tools::md5sum(c(primary_path, validation_path,
                          file.path(validation_raw_dir, "DR1TOT_L.rds"),
                          file.path(validation_raw_dir, "DR2TOT_L.rds")))
write.csv(
  data.frame(path = names(hashes), md5 = unname(hashes), stringsAsFactors = FALSE),
  file.path(output_dir, "source_file_md5.csv"),
  row.names = FALSE
)

sink(file.path(output_dir, "audit_console.txt"))
cat("SOURCE FIELD FREEZE AUDIT\n")
cat("=========================\n\n")
print(variable_audit, row.names = FALSE)
cat("\nValidation dietary-weight merge:\n")
print(weight_merge_summary, row.names = FALSE)
cat("\nFrozen samples:\n")
print(sample_summary, row.names = FALSE)
cat("\nPrimary names containing weight/PSU/strata/PIR:\n")
print(grep("WT|weight|psu|strata|PIR|pir", names(primary), value = TRUE))
cat("\nValidation names containing weight/PSU/strata/PIR:\n")
print(grep("WT|weight|psu|strata|PIR|pir", names(validation), value = TRUE))
cat("\nSession info:\n")
print(sessionInfo())
sink()

cat("Audit completed. Output:", output_dir, "\n")
print(weight_merge_summary)
print(sample_summary)
