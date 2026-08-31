################################################################################
# 01b_sample_missingness_audit.R
# Identify variables responsible for exclusions from the adjusted association
# and common pathway samples after the cohort rebuild.
################################################################################

project_dir <- Sys.getenv("DII_GALLSTONE_PROJECT_DIR", unset = path.expand("~/DII_Gallstone"))
run_dir <- file.path(project_dir, "reanalysis_20260805")
data_dir <- file.path(run_dir, "data_derived")
audit_dir <- file.path(run_dir, "audit")

required <- c(
  "age", "sex_f", "race_r", "education_r", "pir_r", "smoking_status",
  "alcohol_status_f", "pa_binary", "diabetes_r", "hypertension_f",
  "lipid_med_f", "estrogen_f", "bmi", "cap", "ln_hscrp", "dii_day1",
  "energy_day1", "weight_day1", "psu", "strata"
)

audit_one <- function(path, cohort) {
  data <- readRDS(path)
  cap_pool <- data$cap_complete == 1 & !is.na(data$cap) &
    !is.na(data$ln_hscrp) & !is.na(data$bmi)
  rows <- lapply(required, function(variable) {
    data.frame(
      cohort = cohort,
      variable = variable,
      missing_association_pool = sum(is.na(data[[variable]])),
      missing_cap_crp_bmi_pool = sum(is.na(data[[variable]]) & cap_pool),
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

result <- rbind(
  audit_one(file.path(data_dir, "primary_analysis_cohort.rds"), "primary"),
  audit_one(file.path(data_dir, "validation_analysis_cohort.rds"), "validation")
)
write.csv(result, file.path(audit_dir, "reanalysis_missingness_by_variable.csv"), row.names = FALSE)
print(result[result$missing_association_pool > 0 | result$missing_cap_crp_bmi_pool > 0, ], row.names = FALSE)
