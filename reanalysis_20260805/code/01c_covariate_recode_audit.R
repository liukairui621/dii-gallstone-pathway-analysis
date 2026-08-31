################################################################################
# 01c_covariate_recode_audit.R
# Audit questionnaire skip-pattern information for validation covariates.
################################################################################

project_dir <- Sys.getenv("DII_GALLSTONE_PROJECT_DIR", unset = path.expand("~/DII_Gallstone"))
run_dir <- file.path(project_dir, "reanalysis_20260805")
data <- readRDS(file.path(run_dir, "data_derived/validation_analysis_cohort.rds"))
audit_dir <- file.path(run_dir, "audit")

as_text <- function(x) tolower(trimws(as.character(x)))

alcohol_audit <- data.frame(
  alq111 = as.character(data$ALQ111),
  alq121 = as.character(data$ALQ121),
  alq130_valid = !is.na(data$ALQ130) & data$ALQ130 > 0 & data$ALQ130 < 777,
  stringsAsFactors = FALSE
)

alcohol_audit$proposed <- ifelse(
  as_text(alcohol_audit$alq111) == "yes",
  "Drinker",
  ifelse(
    as_text(alcohol_audit$alq111) == "no" |
      as_text(alcohol_audit$alq121) == "never in the last year",
    "Non-drinker",
    ifelse(
      alcohol_audit$alq130_valid |
        (!is.na(alcohol_audit$alq121) &
           !as_text(alcohol_audit$alq121) %in% c("refused", "don't know")),
      "Drinker",
      "Missing"
    )
  )
)

alcohol_summary <- as.data.frame(table(
  alcohol_audit$alq111,
  alcohol_audit$alq121,
  alcohol_audit$alq130_valid,
  alcohol_audit$proposed,
  useNA = "ifany"
))
alcohol_summary <- alcohol_summary[alcohol_summary$Freq > 0, ]
write.csv(alcohol_summary, file.path(audit_dir, "validation_alcohol_skip_pattern.csv"), row.names = FALSE)

cat("Proposed alcohol coding:\n")
print(table(alcohol_audit$proposed, useNA = "always"))
cat("\nMissing ALQ111 with usable ALQ121 or ALQ130:\n")
print(table(
  missing_alq111 = is.na(data$ALQ111),
  usable_other = alcohol_audit$alq130_valid |
    (!is.na(data$ALQ121) &
       !as_text(data$ALQ121) %in% c("refused", "don't know"))
))

cat("\nEstrogen coding by sex and RHQ305:\n")
print(table(data$sex_f, data$RHQ305, useNA = "always"))
