################################################################################
# 00b_eligibility_audit.R
# Audit whether hs-CRP availability was incorrectly imposed on the eligible
# population before the main DII-gallstone association analysis.
################################################################################

suppressPackageStartupMessages({
  library(dplyr)
})

project_dir <- Sys.getenv("DII_GALLSTONE_PROJECT_DIR", unset = path.expand("~/DII_Gallstone"))
run_dir <- file.path(project_dir, "reanalysis_20260805")
audit_dir <- file.path(run_dir, "audit")
dir.create(audit_dir, recursive = TRUE, showWarnings = FALSE)

primary <- readRDS(file.path(project_dir, "data/clean/nhanes_clean_full.rds"))

primary_no_crp <- primary %>%
  filter(
    age >= 20,
    gallstone %in% c(1, 2),
    !is.na(DR1TKCAL),
    !is.na(weight_mec), weight_mec > 0,
    is.na(RIDEXPRG) | RIDEXPRG != 1,
    energy_extreme == 0 | is.na(energy_extreme)
  )

primary_with_crp <- primary_no_crp %>% filter(!is.na(hscrp))

raw_dir <- file.path(project_dir, "data/validation_2123/raw")
demo <- readRDS(file.path(raw_dir, "DEMO_L.rds"))
mcq <- readRDS(file.path(raw_dir, "MCQ_L.rds"))
hscrp <- readRDS(file.path(raw_dir, "HSCRP_L.rds"))
dr1 <- readRDS(file.path(raw_dir, "DR1TOT_L.rds"))

validation <- demo %>%
  select(SEQN, RIDAGEYR, RIAGENDR, RIDEXPRG, WTMEC2YR) %>%
  left_join(mcq %>% select(SEQN, MCQ550), by = "SEQN") %>%
  left_join(hscrp %>% select(SEQN, LBXHSCRP), by = "SEQN") %>%
  left_join(dr1 %>% select(SEQN, DR1TKCAL, WTDRD1), by = "SEQN")

is_yes <- function(x) {
  x_text <- tolower(trimws(as.character(x)))
  x_text %in% c("yes", "1")
}

is_no <- function(x) {
  x_text <- tolower(trimws(as.character(x)))
  x_text %in% c("no", "2")
}

validation <- validation %>%
  mutate(
    gallstone_binary = case_when(
      is_yes(MCQ550) ~ 1,
      is_no(MCQ550) ~ 0,
      TRUE ~ NA_real_
    ),
    sex_numeric = case_when(
      tolower(as.character(RIAGENDR)) %in% c("male", "1") ~ 1,
      tolower(as.character(RIAGENDR)) %in% c("female", "2") ~ 2,
      TRUE ~ NA_real_
    ),
    pregnant = tolower(as.character(RIDEXPRG)) %in% c("yes, positive lab pregnancy test or self-reported pregnant", "yes", "1"),
    energy_extreme =
      (sex_numeric == 1 & (DR1TKCAL < 500 | DR1TKCAL > 5000)) |
      (sex_numeric == 2 & (DR1TKCAL < 400 | DR1TKCAL > 4000))
  )

validation_no_crp <- validation %>%
  filter(
    RIDAGEYR >= 20,
    !is.na(gallstone_binary),
    !is.na(DR1TKCAL),
    !is.na(WTDRD1), WTDRD1 > 0,
    !pregnant | is.na(pregnant),
    !energy_extreme | is.na(energy_extreme)
  )

validation_with_crp <- validation_no_crp %>% filter(!is.na(LBXHSCRP))

summarize_set <- function(data, cohort, definition, outcome_var) {
  data.frame(
    cohort = cohort,
    definition = definition,
    n = nrow(data),
    gallstone_cases = sum(data[[outcome_var]] == 1, na.rm = TRUE),
    gallstone_prevalence_unweighted = mean(data[[outcome_var]] == 1, na.rm = TRUE),
    stringsAsFactors = FALSE
  )
}

summary_table <- bind_rows(
  summarize_set(primary_no_crp, "primary", "Eligible without requiring hs-CRP", "gallstone"),
  summarize_set(primary_with_crp, "primary", "Eligible after requiring hs-CRP", "gallstone"),
  summarize_set(validation_no_crp, "validation", "Eligible without requiring hs-CRP", "gallstone_binary"),
  summarize_set(validation_with_crp, "validation", "Eligible after requiring hs-CRP", "gallstone_binary")
)

write.csv(summary_table, file.path(audit_dir, "eligibility_crp_restriction_audit.csv"), row.names = FALSE)
write.csv(
  data.frame(
    cohort = c("primary", "validation"),
    additional_n_without_crp_requirement = c(
      nrow(primary_no_crp) - nrow(primary_with_crp),
      nrow(validation_no_crp) - nrow(validation_with_crp)
    )
  ),
  file.path(audit_dir, "eligibility_crp_restriction_difference.csv"),
  row.names = FALSE
)

cat("Eligibility restriction audit\n")
print(summary_table, row.names = FALSE)
