################################################################################
# 01_prepare_analysis_data.R
# Rebuild both NHANES analysis cohorts from pre-analysis/raw sources.
#
# Primary association cohorts do not require hs-CRP availability. The common
# pathway samples require BMI, CAP, hs-CRP, and all covariates to be complete.
# Day 1 DII and Day 1 dietary weights are used for the primary analyses.
# Complete two-day means and two-day dietary weights are prepared as sensitivity
# variables. No legacy output is overwritten.
################################################################################

suppressPackageStartupMessages({
  library(dplyr)
})

options(stringsAsFactors = FALSE)

project_dir <- Sys.getenv("DII_GALLSTONE_PROJECT_DIR", unset = path.expand("~/DII_Gallstone"))
run_dir <- file.path(project_dir, "reanalysis_20260805")
data_dir <- file.path(run_dir, "data_derived")
audit_dir <- file.path(run_dir, "audit")
dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(audit_dir, recursive = TRUE, showWarnings = FALSE)

dii_parameter_path <- file.path(project_dir, "data/dii_parameter_table.csv")
dii_parameters <- read.csv(dii_parameter_path, stringsAsFactors = FALSE)

stopifnot(
  identical(dii_parameters$global_sd[dii_parameters$parameter == "PUFA"], 3.76),
  identical(dii_parameters$global_mean[dii_parameters$parameter == "n3_fatty_acids"], 1.06)
)

as_text <- function(x) tolower(trimws(as.character(x)))

yes_value <- function(x) as_text(x) %in% c("yes", "1")
no_value <- function(x) as_text(x) %in% c("no", "2")

make_n3 <- function(data, prefix) {
  variables <- paste0(prefix, c("P183", "P205", "P225", "P226"))
  missing_variables <- setdiff(variables, names(data))
  if (length(missing_variables) > 0) {
    stop("Missing n-3 component variables: ", paste(missing_variables, collapse = ", "))
  }
  rowSums(data[, variables, drop = FALSE], na.rm = FALSE)
}

calculate_dii <- function(data, parameters, variable_column) {
  score <- rep(0, nrow(data))
  count <- rep(0L, nrow(data))

  for (i in seq_len(nrow(parameters))) {
    variable <- parameters[[variable_column]][i]
    if (!variable %in% names(data)) next
    value <- suppressWarnings(as.numeric(data[[variable]]))
    valid <- !is.na(value)
    if (!any(valid)) next
    z_score <- (value - parameters$global_mean[i]) / parameters$global_sd[i]
    centered_percentile <- 2 * (pnorm(z_score) - 0.5)
    parameter_score <- centered_percentile * parameters$effect_score[i]
    score[valid] <- score[valid] + parameter_score[valid]
    count[valid] <- count[valid] + 1L
  }

  score[count == 0] <- NA_real_
  attr(score, "parameter_count") <- count
  score
}

recode_primary <- function() {
  source_path <- file.path(project_dir, "data/clean/nhanes_clean_full.rds")
  data <- readRDS(source_path)

  lux <- readRDS(file.path(project_dir, "data/raw/P_LUX.rds"))
  lux_keep <- lux[, intersect(
    c("SEQN", "LUAXSTAT", "LUXCAPM", "LUXSMED"), names(lux)
  ), drop = FALSE]
  duplicate_lux <- intersect(setdiff(names(lux_keep), "SEQN"), names(data))
  if (length(duplicate_lux) > 0) {
    data <- data[, setdiff(names(data), duplicate_lux), drop = FALSE]
  }
  data <- left_join(data, lux_keep, by = "SEQN")

  data$n3_day1 <- make_n3(data, "DR1T")
  data$n3_day2 <- make_n3(data, "DR2T")
  data$dii_day1 <- calculate_dii(data, dii_parameters, "var_day1")
  data$dii_day2 <- calculate_dii(data, dii_parameters, "var_day2")

  data <- data %>%
    mutate(
      id = SEQN,
      age = as.numeric(age),
      sex_numeric = as.numeric(sex),
      sex_f = factor(
        ifelse(sex_numeric == 1, "Male", ifelse(sex_numeric == 2, "Female", NA)),
        levels = c("Male", "Female")
      ),
      race_r = factor(case_when(
        race_ethnicity == 3 ~ "Non-Hispanic White",
        race_ethnicity == 4 ~ "Non-Hispanic Black",
        race_ethnicity %in% c(1, 2) ~ "Hispanic",
        race_ethnicity %in% c(6, 7) ~ "Non-Hispanic Asian/Other",
        TRUE ~ NA_character_
      ), levels = c(
        "Non-Hispanic White", "Non-Hispanic Black", "Hispanic",
        "Non-Hispanic Asian/Other"
      )),
      education_r = factor(case_when(
        education %in% c(1, 2) ~ "Less than high school",
        education == 3 ~ "High school/GED",
        education %in% c(4, 5) ~ "College or above",
        TRUE ~ NA_character_
      ), levels = c(
        "Less than high school", "High school/GED", "College or above"
      )),
      pir_value = as.numeric(pir),
      pir_r = factor(case_when(
        is.na(pir_value) ~ "Unknown",
        pir_value < 1.3 ~ "<1.3",
        pir_value <= 3.5 ~ "1.3-3.5",
        pir_value > 3.5 ~ ">3.5",
        TRUE ~ NA_character_
      ), levels = c("<1.3", "1.3-3.5", ">3.5", "Unknown")),
      smoking_status = factor(case_when(
        smoke_ever == 2 ~ "Never",
        smoke_ever == 1 & smoke_current == 3 ~ "Former",
        smoke_ever == 1 & smoke_current %in% c(1, 2) ~ "Current",
        TRUE ~ NA_character_
      ), levels = c("Never", "Former", "Current")),
      alcohol_status_f = factor(case_when(
        ALQ111 == 2 ~ "Non-drinker",
        ALQ111 == 1 ~ "Drinker",
        is.na(ALQ111) & !is.na(alcohol_freq) & alcohol_freq > 0 ~ "Drinker",
        TRUE ~ NA_character_
      ), levels = c("Non-drinker", "Drinker")),
      pa_binary = factor(case_when(
        PAQ650 == 1 | PAQ665 == 1 ~ "Any activity",
        PAQ650 == 2 & PAQ665 == 2 ~ "Inactive",
        TRUE ~ NA_character_
      ), levels = c("Inactive", "Any activity")),
      diabetes_r = factor(case_when(
        diabetes_self_report == 2 ~ "No",
        diabetes_self_report %in% c(1, 3) ~ "Yes/borderline",
        TRUE ~ NA_character_
      ), levels = c("No", "Yes/borderline")),
      hypertension_f = factor(case_when(
        hypertension == 2 ~ "No",
        hypertension == 1 ~ "Yes",
        TRUE ~ NA_character_
      ), levels = c("No", "Yes")),
      lipid_med_f = factor(
        ifelse(statin_use == 1, "Yes", ifelse(statin_use == 0, "No", NA)),
        levels = c("No", "Yes")
      ),
      estrogen_f = factor(
        ifelse(estrogen_use == 1, "Yes", ifelse(estrogen_use == 0, "No", NA)),
        levels = c("No", "Yes")
      ),
      gallstone_binary = case_when(
        gallstone == 1 ~ 1,
        gallstone == 2 ~ 0,
        TRUE ~ NA_real_
      ),
      hscrp = as.numeric(hscrp),
      ln_hscrp = log(hscrp),
      bmi = as.numeric(bmi),
      cap_complete = as.integer(as_text(LUAXSTAT) == "complete"),
      cap = as.numeric(LUXCAPM),
      liver_stiffness = as.numeric(LUXSMED),
      psu = as.numeric(psu),
      strata = as.numeric(strata),
      weight_day1 = as.numeric(WTDRD1PP.x),
      weight_two_day = as.numeric(WTDR2DPP.x),
      energy_day1 = as.numeric(DR1TKCAL),
      energy_two_day = rowMeans(cbind(DR1TKCAL, DR2TKCAL), na.rm = FALSE),
      dii_two_day = rowMeans(cbind(dii_day1, dii_day2), na.rm = FALSE),
      pregnancy_excluded = !is.na(RIDEXPRG) & RIDEXPRG == 1,
      energy_extreme =
        (sex_numeric == 1 & (energy_day1 < 500 | energy_day1 > 5000)) |
        (sex_numeric == 2 & (energy_day1 < 400 | energy_day1 > 4000)),
      association_eligible =
        age >= 20 & !is.na(gallstone_binary) & !is.na(dii_day1) &
        !is.na(energy_day1) & !is.na(weight_day1) & weight_day1 > 0 &
        !pregnancy_excluded & !energy_extreme
    )

  data <- data %>% filter(association_eligible)
  data$cohort <- "NHANES 2017-March 2020"
  data
}

recode_validation <- function() {
  raw_dir <- file.path(project_dir, "data/validation_2123/raw")
  read_raw <- function(name) readRDS(file.path(raw_dir, paste0(name, ".rds")))

  demo <- read_raw("DEMO_L")
  mcq <- read_raw("MCQ_L")
  hscrp <- read_raw("HSCRP_L")
  dr1 <- read_raw("DR1TOT_L")
  dr2 <- read_raw("DR2TOT_L")
  bmx <- read_raw("BMX_L")
  diq <- read_raw("DIQ_L")
  smq <- read_raw("SMQ_L")
  alq <- read_raw("ALQ_L")
  paq <- read_raw("PAQ_L")
  bpq <- read_raw("BPQ_L")
  lux <- read_raw("LUX_L")
  rhq <- read_raw("RHQ_L")

  data <- demo %>%
    select(
      SEQN, RIDAGEYR, RIAGENDR, RIDRETH3, SDMVPSU, SDMVSTRA,
      WTMEC2YR, DMDEDUC2, INDFMPIR, RIDEXPRG
    ) %>%
    left_join(mcq %>% select(SEQN, MCQ550, any_of("MCQ560")), by = "SEQN") %>%
    left_join(hscrp %>% select(SEQN, LBXHSCRP), by = "SEQN") %>%
    left_join(dr1 %>% select(SEQN, WTDRD1, starts_with("DR1T")), by = "SEQN") %>%
    left_join(dr2 %>% select(SEQN, WTDR2D, starts_with("DR2T")), by = "SEQN") %>%
    left_join(bmx %>% select(SEQN, BMXBMI), by = "SEQN") %>%
    left_join(diq %>% select(SEQN, DIQ010), by = "SEQN") %>%
    left_join(smq %>% select(SEQN, SMQ020, SMQ040), by = "SEQN") %>%
    left_join(alq %>% select(SEQN, ALQ111, ALQ121, ALQ130), by = "SEQN") %>%
    left_join(
      paq %>% select(SEQN, PAD790Q, PAD790U, PAD800, PAD810Q, PAD810U, PAD820),
      by = "SEQN"
    ) %>%
    left_join(bpq %>% select(SEQN, BPQ020, BPQ101D), by = "SEQN") %>%
    left_join(lux %>% select(SEQN, LUAXSTAT, LUXCAPM, LUXSMED), by = "SEQN") %>%
    left_join(rhq %>% select(SEQN, RHQ305), by = "SEQN")

  data$n3_day1 <- make_n3(data, "DR1T")
  data$n3_day2 <- make_n3(data, "DR2T")
  data$dii_day1 <- calculate_dii(data, dii_parameters, "var_day1")
  data$dii_day2 <- calculate_dii(data, dii_parameters, "var_day2")

  data <- data %>%
    mutate(
      id = SEQN,
      age = as.numeric(RIDAGEYR),
      sex_numeric = case_when(
        as_text(RIAGENDR) == "male" ~ 1,
        as_text(RIAGENDR) == "female" ~ 2,
        TRUE ~ NA_real_
      ),
      sex_f = factor(
        ifelse(sex_numeric == 1, "Male", ifelse(sex_numeric == 2, "Female", NA)),
        levels = c("Male", "Female")
      ),
      race_r = factor(case_when(
        as_text(RIDRETH3) == "non-hispanic white" ~ "Non-Hispanic White",
        as_text(RIDRETH3) == "non-hispanic black" ~ "Non-Hispanic Black",
        as_text(RIDRETH3) %in% c("mexican american", "other hispanic") ~ "Hispanic",
        as_text(RIDRETH3) %in% c(
          "non-hispanic asian", "other race - including multi-racial"
        ) ~ "Non-Hispanic Asian/Other",
        TRUE ~ NA_character_
      ), levels = c(
        "Non-Hispanic White", "Non-Hispanic Black", "Hispanic",
        "Non-Hispanic Asian/Other"
      )),
      education_r = factor(case_when(
        grepl("less than 9th|9-11th", as_text(DMDEDUC2)) ~ "Less than high school",
        grepl("high school graduate", as_text(DMDEDUC2)) ~ "High school/GED",
        grepl("some college|college graduate", as_text(DMDEDUC2)) ~ "College or above",
        TRUE ~ NA_character_
      ), levels = c(
        "Less than high school", "High school/GED", "College or above"
      )),
      pir_value = as.numeric(INDFMPIR),
      pir_r = factor(case_when(
        is.na(pir_value) ~ "Unknown",
        pir_value < 1.3 ~ "<1.3",
        pir_value <= 3.5 ~ "1.3-3.5",
        pir_value > 3.5 ~ ">3.5",
        TRUE ~ NA_character_
      ), levels = c("<1.3", "1.3-3.5", ">3.5", "Unknown")),
      smoking_status = factor(case_when(
        no_value(SMQ020) ~ "Never",
        yes_value(SMQ020) & as_text(SMQ040) == "not at all" ~ "Former",
        yes_value(SMQ020) & as_text(SMQ040) %in% c("every day", "some days") ~ "Current",
        TRUE ~ NA_character_
      ), levels = c("Never", "Former", "Current")),
      alcohol_status_f = factor(case_when(
        no_value(ALQ111) ~ "Non-drinker",
        yes_value(ALQ111) ~ "Drinker",
        TRUE ~ NA_character_
      ), levels = c("Non-drinker", "Drinker")),
      pa_binary = factor(case_when(
        (!is.na(PAD790Q) & PAD790Q > 0 & PAD790Q < 7777) |
          (!is.na(PAD810Q) & PAD810Q > 0 & PAD810Q < 7777) ~ "Any activity",
        PAD790Q == 0 & PAD810Q == 0 ~ "Inactive",
        TRUE ~ NA_character_
      ), levels = c("Inactive", "Any activity")),
      diabetes_r = factor(case_when(
        no_value(DIQ010) ~ "No",
        yes_value(DIQ010) | as_text(DIQ010) == "borderline" ~ "Yes/borderline",
        TRUE ~ NA_character_
      ), levels = c("No", "Yes/borderline")),
      hypertension_f = factor(case_when(
        no_value(BPQ020) ~ "No",
        yes_value(BPQ020) ~ "Yes",
        TRUE ~ NA_character_
      ), levels = c("No", "Yes")),
      lipid_med_f = factor(case_when(
        yes_value(BPQ101D) ~ "Yes",
        TRUE ~ "No"
      ), levels = c("No", "Yes")),
      estrogen_f = factor(case_when(
        yes_value(RHQ305) ~ "Yes",
        TRUE ~ "No"
      ), levels = c("No", "Yes")),
      gallstone_binary = case_when(
        yes_value(MCQ550) ~ 1,
        no_value(MCQ550) ~ 0,
        TRUE ~ NA_real_
      ),
      hscrp = as.numeric(LBXHSCRP),
      ln_hscrp = log(hscrp),
      bmi = as.numeric(BMXBMI),
      cap_complete = as.integer(as_text(LUAXSTAT) == "complete"),
      cap = as.numeric(LUXCAPM),
      liver_stiffness = as.numeric(LUXSMED),
      psu = as.numeric(SDMVPSU),
      strata = as.numeric(SDMVSTRA),
      weight_day1 = as.numeric(WTDRD1),
      weight_two_day = as.numeric(WTDR2D),
      energy_day1 = as.numeric(DR1TKCAL),
      energy_two_day = rowMeans(cbind(DR1TKCAL, DR2TKCAL), na.rm = FALSE),
      dii_two_day = rowMeans(cbind(dii_day1, dii_day2), na.rm = FALSE),
      pregnancy_excluded =
        !is.na(RIDEXPRG) & as_text(RIDEXPRG) ==
          "yes, positive lab pregnancy test or self-reported pregnant at exam",
      energy_extreme =
        (sex_numeric == 1 & (energy_day1 < 500 | energy_day1 > 5000)) |
        (sex_numeric == 2 & (energy_day1 < 400 | energy_day1 > 4000)),
      association_eligible =
        age >= 20 & !is.na(gallstone_binary) & !is.na(dii_day1) &
        !is.na(energy_day1) & !is.na(weight_day1) & weight_day1 > 0 &
        !pregnancy_excluded & !energy_extreme
    )

  data <- data %>% filter(association_eligible)
  data$cohort <- "NHANES August 2021-August 2023"
  data
}

base_covariates <- c(
  "age", "sex_f", "race_r", "education_r", "pir_r", "smoking_status",
  "alcohol_status_f", "pa_binary", "diabetes_r", "hypertension_f",
  "lipid_med_f", "estrogen_f"
)

add_analysis_flags <- function(data) {
  association_model3_required <- c(
    "gallstone_binary", "dii_day1", "energy_day1", "bmi",
    base_covariates, "weight_day1", "psu", "strata"
  )
  pathway_required <- c(
    "gallstone_binary", "dii_day1", "energy_day1", "bmi", "cap", "ln_hscrp",
    base_covariates, "weight_day1", "psu", "strata", "cap_complete"
  )
  two_day_required <- c(
    "gallstone_binary", "dii_two_day", "energy_two_day", "bmi", "cap", "ln_hscrp",
    base_covariates, "weight_two_day", "psu", "strata", "cap_complete"
  )

  data$association_model1 <- complete.cases(
    data[, c("gallstone_binary", "dii_day1", "weight_day1", "psu", "strata"), drop = FALSE]
  ) & data$weight_day1 > 0
  data$association_model2 <- complete.cases(
    data[, c(
      "gallstone_binary", "dii_day1", "age", "sex_f", "race_r",
      "weight_day1", "psu", "strata"
    ), drop = FALSE]
  ) & data$weight_day1 > 0
  data$association_model3 <- complete.cases(
    data[, association_model3_required, drop = FALSE]
  ) & data$weight_day1 > 0
  data$pathway_common_day1 <- complete.cases(
    data[, pathway_required, drop = FALSE]
  ) & data$cap_complete == 1 & data$weight_day1 > 0
  data$pathway_common_two_day <- complete.cases(
    data[, two_day_required, drop = FALSE]
  ) & data$cap_complete == 1 & data$weight_two_day > 0
  data
}

primary <- add_analysis_flags(recode_primary())
validation <- add_analysis_flags(recode_validation())

saveRDS(primary, file.path(data_dir, "primary_analysis_cohort.rds"), compress = "xz")
saveRDS(validation, file.path(data_dir, "validation_analysis_cohort.rds"), compress = "xz")

sample_summary <- bind_rows(lapply(list(primary = primary, validation = validation), function(data) {
  data.frame(
    cohort = unique(data$cohort),
    association_eligible_n = nrow(data),
    association_model1_n = sum(data$association_model1),
    association_model1_cases = sum(data$gallstone_binary[data$association_model1] == 1),
    association_model2_n = sum(data$association_model2),
    association_model3_n = sum(data$association_model3),
    pathway_day1_n = sum(data$pathway_common_day1),
    pathway_day1_cases = sum(data$gallstone_binary[data$pathway_common_day1] == 1),
    pathway_two_day_n = sum(data$pathway_common_two_day),
    pathway_two_day_cases = sum(data$gallstone_binary[data$pathway_common_two_day] == 1),
    stringsAsFactors = FALSE
  )
}))

write.csv(sample_summary, file.path(audit_dir, "reanalysis_sample_summary.csv"), row.names = FALSE)

dii_check <- bind_rows(
  data.frame(
    cohort = "primary",
    n = nrow(primary),
    day1_parameters_available = sum(
      dii_parameters$var_day1 %in% names(primary)
    ),
    day2_complete = sum(!is.na(primary$dii_day2)),
    stringsAsFactors = FALSE
  ),
  data.frame(
    cohort = "validation",
    n = nrow(validation),
    day1_parameters_available = sum(
      dii_parameters$var_day1 %in% names(validation)
    ),
    day2_complete = sum(!is.na(validation$dii_day2)),
    stringsAsFactors = FALSE
  )
)
write.csv(dii_check, file.path(audit_dir, "dii_recalculation_audit.csv"), row.names = FALSE)

factor_audit <- bind_rows(lapply(list(primary = primary, validation = validation), function(data) {
  bind_rows(lapply(c(base_covariates, "race_r", "education_r", "pir_r"), function(variable) {
    count <- table(data[[variable]], useNA = "always")
    data.frame(
      cohort = unique(data$cohort),
      variable = variable,
      level = names(count),
      n = as.integer(count),
      stringsAsFactors = FALSE
    )
  }))
}))
write.csv(factor_audit, file.path(audit_dir, "reanalysis_factor_audit.csv"), row.names = FALSE)

cat("Prepared cohorts:\n")
print(sample_summary, row.names = FALSE)
cat("\nDII audit:\n")
print(dii_check, row.names = FALSE)
