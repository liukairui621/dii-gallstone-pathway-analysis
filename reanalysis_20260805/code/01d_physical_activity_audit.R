################################################################################
# 01d_physical_activity_audit.R
# Inspect the raw leisure-time physical activity fields before harmonization.
################################################################################

project_dir <- Sys.getenv("DII_GALLSTONE_PROJECT_DIR", unset = path.expand("~/DII_Gallstone"))
run_dir <- file.path(project_dir, "reanalysis_20260805")
audit_dir <- file.path(run_dir, "audit")

primary <- readRDS(file.path(project_dir, "data/clean/nhanes_clean_full.rds"))
validation <- readRDS(file.path(project_dir, "data/validation_2123/raw/PAQ_L.rds"))

capture.output(
  {
    cat("Primary leisure-time activity fields\n")
    for (variable in c("PAQ650", "PAQ665")) {
      cat("\n", variable, "\n", sep = "")
      print(table(primary[[variable]], useNA = "ifany"))
    }
    primary_adult <- primary[primary$age >= 20, ]
    old_primary <- primary_adult$PAQ605 == 1 | primary_adult$PAQ650 == 1
    new_primary <- primary_adult$PAQ650 == 1 | primary_adult$PAQ665 == 1
    cat("\nOld versus corrected primary activity flag, age >=20\n")
    print(table(old_primary, new_primary, useNA = "ifany"))

    cat("\nValidation leisure-time activity fields\n")
    print(names(validation))
    for (variable in c(
      "PAD790Q", "PAD790U", "PAD800", "PAD810Q", "PAD810U", "PAD820"
    )) {
      cat("\n", variable, "\n", sep = "")
      print(head(sort(table(validation[[variable]], useNA = "ifany"), decreasing = TRUE), 20))
    }
    old_validation <-
      (!is.na(validation$PAD800) & validation$PAD800 > 0 & validation$PAD800 < 7777) |
      (!is.na(validation$PAD820) & validation$PAD820 > 0 & validation$PAD820 < 7777)
    new_validation <-
      (!is.na(validation$PAD790Q) & validation$PAD790Q > 0 & validation$PAD790Q < 7777) |
      (!is.na(validation$PAD810Q) & validation$PAD810Q > 0 & validation$PAD810Q < 7777)
    cat("\nOld versus corrected validation activity flag\n")
    print(table(old_validation, new_validation, useNA = "ifany"))
  },
  file = file.path(audit_dir, "physical_activity_raw_audit.txt")
)
