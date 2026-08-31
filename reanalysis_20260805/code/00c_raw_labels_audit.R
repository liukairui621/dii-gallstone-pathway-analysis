################################################################################
# 00c_raw_labels_audit.R
# Record raw validation-cycle variable labels and distributions before recoding.
################################################################################

project_dir <- Sys.getenv("DII_GALLSTONE_PROJECT_DIR", unset = path.expand("~/DII_Gallstone"))
raw_dir <- file.path(project_dir, "data/validation_2123/raw")
audit_dir <- file.path(project_dir, "reanalysis_20260805/audit")
dir.create(audit_dir, recursive = TRUE, showWarnings = FALSE)

requests <- list(
  DEMO_L.rds = c("RIAGENDR", "RIDRETH3", "DMDEDUC2", "RIDEXPRG"),
  SMQ_L.rds = c("SMQ020", "SMQ040"),
  ALQ_L.rds = c("ALQ111", "ALQ121", "ALQ130"),
  PAQ_L.rds = c("PAD800", "PAD820"),
  BPQ_L.rds = c("BPQ020", "BPQ101D"),
  DIQ_L.rds = c("DIQ010"),
  LUX_L.rds = c("LUAXSTAT"),
  RHQ_L.rds = c("RHQ305")
)

sink(file.path(audit_dir, "validation_raw_labels_and_levels.txt"))
for (file_name in names(requests)) {
  data <- readRDS(file.path(raw_dir, file_name))
  for (variable in requests[[file_name]]) {
    cat("\n", file_name, " :: ", variable, "\n", sep = "")
    cat("Class:", paste(class(data[[variable]]), collapse = ";"), "\n")
    cat("Label:", paste(attr(data[[variable]], "label"), collapse = ";"), "\n")
    cat("Value labels:\n")
    print(attr(data[[variable]], "labels"))
    cat("Observed distribution:\n")
    print(table(data[[variable]], useNA = "always"))
  }
}
sink()

cat("Raw-label audit written to", audit_dir, "\n")
