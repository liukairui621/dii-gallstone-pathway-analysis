################################################################################
# 03b_finalize_pathway_outputs.R
# Normalize statistic labels in an already completed pathway run and regenerate
# the publication tables without refitting models.
################################################################################

suppressPackageStartupMessages(library(dplyr))

project_dir <- Sys.getenv("DII_GALLSTONE_PROJECT_DIR", unset = path.expand("~/DII_Gallstone"))
run_dir <- file.path(project_dir, "reanalysis_20260805")
output_dir <- file.path(run_dir, "output")
table_dir <- file.path(run_dir, "tables")

format_p <- function(p) {
  if (is.na(p)) return(NA_character_)
  if (p < 0.001) return("<0.001")
  sprintf("%.3f", p)
}

all_summary <- read.csv(
  file.path(output_dir, "pathway_all_statistics.csv"),
  stringsAsFactors = FALSE
)
all_summary$statistic <- sub("\\.exposure_use$", "", all_summary$statistic)
write.csv(all_summary, file.path(output_dir, "pathway_all_statistics.csv"), row.names = FALSE)

archive_path <- file.path(output_dir, "pathway_replicate_results.rds")
archive <- readRDS(archive_path)
for (name in names(archive)) {
  archive[[name]]$summary$statistic <- sub(
    "\\.exposure_use$", "", archive[[name]]$summary$statistic
  )
}
saveRDS(archive, archive_path, compress = "xz")

main_statistics <- c(
  "total", "indirect_bmi_single", "indirect_cap_single",
  "indirect_crp_single", "indirect_bmi_parallel", "indirect_cap_parallel",
  "indirect_crp_parallel", "direct_parallel"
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

cat("Finalized pathway tables:\n")
print(main_formatted, row.names = FALSE)
