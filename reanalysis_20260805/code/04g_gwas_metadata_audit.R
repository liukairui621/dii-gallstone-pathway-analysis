################################################################################
# 04g_gwas_metadata_audit.R
# Freeze OpenGWAS metadata and audit exact-SNP/proxy-assisted MVMR instrument
# flow without storing credentials or individual-level data.
################################################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(ieugwasr)
})

project_dir <- Sys.getenv("DII_GALLSTONE_PROJECT_DIR", unset = path.expand("~/DII_Gallstone"))
run_dir <- file.path(project_dir, "reanalysis_20260805")
output_dir <- file.path(run_dir, "output")
table_dir <- file.path(run_dir, "tables")
log_dir <- file.path(run_dir, "logs")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)

exposure_ids <- c(
  "ieu-b-35",
  "ieu-b-40",
  "ieu-b-111",
  "ebi-a-GCST90091033"
)

metadata_raw <- as.data.frame(gwasinfo(exposure_ids))
write.csv(
  metadata_raw,
  file.path(output_dir, "gwas_metadata_opengwas_raw.csv"),
  row.names = FALSE
)

pick_column <- function(data, candidates, default = NA) {
  available <- intersect(candidates, names(data))
  if (length(available) == 0) return(rep(default, nrow(data)))
  data[[available[1]]]
}

# OpenGWAS leaves the unit field empty for these four records. The effect scales
# and study-level covariates below were therefore frozen from the corresponding
# primary publications rather than inferred from the summary-statistic values.
metadata_curated <- data.frame(
  dataset_id = c(
    "ieu-b-35", "ieu-b-40", "ieu-b-111", "ebi-a-GCST90091033",
    "FinnGen_R11_K11_CHOLELITH"
  ),
  trait = c(
    "C-reactive protein", "Body mass index", "Triglycerides",
    "Non-alcoholic fatty liver disease", "Cholelithiasis"
  ),
  analysis_role = c(
    "MVMR exposure", "MVMR exposure", "MVMR exposure",
    "Univariable steatotic-liver proxy", "MR outcome"
  ),
  source = c(
    "Meta-analysis of 88 studies", "GIANT and UK Biobank meta-analysis",
    "UK Biobank", "Four-cohort EHR-based meta-analysis", "FinnGen Release 11"
  ),
  first_author = c(
    "Ligthart S", "Yengo L", "Richardson TG", "Ghodsian N", "Kurki MI"
  ),
  publication_year = c(2018, 2018, 2020, 2021, 2023),
  pmid = c("30388399", "30124842", "32203549", "34841290", "36653562"),
  doi = c(
    "10.1016/j.ajhg.2018.09.009", "10.1093/hmg/ddy271",
    "10.1371/journal.pmed.1003062", "10.1016/j.xcrm.2021.100437",
    "10.1038/s41586-022-05473-8"
  ),
  population = c("European", "European", "European", "European", "Finnish"),
  sex = c(
    "Males and females", "Males and females", "Males and females",
    "Males and females", "Males and females"
  ),
  sample_size = c(204402, 681275, 441016, 778614, 453733),
  cases = c(NA, NA, NA, 8434, 44582),
  controls = c(NA, NA, NA, 770180, 409151),
  effect_scale = c(
    "Per 1-unit higher natural log-transformed CRP (mg/L)",
    "Inverse-normal-transformed BMI residuals (approximately 1 SD)",
    "Inverse-rank-normalized triglycerides (1 SD)",
    "Log odds of EHR-defined NAFLD", "Log odds of cholelithiasis"
  ),
  reported_gwas_adjustment = c(
    "Study-specific age, sex, and population-structure adjustment",
    "UK Biobank: age, sex, 10 PCs, recruitment center, and genotyping batch; GIANT cohort-specific models",
    "Age, sex, and genotyping array; BOLT-LMM accounted for relatedness and population structure",
    "Cohort-specific models as reported in the source meta-analysis",
    "Sex, age, 10 PCs, chip version, and legacy genotyping batch"
  ),
  genome_build = c(
    "HG19/GRCh37", "HG19/GRCh37", "HG19/GRCh37", "HG19/GRCh37",
    "GRCh38 source file; rsID-matched harmonization"
  ),
  source_url = c(
    "https://opengwas.io/datasets/ieu-b-35",
    "https://opengwas.io/datasets/ieu-b-40",
    "https://opengwas.io/datasets/ieu-b-111",
    "https://opengwas.io/datasets/ebi-a-GCST90091033",
    "https://r11.finngen.fi/pheno/K11_CHOLELITH"
  ),
  stringsAsFactors = FALSE
)

exact <- readRDS(file.path(output_dir, "mr_multivariable_exact_sensitivity.rds"))
proxy <- readRDS(file.path(output_dir, "mr_complete_results.rds"))

instrument_counts <- function(x, strategy) {
  exposure <- x$mvmr_exposure
  p_column <- intersect(c("pval.exposure", "pval"), names(exposure))[1]
  id_column <- intersect(c("id.exposure", "id"), names(exposure))[1]
  snp_column <- intersect(c("SNP", "rsid"), names(exposure))[1]
  if (any(is.na(c(p_column, id_column, snp_column)))) {
    stop("Expected MVMR exposure columns were not found")
  }

  exposure %>%
    transmute(
      dataset_id = .data[[id_column]],
      SNP = .data[[snp_column]],
      p_value = .data[[p_column]]
    ) %>%
    group_by(dataset_id) %>%
    summarise(
      strategy = strategy,
      exposure_associations_available = n_distinct(SNP),
      genome_wide_significant_source_variants = n_distinct(SNP[p_value < 5e-8]),
      .groups = "drop"
    )
}

flow_by_exposure <- bind_rows(
  instrument_counts(exact, "Exact-SNP"),
  instrument_counts(proxy, "Proxy-assisted")
)

exact_snps <- rownames(exact$mvmr_harmonized$exposure_beta)
proxy_snps <- rownames(proxy$mvmr_harmonized$exposure_beta)
strategy_overview <- data.frame(
  strategy = c("Exact-SNP", "Proxy-assisted"),
  joint_exposure_variants_before_outcome_harmonization = c(
    length(unique(exact$mvmr_exposure$SNP)),
    length(unique(proxy$mvmr_exposure$SNP))
  ),
  harmonized_joint_variants = c(length(exact_snps), length(proxy_snps)),
  variants_shared_with_exact_set = c(
    length(exact_snps),
    length(intersect(proxy_snps, exact_snps))
  ),
  variants_not_in_exact_set = c(0, length(setdiff(proxy_snps, exact_snps))),
  outcome_variant_policy = c(
    "FinnGen outcome association required for the exact rsID",
    "FinnGen outcome association required after proxy-assisted exposure extraction"
  ),
  stringsAsFactors = FALSE
)

write.csv(
  metadata_curated,
  file.path(output_dir, "gwas_metadata_curated.csv"),
  row.names = FALSE
)
write.csv(
  flow_by_exposure,
  file.path(output_dir, "mvmr_instrument_flow_by_exposure.csv"),
  row.names = FALSE
)
write.csv(
  strategy_overview,
  file.path(output_dir, "mvmr_instrument_strategy_overview.csv"),
  row.names = FALSE
)

supplementary <- left_join(
  flow_by_exposure,
  metadata_curated,
  by = "dataset_id"
) %>%
  select(
    strategy, dataset_id, trait, source, first_author, publication_year,
    population, sample_size, effect_scale, reported_gwas_adjustment,
    genome_build, exposure_associations_available,
    genome_wide_significant_source_variants, pmid, doi
  )

write.csv(
  metadata_curated,
  file.path(table_dir, "Supplementary_Table_GWAS_metadata.csv"),
  row.names = FALSE
)
write.csv(
  supplementary,
  file.path(table_dir, "Supplementary_Table_MVMR_instrument_flow.csv"),
  row.names = FALSE
)

writeLines(
  c(
    capture.output(str(metadata_raw)),
    "",
    "MVMR exposure object columns:",
    paste(names(exact$mvmr_exposure), collapse = ", "),
    "",
    capture.output(sessionInfo())
  ),
  file.path(log_dir, "sessionInfo_04g_and_metadata_structure.txt")
)

cat("GWAS metadata and MVMR instrument-flow audit completed.\n")
print(metadata_curated, row.names = FALSE)
print(flow_by_exposure, row.names = FALSE)
print(strategy_overview, row.names = FALSE)
