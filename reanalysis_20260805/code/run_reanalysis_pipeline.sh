#!/usr/bin/env bash
set -euo pipefail

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
run_dir="$(cd "${script_dir}/.." && pwd)"
project_dir="${DII_GALLSTONE_PROJECT_DIR:-$(cd "${run_dir}/.." && pwd)}"
export DII_GALLSTONE_PROJECT_DIR="${project_dir}"
cd "${project_dir}/reanalysis_20260805"
mkdir -p logs output tables figures
rm -f logs/PIPELINE_COMPLETE logs/PIPELINE_FAILED

run_step() {
  local script="$1"
  local stem="${script%.R}"
  Rscript "code/${script}" > "logs/${stem}.log" 2>&1
}

trap 'date -Iseconds > logs/PIPELINE_FAILED' ERR

run_step 01_prepare_analysis_data.R
run_step 01b_sample_missingness_audit.R
run_step 01c_covariate_recode_audit.R
run_step 01d_physical_activity_audit.R
run_step 02_descriptive_association.R
run_step 03_pathway_decomposition.R
run_step 03b_finalize_pathway_outputs.R
run_step 03c_collinearity_diagnostics.R
run_step 04_mr_analysis.R
run_step 04c_mvmr_exact_sensitivity.R
run_step 04e_mvmr_diagnostics.R
run_step 04f_compare_mvmr_strategies.R
run_step 04g_gwas_metadata_audit.R
run_step 05_generate_tables_figures.R
run_step 05b_rebuild_table4_figure5.R

date -Iseconds > logs/PIPELINE_COMPLETE
