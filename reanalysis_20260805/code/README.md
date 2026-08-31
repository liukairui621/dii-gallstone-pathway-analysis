# Script order

The main pipeline driver is `run_reanalysis_pipeline.sh`. It runs:

1. `01_prepare_analysis_data.R`
2. `01b_sample_missingness_audit.R`
3. `01c_covariate_recode_audit.R`
4. `01d_physical_activity_audit.R`
5. `02_descriptive_association.R`
6. `03_pathway_decomposition.R`
7. `03b_finalize_pathway_outputs.R`
8. `03c_collinearity_diagnostics.R`
9. `04_mr_analysis.R`
10. `04c_mvmr_exact_sensitivity.R`
11. `04e_mvmr_diagnostics.R`
12. `04f_compare_mvmr_strategies.R`
13. `04g_gwas_metadata_audit.R`
14. `05_generate_tables_figures.R`
15. `05b_rebuild_table4_figure5.R`

The `00*` scripts are source-data and eligibility audits. `04a_check_opengwas_auth.R` verifies that OpenGWAS authentication is configured without printing the JWT.
