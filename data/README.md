# Local input data

This repository does not redistribute participant-level NHANES files, FinnGen summary statistics, or authentication credentials.

The scripts expect the following local layout beneath the repository root:

```text
data/
  dii_parameter_table.csv
  clean/
    nhanes_clean_full.rds
    nhanes_analysis_final_v2.rds
  raw/
    P_LUX.rds
  validation_2123/
    nhanes_2123_analysis.rds
    raw/
      DEMO_L.rds
      MCQ_L.rds
      HSCRP_L.rds
      DR1TOT_L.rds
      DR2TOT_L.rds
      PAQ_L.rds
      [other NHANES component files used by 01_prepare_analysis_data.R]
  mr/
    finngen_R11_K11_CHOLELITH.gz
```

The NHANES component files are public and can be downloaded from the NCHS NHANES site. The local RDS filenames above are harmonized working files created from those public components. Variable construction and final eligibility rules are documented in `reanalysis_20260805/code/01_prepare_analysis_data.R` and the audit scripts.

Do not commit `.Renviron`, API tokens, participant-level RDS files, or FinnGen downloads. The repository `.gitignore` excludes these paths.
