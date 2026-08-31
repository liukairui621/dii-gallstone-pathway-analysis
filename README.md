# DII-gallstone pathway analysis

This repository contains the analysis code and non-identifiable aggregate outputs for:

**Comparing adiposity, hepatic fat, and systemic inflammation in the Dietary Inflammatory Index-gallstone disease association: evidence from two NHANES cycles and Mendelian randomization**

The observational analyses compare BMI, controlled attenuation parameter (CAP), and high-sensitivity C-reactive protein (hs-CRP) in two NHANES cycles. The repository also contains the Mendelian randomization and multivariable Mendelian randomization scripts used as complementary genetic analyses.

## Repository contents

- `reanalysis_20260805/code/`: R scripts for cohort preparation, survey-weighted association models, pathway decomposition, diagnostics, MR, tables, and figures.
- `reanalysis_20260805/output/`: aggregate model outputs and figure-input CSV files.
- `reanalysis_20260805/tables/`: source CSV files for the reported main and supporting tables.
- `reanalysis_20260805/audit/`: non-identifiable sample, variable, eligibility, and missingness audits.
- `reanalysis_20260805/logs/`: selected execution logs and R session information.
- `data/dii_parameter_table.csv`: the 28-parameter DII reference table used by the calculation script.
- `DATA_SOURCES.csv`: public data-source landing pages.

## Data availability

NHANES data are publicly available from the National Center for Health Statistics at https://wwwn.cdc.gov/nchs/nhanes/. The MR exposure datasets are available through IEU OpenGWAS under IDs `ieu-b-40`, `ieu-b-35`, `ieu-b-111`, and `ebi-a-GCST90091033`. The outcome was FinnGen Release 11 endpoint `K11_CHOLELITH`.

Raw NHANES records, the harmonized participant-level analysis files, FinnGen summary data, and authentication credentials are not redistributed. The public repository contains analysis code, aggregate results, and documentation. See `data/README.md` for the expected local input layout.

## Reproduction

The scripts use the environment variable `DII_GALLSTONE_PROJECT_DIR`. From the repository root on Linux or macOS:

```bash
export DII_GALLSTONE_PROJECT_DIR="$PWD"
bash reanalysis_20260805/code/run_reanalysis_pipeline.sh
```

The full pipeline requires locally prepared public-source inputs listed in `data/README.md`, a valid IEU OpenGWAS JWT configured for `ieugwasr`, and a local FinnGen R11 `K11_CHOLELITH` summary file. Use `04a_check_opengwas_auth.R` to verify authentication without printing the token.

The included aggregate CSV files allow the reported numeric outputs to be inspected without redistributing participant-level data.

## Software

The analysis was performed in R 4.3.3. Main packages include `survey`, `dplyr`, `data.table`, `ggplot2`, `gridExtra`, `TwoSampleMR`, `ieugwasr`, `MVMR`, and `MendelianRandomization`. Session details are retained under `reanalysis_20260805/logs/`.

## Citation

Citation metadata are provided in `CITATION.cff`. The planned repository URL is https://github.com/liukairui621/dii-gallstone-pathway-analysis.

## License

Code is released under the MIT License. NHANES, OpenGWAS, and FinnGen data remain subject to their respective source terms.
