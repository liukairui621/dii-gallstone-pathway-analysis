################################################################################
# 05b_rebuild_table4_figure5.R
# Rebuild Table 4 and Figure 5 using exact-SNP MVMR as the reference strategy
# and proxy-assisted MVMR as an instrument-selection comparison.
################################################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(grid)
  library(gridExtra)
})

project_dir <- Sys.getenv("DII_GALLSTONE_PROJECT_DIR", unset = path.expand("~/DII_Gallstone"))
run_dir <- file.path(project_dir, "reanalysis_20260805")
output_dir <- file.path(run_dir, "output")
table_dir <- file.path(run_dir, "tables")
figure_dir <- file.path(run_dir, "figures")
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
unlink(file.path(
  figure_dir,
  c(
    "Figure5B_exact_MVMR_methods.pdf",
    "Figure5B_exact_MVMR_methods.tif",
    "Figure5C_MVMR_strategy_sensitivity.pdf",
    "Figure5C_MVMR_strategy_sensitivity.tif"
  )
))

univariable <- read.csv(
  file.path(output_dir, "mr_univariable_results.csv"),
  stringsAsFactors = FALSE,
  check.names = FALSE
)
il6r <- read.csv(
  file.path(output_dir, "mr_il6r_result.csv"),
  stringsAsFactors = FALSE,
  check.names = FALSE
)
mvmr <- read.csv(
  file.path(output_dir, "mvmr_strategy_comparison_methods.csv"),
  stringsAsFactors = FALSE,
  check.names = FALSE
)
strength <- read.csv(
  file.path(output_dir, "mvmr_exact_conditional_strength.csv"),
  stringsAsFactors = FALSE,
  check.names = FALSE
)
overview <- read.csv(
  file.path(output_dir, "mvmr_strategy_comparison_overview.csv"),
  stringsAsFactors = FALSE,
  check.names = FALSE
)

exposure_labels <- c(
  "ieu-b-111" = "Triglycerides",
  "ieu-b-35" = "Circulating CRP",
  "ieu-b-40" = "BMI"
)

method_labels <- c(
  "Multivariable IVW, random effects" = "MV-IVW",
  "Robust multivariable IVW, random effects" = "Robust MV-IVW",
  "Multivariable MR-Egger, random effects" = "MV-Egger",
  "Multivariable median" = "MV-median"
)

format_p <- function(p) {
  ifelse(p < 0.001, "<0.001", sprintf("%.3f", p))
}

format_or <- function(or, lower, upper) {
  sprintf("%.2f (%.2f-%.2f)", or, lower, upper)
}

univariable_keep <- univariable %>%
  filter(
    (analysis == "Circulating CRP" & method %in% c("Inverse variance weighted", "Weighted median")) |
      (analysis == "cis-CRP" & method == "Inverse variance weighted") |
      (analysis == "BMI" & method == "Inverse variance weighted") |
      (analysis == "GWAS-defined NAFLD proxy" & method %in% c(
        "Inverse variance weighted", "MR Egger", "Weighted median"
      )) |
      (analysis == "PNPLA3/TM6SF2 NAFLD proxy" & method == "Inverse variance weighted")
  ) %>%
  transmute(
    section = "Univariable and targeted analyses",
    exposure = analysis,
    method = case_when(
      method == "Inverse variance weighted" ~ "IVW",
      method == "MR Egger" ~ "MR-Egger",
      TRUE ~ method
    ),
    variants = nsnp,
    b, se, pval,
    or, ci_lower, ci_upper,
    note = case_when(
      analysis == "PNPLA3/TM6SF2 NAFLD proxy" ~ "Exploratory random-effects IVW; two variants",
      TRUE ~ ""
    )
  )

il6r_keep <- il6r %>%
  transmute(
    section = "Univariable and targeted analyses",
    exposure = "IL6R proxy",
    method = "Wald ratio",
    variants = nsnp,
    b, se, pval,
    or, ci_lower, ci_upper,
    note = "rs2228145"
  )

exact_keep <- mvmr %>%
  filter(strategy == "exact_snp") %>%
  transmute(
    section = "Exact-SNP MVMR (reference)",
    exposure = unname(exposure_labels[exposure_id]),
    note = ifelse(
      method == "Multivariable IVW, random effects",
      "Reference estimator",
      "Estimator sensitivity"
    ),
    method = unname(method_labels[method]),
    variants = nsnp,
    b, se,
    pval = p_value,
    or, ci_lower, ci_upper
  )

proxy_keep <- mvmr %>%
  filter(strategy == "proxy_assisted", method == "Multivariable IVW, random effects") %>%
  transmute(
    section = "Proxy-assisted MVMR",
    exposure = unname(exposure_labels[exposure_id]),
    method = "MV-IVW",
    variants = nsnp,
    b, se,
    pval = p_value,
    or, ci_lower, ci_upper,
    note = "47 variants not present in the exact-SNP set"
  )

table4 <- bind_rows(univariable_keep, il6r_keep, exact_keep, proxy_keep) %>%
  mutate(
    section = factor(
      section,
      levels = c(
        "Univariable and targeted analyses",
        "Exact-SNP MVMR (reference)",
        "Proxy-assisted MVMR"
      )
    ),
    exposure = as.character(exposure),
    method = as.character(method)
  ) %>%
  arrange(section, exposure, factor(method, levels = c(
    "IVW", "MR-Egger", "Weighted median", "Wald ratio",
    "MV-IVW", "Robust MV-IVW", "MV-Egger", "MV-median"
  ))) %>%
  mutate(section = as.character(section))

write.csv(
  table4,
  file.path(table_dir, "Table4_MR_results_numeric.csv"),
  row.names = FALSE
)

table4_formatted <- table4 %>%
  transmute(
    Section = section,
    Exposure = exposure,
    Method = method,
    Variants = variants,
    OR_95CI = format_or(or, ci_lower, ci_upper),
    P = format_p(pval),
    Note = note
  )

write.csv(
  table4_formatted,
  file.path(table_dir, "Table4_MR_results_formatted.csv"),
  row.names = FALSE
)

theme_mr <- function(base_size = 9) {
  theme_classic(base_size = base_size) +
    theme(
      text = element_text(family = "sans", colour = "#202124"),
      plot.title = element_text(face = "bold", size = base_size + 1.2, hjust = 0),
      plot.subtitle = element_text(size = base_size - 0.2, colour = "#4A4A4A"),
      axis.title = element_text(face = "bold"),
      strip.background = element_rect(fill = "#F1F3F4", colour = "#667085", linewidth = 0.35),
      strip.text = element_text(face = "bold"),
      legend.position = "bottom",
      legend.title = element_text(face = "bold", margin = margin(r = 7)),
      plot.margin = margin(7, 18, 7, 7)
    )
}

domain_colours <- c(
  "Adiposity" = "#0072B2",
  "Inflammation" = "#009E73",
  "Steatotic liver proxy" = "#D55E00",
  "Triglycerides" = "#6B7280"
)

add_forest_layers <- function(xmax = 2.75) {
  list(
    geom_vline(xintercept = 1, linetype = 2, colour = "#667085", linewidth = 0.4),
    scale_x_log10(
      limits = c(0.55, xmax),
      breaks = c(0.6, 0.8, 1.0, 1.5, 2.0),
      labels = c("0.6", "0.8", "1.0", "1.5", "2.0")
    )
  )
}

panel_a_data <- bind_rows(
  univariable_keep %>%
    filter(
      (exposure == "Circulating CRP" & method == "IVW") |
        exposure == "cis-CRP" |
        exposure == "BMI" |
        (exposure == "GWAS-defined NAFLD proxy" & method == "IVW") |
        exposure == "PNPLA3/TM6SF2 NAFLD proxy"
    ),
  il6r_keep
) %>%
  mutate(
    label = case_when(
      exposure == "Circulating CRP" ~ "Circulating CRP, IVW",
      exposure == "cis-CRP" ~ "cis-CRP, IVW",
      exposure == "BMI" ~ "BMI, IVW",
      exposure == "GWAS-defined NAFLD proxy" ~ "NAFLD proxy, IVW",
      exposure == "PNPLA3/TM6SF2 NAFLD proxy" ~ "PNPLA3/TM6SF2 proxy, IVW",
      TRUE ~ "IL6R proxy, Wald ratio"
    ),
    domain = case_when(
      exposure == "BMI" ~ "Adiposity",
      exposure %in% c("Circulating CRP", "cis-CRP", "IL6R proxy") ~ "Inflammation",
      TRUE ~ "Steatotic liver proxy"
    ),
    result_label = sprintf("%.2f (%.2f-%.2f)", or, ci_lower, ci_upper),
    label = factor(label, levels = rev(c(
      "BMI, IVW", "Circulating CRP, IVW", "cis-CRP, IVW",
      "IL6R proxy, Wald ratio", "NAFLD proxy, IVW",
      "PNPLA3/TM6SF2 proxy, IVW"
    )))
  )

panel_a <- ggplot(panel_a_data, aes(x = or, y = label)) +
  add_forest_layers(xmax = 4.0) +
  geom_errorbarh(aes(xmin = ci_lower, xmax = ci_upper, colour = domain), height = 0.16, linewidth = 0.65) +
  geom_point(aes(colour = domain), size = 2.55) +
  geom_text(aes(x = 2.12, label = result_label), hjust = 0, size = 2.7, colour = "#202124") +
  scale_colour_manual(values = domain_colours) +
  labs(
    title = "A  Univariable and targeted analyses",
    x = "Odds ratio for cholelithiasis (log scale)",
    y = NULL,
    colour = "Evidence domain"
  ) +
  theme_mr(8.7) +
  theme(legend.title = element_blank())

panel_b_data <- exact_keep %>%
  mutate(
    domain = case_when(
      exposure == "BMI" ~ "Adiposity",
      exposure == "Circulating CRP" ~ "Inflammation",
      TRUE ~ "Triglycerides"
    ),
    method = factor(method, levels = rev(c("MV-IVW", "Robust MV-IVW", "MV-Egger", "MV-median"))),
    exposure = factor(exposure, levels = c("Triglycerides", "Circulating CRP", "BMI")),
    result_label = sprintf("%.2f", or)
  )

panel_b <- ggplot(panel_b_data, aes(x = or, y = method)) +
  add_forest_layers() +
  geom_errorbarh(aes(xmin = ci_lower, xmax = ci_upper, colour = domain), height = 0.16, linewidth = 0.65) +
  geom_point(aes(colour = domain), size = 2.55) +
  geom_text(aes(x = 2.12, label = result_label), hjust = 0, size = 2.65, colour = "#202124") +
  facet_wrap(~exposure, nrow = 1) +
  scale_colour_manual(values = domain_colours) +
  labs(
    title = "C  Exact-SNP multivariable MR (reference strategy; 386 variants)",
    subtitle = "Conditional F statistics: triglycerides 52.4, CRP 17.6, BMI 46.2",
    x = "Mutually adjusted odds ratio (log scale)",
    y = NULL,
    colour = "Exposure"
  ) +
  theme_mr(8.7) +
  theme(legend.position = "none")

panel_c_data <- mvmr %>%
  filter(method == "Multivariable IVW, random effects") %>%
  transmute(
    strategy = recode(
      strategy,
      exact_snp = "Exact SNPs (n=386)",
      proxy_assisted = "Proxy-assisted (n=433)"
    ),
    exposure = unname(exposure_labels[exposure_id]),
    or, ci_lower, ci_upper
  ) %>%
  mutate(
    exposure = factor(exposure, levels = rev(c("Triglycerides", "Circulating CRP", "BMI"))),
    result_label = sprintf("%.2f", or)
  )

panel_c <- ggplot(panel_c_data, aes(x = or, y = exposure, colour = strategy)) +
  add_forest_layers() +
  geom_errorbarh(
    aes(xmin = ci_lower, xmax = ci_upper),
    position = position_dodge(width = 0.52), height = 0.15, linewidth = 0.65
  ) +
  geom_point(position = position_dodge(width = 0.52), size = 2.5) +
  geom_text(
    aes(x = 2.12, label = result_label, group = strategy),
    position = position_dodge(width = 0.52), hjust = 0, size = 2.65, colour = "#202124"
  ) +
  scale_colour_manual(values = c(
    "Exact SNPs (n=386)" = "#1F4E79",
    "Proxy-assisted (n=433)" = "#B05A00"
  )) +
  labs(
    title = "B  Instrument-selection comparison of MV-IVW",
    x = "Mutually adjusted odds ratio (log scale)",
    y = NULL,
    colour = "Instrument strategy"
  ) +
  theme_mr(8.7) +
  theme(legend.title = element_blank())

save_plot <- function(plot, stem, width, height) {
  ggsave(
    file.path(figure_dir, paste0(stem, ".pdf")),
    plot = plot, width = width, height = height, units = "in", device = cairo_pdf
  )
  ggsave(
    file.path(figure_dir, paste0(stem, ".tif")),
    plot = plot, width = width, height = height, units = "in", dpi = 600,
    device = "tiff", compression = "lzw"
  )
}

save_plot(panel_a, "Figure5A_univariable_targeted_MR", 8.4, 4.8)
save_plot(panel_b, "Figure5C_exact_MVMR_methods", 10.5, 4.4)
save_plot(panel_c, "Figure5B_MVMR_strategy_comparison", 8.4, 4.3)

combined <- arrangeGrob(
  arrangeGrob(panel_a, panel_c, ncol = 2, widths = c(1.04, 0.96)),
  panel_b,
  nrow = 2,
  heights = c(1.08, 0.92)
)
save_plot(combined, "Figure5_mr_summary", 11.0, 8.2)

write.csv(
  strength,
  file.path(table_dir, "Table4_exact_MVMR_conditional_strength.csv"),
  row.names = FALSE
)
write.csv(
  overview,
  file.path(table_dir, "Table4_MVMR_strategy_diagnostics.csv"),
  row.names = FALSE
)

figure_files <- list.files(
  figure_dir,
  pattern = "^Figure5.*\\.(pdf|tif)$",
  full.names = TRUE
)
figure_manifest <- data.frame(
  file = basename(figure_files),
  bytes = file.info(figure_files)$size,
  md5 = unname(tools::md5sum(figure_files)),
  stringsAsFactors = FALSE
)
write.csv(
  figure_manifest,
  file.path(figure_dir, "Figure5_manifest.csv"),
  row.names = FALSE
)

cat("Rebuilt Table 4 rows:", nrow(table4), "\n")
print(table4_formatted, row.names = FALSE)
cat("\nFigure 5 files:\n")
print(figure_manifest, row.names = FALSE)
