################################################################################
# 05_generate_tables_figures.R
# Generate publication-ready summary tables and all main/supplementary figures
# from the frozen reanalysis outputs.
################################################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(grid)
  library(gridExtra)
})

project_dir <- Sys.getenv("DII_GALLSTONE_PROJECT_DIR", unset = path.expand("~/DII_Gallstone"))
run_dir <- file.path(project_dir, "reanalysis_20260805")
data_dir <- file.path(run_dir, "data_derived")
output_dir <- file.path(run_dir, "output")
table_dir <- file.path(run_dir, "tables")
figure_dir <- file.path(run_dir, "figures")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

association <- read.csv(
  file.path(table_dir, "Table2_association_results_numeric.csv"),
  stringsAsFactors = FALSE
)
pathway <- read.csv(
  file.path(output_dir, "pathway_all_statistics.csv"),
  stringsAsFactors = FALSE
)
rcs <- read.csv(file.path(output_dir, "primary_rcs_curve.csv"))
subgroup <- read.csv(file.path(output_dir, "primary_subgroup_results.csv"))
mr <- read.csv(
  file.path(table_dir, "Table4_MR_results_numeric.csv"),
  stringsAsFactors = FALSE,
  check.names = FALSE
)
sample_summary <- read.csv(
  file.path(run_dir, "audit/reanalysis_sample_summary.csv"),
  stringsAsFactors = FALSE
)

primary_sample <- sample_summary[sample_summary$cohort == "NHANES 2017-March 2020", ]
validation_sample <- sample_summary[
  sample_summary$cohort == "NHANES August 2021-August 2023", ]

primary <- readRDS(file.path(data_dir, "primary_analysis_cohort.rds"))
validation <- readRDS(file.path(data_dir, "validation_analysis_cohort.rds"))

theme_manuscript <- function(base_size = 9.5) {
  theme_classic(base_size = base_size) +
    theme(
      text = element_text(family = "sans", colour = "#202124"),
      plot.title = element_text(face = "bold", size = base_size + 1.5, hjust = 0),
      plot.subtitle = element_text(size = base_size, colour = "#4A4A4A"),
      axis.title = element_text(face = "bold"),
      strip.background = element_rect(fill = "#F1F3F4", colour = "#6B7280", linewidth = 0.35),
      strip.text = element_text(face = "bold"),
      legend.title = element_text(face = "bold"),
      legend.position = "bottom",
      plot.margin = margin(8, 10, 8, 8)
    )
}

save_figure <- function(plot, stem, width, height) {
  ggsave(
    file.path(figure_dir, paste0(stem, ".pdf")),
    plot = plot,
    width = width,
    height = height,
    units = "in",
    device = cairo_pdf
  )
  ggsave(
    file.path(figure_dir, paste0(stem, ".tif")),
    plot = plot,
    width = width,
    height = height,
    units = "in",
    dpi = 600,
    device = "tiff",
    compression = "lzw"
  )
}

format_p <- function(p) {
  if (is.na(p)) return(NA_character_)
  if (p < 0.001) return("<0.001")
  sprintf("%.3f", p)
}

################################################################################
# Table 5: cross-cycle comparison
################################################################################

association_comparison <- association %>%
  filter(exposure == "DII per 1-unit increase") %>%
  transmute(
    cohort,
    analysis = paste0("Association, ", model),
    n,
    cases,
    estimate = sprintf("OR %.2f (%.2f-%.2f)", or, ci_lower, ci_upper),
    p = vapply(p_value, format_p, character(1))
  )

pathway_comparison <- pathway %>%
  filter(
    scheme == "day1",
    statistic %in% c(
      "indirect_bmi_parallel", "indirect_cap_parallel",
      "indirect_crp_parallel"
    )
  ) %>%
  mutate(
    pathway_label = case_when(
      statistic == "indirect_bmi_parallel" ~ "BMI",
      statistic == "indirect_cap_parallel" ~ "CAP",
      statistic == "indirect_crp_parallel" ~ "ln(hs-CRP)"
    )
  ) %>%
  transmute(
    cohort,
    analysis = paste0("Parallel indirect effect, ", pathway_label),
    n,
    cases,
    estimate = sprintf("%.4f (%.4f to %.4f)", estimate, ci_lower, ci_upper),
    p = vapply(p_value, format_p, character(1))
  )

table5 <- bind_rows(association_comparison, pathway_comparison)
write.csv(table5, file.path(table_dir, "Table5_cross_cycle_comparison.csv"), row.names = FALSE)

################################################################################
# Figure 1: analysis framework
################################################################################

nodes <- data.frame(
  x = c(1, 3, 5, 3, 5, 7, 7),
  y = c(4, 4, 4, 2.4, 2.4, 4, 2.4),
  width = c(1.55, 1.55, 1.75, 1.55, 1.75, 1.75, 1.75),
  height = c(0.9, 0.9, 0.9, 0.9, 0.9, 0.9, 0.9),
  label = c(
    "Day 1 DII\nwith dietary weights",
    sprintf(
      "Association models\n%d / %d",
      primary_sample$association_eligible_n,
      validation_sample$association_eligible_n
    ),
    "Single-candidate models\nBMI, CAP, hs-CRP",
    sprintf(
      "Common pathway samples\n%d / %d",
      primary_sample$pathway_day1_n,
      validation_sample$pathway_day1_n
    ),
    "Parallel pathway model\nBMI + CAP + hs-CRP",
    "Complementary MR\nBMI, CRP, NAFLD proxy",
    "Interpretation\nOnly BMI retained support"
  ),
  fill = c("#E8F1F8", "#E8F1F8", "#FDEBD9", "#F1F3F4", "#E7F3EF", "#FCE8E6", "#E7F3EF")
)

edges <- data.frame(
  x = c(1.8, 3.8, 3, 3.8, 5.9, 5.9, 7),
  y = c(4, 4, 3.55, 2.4, 4, 2.4, 3.55),
  xend = c(2.2, 4.05, 3, 4.05, 6.1, 6.1, 7),
  yend = c(4, 4, 2.85, 2.4, 4, 2.4, 2.85)
)

fig1 <- ggplot() +
  geom_segment(
    data = edges,
    aes(x = x, y = y, xend = xend, yend = yend),
    arrow = arrow(length = unit(0.12, "inches"), type = "closed"),
    linewidth = 0.55,
    colour = "#4A5568"
  ) +
  geom_rect(
    data = nodes,
    aes(
      xmin = x - width / 2, xmax = x + width / 2,
      ymin = y - height / 2, ymax = y + height / 2,
      fill = fill
    ),
    colour = "#4A5568",
    linewidth = 0.45
  ) +
  geom_text(
    data = nodes,
    aes(x = x, y = y, label = label),
    size = 3.05,
    lineheight = 0.98
  ) +
  scale_fill_identity() +
  annotate(
    "text", x = 1, y = 5.05,
    label = "NHANES 2017-March 2020 / August 2021-August 2023",
    hjust = 0, fontface = "bold", size = 3.45, colour = "#202124"
  ) +
  coord_cartesian(xlim = c(0.1, 8.0), ylim = c(1.6, 5.25), clip = "off") +
  theme_void() +
  theme(plot.margin = margin(10, 15, 10, 15))
save_figure(fig1, "Figure1_study_framework", 9.0, 4.4)

################################################################################
# Figure 2: participant flow
################################################################################

flow <- bind_rows(
  data.frame(
    cohort = "NHANES 2017-March 2020",
    order = 1:4,
    label = c(
      sprintf(
        "Association-eligible\nn = %d;  cases = %d",
        primary_sample$association_eligible_n,
        primary_sample$association_model1_cases
      ),
      sprintf(
        "Fully adjusted association\nn = %d;  cases = %d",
        primary_sample$association_model3_n,
        association$cases[
          association$cohort == "NHANES 2017-March 2020" &
            association$model == "Model 3" &
            association$exposure == "DII per 1-unit increase"
        ][1]
      ),
      sprintf(
        "Common pathway sample\nn = %d;  cases = %d",
        primary_sample$pathway_day1_n,
        primary_sample$pathway_day1_cases
      ),
      sprintf(
        "Complete two-day sensitivity\nn = %d;  cases = %d",
        primary_sample$pathway_two_day_n,
        primary_sample$pathway_two_day_cases
      )
    )
  ),
  data.frame(
    cohort = "NHANES August 2021-August 2023",
    order = 1:4,
    label = c(
      sprintf(
        "Association-eligible\nn = %d;  cases = %d",
        validation_sample$association_eligible_n,
        validation_sample$association_model1_cases
      ),
      sprintf(
        "Fully adjusted association\nn = %d;  cases = %d",
        validation_sample$association_model3_n,
        association$cases[
          association$cohort == "NHANES August 2021-August 2023" &
            association$model == "Model 3" &
            association$exposure == "DII per 1-unit increase"
        ][1]
      ),
      sprintf(
        "Common pathway sample\nn = %d;  cases = %d",
        validation_sample$pathway_day1_n,
        validation_sample$pathway_day1_cases
      ),
      sprintf(
        "Complete two-day sensitivity\nn = %d;  cases = %d",
        validation_sample$pathway_two_day_n,
        validation_sample$pathway_two_day_cases
      )
    )
  )
) %>%
  mutate(
    x = ifelse(cohort == "NHANES 2017-March 2020", 1, 3),
    y = 5 - order
  )

flow_edges <- flow %>%
  group_by(cohort) %>%
  arrange(order) %>%
  mutate(xend = lead(x), yend = lead(y)) %>%
  filter(!is.na(yend))

fig2 <- ggplot() +
  geom_segment(
    data = flow_edges,
    aes(x = x, y = y - 0.37, xend = xend, yend = yend + 0.37),
    arrow = arrow(length = unit(0.10, "inches"), type = "closed"),
    linewidth = 0.5,
    colour = "#667085"
  ) +
  geom_rect(
    data = flow,
    aes(xmin = x - 0.72, xmax = x + 0.72, ymin = y - 0.36, ymax = y + 0.36),
    fill = "#F8FAFC",
    colour = "#475467",
    linewidth = 0.45
  ) +
  geom_text(data = flow, aes(x = x, y = y, label = label), size = 3.15, lineheight = 0.98) +
  annotate("text", x = 1, y = 4.65, label = "Primary cycle", fontface = "bold", size = 3.8) +
  annotate("text", x = 3, y = 4.65, label = "Validation cycle", fontface = "bold", size = 3.8) +
  coord_cartesian(xlim = c(0.1, 3.9), ylim = c(0.4, 4.9), clip = "off") +
  theme_void() +
  theme(plot.margin = margin(8, 15, 8, 15))
save_figure(fig2, "Figure2_participant_flow", 7.4, 6.2)

################################################################################
# Figure 3: restricted cubic spline and subgroup analyses
################################################################################

p_nonlinearity <- unique(rcs$p_nonlinearity)[1]
rcs_plot <- ggplot(rcs, aes(x = dii, y = or)) +
  geom_ribbon(aes(ymin = ci_lower, ymax = ci_upper), fill = "#9ECAE1", alpha = 0.45) +
  geom_line(colour = "#1F77B4", linewidth = 0.9) +
  geom_hline(yintercept = 1, linetype = 2, colour = "#667085", linewidth = 0.45) +
  geom_vline(xintercept = unique(rcs$reference)[1], linetype = 3, colour = "#667085") +
  annotate(
    "text", x = min(rcs$dii), y = max(rcs$ci_upper, na.rm = TRUE),
    label = paste0("P for non-linearity = ", format_p(p_nonlinearity)),
    hjust = 0, vjust = 1, size = 3.0
  ) +
  labs(
    title = "A  Adjusted dose-response",
    x = "Dietary Inflammatory Index",
    y = "Odds ratio for gallstone disease"
  ) +
  theme_manuscript() +
  theme(legend.position = "none")

subgroup <- subgroup %>%
  mutate(
    level_display = gsub(">=", "\u2265", level, fixed = TRUE),
    display = paste0(level_display, "  (n = ", n, ")"),
    group_order = match(subgroup, c("Sex", "Age", "BMI", "Diabetes")),
    row_order = row_number(),
    display = factor(display, levels = rev(display)),
    p_interaction_label = ifelse(
      !duplicated(subgroup),
      paste0("P-int = ", vapply(p_interaction, format_p, character(1))),
      ""
    )
  )

subgroup_plot <- ggplot(subgroup, aes(x = or, y = display)) +
  geom_vline(xintercept = 1, linetype = 2, colour = "#667085", linewidth = 0.45) +
  geom_errorbarh(aes(xmin = ci_lower, xmax = ci_upper), height = 0.16, linewidth = 0.55) +
  geom_point(aes(colour = subgroup), size = 2.4) +
  geom_text(
    aes(x = 1.75, label = p_interaction_label),
    hjust = 1, size = 2.65, colour = "#4A4A4A"
  ) +
  scale_colour_manual(values = c(
    Sex = "#0072B2", Age = "#009E73", BMI = "#D55E00", Diabetes = "#CC79A7"
  )) +
  coord_cartesian(xlim = c(0.82, 1.77), clip = "off") +
  labs(
    title = "B  Fully adjusted subgroup estimates",
    x = "Odds ratio per 1-unit increase in DII",
    y = NULL,
    colour = "Subgroup"
  ) +
  theme_manuscript() +
  theme(legend.position = "none")

figure3_grob <- arrangeGrob(rcs_plot, subgroup_plot, ncol = 2, widths = c(1.02, 1.2))
ggsave(
  file.path(figure_dir, "Figure3_association_pattern.pdf"),
  figure3_grob,
  width = 10.0,
  height = 5.8,
  device = cairo_pdf
)
ggsave(
  file.path(figure_dir, "Figure3_association_pattern.tif"),
  figure3_grob,
  width = 10.0,
  height = 5.8,
  dpi = 600,
  compression = "lzw"
)

################################################################################
# Figure 4: indirect effects, single versus parallel candidate models
################################################################################

pathway_plot_data <- pathway %>%
  filter(
    scheme == "day1",
    statistic %in% c(
      "indirect_bmi_single", "indirect_cap_single", "indirect_crp_single",
      "indirect_bmi_parallel", "indirect_cap_parallel", "indirect_crp_parallel"
    )
  ) %>%
  mutate(
    candidate = case_when(
      grepl("bmi", statistic) ~ "BMI",
      grepl("cap", statistic) ~ "CAP",
      TRUE ~ "hs-CRP"
    ),
    model = ifelse(grepl("single", statistic), "Single-candidate", "Parallel competing"),
    cohort_short = ifelse(
      grepl("2017", cohort), "NHANES 2017-March 2020", "NHANES August 2021-August 2023"
    ),
    y_label = factor(
      paste(candidate, model, sep = " - "),
      levels = rev(c(
        "BMI - Single-candidate", "BMI - Parallel competing",
        "CAP - Single-candidate", "CAP - Parallel competing",
        "hs-CRP - Single-candidate", "hs-CRP - Parallel competing"
      ))
    )
  )

fig4 <- ggplot(pathway_plot_data, aes(x = estimate, y = y_label)) +
  geom_vline(xintercept = 0, linetype = 2, colour = "#667085", linewidth = 0.45) +
  geom_errorbarh(
    aes(xmin = ci_lower, xmax = ci_upper, colour = candidate),
    height = 0.16,
    linewidth = 0.65
  ) +
  geom_point(aes(colour = candidate, shape = model), size = 2.6) +
  facet_wrap(~cohort_short, ncol = 1) +
  scale_colour_manual(values = c(BMI = "#0072B2", CAP = "#D55E00", `hs-CRP` = "#009E73")) +
  scale_shape_manual(values = c(`Single-candidate` = 16, `Parallel competing` = 17)) +
  labs(
    title = "Candidate indirect effects before and after mutual adjustment",
    subtitle = "Coefficient-product estimates on the log-odds scale; 95% design-based confidence intervals",
    x = "Indirect effect (log-odds scale)",
    y = NULL,
    colour = "Candidate",
    shape = "Model"
  ) +
  theme_manuscript()
save_figure(fig4, "Figure4_competing_pathway_results", 8.5, 7.0)

################################################################################
# Figure 5: complementary MR summary
################################################################################

mr_select <- mr %>%
  filter(
    (Analysis == "CRP->GS" & Method == "IVW") |
      (Analysis == "cis-CRP->GS" & Method == "IVW") |
      (Analysis == "MVMR" & Method %in% c("CRP (adj BMI+TG)", "BMI (adj CRP+TG)")) |
      (Analysis == "NAFLD->GS" & Method == "Inverse variance weighted") |
      (Analysis == "cis-NAFLD->GS" & Method == "IVW")
  ) %>%
  mutate(
    label = case_when(
      Analysis == "CRP->GS" ~ "Circulating CRP, IVW",
      Analysis == "cis-CRP->GS" ~ "cis-CRP, IVW",
      Analysis == "MVMR" & grepl("^CRP", Method) ~ "CRP adjusted for BMI and TG",
      Analysis == "MVMR" & grepl("^BMI", Method) ~ "BMI adjusted for CRP and TG",
      Analysis == "NAFLD->GS" ~ "GWAS-defined NAFLD proxy, IVW",
      Analysis == "cis-NAFLD->GS" ~ "PNPLA3/TM6SF2 proxy, IVW"
    ),
    domain = case_when(
      grepl("^CRP|^cis-CRP|^Circulating CRP", label) ~ "Inflammation",
      grepl("^BMI", label) ~ "Adiposity",
      TRUE ~ "Steatotic liver proxy"
    ),
    label = factor(label, levels = rev(unique(label)))
  )

fig5 <- ggplot(mr_select, aes(x = or, y = label)) +
  geom_vline(xintercept = 1, linetype = 2, colour = "#667085", linewidth = 0.45) +
  geom_errorbarh(aes(xmin = ci_lower, xmax = ci_upper, colour = domain), height = 0.16, linewidth = 0.65) +
  geom_point(aes(colour = domain), size = 2.7) +
  scale_x_log10(breaks = c(0.5, 0.75, 1, 1.5, 2.0)) +
  scale_colour_manual(values = c(
    Adiposity = "#0072B2", Inflammation = "#009E73", `Steatotic liver proxy` = "#D55E00"
  )) +
  labs(
    title = "Complementary Mendelian randomization evidence",
    subtitle = "Odds ratios for cholelithiasis; liver analyses use a related NAFLD phenotype rather than CAP",
    x = "Odds ratio (log scale)",
    y = NULL,
    colour = "Evidence domain"
  ) +
  theme_manuscript()
save_figure(fig5, "Figure5_mr_summary", 8.3, 5.4)

################################################################################
# Supplementary figure: complete two-day pathway sensitivity analysis
################################################################################

two_day <- pathway %>%
  filter(
    scheme == "two_day",
    statistic %in% c(
      "indirect_bmi_parallel", "indirect_cap_parallel", "indirect_crp_parallel"
    )
  ) %>%
  mutate(
    candidate = case_when(
      grepl("bmi", statistic) ~ "BMI",
      grepl("cap", statistic) ~ "CAP",
      TRUE ~ "hs-CRP"
    ),
    cohort_short = ifelse(
      grepl("2017", cohort), "NHANES 2017-March 2020", "NHANES August 2021-August 2023"
    )
  )

fig_s1 <- ggplot(two_day, aes(x = estimate, y = candidate, colour = candidate)) +
  geom_vline(xintercept = 0, linetype = 2, colour = "#667085", linewidth = 0.45) +
  geom_errorbarh(aes(xmin = ci_lower, xmax = ci_upper), height = 0.16, linewidth = 0.65) +
  geom_point(size = 2.6) +
  facet_wrap(~cohort_short, ncol = 1) +
  scale_colour_manual(values = c(BMI = "#0072B2", CAP = "#D55E00", `hs-CRP` = "#009E73")) +
  labs(
    title = "Complete two-day dietary recall sensitivity analysis",
    x = "Parallel indirect effect (log-odds scale)",
    y = NULL
  ) +
  theme_manuscript() +
  theme(legend.position = "none")
save_figure(fig_s1, "Supplementary_Figure_S1_two_day_pathways", 7.5, 5.7)

################################################################################
# Figure metadata and integrity report
################################################################################

figure_files <- list.files(
  figure_dir,
  pattern = "\\.(pdf|tif)$",
  full.names = TRUE
)
figure_manifest <- data.frame(
  file = basename(figure_files),
  bytes = file.info(figure_files)$size,
  md5 = unname(tools::md5sum(figure_files)),
  stringsAsFactors = FALSE
)
write.csv(figure_manifest, file.path(figure_dir, "figure_manifest.csv"), row.names = FALSE)

cat("Generated figures:\n")
print(figure_manifest, row.names = FALSE)
cat("\nCross-cycle table:\n")
print(table5, row.names = FALSE)
