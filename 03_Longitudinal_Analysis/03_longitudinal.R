
# ---------- 0. Setup ----------
source("config.R")
base_dir <- cfg$longitudinal_dir
out_dir <- module_dir("03_longitudinal")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

pkgs <- c("readxl", "dplyr", "tidyr", "tibble", "ggplot2", "lme4", "lmerTest", "emmeans")
missing_pkgs <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs)) stop("Install packages first: ", paste(missing_pkgs, collapse=", "))

library(ggplot2)

# The original expression file contains nonnegative *normalized* expression.
# Only set TRUE if README states values were already log2-transformed.
expression_is_log2 <- cfg$longitudinal_is_log2
if (is.na(expression_is_log2)) stop("Confirm longitudinal expression units in config.R")
expression_label <- if(expression_is_log2) "Log2-normalized expression" else "log2(normalized expression + 1)"
main_max_week <- cfg$longitudinal_main_week
sensitivity_windows <- cfg$longitudinal_windows
genes <- cfg$target_genes
cols <- c("Non-Healer" = "#D65F5F", "Healer" = "#3F94C8")

save_plot <- function(p, file_stem, width = 8, height = 5) {
  ggplot2::ggsave(file.path(out_dir, paste0(file_stem, ".pdf")),
                  p, width = width, height = height, device = "pdf", bg = "white")
  ggplot2::ggsave(file.path(out_dir, paste0(file_stem, ".png")),
                  p, width = width, height = height, dpi = 350, bg = "white")
}

base_theme <- ggplot2::theme_classic(base_size = 12) +
  ggplot2::theme(
    axis.text = ggplot2::element_text(color = "#222222"),
    axis.title = ggplot2::element_text(color = "#222222"),
    strip.background = ggplot2::element_blank(),
    strip.text = ggplot2::element_text(face = "bold", size = 12),
    legend.position = "top",
    plot.title = ggplot2::element_text(face = "bold", size = 13)
  )

# ---------- 1. Load and match patients ----------
clinical_raw <- readxl::read_excel(file.path(base_dir, "Patients.xlsx"),col_types="text")
needed <- c("sample", "week", "patient", "healed")
if (!all(needed %in% names(clinical_raw))) {
  stop("Patients.xlsx missing: ", paste(setdiff(needed, names(clinical_raw)), collapse = ", "))
}
clinical <- clinical_raw |>
  dplyr::mutate(
    sample = trimws(as.character(sample)),
    patient = trimws(as.character(patient)),
    week_num = as.integer(gsub("[^0-9]", "", as.character(week))),
    Group = dplyr::case_when(
      tolower(trimws(as.character(healed))) == "yes" ~ "Healer",
      tolower(trimws(as.character(healed))) == "no" ~ "Non-Healer",
      TRUE ~ NA_character_
    ),
    Group = factor(Group, levels = c("Non-Healer", "Healer"))
  ) |>
  dplyr::select(sample, patient, week_num, Group)

stopifnot(!anyDuplicated(clinical$sample))
stopifnot(!anyNA(clinical$patient), !anyNA(clinical$week_num), !anyNA(clinical$Group))
if(anyDuplicated(unique(clinical[,c("patient","Group")])$patient)) stop("A patient has inconsistent healing groups")
if (anyDuplicated(clinical[, c("patient", "week_num")])) {
  stop("Same patient has more than one sample in the same week; please inspect metadata.")
}

expr <- utils::read.csv(file.path(base_dir, "expression.csv"),
                        check.names = FALSE, stringsAsFactors = FALSE)
names(expr)[1] <- "GeneID"
expr$GeneID <- trimws(as.character(expr$GeneID))
if (!all(genes %in% expr$GeneID)) stop("Missing genes in expression.csv")
if (anyDuplicated(expr$GeneID[expr$GeneID %in% genes])) {
  stop("Duplicated MFAP gene names; aggregate / resolve before analysis")
}

sample_cols <- intersect(clinical$sample, names(expr)[-1])
cat("Clinical samples:", nrow(clinical), "Matched expression samples:", length(sample_cols), "\n")
if (length(sample_cols) != nrow(clinical)) {
  print(setdiff(clinical$sample, sample_cols))
  stop("Not all clinical samples occur in expression.csv. Check column names.")
}

mfap <- expr[expr$GeneID %in% genes, c("GeneID", sample_cols), drop = FALSE] |>
  tidyr::pivot_longer(cols = -GeneID, names_to = "sample", values_to = "expression") |>
  dplyr::mutate(expression = suppressWarnings(as.numeric(expression))) |>
  dplyr::left_join(clinical, by = "sample") |>
  dplyr::mutate(
    GeneID = factor(GeneID, levels = genes),
    patient = factor(patient),
    log2Expr = if (expression_is_log2) expression else log2(expression + 1)
  ) |>
  dplyr::arrange(GeneID, patient, week_num)

if (any(!is.finite(mfap$log2Expr))) stop("NA in MFAP expression; check input format")
if (!expression_is_log2 && any(mfap$expression < 0)) {
  stop("Negative normalized expression detected; inspect whether already log2 transformed")
}
stopifnot(nrow(mfap) == length(genes) * nrow(clinical))
cat("Total observations:", nrow(mfap), "Independent patients:", dplyr::n_distinct(mfap$patient), "\n")
print(table(mfap$GeneID, mfap$Group))
utils::write.csv(mfap, file.path(out_dir, "00_MFAP_patient_matched.csv"), row.names = FALSE)

# Optional: inspect MFAP raw-count zeros; not used for fitting below.
counts_file <- file.path(base_dir, "counts.csv")
if (file.exists(counts_file)) {
  counts <- utils::read.csv(counts_file, check.names = FALSE, stringsAsFactors = FALSE)
  names(counts)[1] <- "GeneID"
  counts_sub <- counts[counts$GeneID %in% genes, c("GeneID", sample_cols), drop = FALSE]
  counts_long <- tidyr::pivot_longer(counts_sub, cols = -GeneID,
                                     names_to = "sample", values_to = "raw_counts")
  count_qc <- counts_long |>
    dplyr::group_by(GeneID) |>
    dplyr::summarise(n_samples = dplyr::n(), zero_pct = 100 * mean(raw_counts == 0),
                     median_counts = median(raw_counts), .groups = "drop")
  print(count_qc)
  utils::write.csv(count_qc, file.path(out_dir, "00_MFAP_raw_counts_QC.csv"), row.names = FALSE)
}

# ---------- 2. Figure 1: Week-1 observed data ----------
week1 <- mfap |> dplyr::filter(week_num == 1)
if (dplyr::n_distinct(week1$Group) != 2) stop("Week1 groups are incomplete")

week1_stats <- week1 |>
  dplyr::group_by(GeneID) |>
  dplyr::group_modify(~ {
    x <- .x
    p <- stats::wilcox.test(log2Expr ~ Group, data = x, exact = FALSE)$p.value
    tibble::tibble(
      n_NonHealer = sum(x$Group == "Non-Healer"),
      n_Healer = sum(x$Group == "Healer"),
      median_NonHealer = median(x$log2Expr[x$Group == "Non-Healer"]),
      median_Healer = median(x$log2Expr[x$Group == "Healer"]),
      median_difference = median_Healer - median_NonHealer,
      p_value = p
    )
  }) |>
  dplyr::ungroup() |>
  dplyr::mutate(FDR = p.adjust(p_value, "BH"))
utils::write.csv(week1_stats, file.path(out_dir, "01_week1_stats.csv"), row.names = FALSE)
print(week1_stats)

ann <- week1 |>
  dplyr::group_by(GeneID) |>
  dplyr::summarise(y = max(log2Expr) + 0.15 * max(1, diff(range(log2Expr))), .groups = "drop") |>
  dplyr::left_join(week1_stats, by = "GeneID") |>
  dplyr::mutate(label = sprintf("P = %.3f; FDR = %.3f", p_value, FDR))
set.seed(cfg$seed)
p1 <- ggplot2::ggplot(week1, ggplot2::aes(Group, log2Expr, fill = Group)) +
  ggplot2::geom_boxplot(width = 0.5, alpha = 0.38, outlier.shape = NA, linewidth = 0.55) +
  ggplot2::geom_jitter(ggplot2::aes(color = Group), width = 0.07,
                       size = 2.6, alpha = 0.9) +
  ggplot2::geom_text(data = ann,
                     ggplot2::aes(x = 1.5, y = y, label = label),
                     inherit.aes = FALSE, size = 3.4) +
  ggplot2::facet_wrap(~GeneID, scales = "free_y", nrow = 1) +
  ggplot2::scale_fill_manual(values = cols) +
  ggplot2::scale_color_manual(values = cols) +
  ggplot2::labs(x = NULL, y = expression_label,
                title = "Week 1: patient-level expression") +
  base_theme + ggplot2::theme(legend.position = "none")
save_plot(p1, "Fig1_Week1_boxplot", 8.5, 4.8)

# ---------- 3. Figure 2: Individual observed patient trajectories ----------
p2 <- ggplot2::ggplot(mfap, ggplot2::aes(week_num, log2Expr, group = patient, color = Group)) +
  ggplot2::geom_line(linewidth = 0.65, alpha = 0.6) +
  ggplot2::geom_point(size = 1.85, alpha = 0.85) +
  ggplot2::facet_grid(GeneID ~ Group, scales = "free_y") +
  ggplot2::scale_color_manual(values = cols) +
  ggplot2::scale_x_continuous(breaks = seq(1, max(mfap$week_num), 2)) +
  ggplot2::labs(x = "Sampling week", y = expression_label,
                title = "Observed trajectories: one line per patient") +
  base_theme + ggplot2::theme(legend.position = "none")
save_plot(p2, "Fig2_Individual_patient_trajectories", 11, 7)

# ---------- 4. Figure 3: Observed weekly medians and patient counts ----------
weekly <- mfap |>
  dplyr::group_by(GeneID, Group, week_num) |>
  dplyr::summarise(n_patients = dplyr::n_distinct(patient),
                   median_expr = median(log2Expr),
                   q1 = as.numeric(quantile(log2Expr, 0.25)),
                   q3 = as.numeric(quantile(log2Expr, 0.75)),
                   .groups = "drop")
utils::write.csv(weekly, file.path(out_dir, "03_observed_weekly_medians.csv"), row.names = FALSE)

p3 <- ggplot2::ggplot(weekly,
                      ggplot2::aes(week_num, median_expr, color = Group, group = Group)) +
  ggplot2::geom_line(linewidth = 0.95) +
  ggplot2::geom_point(ggplot2::aes(size = n_patients), alpha = 0.93) +
  ggplot2::facet_wrap(~GeneID, ncol = 1, scales = "free_y") +
  ggplot2::scale_color_manual(values = cols) +
  ggplot2::scale_size_continuous(range = c(1.6, 4.8), breaks = c(1, 3, 5, 7)) +
  ggplot2::scale_x_continuous(breaks = seq(1, max(mfap$week_num), 2)) +
  ggplot2::labs(x = "Sampling week", y = "Observed patient median: log2 expression",
                size = "Patients at week", color = NULL,
                title = "Observed weekly medians (changing patient composition)") +
  base_theme
save_plot(p3, "Fig3_Observed_weekly_medians", 9.5, 7)

# ---------- 5. Mixed-model utilities ----------
fit_window <- function(gene, last_week) {
  d <- mfap |>
    dplyr::filter(as.character(GeneID) == gene, week_num >= 1, week_num <= last_week) |>
    dplyr::mutate(week_c = week_num - 1,
                  patient = droplevels(patient),
                  Group = droplevels(Group))
  if (nlevels(d$Group) != 2 || dplyr::n_distinct(d$patient) < 4) {
    stop("Insufficient patients/groups for: ", gene, " week 1-", last_week)
  }
  opts <- lme4::lmerControl(optimizer = "bobyqa")
  reduced <- lmerTest::lmer(log2Expr ~ Group + week_c + (1 | patient),
                            data = d, REML = FALSE, control = opts)
  full <- lmerTest::lmer(log2Expr ~ Group * week_c + (1 | patient),
                         data = d, REML = FALSE, control = opts)
  test <- stats::anova(reduced, full)
  ct <- summary(full)$coefficients
  term <- "GroupHealer:week_c"
  if(!term %in% rownames(ct)) stop("Interaction not estimable in window ",last_week)
  beta <- unname(ct[term, "Estimate"])
  se <- unname(ct[term, "Std. Error"])
  list(gene = gene, last_week = last_week, data = d,
       reduced = reduced, full = full,
       n_samples = nrow(d), n_patients = dplyr::n_distinct(d$patient),
       beta = beta, se = se, p = as.numeric(test$`Pr(>Chisq)`[2]),
       singular = lme4::isSingular(full))
}

main_fits <- setNames(lapply(genes, fit_window, last_week = main_max_week), genes)

model_stats <- dplyr::bind_rows(lapply(main_fits, function(z) {
  tibble::tibble(GeneID = z$gene, samples = z$n_samples, patients = z$n_patients,
                beta_Healer_minus_NonHealer = z$beta,
                SE = z$se, p_interaction_LRT = z$p,
                singular_fit = z$singular)
})) |>
  dplyr::mutate(FDR_two_genes = p.adjust(p_interaction_LRT, "BH"))
print(model_stats)
utils::write.csv(model_stats, file.path(out_dir, "04_mixed_model_interaction.csv"), row.names = FALSE)

# ---------- 6. Figure 4: LMM fixed-effect estimates + REAL CI ----------
# Prediction is shown only up to the last week that each group was sampled.
# CIs are calculated from the mixed model (NOT hand-drawn ribbons).
pred_list <- lapply(main_fits, function(z) {
  d <- z$data
  emm <- emmeans::emmeans(z$full, ~ Group * week_c,
                           at = list(week_c = 0:(z$last_week - 1)))
  pred <- as.data.frame(confint(emm)) |>
    dplyr::mutate(week_num = week_c + 1)
  max_obs <- d |>
    dplyr::group_by(Group) |>
    dplyr::summarise(max_observed_week = max(week_num), .groups = "drop")
  pred |>
    dplyr::left_join(max_obs, by = "Group") |>
    dplyr::filter(week_num <= max_observed_week) |>
    dplyr::mutate(GeneID = factor(z$gene, levels = genes))
})
pred <- dplyr::bind_rows(pred_list)
utils::write.csv(pred, file.path(out_dir, "04_mixed_model_predictions_CI.csv"), row.names = FALSE)

p4 <- ggplot2::ggplot() +
  ggplot2::geom_point(data = mfap |> dplyr::filter(week_num <= main_max_week),
                      ggplot2::aes(week_num, log2Expr, color = Group),
                      alpha = 0.17, size = 1.6,
                      position = ggplot2::position_jitter(width = 0.065, height = 0)) +
  ggplot2::geom_ribbon(data = pred,
                       ggplot2::aes(week_num, ymin = lower.CL, ymax = upper.CL,
                                    fill = Group, group = Group),
                       alpha = 0.21, color = NA) +
  ggplot2::geom_line(data = pred,
                     ggplot2::aes(week_num, emmean, color = Group, group = Group),
                     linewidth = 1.05) +
  ggplot2::facet_wrap(~GeneID, scales = "free_y", ncol = 1) +
  ggplot2::scale_color_manual(values = cols) +
  ggplot2::scale_fill_manual(values = cols) +
  ggplot2::scale_x_continuous(breaks = seq(1, main_max_week, 1)) +
  ggplot2::labs(x = "Sampling week", y = expression_label,
                color = NULL, fill = NULL,
                title = "Mixed-model estimates with model-derived 95% CIs",
                subtitle = "Points: actual samples; lines: fixed-effect estimates; no extrapolation beyond group sampling") +
  base_theme
save_plot(p4, "Fig4_LMM_predictions_real_CI", 9.8, 7.4)

# ---------- 7. Figure 5: Slope differences / forest ----------
slope_df <- dplyr::bind_rows(lapply(main_fits, function(z) {
  trends <- emmeans::emtrends(z$full, ~ Group, var = "week_c")
  tdf <- as.data.frame(summary(trends, infer = c(TRUE, TRUE)))
  tdf$GeneID <- factor(z$gene, levels = genes)
  tdf
}))
utils::write.csv(slope_df, file.path(out_dir, "05_LMM_group_slopes_CI.csv"), row.names = FALSE)
print(slope_df)

p5 <- ggplot2::ggplot(slope_df,
                      ggplot2::aes(week_c.trend, Group, color = Group)) +
  ggplot2::geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  ggplot2::geom_segment(ggplot2::aes(x = lower.CL, xend = upper.CL, yend = Group),
                        linewidth = 0.9) +
  ggplot2::geom_point(size = 3.2) +
  ggplot2::facet_wrap(~GeneID, ncol = 1, scales = "free_x") +
  ggplot2::scale_color_manual(values = cols) +
  ggplot2::labs(x = "Estimated slope per week (95% CI)", y = NULL,
                title = "Healing-group-specific longitudinal slopes") +
  base_theme + ggplot2::theme(legend.position = "none")
save_plot(p5, "Fig5_Slope_forest", 8.5, 5.8)

# ---------- 8. Figure 6: Sensitivity across time windows ----------
all_sens <- list()
for (g in genes) {
  for (w in sensitivity_windows) {
    z <- fit_window(g, w)
    all_sens[[paste(g, w, sep = "_")]] <- tibble::tibble(
      GeneID = g, window = paste0("W1–W", w), max_week = w,
      n_samples = z$n_samples, n_patients = z$n_patients,
      beta = z$beta, SE = z$se,
      lower95 = z$beta - 1.96 * z$se,
      upper95 = z$beta + 1.96 * z$se,
      p_interaction_LRT = z$p, singular_fit = z$singular
    )
  }
}
sens <- dplyr::bind_rows(all_sens) |>
  dplyr::mutate(window = factor(window,
                                levels = rev(paste0("W1–W", sensitivity_windows))))
utils::write.csv(sens, file.path(out_dir, "06_sensitivity_interactions.csv"), row.names = FALSE)
print(sens)

p6 <- ggplot2::ggplot(sens, ggplot2::aes(beta, window, color = GeneID)) +
  ggplot2::geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  ggplot2::geom_segment(ggplot2::aes(x = lower95, xend = upper95, yend = window),
                        linewidth = 0.85) +
  ggplot2::geom_point(size = 2.8) +
  ggplot2::facet_wrap(~GeneID, ncol = 1, scales = "free_x") +
  ggplot2::scale_color_manual(values = c("MFAP4" = "#795B9B", "MFAP5" = "#3A90BC")) +
  ggplot2::labs(x = "Healer − Non-Healer slope difference (Wald 95% CI)", y = NULL,
                title = "Time-window sensitivity of healing × week interaction") +
  base_theme + ggplot2::theme(legend.position = "none")
save_plot(p6, "Fig6_Sensitivity_forest", 8.8, 6.5)

# ---------- 9. Figure 7: Patient × week coverage heatmap ----------
patient_info <- clinical |>
  dplyr::distinct(patient, Group) |>
  dplyr::arrange(Group, patient)
patient_levels <- rev(patient_info$patient)
coverage <- tidyr::expand_grid(patient = patient_info$patient,
                               week_num = seq_len(max(clinical$week_num))) |>
  dplyr::left_join(patient_info, by = "patient") |>
  dplyr::left_join(clinical |> dplyr::select(patient, week_num, sample),
                   by = c("patient", "week_num")) |>
  dplyr::mutate(patient = factor(patient, levels = patient_levels),
                observed_group = ifelse(is.na(sample), NA_character_, as.character(Group)))

p7 <- ggplot2::ggplot(coverage,
                      ggplot2::aes(week_num, patient, fill = observed_group)) +
  ggplot2::geom_tile(color = "white", linewidth = 0.22, width = 0.95, height = 0.90) +
  ggplot2::facet_grid(Group ~ ., scales = "free_y", space = "free_y") +
  ggplot2::scale_fill_manual(values = cols, na.value = "grey92",
                             name = "Collected sample") +
  ggplot2::scale_x_continuous(breaks = seq(1, max(clinical$week_num), 2)) +
  ggplot2::labs(x = "Sampling week", y = "Patient ID",
                title = "Actual longitudinal sampling coverage") +
  base_theme + ggplot2::theme(legend.position = "none")
save_plot(p7, "Fig7_Patient_sampling_heatmap", 10, 6.8)

# ---------- 10. Output ----------
cat("\nSUCCESS. All plots and tables are in:\n", normalizePath(out_dir), "\n")
cat("Note: Fig 4 prediction ribbons are model-derived CIs; Fig 6 Wald CIs are approximate.\n")
cat("Review expression.csv normalization method from README before publication.\n")
writeLines(capture.output(sessionInfo()), file.path(out_dir,"sessionInfo.txt"))
