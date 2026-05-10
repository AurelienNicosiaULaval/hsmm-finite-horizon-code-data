suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(purrr)
  library(tidyr)
  library(tibble)
  library(readr)
  library(patchwork)
})

named_palette <- function(levels, values = c("#1b4965", "#e76f51", "#7a7a7a", "#2a9d8f")) {
  stats::setNames(values[seq_along(levels)], levels)
}

metric_interval_summary <- function(data, value) {
  data |>
    summarise(
      median = median({{ value }}, na.rm = TRUE),
      q25 = quantile({{ value }}, probs = 0.25, na.rm = TRUE),
      q75 = quantile({{ value }}, probs = 0.75, na.rm = TRUE),
      .groups = "drop"
    )
}

scenario_short_label <- function(family, persistence, k = NULL) {
  base <- case_when(
    family == "finite" ~ "Finite support",
    family == "light" ~ "Light tail",
    family == "heavy" ~ "Heavier tail",
    TRUE ~ family
  )
  if (!is.null(k)) {
    paste0(base, ", ", persistence, " dwell, K = ", k)
  } else {
    paste0(base, ", ", persistence, " dwell")
  }
}

bound_tracking_plot_data <- function(exact_results, design) {
  figure_r <- design$exact_error$figure_r

  map_dfr(names(figure_r), function(scenario_id) {
    r_target <- unname(figure_r[[scenario_id]])
    exact_results |>
      filter(
        scenario_id == !!scenario_id,
        method == "glued",
        r == r_target
      ) |>
      mutate(
        panel = scenario_short_label(family, persistence, k),
        reference_r = r_target
      )
  }) |>
    pivot_longer(
      cols = c(hidden_tv, observed_tv, segment_bound, embedded_bound, coarse_bound),
      names_to = "metric",
      values_to = "value"
    ) |>
    mutate(
      metric = factor(
        metric,
        levels = c("hidden_tv", "observed_tv", "segment_bound", "embedded_bound", "coarse_bound"),
        labels = c(
          "Hidden-path TV",
          "Observed-path TV",
          "Segment-start bound",
          "Embedded-chain relaxation",
          "Coarse T delta* bound"
        )
      )
    )
}

plot_bound_tracking <- function(exact_results, design) {
  plot_data <- bound_tracking_plot_data(exact_results, design)
  vlines <- plot_data |>
    distinct(panel, reference_r)

  actual_df <- plot_data |>
    filter(metric %in% c("Hidden-path TV", "Observed-path TV"))
  bound_df <- plot_data |>
    filter(metric %in% c("Segment-start bound", "Embedded-chain relaxation", "Coarse T delta* bound"))

  p_actual <- ggplot(actual_df, aes(x = horizon, y = value, color = metric, linetype = metric)) +
    geom_vline(
      data = vlines,
      aes(xintercept = reference_r),
      inherit.aes = FALSE,
      color = "grey75",
      linewidth = 0.4
    ) +
    geom_line(linewidth = 0.9) +
    geom_point(size = 1.5) +
    facet_wrap(~panel, ncol = 2, scales = "fixed") +
    scale_color_manual(values = c("Hidden-path TV" = "#1b4965", "Observed-path TV" = "#2a9d8f")) +
    scale_linetype_manual(values = c("Hidden-path TV" = "solid", "Observed-path TV" = "solid")) +
    labs(
      x = "Horizon T",
      y = "Exact error",
      color = NULL,
      linetype = NULL
    ) +
    coord_cartesian(ylim = c(0, 1)) +
    theme_minimal(base_size = 11) +
    theme(
      legend.position = "bottom",
      panel.grid.minor = element_blank(),
      strip.text = element_text(face = "plain")
    )

  p_bound <- ggplot(bound_df, aes(x = horizon, y = value, color = metric, linetype = metric)) +
    geom_vline(
      data = vlines,
      aes(xintercept = reference_r),
      inherit.aes = FALSE,
      color = "grey75",
      linewidth = 0.4
    ) +
    geom_line(linewidth = 0.9) +
    geom_point(size = 1.5) +
    facet_wrap(~panel, ncol = 2, scales = "fixed") +
    scale_color_manual(
      values = c(
        "Segment-start bound" = "#e76f51",
        "Embedded-chain relaxation" = "#f4a261",
        "Coarse T delta* bound" = "#7f7f7f"
      )
    ) +
    scale_linetype_manual(
      values = c(
        "Segment-start bound" = "longdash",
        "Embedded-chain relaxation" = "dotdash",
        "Coarse T delta* bound" = "dotted"
      )
    ) +
    labs(
      x = "Horizon T",
      y = "Theoretical bound",
      color = NULL,
      linetype = NULL
    ) +
    coord_cartesian(ylim = c(0, 1)) +
    theme_minimal(base_size = 11) +
    theme(
      legend.position = "bottom",
      panel.grid.minor = element_blank(),
      strip.text = element_text(face = "plain")
    )

  p_actual / p_bound
}

plot_glued_vs_normalized <- function(exact_results) {
  exact_results |>
    filter(method %in% c("glued", "normalized"), family != "finite") |>
    filter(r %in% c(6, 8)) |>
    mutate(
      panel = paste0(
        case_when(
          family == "light" ~ "Light tail",
          family == "heavy" ~ "Heavier tail",
          TRUE ~ family
        ),
        ", K = ", k
      ),
      method = factor(method, levels = c("glued", "normalized"), labels = c("Glued truncation", "Normalized truncation"))
    ) |>
    ggplot(aes(x = horizon, y = hidden_tv, color = method)) +
    geom_line(linewidth = 0.9) +
    geom_point(size = 1.2) +
    facet_grid(panel ~ r, labeller = label_both) +
    scale_color_manual(values = c("Glued truncation" = "#1b4965", "Normalized truncation" = "#e76f51")) +
    labs(
      x = "Horizon T",
      y = "Exact hidden-path TV",
      color = NULL
    ) +
    theme_minimal(base_size = 11) +
    theme(
      legend.position = "bottom",
      panel.grid.minor = element_blank(),
      strip.text = element_text(face = "plain")
    )
}

continuous_practical_plot_data <- function(continuous_practical_results) {
  continuous_practical_results |>
    mutate(
      scenario_panel = scenario_short_label(family, persistence),
      overlap = factor(overlap, levels = c("easy", "moderate", "hard"), labels = c("Easy", "Moderate", "Hard"))
    ) |>
    pivot_longer(
      cols = c(
        abs_loglik_gap_per_obs,
        abs_predictive_gap_per_obs,
        mean_smooth_tv,
        decode_disagreement,
        dwell_mean_mae,
        speedup
      ),
      names_to = "metric",
      values_to = "value"
    ) |>
    group_by(scenario_panel, overlap, r, metric) |>
    metric_interval_summary(value) |>
    ungroup() |>
    mutate(
      metric = factor(
        metric,
        levels = c(
          "abs_loglik_gap_per_obs",
          "abs_predictive_gap_per_obs",
          "mean_smooth_tv",
          "decode_disagreement",
          "dwell_mean_mae",
          "speedup"
        ),
        labels = c(
          "Abs. log-likelihood gap / T",
          "Abs. holdout log-score gap / T",
          "Mean smoothing TV",
          "Viterbi disagreement",
          "Dwell-mean MAE",
          "Speedup over exact"
        )
      )
    )
}

plot_continuous_practical_results <- function(continuous_practical_results) {
  plot_data <- continuous_practical_plot_data(continuous_practical_results)

  ggplot(plot_data, aes(x = r, y = median, color = overlap, fill = overlap)) +
    geom_ribbon(aes(ymin = q25, ymax = q75), alpha = 0.15, linewidth = 0) +
    geom_line(linewidth = 0.9) +
    geom_point(size = 1.4) +
    facet_grid(metric ~ scenario_panel, scales = "free_y") +
    scale_color_manual(values = c("Easy" = "#1b9e77", "Moderate" = "#7570b3", "Hard" = "#d95f02")) +
    scale_fill_manual(values = c("Easy" = "#1b9e77", "Moderate" = "#7570b3", "Hard" = "#d95f02")) +
    labs(
      x = "Truncation level R",
      y = NULL,
      color = "Emission overlap",
      fill = "Emission overlap"
    ) +
    theme_minimal(base_size = 11) +
    theme(
      legend.position = "bottom",
      panel.grid.minor = element_blank(),
      strip.text = element_text(face = "plain")
    )
}

practical_plot_data <- function(practical_results) {
  practical_results |>
    mutate(
      scenario_panel = scenario_short_label(family, persistence),
      overlap = factor(overlap, levels = c("easy", "moderate", "hard"), labels = c("Easy", "Moderate", "Hard"))
    ) |>
    pivot_longer(
      cols = c(abs_loglik_gap_per_obs, mean_filter_tv, mean_smooth_tv, decode_disagreement, speedup),
      names_to = "metric",
      values_to = "value"
    ) |>
    group_by(scenario_panel, overlap, r, metric) |>
    metric_interval_summary(value) |>
    ungroup() |>
    mutate(
      metric = factor(
        metric,
        levels = c("abs_loglik_gap_per_obs", "mean_filter_tv", "mean_smooth_tv", "decode_disagreement", "speedup"),
        labels = c(
          "Abs. log-likelihood gap / T",
          "Mean filtering TV",
          "Mean smoothing TV",
          "Viterbi disagreement",
          "Speedup over exact"
        )
      )
    )
}

plot_practical_results <- function(practical_results) {
  plot_data <- practical_plot_data(practical_results)

  ggplot(plot_data, aes(x = r, y = median, color = overlap, fill = overlap)) +
    geom_ribbon(aes(ymin = q25, ymax = q75), alpha = 0.15, linewidth = 0) +
    geom_line(linewidth = 0.9) +
    geom_point(size = 1.4) +
    facet_grid(metric ~ scenario_panel, scales = "free_y") +
    scale_color_manual(values = c("Easy" = "#1b9e77", "Moderate" = "#7570b3", "Hard" = "#d95f02")) +
    scale_fill_manual(values = c("Easy" = "#1b9e77", "Moderate" = "#7570b3", "Hard" = "#d95f02")) +
    labs(
      x = "Truncation level R",
      y = NULL,
      color = "Emission overlap",
      fill = "Emission overlap"
    ) +
    theme_minimal(base_size = 11) +
    theme(
      legend.position = "bottom",
      panel.grid.minor = element_blank(),
      strip.text = element_text(face = "plain")
    )
}

estimation_plot_data <- function(estimation_results) {
  approx <- estimation_results |>
    filter(fit_type == "approximate") |>
    mutate(
      scenario_panel = scenario_short_label(family, persistence),
      sample_size = factor(n_obs, levels = sort(unique(n_obs)), labels = paste0("Length = ", sort(unique(n_obs))))
    )

  summary <- approx |>
    pivot_longer(
      cols = c(exact_loglik_loss, dwell_mean_mae, occupancy_mae, decode_disagreement_to_exact),
      names_to = "metric",
      values_to = "value"
    ) |>
    group_by(scenario_panel, sample_size, r, recommended_r, metric) |>
    metric_interval_summary(value) |>
    ungroup()

  benchmark <- estimation_results |>
    filter(fit_type == "exact") |>
    mutate(
      scenario_panel = scenario_short_label(family, persistence),
      sample_size = factor(n_obs, levels = sort(unique(n_obs)), labels = paste0("Length = ", sort(unique(n_obs))))
    ) |>
    pivot_longer(
      cols = c(exact_loglik_loss, dwell_mean_mae, occupancy_mae, decode_disagreement_to_exact),
      names_to = "metric",
      values_to = "value"
    ) |>
    group_by(scenario_panel, sample_size, metric) |>
    summarise(reference = median(value), .groups = "drop")

  list(summary = summary, benchmark = benchmark)
}

plot_estimation_results <- function(estimation_results) {
  plot_data <- estimation_plot_data(estimation_results)
  palette <- named_palette(levels(plot_data$summary$sample_size))

  ggplot(plot_data$summary, aes(x = r, y = median, color = sample_size, fill = sample_size)) +
    geom_vline(
      aes(xintercept = recommended_r, color = sample_size),
      linewidth = 0.35,
      alpha = 0.45,
      show.legend = FALSE
    ) +
    geom_hline(
      data = plot_data$benchmark,
      aes(yintercept = reference, color = sample_size),
      linewidth = 0.4,
      linetype = "dashed",
      inherit.aes = FALSE,
      alpha = 0.7
    ) +
    geom_ribbon(aes(ymin = q25, ymax = q75), alpha = 0.15, linewidth = 0) +
    geom_line(linewidth = 0.9) +
    geom_point(size = 1.4) +
    facet_grid(
      factor(metric, levels = c("exact_loglik_loss", "dwell_mean_mae", "occupancy_mae", "decode_disagreement_to_exact"),
             labels = c("Exact log-likelihood loss", "Dwell-mean MAE", "Occupancy MAE", "Decoding disagreement")) ~ scenario_panel,
      scales = "free_y"
    ) +
    scale_color_manual(values = palette) +
    scale_fill_manual(values = palette) +
    labs(
      x = "Truncation level R",
      y = NULL,
      color = NULL,
      fill = NULL
    ) +
    theme_minimal(base_size = 11) +
    theme(
      legend.position = "bottom",
      panel.grid.minor = element_blank(),
      strip.text = element_text(face = "plain")
    )
}

tradeoff_plot_data <- function(estimation_results) {
  estimation_results |>
    filter(fit_type == "approximate") |>
    mutate(
      scenario_panel = scenario_short_label(family, persistence),
      sample_size = factor(n_obs, levels = sort(unique(n_obs)), labels = paste0("Length = ", sort(unique(n_obs))))
    ) |>
    group_by(scenario_panel, sample_size, r, recommended_r) |>
    summarise(
      fit_time = median(fit_time),
      exact_loglik_loss = median(exact_loglik_loss),
      .groups = "drop"
    ) |>
    group_by(scenario_panel, sample_size) |>
    mutate(highlight = r == closest_recommended_r(r, first(recommended_r))) |>
    ungroup()
}

plot_tradeoff <- function(estimation_results) {
  plot_data <- tradeoff_plot_data(estimation_results)
  palette <- named_palette(levels(plot_data$sample_size))

  ggplot(plot_data, aes(x = fit_time, y = exact_loglik_loss, color = sample_size)) +
    geom_path(linewidth = 0.8, alpha = 0.7) +
    geom_point(aes(shape = highlight), size = 2.3) +
    facet_wrap(~scenario_panel, scales = "free") +
    scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 17), guide = "none") +
    scale_color_manual(values = palette) +
    labs(
      x = "Median fit time (seconds)",
      y = "Median exact log-likelihood loss",
      color = NULL
    ) +
    theme_minimal(base_size = 11) +
    theme(
      legend.position = "bottom",
      panel.grid.minor = element_blank(),
      strip.text = element_text(face = "plain")
    )
}

simulation_design_table <- function(design) {
  rows <- list(
    tibble(
      Module = "Exact finite-horizon comparison",
      Family = "Finite, light, heavier",
      Persistence = "Moderate and long",
      Overlap = "Moderate",
      `K` = "2 and 3",
      Metrics = "Exact hidden and observed TV; segment-start, embedded-chain, and coarse bounds",
      Replications = "Exact enumeration"
    ),
    tibble(
      Module = "Discrete practical perturbation",
      Family = "Light, heavier",
      Persistence = "Moderate or long",
      Overlap = "Easy, moderate, hard",
      `K` = "2",
      Metrics = "Log-likelihood, filtering, smoothing, decoding, runtime",
      Replications = as.character(design$practical$replicates)
    ),
    tibble(
      Module = "Continuous-emission stress test",
      Family = "Light, heavier",
      Persistence = "Moderate or long",
      Overlap = "Easy, moderate, hard",
      `K` = "2",
      Metrics = "Log-likelihood, predictive score, smoothing, decoding, dwell error, runtime",
      Replications = as.character(design$continuous_practical$replicates)
    ),
    tibble(
      Module = "Estimation stability",
      Family = "Light, heavier",
      Persistence = "Moderate or long",
      Overlap = "Moderate, hard",
      `K` = "2",
      Metrics = "Exact log-likelihood loss, occupancy, dwell error, decoding, fit time",
      Replications = paste0(design$estimation$replicates, " at lengths ", paste(design$estimation$sample_sizes, collapse = ", "))
    )
  )

  bind_rows(rows)
}

calibration_summary_table <- function(continuous_practical_results, target_bound = 0.05) {
  recommended <- continuous_practical_results |>
    group_by(scenario_id, scenario_label, family, persistence, overlap, r) |>
    summarise(segment_bound = median(segment_bound), .groups = "drop_last") |>
    arrange(r, .by_group = TRUE) |>
    summarise(
      recommended_r = {
        hit <- r[segment_bound <= target_bound]
        if (length(hit)) min(hit) else max(r)
      },
      .groups = "drop"
    )

  continuous_practical_results |>
    left_join(recommended, by = c("scenario_id", "scenario_label", "family", "persistence", "overlap")) |>
    filter(r == recommended_r) |>
    group_by(scenario_id, scenario_label, family, persistence, overlap, recommended_r) |>
    summarise(
      loglik_success = mean(success_loglik),
      predictive_success = mean(success_predictive),
      smoothing_success = mean(success_smoothing),
      decoding_success = mean(success_decoding),
      dwell_success = mean(success_dwell),
      .groups = "drop"
    ) |>
    transmute(
      Scenario = scenario_label,
      `Recommended R` = recommended_r,
      `Likelihood` = round(loglik_success, 2),
      `Predictive` = round(predictive_success, 2),
      `Smoothing` = round(smoothing_success, 2),
      `Decoding` = round(decoding_success, 2),
      `Dwell` = round(dwell_success, 2)
    )
}

scenario_definition_table <- function(design) {
  used_ids <- unique(c(
    design$manuscript$bound_tracking,
    design$manuscript$practical,
    design$manuscript$estimation
  ))

  bind_rows(lapply(design$scenarios[used_ids], function(scn) {
    tibble(
      Scenario = scn$id,
      Family = scn$family,
      Persistence = scn$persistence,
      Overlap = scn$overlap,
      `K` = scn$k,
      `Emission probabilities` = paste0(sprintf("%.2f", scn$emissions), collapse = ", "),
      `Dwell means` = paste0(sprintf("%.2f", vapply(scn$dwell, dwell_mean, numeric(1))), collapse = ", ")
    )
  }))
}

closest_recommended_r <- function(r_values, recommended_r) {
  valid <- r_values[r_values >= recommended_r]
  if (length(valid) == 0L || is.na(recommended_r)) {
    max(r_values)
  } else {
    min(valid)
  }
}

escape_tex <- function(x) {
  x <- as.character(x)
  gsub("_", "\\_", x, fixed = TRUE)
}

write_table_tex <- function(data, file, caption, label, digits = 3) {
  data[] <- lapply(data, escape_tex)
  columns <- names(data)
  align <- paste(rep("l", length(columns)), collapse = "")
  body <- apply(data, 1, function(row) {
    paste(row, collapse = " & ")
  })

  lines <- c(
    "\\begin{table}[t]",
    "\\centering",
    paste0("\\caption{", caption, "}"),
    paste0("\\label{", label, "}"),
    "\\resizebox{\\textwidth}{!}{%",
    paste0("\\begin{tabular}{", align, "}"),
    "\\toprule",
    paste(columns, collapse = " & "),
    "\\\\",
    "\\midrule",
    paste0(body, " \\\\"),
    "\\bottomrule",
    "\\end{tabular}",
    "}",
    "\\end{table}"
  )

  writeLines(lines, file)
}

save_outputs <- function(exact_results,
                         practical_results,
                         continuous_practical_results,
                         estimation_results,
                         design,
                         base_dir = ".",
                         results_dir = file.path(base_dir, "simulation", "results"),
                         figures_dir = file.path(base_dir, "csda_submission_package_final", "figures"),
                         generated_dir = file.path(base_dir, "csda_submission_package_final", "generated")) {
  dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(figures_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(generated_dir, recursive = TRUE, showWarnings = FALSE)

  saveRDS(exact_results, file.path(results_dir, "exact_error_results.rds"))
  saveRDS(practical_results, file.path(results_dir, "practical_results.rds"))
  saveRDS(continuous_practical_results, file.path(results_dir, "continuous_practical_results.rds"))
  saveRDS(estimation_results, file.path(results_dir, "estimation_results.rds"))

  readr::write_csv(exact_results, file.path(results_dir, "exact_error_results.csv"))
  readr::write_csv(practical_results, file.path(results_dir, "practical_results.csv"))
  readr::write_csv(continuous_practical_results, file.path(results_dir, "continuous_practical_results.csv"))
  readr::write_csv(estimation_results, file.path(results_dir, "estimation_results.csv"))

  ggsave(
    filename = file.path(figures_dir, "simulation_bounds_main.pdf"),
    plot = plot_bound_tracking(exact_results, design),
    width = 8.4,
    height = 8.2
  )
  ggsave(
    filename = file.path(figures_dir, "simulation_glued_vs_normalized_main.pdf"),
    plot = plot_glued_vs_normalized(exact_results),
    width = 8.6,
    height = 6.2
  )
  ggsave(
    filename = file.path(figures_dir, "simulation_continuous_main.pdf"),
    plot = plot_continuous_practical_results(continuous_practical_results),
    width = 8.8,
    height = 9.0
  )
  ggsave(
    filename = file.path(figures_dir, "simulation_estimation_main.pdf"),
    plot = plot_estimation_results(estimation_results),
    width = 8.8,
    height = 8.8
  )
  ggsave(
    filename = file.path(figures_dir, "simulation_practical_supp.pdf"),
    plot = plot_practical_results(practical_results),
    width = 8.8,
    height = 8.5
  )
  ggsave(
    filename = file.path(figures_dir, "simulation_tradeoff_supp.pdf"),
    plot = plot_tradeoff(estimation_results),
    width = 8.0,
    height = 4.8
  )
  ggsave(
    filename = file.path(figures_dir, "simulation_glued_vs_normalized_supp.pdf"),
    plot = plot_glued_vs_normalized(exact_results),
    width = 8.6,
    height = 6.2
  )

  design_table <- simulation_design_table(design)
  calibration_table <- calibration_summary_table(
    continuous_practical_results = continuous_practical_results,
    target_bound = design$rule_of_thumb$target_bound
  )
  scenario_table <- scenario_definition_table(design)

  readr::write_csv(design_table, file.path(results_dir, "design_table.csv"))
  readr::write_csv(calibration_table, file.path(results_dir, "rule_of_thumb_table.csv"))
  readr::write_csv(scenario_table, file.path(results_dir, "scenario_definition_table.csv"))

  write_table_tex(
    data = design_table,
    file = file.path(generated_dir, "simulation_design_table_supp.tex"),
    caption = "Simulation design used in the numerical study. The exact finite-horizon layer is deterministic; the remaining layers are Monte Carlo studies with the listed replication counts.",
    label = "tab:simulation_design"
  )
  write_table_tex(
    data = calibration_table,
    file = file.path(generated_dir, "simulation_rule_table.tex"),
    caption = "Empirical success rates at the bound-selected truncation in the continuous-emission stress test. Each entry is the proportion of Monte Carlo data sets for which the selected truncation met the prespecified criterion for the corresponding inferential goal.",
    label = "tab:simulation_rule"
  )
  write_table_tex(
    data = scenario_table,
    file = file.path(generated_dir, "simulation_scenarios_table.tex"),
    caption = "Simulation scenarios used across the main paper and supplement.",
    label = "tab:simulation_scenarios"
  )
}
