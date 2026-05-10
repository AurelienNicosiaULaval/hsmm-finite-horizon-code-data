format_num <- function(x, digits = 3) {
  formatC(x, digits = digits, format = "fg", flag = "#")
}

continuous_track_segment_data <- function(obs_df, states, model_label) {
  data.frame(
    model = model_label,
    x_start = head(obs_df$x, -1L),
    y_start = head(obs_df$y, -1L),
    x_end = tail(obs_df$x, -1L),
    y_end = tail(obs_df$y, -1L),
    state = factor(tail(states, -1L), levels = c(1, 2), labels = c("State 1", "State 2")),
    stringsAsFactors = FALSE
  )
}

plot_track_comparison_continuous <- function(obs_df, benchmark_fit, recommended_fit) {
  seg_df <- rbind(
    continuous_track_segment_data(obs_df, benchmark_fit$viterbi, "HSMM benchmark"),
    continuous_track_segment_data(obs_df, recommended_fit$viterbi, paste0("Recommended truncation (R=", recommended_fit$r, ")"))
  )

  ggplot2::ggplot(seg_df) +
    ggplot2::geom_segment(
      ggplot2::aes(
        x = x_start,
        y = y_start,
        xend = x_end,
        yend = y_end,
        color = state
      ),
      linewidth = 0.4,
      alpha = 0.9
    ) +
    ggplot2::facet_wrap(~model, ncol = 2) +
    ggplot2::coord_equal() +
    ggplot2::scale_color_manual(values = c("State 1" = "#1b9e77", "State 2" = "#d95f02")) +
    ggplot2::labs(
      x = "Projected x coordinate (m)",
      y = "Projected y coordinate (m)",
      color = NULL
    ) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(
      legend.position = "top",
      panel.grid.minor = ggplot2::element_blank()
    )
}

continuous_stability_plot_data <- function(fixed_relative,
                                           refit_relative,
                                           hmm_relative,
                                           train_predictive,
                                           recommended_r) {
  fixed_df <- fixed_relative[, c("r", "abs_loglik_gap_per_obs", "mean_smooth_tv", "decode_disagreement")]
  fixed_df$layer <- "Benchmark fixed, only dwell truncated"

  refit_df <- refit_relative[, c("r", "abs_loglik_gap_per_obs", "mean_smooth_tv", "decode_disagreement")]
  refit_df$layer <- "Model refit at each R"

  combined <- rbind(fixed_df, refit_df)
  combined_long <- tidyr::pivot_longer(
    combined,
    cols = c(abs_loglik_gap_per_obs, mean_smooth_tv, decode_disagreement),
    names_to = "metric",
    values_to = "value"
  )

  predictive_df <- train_predictive[grepl("^Refit R=", train_predictive$model_label), c("r", "predictive_log_score_per_obs")]
  predictive_df$layer <- "Train fit, holdout conditional log-score"
  predictive_long <- data.frame(
    r = predictive_df$r,
    layer = predictive_df$layer,
    metric = "predictive_log_score_per_obs",
    value = predictive_df$predictive_log_score_per_obs,
    stringsAsFactors = FALSE
  )

  out <- rbind(combined_long, predictive_long)
  out$metric <- factor(
    out$metric,
    levels = c("abs_loglik_gap_per_obs", "mean_smooth_tv", "decode_disagreement", "predictive_log_score_per_obs"),
    labels = c(
      "Absolute log-likelihood gap per observation",
      "Mean smoothing TV to benchmark",
      "Viterbi disagreement to benchmark",
      "Holdout predictive log-score per observation"
    )
  )

  hmm_points <- data.frame(
    r = c(1, 1, 1, 1),
    layer = rep("HMM baseline", 4),
    metric = factor(
      c(
        "Absolute log-likelihood gap per observation",
        "Mean smoothing TV to benchmark",
        "Viterbi disagreement to benchmark",
        "Holdout predictive log-score per observation"
      ),
      levels = levels(out$metric)
    ),
    value = c(
      hmm_relative$abs_loglik_gap_per_obs,
      hmm_relative$mean_smooth_tv,
      hmm_relative$decode_disagreement,
      train_predictive$predictive_log_score_per_obs[train_predictive$model_label == "HMM"]
    ),
    stringsAsFactors = FALSE
  )

  list(lines = out, hmm = hmm_points, recommended_r = recommended_r)
}

plot_realdata_stability_continuous <- function(fixed_relative,
                                               refit_relative,
                                               hmm_relative,
                                               train_predictive,
                                               recommended_r) {
  plot_data <- continuous_stability_plot_data(
    fixed_relative = fixed_relative,
    refit_relative = refit_relative,
    hmm_relative = hmm_relative,
    train_predictive = train_predictive,
    recommended_r = recommended_r
  )

  ggplot2::ggplot(plot_data$lines) +
    ggplot2::geom_line(
      ggplot2::aes(x = r, y = value, color = layer),
      linewidth = 0.7
    ) +
    ggplot2::geom_point(
      ggplot2::aes(x = r, y = value, color = layer),
      size = 1.8
    ) +
    ggplot2::geom_point(
      data = plot_data$hmm,
      ggplot2::aes(x = r, y = value),
      inherit.aes = FALSE,
      shape = 17,
      size = 2.2,
      color = "grey25"
    ) +
    ggplot2::geom_vline(
      xintercept = recommended_r,
      linetype = "dashed",
      color = "grey40"
    ) +
    ggplot2::facet_wrap(~metric, scales = "free_y", ncol = 2) +
    ggplot2::scale_color_manual(values = c(
      "Benchmark fixed, only dwell truncated" = "#1b9e77",
      "Model refit at each R" = "#7570b3",
      "Train fit, holdout conditional log-score" = "#7570b3"
    )) +
    ggplot2::labs(
      x = "Truncation level R",
      y = NULL,
      color = NULL
    ) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(
      legend.position = "top",
      panel.grid.minor = ggplot2::element_blank()
    )
}

continuous_dwell_plot_data <- function(model_summary, train_predictive, benchmark_fit) {
  keep <- grepl("^Refit R=", model_summary$model_label) | model_summary$model_label %in% c("HMM", "HSMM benchmark")
  summary_df <- model_summary[keep, c(
    "model_label",
    "model_type",
    "r",
    "occupancy_state2",
    "dwell_mean_state1",
    "dwell_mean_state2",
    "step_mean_state1",
    "step_mean_state2",
    "elapsed_seconds"
  )]
  summary_df$r_join <- ifelse(is.na(summary_df$r), -1L, summary_df$r)
  predictive_df <- train_predictive
  predictive_df$r_join <- ifelse(is.na(predictive_df$r), -1L, predictive_df$r)
  predictive_df <- predictive_df[, c("model_label", "model_type", "r_join", "predictive_log_score_per_obs")]
  summary_df <- merge(summary_df, predictive_df, by = c("model_label", "model_type", "r_join"), all.x = TRUE)
  summary_df$r_plot <- ifelse(is.na(summary_df$r), 1, summary_df$r)

  long_df <- tidyr::pivot_longer(
    summary_df,
    cols = c(
      dwell_mean_state1,
      dwell_mean_state2,
      occupancy_state2,
      step_mean_state1,
      step_mean_state2,
      predictive_log_score_per_obs,
      elapsed_seconds
    ),
    names_to = "metric",
    values_to = "value"
  )

  benchmark_values <- data.frame(
    metric = c(
      "dwell_mean_state1",
      "dwell_mean_state2",
      "occupancy_state2",
      "step_mean_state1",
      "step_mean_state2",
      "elapsed_seconds"
    ),
    benchmark_value = c(
      continuous_dwell_means_from_fit(benchmark_fit)[1],
      continuous_dwell_means_from_fit(benchmark_fit)[2],
      continuous_occupancy_from_inference(benchmark_fit$inference)[2],
      benchmark_fit$model_par$emission_par$step_mean[1],
      benchmark_fit$model_par$emission_par$step_mean[2],
      benchmark_fit$elapsed
    ),
    stringsAsFactors = FALSE
  )

  long_df <- merge(long_df, benchmark_values, by = "metric", all.x = TRUE)
  long_df$metric <- factor(
    long_df$metric,
    levels = c(
      "dwell_mean_state1",
      "dwell_mean_state2",
      "occupancy_state2",
      "step_mean_state1",
      "step_mean_state2",
      "predictive_log_score_per_obs",
      "elapsed_seconds"
    ),
    labels = c(
      "Estimated mean dwell, State 1",
      "Estimated mean dwell, State 2",
      "Smoothed occupancy, State 2",
      "Gamma mean step, State 1",
      "Gamma mean step, State 2",
      "Holdout predictive log-score per observation",
      "Fit time (seconds)"
    )
  )

  long_df
}

plot_realdata_dwell_continuous <- function(model_summary, train_predictive, benchmark_fit, recommended_r) {
  plot_df <- continuous_dwell_plot_data(
    model_summary = model_summary,
    train_predictive = train_predictive,
    benchmark_fit = benchmark_fit
  )
  line_df <- plot_df[grepl("^Refit R=", plot_df$model_label) & !is.na(plot_df$value), , drop = FALSE]
  hline_df <- plot_df[!is.na(plot_df$benchmark_value), , drop = FALSE]
  hmm_df <- plot_df[plot_df$model_label == "HMM" & !is.na(plot_df$value), , drop = FALSE]

  ggplot2::ggplot(line_df) +
    ggplot2::geom_line(
      ggplot2::aes(x = r_plot, y = value),
      color = "#1f78b4",
      linewidth = 0.7
    ) +
    ggplot2::geom_point(
      ggplot2::aes(x = r_plot, y = value),
      color = "#1f78b4",
      size = 1.8
    ) +
    ggplot2::geom_hline(
      data = hline_df,
      ggplot2::aes(yintercept = benchmark_value),
      linetype = "dashed",
      color = "grey35"
    ) +
    ggplot2::geom_point(
      data = hmm_df,
      ggplot2::aes(x = r_plot, y = value),
      inherit.aes = FALSE,
      shape = 17,
      size = 2.2,
      color = "grey20"
    ) +
    ggplot2::geom_vline(
      xintercept = recommended_r,
      linetype = "dashed",
      color = "grey40"
    ) +
    ggplot2::facet_wrap(~metric, scales = "free_y", ncol = 2) +
    ggplot2::labs(
      x = "Truncation level R",
      y = NULL
    ) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank())
}

plot_probability_window_continuous <- function(window_df) {
  long_df <- tidyr::pivot_longer(
    window_df,
    cols = c("HMM", "Recommended", "Benchmark"),
    names_to = "model",
    values_to = "prob_state2"
  )

  ggplot2::ggplot(long_df, ggplot2::aes(x = timestamp, y = prob_state2, color = model)) +
    ggplot2::geom_line(linewidth = 0.7) +
    ggplot2::scale_color_manual(values = c(
      "HMM" = "grey25",
      "Recommended" = "#1b9e77",
      "Benchmark" = "#d95f02"
    )) +
    ggplot2::labs(
      x = NULL,
      y = "Smoothed probability of State 2",
      color = NULL
    ) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(
      legend.position = "top",
      panel.grid.minor = ggplot2::element_blank()
    )
}

plot_preprocessing_diagnostics_continuous <- function(case_data) {
  block_df <- case_data$selected_block
  analysis_df <- case_data$analysis_data_full
  gap_df <- data.frame(delta_minutes = block_df$delta_minutes[-1L])
  step_df <- data.frame(value = analysis_df$step_km, variable = "Step length (km)")
  turn_df <- data.frame(value = analysis_df$turning_angle, variable = "Turning angle (rad)")
  feature_df <- rbind(step_df, turn_df)

  p1 <- ggplot2::ggplot(gap_df, ggplot2::aes(x = delta_minutes)) +
    ggplot2::geom_histogram(bins = 30, fill = "#4d9221", color = "white") +
    ggplot2::labs(x = "Inter-fix gap (minutes)", y = "Count") +
    ggplot2::theme_minimal(base_size = 11)

  p2 <- ggplot2::ggplot(feature_df, ggplot2::aes(x = value)) +
    ggplot2::geom_histogram(bins = 35, fill = "#2b8cbe", color = "white") +
    ggplot2::facet_wrap(~variable, scales = "free_x", ncol = 1) +
    ggplot2::labs(x = NULL, y = "Count") +
    ggplot2::theme_minimal(base_size = 11)

  list(gap_plot = p1, feature_plot = p2)
}

bound_horizon_data_continuous <- function(benchmark_fit,
                                          r_values = c(8L, 12L, 16L, 24L, 32L),
                                          horizons = c(24L, 48L, 72L, 96L, 120L, 168L, 240L)) {
  do.call(rbind, lapply(r_values, function(r_value) {
    model <- build_continuous_augmented_model(
      mu = benchmark_fit$model_par$mu,
      q_mat = benchmark_fit$model_par$q,
      dwell_specs = benchmark_fit$model_par$dwell_specs,
      emission_par = benchmark_fit$model_par$emission_par,
      r_max = r_value,
      method = "glued",
      exact = FALSE
    )
    delta <- vapply(seq_len(2L), function(ii) shifted_dwell_tail(benchmark_fit$model_par$dwell_specs[[ii]], r_value), numeric(1))
    data.frame(
      r = r_value,
      horizon = horizons,
      segment_bound = vapply(horizons, function(hh) segment_count_bound_value(model, horizon = hh), numeric(1)),
      embedded_bound = vapply(horizons, function(hh) embedded_chain_bound_value(model$mu, model$q, delta, horizon = hh), numeric(1)),
      coarse_bound = horizons * max(delta),
      stringsAsFactors = FALSE
    )
  }))
}

plot_bound_horizon_continuous <- function(benchmark_fit,
                                          r_values = c(8L, 12L, 16L, 24L, 32L),
                                          horizons = c(24L, 48L, 72L, 96L, 120L, 168L, 240L),
                                          target_horizon = 120L) {
  df <- bound_horizon_data_continuous(
    benchmark_fit = benchmark_fit,
    r_values = r_values,
    horizons = horizons
  )
  long_df <- tidyr::pivot_longer(
    df,
    cols = c(segment_bound, embedded_bound, coarse_bound),
    names_to = "bound_type",
    values_to = "value"
  )
  long_df$bound_type <- factor(
    long_df$bound_type,
    levels = c("segment_bound", "embedded_bound", "coarse_bound"),
    labels = c("Segment-start", "Embedded-chain", "Coarse")
  )

  ggplot2::ggplot(long_df, ggplot2::aes(x = horizon, y = value, color = factor(r))) +
    ggplot2::geom_line(linewidth = 0.8) +
    ggplot2::geom_point(size = 1.5) +
    ggplot2::geom_vline(xintercept = target_horizon, linetype = "dashed", color = "grey35") +
    ggplot2::facet_wrap(~bound_type, scales = "free_y", ncol = 1) +
    ggplot2::labs(
      x = "Analysis horizon",
      y = "Bound value",
      color = "R"
    ) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(
      legend.position = "top",
      panel.grid.minor = ggplot2::element_blank()
    )
}

plot_longtrack_sensitivity_continuous <- function(model_summary,
                                                  train_predictive,
                                                  relative_to_reference,
                                                  hmm_relative,
                                                  reference_r,
                                                  recommended_r) {
  keep <- grepl("^Refit R=", model_summary$model_label)
  summary_df <- model_summary[keep, c("model_label", "r", "occupancy_state2", "dwell_mean_state1", "dwell_mean_state2", "elapsed_seconds")]
  predictive_df <- train_predictive[grepl("^Refit R=", train_predictive$model_label), c("r", "predictive_log_score_per_obs")]
  summary_df <- merge(summary_df, predictive_df, by = "r", all.x = TRUE)
  relative_df <- relative_to_reference[, c("r", "decode_disagreement")]
  summary_df <- merge(summary_df, relative_df, by = "r", all.x = TRUE)

  long_df <- tidyr::pivot_longer(
    summary_df,
    cols = c(dwell_mean_state1, dwell_mean_state2, occupancy_state2, predictive_log_score_per_obs, decode_disagreement),
    names_to = "metric",
    values_to = "value"
  )
  long_df$metric <- factor(
    long_df$metric,
    levels = c("dwell_mean_state1", "dwell_mean_state2", "occupancy_state2", "predictive_log_score_per_obs", "decode_disagreement"),
    labels = c(
      "Estimated mean dwell, State 1",
      "Estimated mean dwell, State 2",
      "Smoothed occupancy, State 2",
      "Holdout predictive log-score per observation",
      paste0("Decoding disagreement to R=", reference_r)
    )
  )

  hmm_df <- data.frame(
    r = 1L,
    metric = factor(
      c(
        "Estimated mean dwell, State 1",
        "Estimated mean dwell, State 2",
        "Smoothed occupancy, State 2",
        "Holdout predictive log-score per observation",
        paste0("Decoding disagreement to R=", reference_r)
      ),
      levels = levels(long_df$metric)
    ),
    value = c(
      model_summary$dwell_mean_state1[model_summary$model_label == "HMM"],
      model_summary$dwell_mean_state2[model_summary$model_label == "HMM"],
      model_summary$occupancy_state2[model_summary$model_label == "HMM"],
      train_predictive$predictive_log_score_per_obs[train_predictive$model_label == "HMM"],
      hmm_relative$decode_disagreement
    ),
    stringsAsFactors = FALSE
  )

  ggplot2::ggplot(long_df, ggplot2::aes(x = r, y = value)) +
    ggplot2::geom_line(color = "#1f78b4", linewidth = 0.7) +
    ggplot2::geom_point(color = "#1f78b4", size = 1.8) +
    ggplot2::geom_point(
      data = hmm_df,
      ggplot2::aes(x = r, y = value),
      inherit.aes = FALSE,
      shape = 17,
      size = 2.2,
      color = "grey20"
    ) +
    ggplot2::geom_vline(xintercept = recommended_r, linetype = "dashed", color = "grey40") +
    ggplot2::geom_vline(xintercept = reference_r, linetype = "dotted", color = "grey55") +
    ggplot2::facet_wrap(~metric, scales = "free_y", ncol = 2) +
    ggplot2::labs(
      x = "Truncation level R",
      y = NULL
    ) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank())
}

plot_k3_sensitivity_continuous <- function(model_summary,
                                           train_predictive,
                                           relative_to_reference,
                                           reference_r) {
  summary_df <- merge(
    model_summary[, c("model_label", "r", "high_step_occupancy", "dwell_mean_state1", "dwell_mean_state2", "dwell_mean_state3", "short_high_runs", "elapsed_seconds")],
    train_predictive[, c("r", "predictive_log_score_per_obs")],
    by = "r",
    all.x = TRUE
  )
  summary_df <- merge(
    summary_df,
    relative_to_reference[, c("r", "decode_disagreement")],
    by = "r",
    all.x = TRUE
  )

  long_df <- tidyr::pivot_longer(
    summary_df,
    cols = c(
      high_step_occupancy,
      dwell_mean_state1,
      dwell_mean_state2,
      dwell_mean_state3,
      short_high_runs,
      predictive_log_score_per_obs,
      decode_disagreement,
      elapsed_seconds
    ),
    names_to = "metric",
    values_to = "value"
  )
  long_df$metric <- factor(
    long_df$metric,
    levels = c(
      "high_step_occupancy",
      "dwell_mean_state1",
      "dwell_mean_state2",
      "dwell_mean_state3",
      "short_high_runs",
      "predictive_log_score_per_obs",
      "decode_disagreement",
      "elapsed_seconds"
    ),
    labels = c(
      "Smoothed occupancy of high-mobility state",
      "Estimated mean dwell, State 1",
      "Estimated mean dwell, State 2",
      "Estimated mean dwell, State 3",
      "Decoded high-mobility episodes of length < 3",
      "Holdout predictive log-score per observation",
      paste0("Decoding disagreement to R=", reference_r),
      "Fit time (seconds)"
    )
  )

  ggplot2::ggplot(long_df, ggplot2::aes(x = r, y = value)) +
    ggplot2::geom_line(color = "#1f78b4", linewidth = 0.7) +
    ggplot2::geom_point(color = "#1f78b4", size = 1.8) +
    ggplot2::geom_vline(xintercept = reference_r, linetype = "dotted", color = "grey40") +
    ggplot2::facet_wrap(~metric, scales = "free_y", ncol = 2) +
    ggplot2::labs(
      x = "Truncation level R",
      y = NULL
    ) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank())
}

write_realdata_summary_table_continuous <- function(output_path,
                                                    hmm_relative,
                                                    fixed_relative,
                                                    refit_relative,
                                                    recommended_r,
                                                    target_horizon = 120L) {
  keep_fixed <- fixed_relative[fixed_relative$r == recommended_r, , drop = FALSE]
  keep_refit <- refit_relative[refit_relative$r == recommended_r, , drop = FALSE]

  rows <- list(
    c(
      "HMM baseline",
      "--",
      hmm_relative$state_size,
      format_num(hmm_relative$abs_loglik_gap_per_obs, 3),
      format_num(hmm_relative$mean_smooth_tv, 3),
      format_num(hmm_relative$decode_disagreement, 3)
    ),
    c(
      "Fixed-parameter truncation",
      recommended_r,
      keep_fixed$state_size,
      format_num(keep_fixed$abs_loglik_gap_per_obs, 3),
      format_num(keep_fixed$mean_smooth_tv, 3),
      format_num(keep_fixed$decode_disagreement, 3)
    ),
    c(
      "Refit truncation",
      recommended_r,
      keep_refit$state_size,
      format_num(keep_refit$abs_loglik_gap_per_obs, 3),
      format_num(keep_refit$mean_smooth_tv, 3),
      format_num(keep_refit$decode_disagreement, 3)
    )
  )

  lines <- c(
    "\\begin{table}[t]",
    "\\centering",
    paste0(
      "\\caption{Benchmark-relative summaries for the continuous-emission buffalo analysis, using the training-fitted exact HSMM reference evaluated on the full benchmark window. The recommended truncation is the smallest fixed-parameter truncation for which the segment-start bound at horizon ",
      target_horizon,
      " falls below the illustrative tolerance 0.05.}"
    ),
    "\\label{tab:realdata_summary}",
    "\\resizebox{\\textwidth}{!}{%",
    "\\begin{tabular}{lccccc}",
    "\\toprule",
    "Model & $R$ & state size & log-likelihood gap / obs. & mean smoothing TV & decoding disagreement \\\\",
    "\\midrule"
  )

  for (row in rows) {
    lines <- c(lines, paste(row, collapse = " & "), "\\\\")
  }

  lines <- c(
    lines,
    "\\bottomrule",
    "\\end{tabular}",
    "}",
    "\\end{table}"
  )

  writeLines(lines, con = output_path)
}
