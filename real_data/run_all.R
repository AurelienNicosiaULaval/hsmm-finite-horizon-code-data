#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ctmm)
  library(ggplot2)
  library(grid)
  library(tidyr)
})

script_flag <- grep("^--file=", commandArgs(), value = TRUE)
script_path <- if (length(script_flag)) {
  normalizePath(sub("^--file=", "", script_flag[1]))
} else {
  normalizePath(file.path(getwd(), "real_data", "run_all.R"))
}
root_dir <- normalizePath(file.path(dirname(script_path), ".."))

source(file.path(root_dir, "real_data", "R", "config.R"))
source(file.path(root_dir, "real_data", "R", "preprocess.R"))
source(file.path(root_dir, "real_data", "R", "continuous_modeling.R"))
source(file.path(root_dir, "real_data", "R", "continuous_fit_models.R"))
source(file.path(root_dir, "real_data", "R", "continuous_reporting.R"))
source(file.path(root_dir, "real_data", "R", "modeling.R"))
source(file.path(root_dir, "real_data", "R", "fit_models.R"))
source(file.path(root_dir, "real_data", "R", "reporting.R"))

save_two_panel_figure <- function(plot_top, plot_bottom, filename, width = 8, height = 9) {
  grDevices::pdf(filename, width = width, height = height)
  grid::grid.newpage()
  lay <- grid::grid.layout(nrow = 2, ncol = 1, heights = grid::unit(c(0.45, 0.55), "npc"))
  grid::pushViewport(grid::viewport(layout = lay))
  print(plot_top, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 1))
  print(plot_bottom, vp = grid::viewport(layout.pos.row = 2, layout.pos.col = 1))
  grDevices::dev.off()
}

args <- commandArgs(trailingOnly = TRUE)
quick <- "--quick" %in% args
run_extended <- !quick

design <- real_data_design(quick = quick)
real_data_seed <- design$seed
set.seed(real_data_seed)
holdout_size <- design$holdout_size
max_observations <- design$max_observations
r_grid <- design$r_grid

output_dirs <- list(
  processed = file.path(root_dir, "real_data", "data", "processed"),
  results = file.path(root_dir, "real_data", "results"),
  models = file.path(root_dir, "real_data", "results", "models"),
  figures = file.path(root_dir, "outputs", "figures"),
  generated = file.path(root_dir, "outputs", "tables")
)

if (quick) {
  output_dirs <- list(
    processed = file.path(root_dir, "real_data", "data", "processed", "quick"),
    results = file.path(root_dir, "real_data", "results", "quick"),
    models = file.path(root_dir, "real_data", "results", "quick", "models"),
    figures = file.path(root_dir, "real_data", "results", "quick", "figures"),
    generated = file.path(root_dir, "real_data", "results", "quick", "generated")
  )
  message("Quick real-data outputs will be written under: ", output_dirs$results)
}

invisible(lapply(output_dirs, dir.create, recursive = TRUE, showWarnings = FALSE))

case_data <- prepare_buffalo_case(
  animal_id = design$animal_id,
  gap_range = design$gap_range_minutes,
  holdout_size = holdout_size,
  max_observations = max_observations,
  zero_step_offset = design$zero_step_offset
)

saveRDS(
  case_data,
  file = file.path(output_dirs$processed, "buffalo_cilla_case.rds")
)
utils::write.csv(
  case_data$analysis_data,
  file = file.path(output_dirs$processed, "buffalo_cilla_analysis.csv"),
  row.names = FALSE
)
utils::write.csv(
  case_data$analysis_data_full,
  file = file.path(output_dirs$processed, "buffalo_cilla_analysis_full.csv"),
  row.names = FALSE
)

continuous_results <- run_continuous_model_comparison(
  case_data = case_data,
  obs_df = case_data$analysis_data,
  r_grid = r_grid,
  maxit_hmm = if (quick) 60L else 90L,
  maxit_hsmm = if (quick) 60L else 80L
)

recommended_r <- recommended_r_from_bound(
  fixed_relative = continuous_results$summaries$fixed_relative,
  target_bound = design$target_bound,
  horizon = holdout_size
)
if (is.na(recommended_r)) {
  recommended_r <- max(r_grid)
}
continuous_results$recommended_r <- recommended_r
continuous_results$fits$recommended_full <- continuous_results$fits$trunc_full[[paste0("R", recommended_r)]]

window_df <- selected_probability_window_continuous(
  obs_df = case_data$analysis_data,
  fit_list = list(
    hmm_full = continuous_results$fits$hmm_full,
    recommended_full = continuous_results$fits$recommended_full,
    benchmark_full = continuous_results$fits$benchmark_full
  ),
  start_index = max(1L, continuous_results$train_length - 24L),
  window_size = holdout_size
)

if (run_extended) {
  longtrack_results <- run_continuous_long_track_sensitivity(
    case_data = case_data,
    r_grid = r_grid,
    holdout_size = holdout_size,
    maxit_hmm = 80L,
    maxit_hsmm = 70L
  )
  k3_results <- run_continuous_k3_sensitivity(
    case_data = case_data,
    r_grid = design$k3_r_grid,
    holdout_size = holdout_size,
    maxit_hsmm = 120L
  )

  categorical_results <- run_real_data_model_comparison(
    case_data = case_data,
    r_grid = r_grid,
    maxit_hmm = 160L,
    maxit_hsmm = 160L
  )
  categorical_recommended_r <- recommended_r_from_bound(
    fixed_relative = categorical_results$summaries$fixed_relative,
    target_bound = design$target_bound,
    horizon = holdout_size
  )
  if (is.na(categorical_recommended_r)) {
    categorical_recommended_r <- max(r_grid)
  }
  categorical_results$recommended_r <- categorical_recommended_r
} else {
  longtrack_results <- NULL
  k3_results <- NULL
  categorical_results <- NULL
  categorical_recommended_r <- NA_integer_
}

saveRDS(
  continuous_results,
  file = file.path(output_dirs$results, "realdata_results.rds")
)
saveRDS(
  continuous_results,
  file = file.path(output_dirs$results, "realdata_results_continuous.rds")
)
if (run_extended) {
  saveRDS(
    categorical_results,
    file = file.path(output_dirs$results, "realdata_results_categorical.rds")
  )
  saveRDS(
    longtrack_results,
    file = file.path(output_dirs$results, "realdata_results_longtrack.rds")
  )
  saveRDS(
    k3_results,
    file = file.path(output_dirs$results, "realdata_results_k3_sensitivity.rds")
  )
}
saveRDS(
  continuous_results$fits,
  file = file.path(output_dirs$models, "realdata_model_objects.rds")
)
if (run_extended) {
  saveRDS(
    categorical_results$fits,
    file = file.path(output_dirs$models, "realdata_categorical_model_objects.rds")
  )
}

utils::write.csv(
  continuous_results$summaries$model_summary,
  file = file.path(output_dirs$results, "realdata_model_summary.csv"),
  row.names = FALSE
)
utils::write.csv(
  continuous_results$summaries$train_predictive,
  file = file.path(output_dirs$results, "realdata_train_predictive.csv"),
  row.names = FALSE
)
utils::write.csv(
  continuous_results$summaries$fixed_relative,
  file = file.path(output_dirs$results, "realdata_fixed_relative.csv"),
  row.names = FALSE
)
utils::write.csv(
  continuous_results$summaries$refit_relative,
  file = file.path(output_dirs$results, "realdata_refit_relative.csv"),
  row.names = FALSE
)
utils::write.csv(
  continuous_results$summaries$hmm_relative,
  file = file.path(output_dirs$results, "realdata_hmm_relative.csv"),
  row.names = FALSE
)
utils::write.csv(
  window_df,
  file = file.path(output_dirs$results, "realdata_probability_window.csv"),
  row.names = FALSE
)
if (run_extended) {
  utils::write.csv(
    longtrack_results$summaries$model_summary,
    file = file.path(output_dirs$results, "realdata_longtrack_model_summary.csv"),
    row.names = FALSE
  )
  utils::write.csv(
    longtrack_results$summaries$train_predictive,
    file = file.path(output_dirs$results, "realdata_longtrack_predictive.csv"),
    row.names = FALSE
  )
  utils::write.csv(
    longtrack_results$summaries$relative_to_reference,
    file = file.path(output_dirs$results, "realdata_longtrack_relative.csv"),
    row.names = FALSE
  )
  utils::write.csv(
    k3_results$summaries$model_summary,
    file = file.path(output_dirs$results, "realdata_k3_model_summary.csv"),
    row.names = FALSE
  )
  utils::write.csv(
    k3_results$summaries$train_predictive,
    file = file.path(output_dirs$results, "realdata_k3_predictive.csv"),
    row.names = FALSE
  )
  utils::write.csv(
    k3_results$summaries$relative_to_reference,
    file = file.path(output_dirs$results, "realdata_k3_relative.csv"),
    row.names = FALSE
  )
  utils::write.csv(
    categorical_results$summaries$model_summary,
    file = file.path(output_dirs$results, "realdata_categorical_model_summary.csv"),
    row.names = FALSE
  )
  utils::write.csv(
    categorical_results$summaries$fixed_relative,
    file = file.path(output_dirs$results, "realdata_categorical_fixed_relative.csv"),
    row.names = FALSE
  )
  utils::write.csv(
    categorical_results$summaries$refit_relative,
    file = file.path(output_dirs$results, "realdata_categorical_refit_relative.csv"),
    row.names = FALSE
  )
}

track_plot <- plot_track_comparison_continuous(
  obs_df = case_data$analysis_data,
  benchmark_fit = continuous_results$fits$benchmark_full,
  recommended_fit = continuous_results$fits$recommended_full
)
stability_plot <- plot_realdata_stability_continuous(
  fixed_relative = continuous_results$summaries$fixed_relative,
  refit_relative = continuous_results$summaries$refit_relative,
  hmm_relative = continuous_results$summaries$hmm_relative,
  train_predictive = continuous_results$summaries$train_predictive,
  recommended_r = recommended_r
)
dwell_plot <- plot_realdata_dwell_continuous(
  model_summary = continuous_results$summaries$model_summary,
  train_predictive = continuous_results$summaries$train_predictive,
  benchmark_fit = continuous_results$fits$benchmark_full,
  recommended_r = recommended_r
)
probability_plot <- plot_probability_window_continuous(window_df)
preprocess_plots <- plot_preprocessing_diagnostics_continuous(case_data)
bound_plot <- plot_bound_horizon_continuous(
  benchmark_fit = continuous_results$fits$benchmark_full,
  r_values = sort(unique(c(8L, recommended_r, 24L, max(r_grid)))),
  horizons = sort(unique(c(24L, 48L, 72L, 96L, holdout_size, 168L, 240L))),
  target_horizon = holdout_size
)
if (run_extended) {
  longtrack_plot <- plot_longtrack_sensitivity_continuous(
    model_summary = longtrack_results$summaries$model_summary,
    train_predictive = longtrack_results$summaries$train_predictive,
    relative_to_reference = longtrack_results$summaries$relative_to_reference,
    hmm_relative = longtrack_results$summaries$hmm_relative,
    reference_r = longtrack_results$reference_r,
    recommended_r = recommended_r
  )
  k3_plot <- plot_k3_sensitivity_continuous(
    model_summary = k3_results$summaries$model_summary,
    train_predictive = k3_results$summaries$train_predictive,
    relative_to_reference = k3_results$summaries$relative_to_reference,
    reference_r = k3_results$reference_r
  )
  categorical_stability_plot <- plot_realdata_stability(
    fixed_relative = categorical_results$summaries$fixed_relative,
    refit_relative = categorical_results$summaries$refit_relative,
    hmm_relative = categorical_results$summaries$hmm_relative,
    train_predictive = categorical_results$summaries$train_predictive,
    recommended_r = categorical_recommended_r
  )
}

ggplot2::ggsave(
  filename = file.path(output_dirs$figures, "realdata_track_main.pdf"),
  plot = track_plot,
  width = 8.2,
  height = 4.6
)
ggplot2::ggsave(
  filename = file.path(output_dirs$figures, "realdata_stability_main.pdf"),
  plot = stability_plot,
  width = 8.4,
  height = 6.6
)
ggplot2::ggsave(
  filename = file.path(output_dirs$figures, "realdata_dwell_main.pdf"),
  plot = dwell_plot,
  width = 8.6,
  height = 8.4
)
ggplot2::ggsave(
  filename = file.path(output_dirs$figures, "realdata_probs_main.pdf"),
  plot = probability_plot,
  width = 8.3,
  height = 3.8
)
save_two_panel_figure(
  plot_top = preprocess_plots$gap_plot,
  plot_bottom = preprocess_plots$feature_plot,
  filename = file.path(output_dirs$figures, "realdata_preprocess_supp.pdf")
)
ggplot2::ggsave(
  filename = file.path(output_dirs$figures, "realdata_bound_horizon_supp.pdf"),
  plot = bound_plot,
  width = 7.2,
  height = 7.8
)
if (run_extended) {
  ggplot2::ggsave(
    filename = file.path(output_dirs$figures, "realdata_longtrack_supp.pdf"),
    plot = longtrack_plot,
    width = 8.3,
    height = 7.5
  )
  ggplot2::ggsave(
    filename = file.path(output_dirs$figures, "realdata_k3_sensitivity_supp.pdf"),
    plot = k3_plot,
    width = 8.4,
    height = 8.8
  )
  ggplot2::ggsave(
    filename = file.path(output_dirs$figures, "realdata_categorical_stability_supp.pdf"),
    plot = categorical_stability_plot,
    width = 8.4,
    height = 6.6
  )
}

write_realdata_summary_table_continuous(
  output_path = file.path(output_dirs$generated, "realdata_summary_table.tex"),
  hmm_relative = continuous_results$summaries$hmm_relative,
  fixed_relative = continuous_results$summaries$fixed_relative,
  refit_relative = continuous_results$summaries$refit_relative,
  recommended_r = recommended_r,
  target_horizon = holdout_size
)

note_lines <- c(
  "Buffalo case-study note",
  "",
  paste0("Dataset: ctmm::buffalo (animal: ", case_data$metadata$animal_id, ")."),
  paste0(
    "Selected block: ",
    case_data$metadata$selected_fix_count,
    " fixes from ",
    format(case_data$metadata$selected_start_time, tz = "UTC", usetz = TRUE),
    " to ",
    format(case_data$metadata$selected_end_time, tz = "UTC", usetz = TRUE),
    "."
  ),
  paste0(
    "Benchmark block: ",
    case_data$metadata$analysis_observation_count,
    " derived movement observations, with ",
    case_data$metadata$training_observation_count,
    " for fitting and ",
    case_data$metadata$test_observation_count,
    " in the terminal holdout block."
  ),
  paste0(
    "Full regular block for refit-only sensitivity: ",
    case_data$metadata$full_observation_count,
    " derived movement observations."
  ),
  paste0(
    "Continuous main analysis uses Gamma step lengths and von Mises turning angles with a fixed positive offset of ",
    case_data$metadata$zero_step_offset,
    " km applied to the ",
    case_data$metadata$zero_step_count,
    " zero-step observations."
  ),
  paste0(
    "Recommended truncation from the occupation-weighted bound at horizon ",
    holdout_size,
    ": R = ",
    recommended_r,
    "."
  )
)
if (run_extended) {
  note_lines <- c(
    note_lines,
    paste0(
      "The categorical discretized analysis was retained as a supplementary bounded-emission sensitivity check with recommended R = ",
      categorical_recommended_r,
      "."
    ),
    paste0(
      "A supplementary K = 3 continuous-emission sensitivity analysis was fitted on the full regular block with truncation levels 8, 16, 24, and 32, using R = ",
      k3_results$reference_r,
      " as the refit-only reference."
    )
  )
}
writeLines(
  note_lines,
  con = file.path(output_dirs$results, "data_choice_note.txt")
)

writeLines(
  c(
    paste("quick_mode:", quick),
    paste("real_data_seed:", design$seed),
    paste("animal_id:", design$animal_id),
    paste("holdout_size:", design$holdout_size),
    paste("max_observations:", design$max_observations),
    paste("target_bound:", design$target_bound),
    paste("r_grid:", paste(design$r_grid, collapse = ",")),
    paste("k3_r_grid:", paste(design$k3_r_grid, collapse = ","))
  ),
  con = file.path(output_dirs$results, "run_metadata.txt")
)

session_info <- utils::capture.output(sessionInfo())
writeLines(
  session_info,
  con = file.path(output_dirs$results, "session_info.txt")
)
