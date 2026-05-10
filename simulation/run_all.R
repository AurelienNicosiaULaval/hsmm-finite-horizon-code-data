#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
quick_mode <- "--quick" %in% args

script_flag <- grep("^--file=", commandArgs(), value = TRUE)
script_path <- if (length(script_flag)) {
  normalizePath(sub("^--file=", "", script_flag[1]))
} else {
  normalizePath(file.path(getwd(), "simulation", "run_all.R"), mustWork = FALSE)
}
root_dir <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
options(hsmm.project_root = root_dir)

source(file.path(root_dir, "simulation", "R", "hsmm_core.R"))
source(file.path(root_dir, "simulation", "R", "design.R"))
source(file.path(root_dir, "simulation", "R", "exact_metrics.R"))
source(file.path(root_dir, "simulation", "R", "practical_estimation.R"))
source(file.path(root_dir, "simulation", "R", "continuous_practical.R"))
source(file.path(root_dir, "simulation", "R", "reporting.R"))

design <- simulation_design()

if (quick_mode) {
  design$practical$replicates <- 6L
  design$estimation$replicates <- 2L
  design$estimation$maxit <- 25L
  design$practical$horizon <- 60L
  design$continuous_practical$horizon <- 60L
  design$continuous_practical$holdout_size <- 20L
  design$continuous_practical$replicates <- 4L
  design$estimation$sample_sizes <- c(60L, 100L)
  message("Running in quick mode")
}

output_dirs <- list(
  results = file.path(root_dir, "simulation", "results"),
  figures = file.path(root_dir, "outputs", "figures"),
  generated = file.path(root_dir, "outputs", "tables")
)

if (quick_mode) {
  output_dirs <- list(
    results = file.path(root_dir, "simulation", "results", "quick"),
    figures = file.path(root_dir, "simulation", "results", "quick", "figures"),
    generated = file.path(root_dir, "simulation", "results", "quick", "generated")
  )
  message("Quick simulation outputs will be written under: ", output_dirs$results)
}

dir.create(output_dirs$results, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(output_dirs$results, "cache"), recursive = TRUE, showWarnings = FALSE)
dir.create(output_dirs$figures, recursive = TRUE, showWarnings = FALSE)
dir.create(output_dirs$generated, recursive = TRUE, showWarnings = FALSE)

relative_to_root <- function(path) {
  normalized_path <- normalizePath(path, mustWork = FALSE)
  normalized_root <- paste0(normalizePath(root_dir, mustWork = TRUE), .Platform$file.sep)
  if (startsWith(normalized_path, normalized_root)) {
    sub(normalized_root, "", normalized_path, fixed = TRUE)
  } else {
    normalized_path
  }
}

message("Computing exact finite-horizon error grid")
exact_results <- exact_error_grid(design)

message("Running practical perturbation study")
practical_results <- run_practical_module(design)

message("Running continuous-emission perturbation study")
continuous_practical_results <- run_continuous_practical_module(design)

message("Running estimation study")
estimation_results <- run_estimation_module(design)

message("Saving figures, tables, and result files")
save_outputs(
  exact_results = exact_results,
  practical_results = practical_results,
  continuous_practical_results = continuous_practical_results,
  estimation_results = estimation_results,
  design = design,
  base_dir = root_dir,
  results_dir = output_dirs$results,
  figures_dir = output_dirs$figures,
  generated_dir = output_dirs$generated
)

writeLines(
  c(
    paste("quick_mode:", quick_mode),
    paste("practical_seed:", design$seeds$practical),
    paste("estimation_seed:", design$seeds$estimation),
    paste("continuous_practical_seed:", design$seeds$continuous_practical),
    paste("results_dir:", relative_to_root(output_dirs$results)),
    paste("figures_dir:", relative_to_root(output_dirs$figures)),
    paste("generated_dir:", relative_to_root(output_dirs$generated))
  ),
  con = file.path(output_dirs$results, "run_metadata.txt")
)

writeLines(capture.output(sessionInfo()), con = file.path(output_dirs$results, "session_info.txt"))

message("Simulation study complete")
