#!/usr/bin/env Rscript

root_dir <- normalizePath(getwd(), mustWork = TRUE)
if (!file.exists(file.path(root_dir, "DESCRIPTION"))) {
  stop("run_fast.R must be run from the hsmm_finite_horizon_code_data package root.")
}

log_dir <- file.path(root_dir, "outputs", "logs")
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)
log_file <- file.path(log_dir, paste0("run_fast_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".log"))

required_packages <- c("circular", "ctmm", "dplyr", "ggplot2", "patchwork", "purrr", "readr", "tibble", "tidyr")
missing_packages <- setdiff(required_packages, rownames(installed.packages()))
if (length(missing_packages)) {
  stop("Missing required R packages: ", paste(missing_packages, collapse = ", "))
}

log_message <- function(...) {
  line <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "  ", paste0(..., collapse = ""))
  cat(line, "\n", file = log_file, append = TRUE, sep = "")
  message(paste0(..., collapse = ""))
}

run_step <- function(label, args) {
  log_message("Starting: ", label)
  status <- system2(file.path(R.home("bin"), "Rscript"), args = args, stdout = log_file, stderr = log_file)
  if (!identical(as.integer(status), 0L)) {
    stop("Step failed: ", label, ". See ", log_file)
  }
  log_message("Finished: ", label)
}

start_time <- Sys.time()
log_message("Fast reproduction started")
run_step("Prepare public buffalo data from ctmm", "scripts/00_download_or_prepare_data.R")

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(purrr)
  library(tibble)
})

source(file.path(root_dir, "simulation", "R", "hsmm_core.R"))
source(file.path(root_dir, "simulation", "R", "design.R"))
source(file.path(root_dir, "simulation", "R", "exact_metrics.R"))
source(file.path(root_dir, "simulation", "R", "practical_estimation.R"))
source(file.path(root_dir, "simulation", "R", "reporting.R"))

design <- simulation_design()
set.seed(design$seeds$practical)
scenario <- design$scenarios[["light_K2_moderate_moderate"]]
r_value <- 4L
horizons <- 2:7

log_message("Running miniature exact finite-horizon comparison")
fast_exact <- purrr::map_dfr(horizons, function(horizon) {
  approx_model <- build_augmented_model(scenario, r_max = r_value, method = "glued")
  bounds <- bound_summary(approx_model, horizon)
  tibble::tibble(
    scenario_id = scenario$id,
    scenario_label = scenario$label,
    family = scenario$family,
    persistence = scenario$persistence,
    overlap = scenario$overlap,
    k = scenario$k,
    method = "glued",
    r = r_value,
    horizon = horizon,
    hidden_tv = hidden_tv_exact(scenario, approx_model, horizon),
    observed_tv = observed_tv_exact(scenario, approx_model, horizon),
    delta_max = max(approx_model$delta)
  ) |>
    dplyr::bind_cols(bounds)
})

log_message("Running miniature discrete perturbation simulation")
sim <- simulate_hsmm(scenario, horizon = 30L)
fast_practical <- purrr::map_dfr(c(4L, 6L), function(r_max) {
  practical_metrics_one(scenario = scenario, y = sim$y, hidden = sim$hidden, r_max = r_max) |>
    dplyr::mutate(
      scenario_id = scenario$id,
      scenario_label = scenario$label,
      family = scenario$family,
      persistence = scenario$persistence,
      overlap = scenario$overlap,
      replicate = 1L
    )
})

dir.create(file.path(root_dir, "outputs", "results", "fast"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(root_dir, "outputs", "figures"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(root_dir, "outputs", "tables"), recursive = TRUE, showWarnings = FALSE)
readr::write_csv(fast_exact, file.path(root_dir, "outputs", "results", "fast", "fast_exact_error_results.csv"))
readr::write_csv(fast_practical, file.path(root_dir, "outputs", "results", "fast", "fast_practical_results.csv"))

design_table <- simulation_design_table(design)
write_table_tex(
  data = design_table,
  file = file.path(root_dir, "outputs", "tables", "fast_simulation_design_table.tex"),
  caption = "Simulation design metadata regenerated during the fast validation run.",
  label = "tab:fast_simulation_design"
)

plot_data <- fast_exact |>
  tidyr::pivot_longer(
    cols = c(hidden_tv, observed_tv, segment_bound, embedded_bound, coarse_bound),
    names_to = "metric",
    values_to = "value"
  )
fast_plot <- ggplot(plot_data, aes(x = horizon, y = value, color = metric)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 1.5) +
  scale_color_manual(values = c(
    hidden_tv = "#1b4965",
    observed_tv = "#2a9d8f",
    segment_bound = "#e76f51",
    embedded_bound = "#f4a261",
    coarse_bound = "#7f7f7f"
  )) +
  labs(
    x = "Horizon T",
    y = "TV error or bound",
    color = NULL,
    title = "Fast finite-horizon smoke test"
  ) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "bottom")

ggplot2::ggsave(
  filename = file.path(root_dir, "outputs", "figures", "fast_simulation_bounds_main.pdf"),
  plot = fast_plot,
  width = 7,
  height = 4.8
)

elapsed <- difftime(Sys.time(), start_time, units = "mins")
log_message("Fast reproduction completed in ", round(as.numeric(elapsed), 2), " minutes")
message("Fast reproduction completed. Log: ", log_file)
