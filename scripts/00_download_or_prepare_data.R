#!/usr/bin/env Rscript

script_flag <- grep("^--file=", commandArgs(), value = TRUE)
script_path <- if (length(script_flag)) {
  normalizePath(sub("^--file=", "", script_flag[1]))
} else {
  normalizePath(file.path(getwd(), "scripts", "00_download_or_prepare_data.R"), mustWork = FALSE)
}
root_dir <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)

if (!requireNamespace("ctmm", quietly = TRUE)) {
  stop("Package 'ctmm' is required to load the public buffalo data object ctmm::buffalo.")
}

source(file.path(root_dir, "real_data", "R", "config.R"))
source(file.path(root_dir, "real_data", "R", "preprocess.R"))

design <- real_data_design(quick = FALSE)
out_dir <- file.path(root_dir, "data", "processed")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

case_data <- prepare_buffalo_case(
  animal_id = design$animal_id,
  gap_range = design$gap_range_minutes,
  holdout_size = design$holdout_size,
  max_observations = design$max_observations,
  zero_step_offset = design$zero_step_offset
)

saveRDS(case_data, file.path(out_dir, "buffalo_cilla_case.rds"))
utils::write.csv(case_data$analysis_data, file.path(out_dir, "buffalo_cilla_analysis.csv"), row.names = FALSE)
utils::write.csv(case_data$analysis_data_full, file.path(out_dir, "buffalo_cilla_analysis_full.csv"), row.names = FALSE)

writeLines(
  c(
    "Buffalo data preparation",
    "",
    "Source: ctmm::buffalo, loaded from the R package ctmm.",
    paste0("Animal id: ", design$animal_id),
    paste0("Selected fixes: ", case_data$metadata$selected_fix_count),
    paste0("Benchmark movement observations: ", case_data$metadata$analysis_observation_count),
    paste0("Full regular movement observations: ", case_data$metadata$full_observation_count),
    "Processed output directory: data/processed"
  ),
  con = file.path(out_dir, "data_preparation_note.txt")
)

message("Prepared buffalo case-study data under data/processed")
