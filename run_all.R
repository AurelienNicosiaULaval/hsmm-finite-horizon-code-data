#!/usr/bin/env Rscript

root_dir <- normalizePath(getwd(), mustWork = TRUE)
if (!file.exists(file.path(root_dir, "DESCRIPTION"))) {
  stop("run_all.R must be run from the hsmm_finite_horizon_code_data package root.")
}

log_dir <- file.path(root_dir, "outputs", "logs")
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)
log_file <- file.path(log_dir, paste0("run_all_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".log"))

run_step <- function(label, args) {
  cat("\n==== ", label, " ====\n", file = log_file, append = TRUE, sep = "")
  status <- system2(file.path(R.home("bin"), "Rscript"), args = args, stdout = log_file, stderr = log_file)
  if (!identical(as.integer(status), 0L)) {
    stop("Step failed: ", label, ". See ", log_file)
  }
}

copy_tree <- function(from, to, exclude_dirs = character()) {
  dir.create(to, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(from)) return(invisible(FALSE))
  files <- list.files(from, recursive = TRUE, all.files = FALSE, full.names = TRUE, no.. = TRUE)
  if (length(exclude_dirs)) {
    rel <- substring(files, nchar(normalizePath(from, mustWork = TRUE)) + 2L)
    keep <- !vapply(rel, function(x) any(startsWith(x, paste0(exclude_dirs, "/"))), logical(1))
    files <- files[keep]
  }
  files <- files[file.exists(files) & !dir.exists(files)]
  for (src in files) {
    rel <- substring(src, nchar(normalizePath(from, mustWork = TRUE)) + 2L)
    dest <- file.path(to, rel)
    dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE)
    file.copy(src, dest, overwrite = TRUE)
  }
  invisible(TRUE)
}

start_time <- Sys.time()
cat("Full reproduction started: ", format(start_time), "\n", file = log_file, sep = "")

run_step("Prepare public buffalo data from ctmm", "scripts/00_download_or_prepare_data.R")
run_step("Full simulation workflow", "simulation/run_all.R")
run_step("Full real-data workflow", "real_data/run_all.R")

copy_tree(file.path(root_dir, "simulation", "results"), file.path(root_dir, "outputs", "results", "simulation"), exclude_dirs = c("cache", "quick"))
copy_tree(file.path(root_dir, "real_data", "results"), file.path(root_dir, "outputs", "results", "real_data"), exclude_dirs = c("cache", "quick"))

elapsed <- difftime(Sys.time(), start_time, units = "hours")
cat("\nFull reproduction completed in ", round(as.numeric(elapsed), 2), " hours.\n", file = log_file, append = TRUE, sep = "")
message("Full reproduction completed. Log: ", log_file)
