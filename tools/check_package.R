#!/usr/bin/env Rscript

root_dir <- normalizePath(getwd(), mustWork = TRUE)
if (!file.exists(file.path(root_dir, "README.md")) || basename(root_dir) != "hsmm_finite_horizon_code_data") {
  stop("tools/check_package.R must be run from the hsmm_finite_horizon_code_data package root.")
}

log_dir <- file.path(root_dir, "outputs", "logs")
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)
report_file <- file.path(log_dir, "package_validation.txt")

failures <- character()
warnings <- character()
add_failure <- function(x) failures <<- c(failures, x)
add_warning <- function(x) warnings <<- c(warnings, x)
rel <- function(...) file.path(root_dir, ...)

required_dirs <- c(
  "R", "scripts", "data", "data/raw", "data/processed", "outputs",
  "outputs/figures", "outputs/tables", "outputs/logs", "paper_artifacts",
  "paper_artifacts/figures", "paper_artifacts/tables", "tests", "tools",
  "simulation", "real_data"
)
for (d in required_dirs) if (!dir.exists(rel(d))) add_failure(paste("Missing directory:", d))

required_files <- c(
  "README.md", "REPRODUCIBILITY.md", "LICENSE", "CITATION.cff", "MANIFEST.tsv",
  "session_info.txt", "run_all.R", "run_fast.R", "Makefile", "DESCRIPTION", "renv.lock",
  "scripts/00_download_or_prepare_data.R", "tools/check_package.R", "tools/make_zip.R",
  "data/README.md", "data/raw/README.md",
  "simulation/run_all.R", "real_data/run_all.R"
)
for (f in required_files) if (!file.exists(rel(f))) add_failure(paste("Missing required file:", f))
if (!file.exists(rel("CHECKSUMS.txt"))) add_warning("CHECKSUMS.txt is not present yet; tools/make_zip.R creates it.")

main_figures <- c(
  "simulation_bounds_main.pdf", "simulation_continuous_main.pdf",
  "realdata_stability_main.pdf", "realdata_probs_main.pdf"
)
main_tables <- c("simulation_design_table.tex", "simulation_rule_table.tex", "realdata_summary_table.tex")
supp_figures <- c(
  "simulation_glued_vs_normalized_main.pdf", "simulation_practical_supp.pdf",
  "simulation_estimation_main.pdf", "simulation_tradeoff_supp.pdf",
  "realdata_preprocess_supp.pdf", "realdata_bound_horizon_supp.pdf",
  "realdata_dwell_main.pdf", "realdata_longtrack_supp.pdf",
  "realdata_k3_sensitivity_supp.pdf", "realdata_categorical_stability_supp.pdf",
  "realdata_track_main.pdf"
)
supp_tables <- c("simulation_design_table_supp.tex", "simulation_scenarios_table.tex")
for (f in c(main_figures, supp_figures)) {
  if (!file.exists(rel("paper_artifacts", "figures", f))) add_failure(paste("Missing paper figure artifact:", f))
  if (!file.exists(rel("outputs", "figures", f))) add_warning(paste("Missing precomputed output figure copy:", f))
}
for (f in c(main_tables, supp_tables)) {
  if (!file.exists(rel("paper_artifacts", "tables", f))) add_failure(paste("Missing paper table artifact:", f))
  if (!file.exists(rel("outputs", "tables", f))) add_warning(paste("Missing precomputed output table copy:", f))
}

processed_files <- c("buffalo_cilla_analysis.csv", "buffalo_cilla_analysis_full.csv", "buffalo_cilla_case.rds")
for (f in processed_files) if (!file.exists(rel("data", "processed", f))) add_failure(paste("Missing processed data file:", f))

required_packages <- c("circular", "ctmm", "dplyr", "ggplot2", "patchwork", "purrr", "readr", "tibble", "tidyr")
missing_packages <- setdiff(required_packages, rownames(installed.packages()))
if (length(missing_packages)) add_failure(paste("Missing R packages:", paste(missing_packages, collapse = ", ")))

r_files <- list.files(root_dir, pattern = "[.]R$", recursive = TRUE, full.names = TRUE)
for (f in r_files) {
  tryCatch(parse(f), error = function(e) add_failure(paste0("R parse failure in ", substring(f, nchar(root_dir) + 2L), ": ", conditionMessage(e))))
}

all_files <- list.files(root_dir, all.files = TRUE, recursive = TRUE, full.names = TRUE, no.. = TRUE)
rel_files <- substring(all_files, nchar(root_dir) + 2L)
forbidden <- rel_files[grepl("(^|/)\\.git($|/)|(^|/)\\.DS_Store$|(^|/)__MACOSX($|/)|[.]Rhistory$|[.]RData$|[.]aux$|[.]fdb_latexmk$|[.]fls$|[.]log$|[.]out$|[.]synctex[.]gz$|~$|[.]bak$", rel_files)]
forbidden <- forbidden[!grepl("^outputs/logs/.*[.]log$", forbidden)]
if (length(forbidden)) add_failure(paste("Forbidden local/temporary files included:", paste(forbidden, collapse = ", ")))

text_ext <- "\\.(R|r|md|MD|txt|tsv|csv|tex|cff|yml|yaml|DESCRIPTION|Makefile)$"
text_files <- all_files[grepl(text_ext, all_files) | basename(all_files) %in% c("DESCRIPTION", "Makefile", "LICENSE")]
for (f in text_files[file.exists(text_files)]) {
  lines <- tryCatch(readLines(f, warn = FALSE), error = function(e) character())
  if (!length(lines)) next
  rel_f <- substring(f, nchar(root_dir) + 2L)
  local_path_pattern <- paste0("/", "Users/|/", "home/[^/]+|~[/]")
  if (any(grepl(local_path_pattern, lines))) add_failure(paste("Absolute local path found in", rel_f))
  private_patterns <- c("BEGIN (RSA |OPENSSH |PRIVATE )?KEY", "api[_-]?key\\s*=", "password\\s*=", "secret\\s*=", "access[_-]?token\\s*=")
  if (any(vapply(private_patterns, function(p) any(grepl(p, lines, ignore.case = TRUE, perl = TRUE)), logical(1)))) {
    add_failure(paste("Possible private credential pattern found in", rel_f))
  }
}

manifest_path <- rel("MANIFEST.tsv")
if (file.exists(manifest_path)) {
  manifest <- tryCatch(read.delim(manifest_path, stringsAsFactors = FALSE), error = function(e) NULL)
  expected_cols <- c("file", "type", "source_script", "paper_location", "description", "reproducible_in_fast_mode", "reproducible_in_full_mode", "notes")
  if (is.null(manifest)) {
    add_failure("MANIFEST.tsv could not be read as tab-separated text.")
  } else if (!identical(names(manifest), expected_cols)) {
    add_failure("MANIFEST.tsv columns do not match the required schema.")
  } else {
    missing_manifest_files <- manifest$file[!file.exists(rel(manifest$file))]
    if (length(missing_manifest_files)) add_failure(paste("Manifest references missing files:", paste(missing_manifest_files, collapse = ", ")))
  }
}

report <- c(
  "Package validation report",
  paste("Timestamp:", format(Sys.time())),
  paste("Package root:", basename(root_dir)),
  "",
  "Warnings:",
  if (length(warnings)) paste0("- ", warnings) else "- none",
  "",
  "Failures:",
  if (length(failures)) paste0("- ", failures) else "- none",
  ""
)
writeLines(report, report_file)
cat(paste(report, collapse = "\n"), "\n")

if (length(failures)) quit(status = 1)
