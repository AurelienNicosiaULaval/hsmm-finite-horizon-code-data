#!/usr/bin/env Rscript

start_dir <- normalizePath(getwd(), mustWork = TRUE)
if (basename(start_dir) == "hsmm_finite_horizon_code_data") {
  package_dir <- start_dir
  parent_dir <- dirname(start_dir)
} else if (dir.exists(file.path(start_dir, "hsmm_finite_horizon_code_data"))) {
  package_dir <- normalizePath(file.path(start_dir, "hsmm_finite_horizon_code_data"), mustWork = TRUE)
  parent_dir <- start_dir
} else {
  stop("Run this script from the package root or its parent directory.")
}

old_wd <- setwd(package_dir)
on.exit(setwd(old_wd), add = TRUE)

message("Running package validation before checksums...")
status <- system2(file.path(R.home("bin"), "Rscript"), "tools/check_package.R")
if (!identical(as.integer(status), 0L)) stop("Package validation failed before ZIP creation.")

all_files <- list.files(".", all.files = TRUE, recursive = TRUE, full.names = FALSE, no.. = TRUE)
all_files <- all_files[file.exists(all_files) & !dir.exists(all_files)]
exclude <- grepl("(^|/)\\.DS_Store$|(^|/)__MACOSX($|/)|(^|/)\\.git($|/)|(^|/)renv/library($|/)|(^|/)simulation/results/cache($|/)|(^|/)real_data/results/cache($|/)|[.]log$", all_files)
checksum_files <- sort(setdiff(all_files[!exclude], c("CHECKSUMS.txt")))

checksum_lines <- if (nzchar(Sys.which("shasum"))) {
  unlist(lapply(checksum_files, function(f) {
    out <- system2("shasum", args = c("-a", "256", f), stdout = TRUE)
    sub("  ", " *", out, fixed = TRUE)
  }), use.names = FALSE)
} else {
  md5 <- tools::md5sum(checksum_files)
  paste(unname(md5), paste0("*", names(md5)))
}
writeLines(c("# SHA256 checksums; CHECKSUMS.txt is excluded from its own checksum list.", checksum_lines), "CHECKSUMS.txt")

message("Running package validation after checksums...")
status <- system2(file.path(R.home("bin"), "Rscript"), "tools/check_package.R")
if (!identical(as.integer(status), 0L)) stop("Package validation failed after checksum creation.")

zip_file <- file.path(parent_dir, "hsmm_finite_horizon_code_data.zip")
if (file.exists(zip_file)) unlink(zip_file)

setwd(parent_dir)
zip_cmd <- Sys.which("zip")
if (!nzchar(zip_cmd)) stop("The 'zip' command was not found on PATH.")
args <- c(
  "-r", "-q", basename(zip_file), basename(package_dir),
  "-x", "*/.git/*", "*/.DS_Store", "*/__MACOSX/*", "*/renv/library/*",
  "*/simulation/results/cache/*", "*/real_data/results/cache/*", "*.Rhistory", "*.RData",
  "*.aux", "*.fdb_latexmk", "*.fls", "*.log", "*.out", "*.synctex.gz", "*~", "*.bak"
)
status <- system2(zip_cmd, args = args)
if (!identical(as.integer(status), 0L)) stop("zip command failed.")
message("Created ", zip_file)
