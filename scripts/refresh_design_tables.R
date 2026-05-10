#!/usr/bin/env Rscript

script_flag <- grep("^--file=", commandArgs(), value = TRUE)
script_path <- if (length(script_flag)) {
  normalizePath(sub("^--file=", "", script_flag[1]))
} else {
  normalizePath(file.path(getwd(), "scripts", "refresh_design_tables.R"), mustWork = FALSE)
}
root_dir <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)

source(file.path(root_dir, "simulation", "R", "hsmm_core.R"))
source(file.path(root_dir, "simulation", "R", "design.R"))
source(file.path(root_dir, "simulation", "R", "reporting.R"))

design <- simulation_design()
design_table <- simulation_design_table(design)

generated_dir <- file.path(root_dir, "outputs", "tables")
dir.create(generated_dir, recursive = TRUE, showWarnings = FALSE)

write_table_tex(
  data = design_table,
  file = file.path(generated_dir, "simulation_design_table_supp.tex"),
  caption = "Simulation design used in the numerical study. The exact finite-horizon layer is deterministic; the remaining layers are Monte Carlo studies with the listed replication counts.",
  label = "tab:simulation_design"
)

message("Refreshed outputs/tables/simulation_design_table_supp.tex from the full simulation design metadata.")
