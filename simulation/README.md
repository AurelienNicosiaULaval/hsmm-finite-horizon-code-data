Simulation workflow

This directory contains the reproducible simulation program for the HSMM approximation paper.

Main entry point

- Run the full study with:
  - `Rscript simulation/run_all.R`
- Run a smaller validation pass with:
  - `Rscript simulation/run_all.R --quick`

The quick validation pass writes to `simulation/results/quick/` and does not refresh
the manuscript-facing figures or tables under `csda_submission_package_final/`.

What the full run does

- computes the exact finite-horizon hidden-path and observed-path error grid,
- runs the longer-horizon discrete-emission perturbation study,
- runs an additional continuous-emission stress test outside the bounded-emission theory,
- runs the estimation study,
- writes `.rds` and `.csv` result files to `simulation/results/`,
- writes figure PDFs to `csda_submission_package_final/figures/`,
- writes LaTeX table fragments to `csda_submission_package_final/generated/`.

Default calibrated design used for the manuscript

- Exact finite-horizon grid:
  - horizons `T <= 12` for `K = 2`,
  - horizons `T <= 10` for `K = 3`,
  - truncation grid `R in {4, 5, 6, 8, 10, 12}`.
- Practical perturbation study:
  - 80 replicated sequences,
  - horizon 120.
- Continuous-emission stress test:
  - 60 replicated sequences,
  - horizon 120,
  - terminal holdout block of length 40.
- Estimation study:
  - 24 replicated sequences per setting,
  - sample sizes 100 and 160,
  - truncation grid `R in {4, 6, 8, 10, 12, 15, 20}`.

Key files

- `R/hsmm_core.R`: dwell-law utilities, augmented-state construction, forward-backward recursions, Viterbi decoding, simulation.
- `R/exact_metrics.R`: exact finite-horizon hidden-path and observed-path error calculations and bound summaries.
- `R/practical_estimation.R`: Monte Carlo perturbation summaries and approximate-likelihood fitting.
- `R/continuous_practical.R`: continuous-emission empirical stress test using Gamma and von Mises emissions.
- `R/reporting.R`: figures, tables, and output writers.
- `run_all.R`: orchestrates the complete workflow.
