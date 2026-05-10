# Reproducibility guide

## Computational environment

The package was assembled on:

- Operating system: macOS Darwin 25.5.0, arm64.
- R version: R 4.5.0 (2025-04-11).

Package versions observed on the assembly machine:

- circular 0.5.2
- ctmm 1.3.0
- dplyr 1.2.1
- ggplot2 4.0.2
- patchwork 1.3.2
- purrr 1.2.1
- readr 2.1.5
- tibble 3.3.1
- tidyr 1.3.2

The full package state is recorded in `renv.lock`. The current build session is recorded in `session_info.txt`.

## Random seeds

Simulation seeds are defined in `simulation/R/design.R`:

- Discrete practical perturbation study: `20260420`.
- Estimation study: `20260421`.
- Continuous-emission stress test: `20260422`.

The real-data workflow seed is defined in `real_data/R/config.R`:

- Buffalo real-data workflow: `20260422`.

The exact finite-horizon comparison is deterministic enumeration and does not use Monte Carlo random numbers.

No parallel computation is used in the supplied scripts.

## Monte Carlo sizes used in the paper

The full paper design uses:

- Exact finite-horizon grid: deterministic enumeration; horizons `T <= 12` for `K = 2`, `T <= 10` for `K = 3`, truncation grid `{4, 5, 6, 8, 10, 12}`.
- Discrete practical perturbation: 80 replicated sequences, horizon 120.
- Continuous-emission stress test: 60 replicated sequences, horizon 120, terminal holdout size 40.
- Estimation layer: 24 replicated sequences per setting, sample sizes 100 and 160.
- Buffalo case study: no Monte Carlo; repeated model fitting over truncation grids.

## Fast mode versus full mode

Fast mode is intended as a reviewer smoke test. It does not reproduce the final paper numerical values. On the package assembly machine, the tested fast runtime was approximately 0.06 minutes.

Fast mode:

```sh
Rscript run_fast.R
```

It performs public data preparation from `ctmm::buffalo` and then runs a miniature simulation workflow using the same project functions. The fast workflow uses one two-state shifted-Poisson scenario, one glued truncation level, horizons 2 through 7 for the exact finite-horizon comparison, and one simulated sequence of length 30 for a small discrete perturbation check at two truncation levels.

Fast-mode outputs are stored under `outputs/results/fast/`; representative fast artifacts are written to `outputs/figures/fast_simulation_bounds_main.pdf` and `outputs/tables/fast_simulation_design_table.tex`.

Full mode:

```sh
Rscript run_all.R
```

It runs the full simulation workflow and the full buffalo real-data workflow, then refreshes `outputs/figures/`, `outputs/tables/`, and `outputs/results/`.

## Exact commands

Validate the package:

```sh
Rscript tools/check_package.R
```

Prepare or refresh the buffalo processed files from the public `ctmm::buffalo` object:

```sh
Rscript scripts/00_download_or_prepare_data.R
```

Run a fast smoke test:

```sh
Rscript run_fast.R
```

Run the full reproduction pipeline:

```sh
Rscript run_all.R
```

Equivalent Make targets:

```sh
make validate
make fast
make full
make zip
```

## Computationally expensive steps

The full reproduction is expensive mainly because of:

- exact finite-horizon enumeration for hidden and observed paths;
- Monte Carlo loops over multiple truncation levels;
- repeated approximate-likelihood optimization in the estimation layer;
- full buffalo refit-only sensitivity layers, including the `K = 3` and categorical supplementary analyses.

For this reason, full precomputed outputs are bundled under `outputs/results/`, and final paper figure/table artifacts are bundled under `paper_artifacts/`.

## Cached and precomputed outputs

The ZIP includes precomputed full-design outputs from the current manuscript state:

- `outputs/results/simulation/`: full simulation CSV/RDS summaries and session information.
- `outputs/results/real_data/`: full buffalo case-study CSV/RDS summaries, model objects, and session information.
- `outputs/figures/` and `outputs/tables/`: current generated paper figures and tables.
- `paper_artifacts/figures/` and `paper_artifacts/tables/`: exact artifacts used by the submitted manuscript and supplement.

These files are included so reviewers can inspect the reported outputs without rerunning expensive computations. They should not be treated as newly generated unless the corresponding reproduction scripts are rerun.

## Data reproducibility

The script `scripts/00_download_or_prepare_data.R` loads `ctmm::buffalo`, extracts the Cilla track, selects the nearly hourly regular block, computes step lengths and turning angles, applies the same training/holdout split used in the paper, and writes derived files under `data/processed/`.

Raw telemetry exports are not bundled as separate files. The public source is the `buffalo` data object distributed with the R package `ctmm`.
