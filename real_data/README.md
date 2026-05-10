Real-data analysis workflow

This directory contains the reproducible real-data case study for the HSMM approximation paper.

Main entry point

- Run the complete workflow with:

```sh
Rscript real_data/run_all.R
```

- Run a smaller debugging workflow with:

```sh
Rscript real_data/run_all.R --quick
```

The quick debugging workflow writes to `real_data/results/quick/` and
`real_data/data/processed/quick/`. It does not refresh the manuscript-facing
figures or tables under `csda_submission_package_final/`.

What the script does

- loads the African buffalo GPS data bundled with `ctmm`
- selects the Cilla track and extracts a nearly hourly regular block
- computes step length and turning angle
- builds two analysis layers:
  - a continuous-emission main analysis with Gamma step lengths and von Mises turning angles
  - a categorical sensitivity analysis that discretizes the movement features into a 9-category emission alphabet
- for the continuous main analysis, fits:
  - a two-state HMM baseline
  - an exact finite-horizon HSMM benchmark with shifted negative-binomial dwell laws
  - a sequence of glued-truncation finite-state approximations
- for the longer regular block, runs a refit-only continuous sensitivity layer without an exact benchmark
- saves processed data, model objects, summary tables, and figures

Key outputs

- processed data:
  - `real_data/data/processed/buffalo_cilla_case.rds`
  - `real_data/data/processed/buffalo_cilla_analysis.csv`
  - `real_data/data/processed/buffalo_cilla_analysis_full.csv`
- model objects:
  - `real_data/results/models/realdata_model_objects.rds`
  - `real_data/results/models/realdata_categorical_model_objects.rds`
- summary files:
  - `real_data/results/realdata_results.rds`
  - `real_data/results/realdata_results_continuous.rds`
  - `real_data/results/realdata_results_categorical.rds`
  - `real_data/results/realdata_results_longtrack.rds`
  - `real_data/results/realdata_model_summary.csv`
  - `real_data/results/realdata_fixed_relative.csv`
  - `real_data/results/realdata_refit_relative.csv`
  - `real_data/results/realdata_train_predictive.csv`
  - `real_data/results/realdata_longtrack_model_summary.csv`
  - `real_data/results/realdata_longtrack_predictive.csv`
  - `real_data/results/realdata_longtrack_relative.csv`
- manuscript figures:
  - `csda_submission_package_final/figures/realdata_track_main.pdf`
  - `csda_submission_package_final/figures/realdata_stability_main.pdf`
  - `csda_submission_package_final/figures/realdata_dwell_main.pdf`
  - `csda_submission_package_final/figures/realdata_probs_main.pdf`
  - `csda_submission_package_final/figures/realdata_preprocess_supp.pdf`
  - `csda_submission_package_final/figures/realdata_bound_horizon_supp.pdf`
  - `csda_submission_package_final/figures/realdata_longtrack_supp.pdf`
  - `csda_submission_package_final/figures/realdata_categorical_stability_supp.pdf`

Notes

- Rerun settings are centralized in `R/config.R`.
- The main benchmark comparison uses a 180-observation analysis window and a 36-observation terminal holdout block.
- This reduction from the full regular block is deliberate. It keeps repeated exact finite-horizon benchmark fitting computationally feasible while preserving a genuinely observed movement sequence with regular sampling.
- The exact HSMM benchmark is fitted on the 144-observation training portion of that window and then evaluated on the full 180 observations for holdout and benchmark-relative summaries.
- The continuous-emission layer is the main application discussed in the paper. The categorical layer is retained as a theorem-aligned bounded-emission sensitivity analysis for the supplement.
