# Code and data package report

Package name: hsmm_finite_horizon_code_data

Package version or date: 1.0.0, 2026-05-10

Repository URL: https://github.com/AurelienNicosiaULaval/hsmm-finite-horizon-code-data

## Package contents

The package contains the R code, processed data derivatives, precomputed numerical outputs, paper figure/table artifacts, and reproducibility scripts for the manuscript:

"How Large Should an Augmented HMM Approximation Be? Finite-Horizon Error Control for Hidden Semi-Markov Models"

Top-level folders:

- `R/`, mirrored R source files for inspection.
- `simulation/`, simulation workflow.
- `real_data/`, buffalo case-study workflow.
- `scripts/`, data preparation and helper scripts.
- `data/`, data documentation and processed buffalo derivatives.
- `outputs/`, precomputed outputs and regenerated outputs.
- `paper_artifacts/`, figures and tables used by the manuscript and supplement.
- `tests/`, validation notes.
- `tools/`, package validation and ZIP creation tools.

## Reproducibility status

Fast reproduction was tested on the package assembly machine with:

```sh
Rscript tools/check_package.R
Rscript run_fast.R
```

The fast run completed successfully in approximately 0.06 minutes during package assembly. The exact runtime depends on hardware and installed BLAS/LAPACK.

Full reproduction was not rerun during final submission preparation because it is computationally expensive. The bundled full-design outputs are provided under `outputs/` and `paper_artifacts/`.

## Computational environment

The package was assembled and tested on macOS Darwin 25.5.0, arm64, with R 4.5.0. Package versions are listed in `REPRODUCIBILITY.md`, `session_info.txt`, and `renv.lock`.

## Missing files

No required package files were missing at the time of validation.

## Non-reproducible or cached steps

The full reproduction uses precomputed outputs because the full Monte Carlo and buffalo refit workflows can be computationally expensive. These cached outputs are documented in `REPRODUCIBILITY.md` and cross-referenced in `MANIFEST.tsv`.

## Licensing and data-access concerns

The buffalo movement data are loaded from the public `ctmm::buffalo` data object. Raw telemetry exports are not redistributed separately.

No open-source reuse license has been assigned yet. The included `LICENSE` file is a conservative placeholder. A formal reuse license should be confirmed by the author before archival release with a DOI.
