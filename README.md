# AUMVC Implementation

## Overview

This repository implements and validates Mass-Volume (MV) curves and AUMVC in R for label-free evaluation and tuning of outlier detectors. It studies how high dimensionality affects Monte Carlo volume estimation and whether computing AUMVC in manifold-embedding spaces improves its reliability.

## Experiments

- **Aim 1 — AUMVC Implementation in R:** Implement AUMVC with sanity checks and validate it against `christian-oleary/emmv`.
- **Aim 2 — Validation against Labels:** Compare AUMVC rankings of OCSVM, LOF, and Isolation Forest with ROC-AUC and PR-AUC.
- **Aim 3 — High-dimensional Analysis:** Study numerical reliability, pairwise ranking agreement, runtime, embedding dimension for outlier detection, and bandwidth preference in ambient, Goix feature subsampling, MDS, and Isomap spaces.
- **Aim 4 — Label-free Hyperparameter Tuning:** Reproduce calibrated OCSVM bandwidth selection, tune OCSVM and LOF, and evaluate bandwidth-selection regret.

## Repository structure

- `aumvc/` — MV and EM implementations and Monte Carlo implementations.
- `detectors/` — OCSVM, LOF, Isolation Forest, and detector validation.
- `dataset/` — the collection of real datasets
- `experiments/aim1/` to `experiments/aim4/` — experimental scripts, settings, and saved outputs.

## Computing environment

The recorded environment is:

- R 4.3.2 (2023-10-31), `aarch64-apple-darwin20` (64-bit).
- macOS Sonoma 14.6.1.
- Apple M1 Pro, 10 CPU cores, 16 GB RAM.
- Default R matrix products and BLAS; LAPACK 3.11.0.

## Dependencies

The following external R packages are used by the implementation and experiments. Versions are from the recorded environment:

- `e1071` (1.7-14), `dbscan` (1.2.2), `isotree` (0.6.1-4): outlier detectors.
- `vegan` (2.7-1), `manifun` (0.1.0): manifold embedding.
- `future` (1.40.0), `future.apply` (1.11.3): parallel execution.
- `pak` (0.11.1): installation of `manifun`.

The standard R packages used by the scripts are included with R.

Install `manifun` from [HerrMo/manifun](https://github.com/HerrMo/manifun).

From the repository root:

```bash
Rscript -e 'install.packages(c("e1071", "dbscan", "isotree", "vegan", "future", "future.apply", "pak"), repos="https://cloud.r-project.org")'
Rscript experiments/install_manifun.R
```

Python is required only for the Python reference validation in Aim 1. Use a project-local virtual environment (`.venv`) and install the dependencies in `requirements.txt`. See [Aim 1](experiments/aim1/README.md) for the setup commands. The validation script uses only this environment and does not install packages automatically.

## Run

Run all commands from the repository root. See the README for each aim for the full execution commands, data inputs, settings, and output variables:

- [Aim 1](experiments/aim1/README.md)
- [Aim 2](experiments/aim2/README.md)
- [Aim 3](experiments/aim3/README.md)
- [Aim 4](experiments/aim4/README.md)


**Saved results:** Keep the existing results and visualization directories to preserve the thesis version (some re-run may lead to slightly difference in details). Some scripts overwrite existing files; run new experiments or regenerate visualizations in a separate copy of the repository. The aim-specific READMEs describe the output paths and inputs.
