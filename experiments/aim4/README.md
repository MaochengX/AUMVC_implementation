# Aim 4 — Label-free hyperparameter tuning

Aim 4 studies AUMVC for label-free parameter selection. It includes the reproduction of calibrated OCSVM bandwidth selection, OCSVM and LOF tuning, and regret analysis using the widened bandwidth grid from Aim 3. Run all commands from the repository root. Output paths below are relative to `experiments/aim4/` unless stated otherwise.

The experimental results and their interpretation are available in [Aim 4 Results](aim4_results.pdf).

## 1. Reproduction experiment

```bash
Rscript experiments/aim4/reproduction.R
Rscript experiments/aim4/boston_seed_stability.R
Rscript experiments/aim4/reproduction_analysis.R
```

Uses Boston Housing (`dataset/boston/Boston_housing.data`, 506 observations, average number of rooms and lower-status population percentage) and a generated two-dimensional Gaussian mixture. The seed-stability script repeats the Boston experiment across five seeds by default.

Configurations are in `REPRODUCTION_SETTINGS` in `reproduction.R`:

- `seed`: 1234; `nu`: 0.4; `train_fraction`: 0.8.
- `sigma_boston`, `sigma_gaussian_mixture`: 30 equally spaced bandwidths in [0.01, 4] and [0.01, 3], respectively; `gamma = 1 / (2 * sigma^2)`.
- `boston_models`, `gaussian_mixture_models`: 25 and 10 fitting-calibration splits.
- `gaussian_mixture_n`: 1000 observations; `n_mc`: 10000 reference points.
- `mass_grid`: 10 equally spaced levels from 0.91 to 0.99; `alpha`: 0.95 for set evaluation.
- `boston_calibration_tolerance`: 0.02, also the default for Gaussian mixture selection; `solver_tolerance`: 0.001.
- `truth_n`, `true_mass_n`: 1000000 and 100000 samples for the density threshold and true mass evaluation.

`REPRODUCTION_STUDIES` selects `boston`, `gaussian_mixture`, or both (comma-separated). `BOSTON_SEED_RUNS` controls the seed-stability run count.

The bandwidth with the smallest calibrated MV area is selected among candidates passing calibration and degeneracy checks. Outputs:

- `reproduction/boston/bandwidth.csv`, `reproduction/gaussian_mixture/bandwidth.csv`: candidate `sigma`, `gamma`, `mv_area`, `volume_95`, calibration error, degeneracy flags, `valid_calibration`, and `selected`.
- `reproduction/boston/seed_stability.csv`: selected bandwidth and MV area for each seed.
- `reproduction/gaussian_mixture/set_comparison.csv`: target mass, estimated true mass, symmetric-difference volume within the reference box, and their Monte Carlo uncertainty.
- `reproduction/summary.csv`: summary from `reproduction_analysis.R`, which also generates an additional selection PDF.

## 2. OCSVM and LOF tuning

```bash
Rscript experiments/aim4/ocsvm_tune.R
Rscript experiments/aim4/lof_tune.R
Rscript experiments/aim4/tuning_analysis.R
```

Both experiments use ECG5000 and Fashion-MNIST with the data preparation described in Aim 3. Each run uses six disjoint splits: embedding, detector fitting, reference-box construction, AUMVC selection, label-based validation, and final testing. AUMVC selects the minimum among reliable candidates. The default parameter is used if all candidates are unreliable or the reliable minimum is tied. ROC and PR select using the validation split; test performance is evaluated separately.

Configurations are in `AIM4B_SETTINGS` in `tuning_common.R` and the detector-specific scripts:

- `AIM4B_RUNS`: 2000 runs by default; `AIM4B_DATASETS`: `ecg5000,fashion_mnist`.
- `embedding_dims`: 5 for both datasets; `AIM4B_MC`: 100000 reference points; one MC repetition.
- `alpha_grid`: 0.9 to 0.999 with spacing 0.0001; `minimum_hit_count`: 10; `maximum_relative_mc_se`: 0.10. Uses the complete reliability rule from Aim 3.
- `OCSVM_GAMMA_SCALES`: 1, 2, 4, 6, 8, 10, 12, 14, 16, 64; default 1; `OCSVM_NU`: 0.5.
- `LOF_K_GRID`: 2, 3, 5, 7, 10, 12, 15, 17, 20, 25, 30, 40; default 20.
- `AIM4B_SAVE_EVERY`: write checkpoints every 25 runs by default.

Each detector writes `candidates.csv` and `selections.csv` under `{ocsvm,lof}_tune/{ecg5000,fashion_mnist}/`. `tuning_analysis.R` reads these files and writes `evaluation.csv` for each detector, with summaries for successful selections and the complete rule with default fallback.

**Candidate variables:**

- `parameter`: OCSVM bandwidth scale or LOF neighborhood size.
- `aumvc`, `relative_mc_se`, `min_hit_count`, `zero_occupancy`: normalized AUMVC and numerical diagnostics.
- `full_box`, `threshold_collapsed`, `reference_collapsed`, `reliable`: degeneracy and reliability indicators.
- `validation_roc`, `validation_pr`: criteria for label-based selection.
- `test_roc`, `test_pr`: independent test criteria.

**Selection variables:**

- `selection_status`: `selected`, `all_unreliable`, or `tie`; `n_reliable`: number of eligible candidates.
- `aumvc_choice`, `roc_label_choice`, `pr_label_choice`, `default`: chosen parameter values (including fallback in `aumvc_choice`).
- `chose_most_local`: successful selection of the most localized candidate in the full grid, not necessarily the narrowest reliable one.
- `more_local_than_roc`: larger OCSVM bandwidth scale or smaller LOF neighborhood size than the ROC-selected value, for successful selections.
- `test_roc_aumvc`, `test_pr_aumvc`: test performance of the AUMVC selection rule.
- `roc_loss_vs_labels`, `pr_loss_vs_labels`: label-selected test criterion minus AUMVC-selected test criterion. The thesis signed difference (AUMVC minus label selection) uses the opposite sign.
- `roc_gain_vs_default`, `pr_gain_vs_default`: AUMVC-selected test criterion minus default test criterion.

## 3. LOF diagnostics

```bash
Rscript experiments/aim4/lof_cluster_check.R
Rscript experiments/aim4/lof_extended_tune.R
```

The masking check compares LOF trained on contaminated and normal-only detector-fitting samples on ECG5000, using the same test observations. `LOF_CLUSTER_RUNS` defaults to 30. Saves `lof_cluster_check/ecg5000/paired_test_scores.csv`.

The extended-grid experiment adds 50, 60 and 80 to the LOF neighborhood grid on ECG5000. It uses `AIM4B_RUNS` (2000 by default), and saves `candidates.csv` and `selections.csv` in `lof_extended_tune/ecg5000/`.

## 4. Bandwidth-selection regret

The widened-grid experiment and the paired bootstrap are in Aim 3:

```bash
Rscript experiments/aim3/widen_grid_experiment.R
Rscript experiments/aim3/widen_bootstrap_test.R
```

The bootstrap requires `experiments/aim3/widen_result/synthetic/widen_experiment/analysis/selection.csv` from the widened-grid experiment. It uses 1000 class-stratified paired resamples for the two specified synthetic cases and saves `paired_bootstrap.csv`, `paired_bootstrap_summary.csv`, and `paired_bootstrap_report.pdf` in that analysis directory.

- `chosen_gamma`, `status`: AUMVC selection and its availability.
- `roc_regret`, `pr_regret`: loss relative to the best candidate in the tested grid, evaluated on the same label-evaluation split.
- `median_roc_range`: median within-case range of ROC-AUC across bandwidth candidates.
- `roc_unique_optima`, `roc_boundary_optima`: counts of unique ROC-optimal selections and those at grid endpoints.

`aim3_figures.R` handles the regret analysis, default/random comparison, grid diagnostics and bootstrap visualization using the archived inputs described in the Aim 3 README. Preserve the earlier reliability-rule results; current widened-grid reruns need not yield the same selection population.

## 5. Generate visualizations from saved results

```bash
AIM4_SET_OVERLAY=0 Rscript experiments/aim4/aim4_figures.R
```

The script reads the reproduction and tuning CSVs (including the `evaluation.csv` files) and the additional diagnostics. Outputs are saved in `interpretation/figures/` and `interpretation/tables/`. By default (`AIM4_SET_OVERLAY=1`), the Gaussian-mixture set overlay reconstructs the data and refits the selected OCSVM models. Setting it to 0 skips that overlay and keeps the existing image. Preserve the existing OCSVM and LOF candidate-profile PNGs as they are not generated by the current figure script.

**Saving behavior:** These experimental and analysis scripts overwrite their respective output files. The visualization script can also overwrite PNGs and summary CSVs. Use a separate repository copy for reruns, and keep the original saved outputs for thesis reproduction.
