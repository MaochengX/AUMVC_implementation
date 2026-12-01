# Aim 2 — Validation against labels

Aim 2 checks whether AUMVC agrees with ROC-AUC and PR-AUC when comparing One-Class SVM, Local Outlier Factor, and Isolation Forest. Run the commands from the repository root.

The experimental results and their interpretation are available in [Aim 2 Results](aim2_results.pdf).

## 1. Synthetic experiment

```bash
Rscript experiments/aim2/synthetic.R
```

Generates a 2D dataset with a central normal cluster and anomalies in a surrounding ring. Saves `experiments/aim2/result/synthetic/expN/synthetic_results.csv`.

## 2. Real-data experiment

```bash
Rscript experiments/aim2/real_experiment.R
```

Evaluates Adult, HTTP, Pima, SMTP, and Wilt (selected in `settings.R`). Saves `experiments/aim2/result/real/expN/real_results.csv`.

The data paths used by `real_data.R` are:

- `dataset/adult/adult.data` and `adult.test`: six numerical features; income above 50K is anomalous.
- `dataset/http/http.csv`, `dataset/pima/pima.csv`, `dataset/smtp/smtp.csv`: feature columns and binary `label` column (1 for anomalies).
- `dataset/wilt/training.csv` and `testing.csv`: five numerical features; class `w` is anomalous.

**Saving behavior:** Each execution creates a new `expN` folder, preserving previous results.

## 3. Settings and evaluation

Configurations are in `experiments/aim2/settings.R`.

- `n_runs`: 50 runs per dataset.
- `max_anomaly_fraction`: maximum real-data anomaly proportion (0.10).
- `split_fractions`: 0.40, 0.20, 0.20, 0.20 for detector fitting, reference-box construction, AUMVC evaluation, and label evaluation.
- `split_maximums`: respective sample-size caps of 10000, 20000, 20000, 50000. Excess observations are redistributed where capacity remains.
- `n_reference`, `n_mc_repetitions`, `aumvc_alpha_grid`: 100000 reference points, one repetition, and mass levels from 0.9 to 0.999 with spacing 0.0001.
- `detectors`: OCSVM (`nu = 0.5`, `gamma = 1 / detector_dim`), LOF (`k = 20`), and Isolation Forest (100 trees, subsample size at most 256).
- `minimum_hit_count`, `maximum_relative_mc_se`: 10 and 0.10 for the reliability count.
- `confidence_level`: 0.95 for the paired Monte Carlo confidence interval.

The `strict` comparison uses AUMVC directly; `uncertainty_aware` excludes pairs whose paired confidence interval contains zero or has non-finite bounds.

## 4. Output variables

The CSV contains three detector rows and two comparison rows per dataset. Empty cells correspond to variables not applicable to that row type.

**Detector rows:**

- `AUMVC`, `AUMVC_normalized`: mean raw and box-normalized AUMVC, with standard deviations across runs.
- `AUMVC_normalized_MC_SE`, `AUMVC_relative_MC_SE`: mean Monte Carlo SE and mean relative Monte Carlo SE of normalized AUMVC.
- `minimum_hit_count`: minimum reference hit count across mass levels and runs.
- `reliable_runs`: number of runs passing the hit-count and relative SE thresholds; not used to filter the ranking comparisons.
- `ROC_AUC`, `PR_AUC`: mean label-based criteria with standard deviations across runs.

**Comparison rows:**

- `comparison`: `strict` or `uncertainty_aware`.
- `metric`: `ROC/PR consensus`.
- `matching_pairs`: number of compared pairs with matching AUMVC and ROC/PR preferences.
- `compared_pairs`: number of pairs eligible for the comparison.
- `total_pairs`: three possible detector pairs per run.
- `percentage`: `100 * matching_pairs / compared_pairs`.

The `TOTAL` rows for real data sum pair counts across datasets before calculating the percentage.
