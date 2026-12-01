# Aim 1 — AUMVC validation

Aim 1 checks the R implementation of AUMVC using simple low-dimensional examples and an independent Python reference. Run the following commands from the repository root.

The experimental results and their interpretation are available in [Aim 1 Results](aim1_results.pdf).

## 1. One-cluster example

```bash
Rscript experiments/aim1/one_cluster.R
```

Evaluates AUMVC on a 2D one-cluster dataset with two generated anomalies. Prints raw `AUMVC` and its Monte Carlo standard error (`MC_SE`).

## 2. Two-cluster example

```bash
Rscript experiments/aim1/two_clusters.R
```

Evaluates AUMVC on a 2D two-cluster dataset and checks the consistency of the normality and anomaly score conventions.

## 3. Python reference validation

Compares the R implementation with **`christian-oleary/emmv` (`emmv==0.0.4`)** using one-cluster, two-cluster, and elliptical Gaussian cases.

Create a virtual environment and install the Python dependencies once from the repository root. Python 3.11 or 3.12 is recommended for the NumPy version range in `requirements.txt`.

macOS/Linux:

```bash
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
Rscript experiments/aim1/python_validation.R
```

Windows (PowerShell):

```powershell
py -3.12 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
Rscript experiments/aim1/python_validation.R
```


## 4. Settings and output variables

The sanity-check settings are in `settings.R`: `seed`, `n_reference` (100000), `n_mc_repetitions` (1), and `aumvc_alpha_grid` (0.9 to 0.999, spacing 0.0001). The sample sizes and Gaussian parameters are in `one_cluster` and `two_clusters`.

The Python validation settings are in `python_validation.R`. The tolerance is `1e-10`.

- `r_aumvc`, `python_aumvc`: raw AUMVC from the two implementations.
- `curve_difference`: maximum absolute MV-curve difference.
- `aumvc_difference`, `normalized_difference`: absolute AUMVC differences before and after box-volume normalization.
- `direction_difference`: maximum absolute difference in MV-curve volumes and raw AUMVC between score orientations.
- `passed`: whether the differences meet the numerical tolerance.

**Outputs:** All three scripts print to the terminal. They do not save result CSVs.
