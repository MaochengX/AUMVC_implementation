source("experiments/aim4/lof_tune.R")

run_lof_cluster_check <- function(
    n_runs = as.integer(Sys.getenv("LOF_CLUSTER_RUNS", "30")),
    settings = AIM4B_SETTINGS) {
  if (length(n_runs) != 1L || is.na(n_runs) || n_runs < 20L)
    stop("Provide at least 20 paired runs.", call. = FALSE)
  dataset <- "ecg5000"
  ks <- sort(unique(c(LOF_K_GRID, 50L, 60L, 80L)))
  registry <- real_registry()
  loaded <- registry[[dataset]]$load(AIM3_SETTINGS$real[[dataset]]$data_dir)
  rows <- vector("list", n_runs)
  output <- file.path("experiments", "aim4", "lof_cluster_check", dataset)
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  for (run in seq_len(n_runs)) {
    prepared <- prepare_aim4b_case(dataset, run, loaded, registry, settings)
    contaminated <- prepared$detector_train
    clean <- contaminated[prepared$train_labels == 0L, , drop = FALSE]
    if (nrow(clean) <= max(ks)) stop("Not enough normal training points for k=80.")
    scores <- lapply(list(contaminated = contaminated, normal_only = clean),
                     function(train) {
                       models <- lapply(ks, function(k) fit_lof(train, k = k))
                       score_lof_grid_shared(train, prepared$test, models)
                     })
    group <- lapply(names(scores), function(condition) {
      grid <- scores[[condition]]
      data.frame(dataset = dataset, run = run, k = ks,
                 training = condition,
                 n_train = nrow(contaminated),
                 n_train_anomalies = sum(prepared$train_labels == 1L),
                 n_train_used = if (condition == "normal_only") nrow(clean) else nrow(contaminated),
                 test_roc = vapply(seq_along(ks), function(j)
                   roc_auc_score(prepared$test_labels, grid[, j]), numeric(1)),
                 test_pr = vapply(seq_along(ks), function(j)
                   pr_auc_score(prepared$test_labels, grid[, j]), numeric(1)))
    })
    rows[[run]] <- do.call(rbind, group)
    if (run %% 5L == 0L || run == n_runs) {
      utils::write.csv(do.call(rbind, rows[seq_len(run)]),
                       file.path(output, "paired_test_scores.csv"), row.names = FALSE)
    }
  }
  invisible(do.call(rbind, rows))
}

if (sys.nframe() == 0L) run_lof_cluster_check()
