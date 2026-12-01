source("experiments/aim4/reproduction.R")

run_boston_seed_stability <- function(
    seeds = seq(from = REPRODUCTION_SETTINGS$seed, by = 1L,
                length.out = as.integer(Sys.getenv("BOSTON_SEED_RUNS", "5"))),
    settings = REPRODUCTION_SETTINGS) {
  if (length(seeds) < 3L || anyNA(seeds) || anyDuplicated(seeds))
    stop("Use at least three distinct seeds.", call. = FALSE)
  x <- reproduction_boston()
  rows <- lapply(seeds, function(seed) {
    splits <- reproduction_splits(nrow(x), settings$boston_models,
                                  settings$train_fraction, seed + 1L)
    reference <- reproduction_reference(x, settings$n_mc, seed + 2L)
    fitted <- reproduction_tune(x, settings$sigma_boston, splits, reference,
                                settings$mass_grid, settings$nu,
                                settings$solver_tolerance,
                                settings$boston_calibration_tolerance)
    tab <- fitted$table
    if (!isTRUE(tab$valid_calibration[tab$selected]))
      stop("Selected candidate failed calibration at seed ", seed)
    data.frame(seed = seed, selected_sigma = tab$sigma[tab$selected],
               selected_mv_area = tab$mv_area[tab$selected],
               next_valid_sigma = {
                 good <- tab[tab$valid_calibration, , drop = FALSE]
                 good <- good[order(good$mv_area, good$sigma), , drop = FALSE]
                 good$sigma[min(2L, nrow(good))]
               },
               n_valid = sum(tab$valid_calibration),
               n_candidates = nrow(tab))
  })
  output <- file.path(settings$output, "boston")
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  result <- do.call(rbind, rows)
  utils::write.csv(result, file.path(output, "seed_stability.csv"), row.names = FALSE)
  invisible(result)
}

if (sys.nframe() == 0L) run_boston_seed_stability()
