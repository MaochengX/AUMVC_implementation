source("experiments/aim4/lof_tune.R")

run_lof_extended <- function(settings = AIM4B_SETTINGS) {
  settings$datasets <- "ecg5000"
  grid <- sort(unique(c(LOF_K_GRID, 50L, 60L, 80L)))
  if (!identical(grid, c(2L, 3L, 5L, 7L, 10L, 12L, 15L, 17L,
                         20L, 25L, 30L, 40L, 50L, 60L, 80L)))
    stop("Unexpected extended LOF grid.")
  run_aim4b("lof_extended", settings, score_lof_grid,
            grid, LOF_DEFAULT_K, min(grid))
}

if (sys.nframe() == 0L) run_lof_extended()
