source("experiments/aim3/real_experiment.R")

run_shuttle_reference_boxes <- function(
    n_runs = as.integer(Sys.getenv("AIM3_BOX_RUNS", "10")),
    dimensions = c(2L, 5L), settings = AIM3_SETTINGS) {
  if (length(n_runs) != 1L || is.na(n_runs) || n_runs < 1L)
    stop("Invalid number of runs.")
  dataset <- "shuttle"
  registry <- real_registry()
  loaded <- registry[[dataset]]$load(settings$real[[dataset]]$data_dir)
  records <- vector("list", n_runs * length(dimensions))
  index <- match(dataset, settings$real$datasets)
  counter <- 0L
  for (run in seq_len(n_runs)) {
    seed <- settings$seed + run * 100000L + index * 10000L
    sampled <- registry[[dataset]]$sample(loaded, seed, settings$real[[dataset]])
    settings$split_counts <- real_split_counts(nrow(sampled$x))
    for (q in dimensions) {
      p <- prepare_case_data(
        list(x=sampled$x, labels=sampled$labels, intrinsic_dim=as.integer(q)),
        seed + 50000L, settings)
      emb <- prepare_embedding_data(p, "mds", settings)
      reference <- make_experiment_reference(emb$reference,seed + 50000L + 4000L,settings)
      lo <- reference$box$lower
      hi <- reference$box$upper
      iqr <- apply(emb$reference,2L,IQR)
      counter <- counter + 1L
      records[[counter]] <- data.frame(dataset=dataset,run=run,q=q,
        coordinate=seq_along(lo),lower=lo,upper=hi,width=hi-lo,
        reference_iqr=iqr,width_to_iqr=ifelse(iqr>0,(hi-lo)/iqr,NA_real_))
    }
  }
  path <- file.path("experiments","aim3","interpretation","diagnostics")
  dir.create(path,recursive=TRUE,showWarnings=FALSE)
  output <- do.call(rbind,records)
  utils::write.csv(output,file.path(path,"shuttle_reference_box_scan.csv"),row.names=FALSE)
  invisible(output)
}

if (sys.nframe() == 0L) run_shuttle_reference_boxes()
