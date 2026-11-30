# Rscript full-deadline.R matrix.rds fresh-output-directory
# matrix.rds contains the complete 10000 x 550 observed matrix from sample 002.
library(NMFbenchmarks)
args <- commandArgs(TRUE)
if (length(args) == 4L && args[1L] == "--worker") {
  y <- readRDS(args[2L])
  method <- args[4L]
  path <- function(n) file.path(args[3L], paste(method, n, sep="-"))
  stopifnot(is.matrix(y), identical(dim(y), c(10000L, 550L)))
  bins <- cut(seq_len(nrow(y)), 100L, labels = FALSE)
  tic <- rowSums(y)
  j <- vapply(split(seq_len(nrow(y)), bins), function(i) i[which.max(tic[i])], 1L)
  spectra <- y[j, , drop = FALSE]
  stopifnot(all(rowSums(spectra) > 0))
  spectra <- spectra / rowSums(spectra)
  writeLines(as.character(Sys.time()), path("entered"))
  fit <- nmfBenchmark(y, method, rank=100L, start=list(S=spectra),
                      unimodal=TRUE, threads=4L, timeout=600)
  saveRDS(fit$elapsed_s, path("completed.rds"))
} else {
  stopifnot(length(args) == 2L, requireNamespace("processx", quietly = TRUE))
  if (!dir.create(args[2L])) stop("Choose a fresh output directory.")
  script <- system.file("benchmarks/full-deadline.R", package="NMFbenchmarks", mustWork=TRUE)
  for (method in c("ALS", "MCR-ALS")) {
    path <- function(n) file.path(args[2L], paste(method, n, sep="-"))
    child <- processx::process$new(file.path(R.home("bin"), "Rscript"),
      c(script, "--worker", args, method), cleanup_tree=TRUE,
      stdout=path("stdout.txt"), stderr=path("stderr.txt"))
    begin <- proc.time()[["elapsed"]]
    while (!file.exists(path("entered")) && child$is_alive() && proc.time()[["elapsed"]]-begin < 120)
      Sys.sleep(.1)
    if (!file.exists(path("entered"))) { child$kill_tree(); stop("Input preparation failed for ",method) }
    begin <- proc.time()[["elapsed"]]
    child$wait(timeout=60000L)
    exceeded <- child$is_alive()
    elapsed <- proc.time()[["elapsed"]]-begin
    if (exceeded) child$kill_tree()
    if (!exceeded && !file.exists(path("completed.rds"))) stop("Solver failed before deadline. See logs.")
    utils::write.csv(data.frame(method, scans=10000L, ions=550L, rank=100L,
      deadline_s=60L, observed_s=elapsed, completed=!exceeded), path("timing.csv"), row.names=FALSE)
  }
}
