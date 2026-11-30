benchmarkNMFWindow <- function(samples = 1:16, method = "ALS", rank = "parallel",
                               start = "auto", ...) {
  window <- nmfBenchmarkWindow(samples)
  args <- list(Y = window$Y, method = method, rank = rank, ...)
  if (identical(start, "psf")) {
    if (!is.numeric(rank)) stop("Supply a numeric factor count for the packaged PSF control.")
    args <- c(args, nmfBenchmarkStart(rank, samples))
  } else args$start <- start
  fit <- do.call(nmfBenchmark, args)
  if (fit$status != "ok") return(list(fit = fit))
  c(list(fit = fit), scoreNMFBenchmark(fit, window))
}
