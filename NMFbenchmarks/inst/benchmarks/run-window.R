# Run serially on the original public simulated count matrices.
# Install the optional MATLAB backends once before running the full grid.
library(NMFbenchmarks)
runWindowComparison <- function(methods = c("ALS", "MCR-ALS", "PARAFAC2", "CP"),
                                threads = 4L) {
  rows <- occurrences <- list()
  for (samples in list(2L, 1:16)) for (method in methods) {
    tensor <- method %in% c("PARAFAC2", "CP")
    single <- length(samples) == 1L
    if (single && tensor) next
    arms <- if (tensor) "psf" else c("parallel", "parallel_cor", "given", "psf")
    for (arm in arms) {
      rank <- if (arm %in% c("parallel", "parallel_cor")) arm else
        if (single) 8L else if (arm == "psf") 19L else 15L
      fit <- benchmarkNMFWindow(samples, method, rank,
        start = if (arm == "psf") "psf" else "auto", unimodal = !tensor,
        tolerance = if (arm == "psf" && method == "ALS") 1e-5 else NULL,
        threads = threads, seed = 1L)
      id <- paste(length(samples), method, arm, sep = "_")
      rows[[id]] <- data.frame(samples = length(samples), method, arm,
        fit$summary, solver_s = fit$fit$solver_s, elapsed_s = fit$fit$elapsed_s)
      occurrences[[id]] <- data.frame(samples = length(samples), method, arm,
                                      fit$occurrences)
    }
  }
  list(summary = do.call(rbind, rows), occurrences = occurrences)
}
