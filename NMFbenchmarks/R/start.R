nmfBenchmarkStart <- function(rank, samples = 1:16) {
  path <- if (identical(as.integer(samples), 1:16)) "multiset-psf.rds" else
    if (identical(samples, 2L) || identical(samples, 2)) "single-002-psf.rds" else
      stop("The packaged PSF starts are for the full window batch or sample 002 alone.")
  z <- readRDS(system.file("extdata", path, package = "NMFbenchmarks", mustWork = TRUE))
  r <- whole_number(rank, "rank")
  if (r > nrow(z$S)) stop("The requested rank exceeds the saved PSF dictionary.")
  strength <- Reduce("+", lapply(z$H, colSums))
  u <- unit_rows(z$S)
  keep <- integer()
  for (i in seq_len(r)) {
    score <- strength * rowSums(u^2)
    score[keep] <- -Inf
    j <- which.max(score)
    if (score[j] <= 0) stop("The dictionary has insufficient distinct spectra.")
    keep <- c(keep, j)
    v <- u[j, ] / sqrt(sum(u[j, ]^2))
    u <- u - tcrossprod(drop(u %*% v), v)
  }
  list(start = list(S = z$S[keep, , drop = FALSE],
                    H = lapply(z$H, function(h) h[, keep, drop = FALSE])),
       background = if (is.null(z$basis)) z$B else
         lapply(z$basis, function(b) pmax(b$u %*% b$v, 0)))
}
