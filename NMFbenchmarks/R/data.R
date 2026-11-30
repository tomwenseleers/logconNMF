matrices <- function(x) {
  if (is.matrix(x)) x <- list(x)
  if (!is.list(x) || !length(x) || !all(vapply(x, function(a)
      is.matrix(a) && is.numeric(a) && min(dim(a)) > 0L && all(is.finite(a)), TRUE)))
    stop("Supply one finite numeric scan-by-channel matrix or a list of them.")
  if (length(unique(vapply(x, ncol, 0L))) != 1L)
    stop("All samples must use the same ordered channels.")
  labs <- lapply(x, colnames)
  if (!all(vapply(labs, identical, TRUE, labs[[1L]])))
    stop("Channel names and their order must agree across samples.")
  x
}

whole_number <- function(x, name, minimum = 1L) {
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x < minimum ||
      x > .Machine$integer.max || x != floor(x)) stop("Invalid ", name, ".")
  as.integer(x)
}

nmfBenchmarkWindow <- function(samples = 1:16) {
  d <- readRDS(system.file("extdata", "window.rds", package = "NMFbenchmarks",
                           mustWork = TRUE))
  if (!is.numeric(samples) || !length(samples) || anyNA(samples) ||
      any(samples != floor(samples)) || any(!samples %in% seq_along(d$Y)) ||
      anyDuplicated(samples)) stop("Choose distinct sample numbers from 1 to 16.")
  d$Y <- d$Y[samples]
  d$time <- d$time[samples]
  for (key in c("truth", "edges")) {
    h <- d[[key]]$H[samples]
    names(h) <- names(d$Y)
    keep <- Reduce("+", lapply(h, colSums)) > 0
    d[[key]]$H <- lapply(h, function(a) a[, keep, drop = FALSE])
    d[[key]]$S <- d[[key]]$S[keep, , drop = FALSE]
    d[[key]]$id <- d[[key]]$id[keep]
  }
  d
}
