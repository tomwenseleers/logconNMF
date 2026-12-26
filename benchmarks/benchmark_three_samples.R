# Reproduce the three-sample tests on unequal scan grids.
# Simulation and per-sample spectral matching are outside the timed interval.
library(logconNMF)
unit_rows <- function(x) x / pmax(sqrt(rowSums(x^2)), .Machine$double.xmin)
measure <- function(presence) {
  sim <- simulateGCMSSamples(samples = 3L, n = c(580L, 600L, 620L), k = 26L,
    preset = "time_area_acid", presence = presence, seed = 811)
  samples <- lapply(sim$samples, function(s) list(
    y = s$Y, time = s$time, edges = s$edges, exposure = s$raw_exposure,
    sample_id = s$sample_id, X = convMatrix(dnorm(-8:8, sd = 1.6), nrow(s$Y)),
    background = splines::bs(s$time, df = 4L, intercept = TRUE),
    small_width = 2 * sqrt(2 * log(100)) * 1.6 * median(diff(s$time))))
  seconds <- system.time(fit <- logconNMF(samples, family = poisson("identity"),
    ncores = 8L, control = list(initial = list(profile_cycles = 4L, fusion_passes = 2L))))[["elapsed"]]
  cosines <- tcrossprod(unit_rows(as.matrix(fit$P)), unit_rows(as.matrix(sim$P)))
  best <- max.col(cosines, ties.method = "first")
  valid <- cosines[cbind(seq_along(best), best)] >= .9
  present <- is.finite(fit$areas) & fit$areas > 0
  stopifnot(nrow(present) == length(samples), ncol(present) == length(best))
  hits <- vapply(seq_along(samples), function(i) {
    id <- unique(best[valid & present[i, ]])
    sum(sim$present[id, i])
  }, 0)
  TP <- sum(hits)
  data.frame(presence, true_rank = sum(rowSums(sim$present) > 0),
    estimated_rank = fit$rank, n_true = sum(sim$present), TP,
    FP = sum(present) - TP, FN = sum(sim$present) - TP, seconds, GIC = as.numeric(GIC(fit)))
}
result <- do.call(rbind, lapply(c(1, .5), measure))
print(result)
write.csv(result, "benchmarks/results/three_samples.csv", row.names = FALSE)
