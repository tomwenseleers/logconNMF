test_that("native interval and spectrum proposals agree with the conditional likelihood", {
  t <- seq_len(31L)
  p <- rbind(c(.8, .2, 0), c(0, .3, .7))
  h <- 1500 * exp(-.5 * (outer(t, c(12, 21), "-")/4)^2)
  h[h < 20] <- 0
  # The first column extends too far and has an incorrect ion ratio.
  truth <- h
  truth[t < 8 | t > 16, 1] <- 0
  q <- p
  q[1, ] <- c(.25, .75, 0)
  make <- function(scale) {
    b <- matrix(4, nrow(h), ncol(p))
    x <- list2env(list(t = t, h = h * scale, bg = b, phi = 1.5, warp = t,
                       y = round(b + scale * truth %*% q),
                       mu = b + scale * h %*% p), parent = emptyenv())
    disk_fixture(x)
  }
  sets <- list(make(1), make(.55))
  price <- 7
  a <- disk_spectral_offers(sets, p, 1:2, price, 1L)
  expect_identical(a, disk_spectral_offers(sets, p, 1:2, price, 2L))
  expect_true(length(a) > 0L)
  for (trial in a) {
    x <- sets[[trial$si]]
    b <- cc_local_window(x, p, trial$k, 1:3, trial$si, TRUE)
    heights <- as.numeric(b$h)
    s <- cc_local_spectrum(b$y/x$phi, b$off/x$phi, heights/x$phi, p[trial$k, ], price)
    gain <- cc_diff(b$y, b$old, b$off + tcrossprod(heights, s), x$phi) -
      price * (sum(s > 0) - 1L)
    expect_equal(trial$q * trial$ratio, s, tolerance = 1e-10)
    expect_equal(trial$gain, gain, tolerance = 1e-9)
  }
  reference <- list(make(1), make(.55))
  # Exhaustive interval scan at fixed heights. This is quadratic instead
  # of the prefix-sum implementation in the package.
  count <- 0L
  for (x in reference) for (k in 1:2) {
    j <- which(p[k, ] > 0)
    b <- cc_local_window(x, p, k, j, 1L, TRUE)
    v <- as.numeric(b$h)
    n <- length(v)
    u <- p[k, j]
    g <- tcrossprod(v, u)
    gain <- rowSums(b$y * log1p(g/b$off) - g)
    ends <- which(upper.tri(matrix(0, n, n), diag = TRUE), arr.ind = TRUE)
    best <- which.max(apply(ends, 1, function(ab) sum(gain[ab[1]:ab[2]])))
    use <- ends[best, 1]:ends[best, 2]
    if (length(use) == n) next
    next_h <- numeric(n)
    next_h[use] <- cc_local_profile(b$t[use], b$y[use, , drop = FALSE],
                                    b$off[use, , drop = FALSE], u, v[use], x$phi, price)
    mu <- b$off + tcrossprod(next_h, u)
    df <- cc_matrix_faces(b$t, matrix(next_h), TRUE) - cc_matrix_faces(b$t, b$h, TRUE)
    if (any(next_h > 0) && cc_diff(b$y, mu, b$old, x$phi) + price * df < -1e-5) {
      count <- count + 1L
      cc_set_h(x, b$r, k, next_h)
      cc_set_mu(x, b$r, j, mu)
    }
  }
  expect_gt(count, 0L)
  expect_equal(disk_refit_intervals(sets, p, price, 2L), count)
  for (i in seq_along(sets)) {
    x <- sets[[i]]
    expect_equal(as_sparse(x$h), as_sparse(reference[[i]]$h))
    expect_equal(as.matrix(x$mu), as.matrix(reference[[i]]$mu))
    expect_equal(as.matrix(x$mu), as.matrix(as_sparse(x$h) %*% p + as.matrix(x$bg)))
  }
})

test_that("batch counts use shared selection and respect explicit alignment and solver options", {
  n <- 110L
  X <- convMatrix(convKernel("gaussian", 21L, list(sigma = 2)), n)
  t <- seq_len(n)
  samples <- lapply(0:2, function(shift) {
    h <- cbind(2500*exp(-.5*((t-25-shift)/3)^2), 1500*exp(-.5*((t-80-shift)/4)^2))
    p <- rbind(c(.5, .35, .15, 0), c(0, .1, .15, .75))
    list(y = round(4 + h %*% p), time = t, X = X)
  })
  run <- function(align, initial = list()) {
    logconNMF(samples, precluster = FALSE, ncores = 1L, dispersion = 2,
              family = quasipoisson("identity"), align = align, objective.trace = TRUE,
              control = list(alignment_window = 4, initial = initial, penalty_search = TRUE))
  }
  z <- run(TRUE)
  expect_identical(z$control$initial$initial_solver$solver, "autoSelect")
  expect_identical(z$rank, 2L)
  expect_true(all(z$initial_selection$candidates >= 2L))
  expect_false(anyNA(z$initial_selection$staged_background))
  expect_identical(z$alignment$method, "batch_landmarks")
  expect_true("profile intervals" %in% names(z$refinement$batch_moves))
  for (i in seq_along(samples)) {
    map <- z$alignment$maps[[i]]$evaluate
    expect_true(all(diff(map(t)) > 0))
    expect_lte(max(abs(map(t) - t)), 4 + 1e-10)
    expect_equal(sampleNMF(z, i)$time, t)
  }
  expect_equal(tail(z$objective_trace$objective, 1L), z$conditional_objective$objective)
  expect_true(all(diff(z$objective_trace$objective) <= 1e-5))
  fixed <- run(FALSE, list(initial_solver = list(solver = "eigen")))
  expect_identical(fixed$control$initial$initial_solver$solver, "eigen")
  expect_true(all(is.na(fixed$initial_selection$staged_background)))
  expect_identical(fixed$alignment$method, "none")
  for (m in fixed$alignment$maps) expect_equal(m$evaluate(t), t)
})

test_that("a short count series with zero background starts with a feasible mean", {
  # Exercise the small-design GLM path in the two-channel help example.
  X <- convMatrix(convKernel("gaussian", 9L), 50L)
  signal <- cbind(700 * X[, 16L] + 350 * X[, 35L],
                  150 * X[, 16L] + 500 * X[, 35L])
  set.seed(12)
  for (m in 2:1) {
    samples <- lapply(c(1, 1.4), function(a) {
      y <- matrix(rpois(50L * m, a * signal[, seq_len(m)]), 50L)
      list(y = y, time = seq_len(50L), X = X)
    })
    fit <- logconNMF(samples, ncores = 1L, objective.trace = TRUE)
    expect_equal(fit$rank, 2L)
    expect_equal(fit$L, 4L)
    expect_true(all(diff(fit$objective_trace$objective) <= 1e-5))
    for (p in fit$paths) expect_true(all(readRDS(p)$alpha >= 0))
  }
})

test_that("a donor fit restores the end of a long tail and retains a distinct singleton", {
  t <- seq_len(40L)
  h <- 2000 * exp(-abs(t - 18)/4) * (t >= 12 & t <= 28)
  long <- 4000 * exp(-abs(t - 5)/6) * (t <= 28)
  fixture <- function(rare) {
    p <- rbind(diag(4)[1:3, ], if (rare) c(.52, .38, .04, .06) else c(.58, .36, .06, 0))
    bg <- matrix(3, length(t), 4L)
    part <- function(u, truth = u) {
      disk_fixture(list2env(list(t = t, h = u, bg = bg, phi = 1, warp = t,
         y = round(bg + truth %*% p), mu = bg + u %*% p), parent = emptyenv()))
    }
    donor <- cbind(.58 * h, .36 * h, long, 0)
    prior <- cbind(0, 0, long * (t <= 12), h)
    samples <- list(part(donor), part(2 * donor), part(prior, if (rare) prior else donor))
    z <- list2env(list(data = samples, p = p, price = 7), parent = emptyenv())
    z$bands <- cc_aligned_ranges(z, FALSE)
    z
  }
  z <- fixture(FALSE)
  x <- z$data[[3]]
  cost <- function() cc_dimension(z$data, z$p, cc_D(z$data), z$price)$objective
  before <- cost()
  # The first two spectra alone cannot account for the third ion.
  expect_gt(cc_exchange_trial(z, 3L, 4L, 1:2)$cost, 2 * z$price)
  expect_identical(cc_reassign_singletons(z), 1L)
  expect_lt(cost(), before)
  expect_equal(nrow(z$p), 3L)
  expect_true(all(cc_column_mass(x$h) > 0))
  expect_gt(x$h[18L, 3L], 0)
  expect_equal(as.matrix(x$mu), as.matrix(x$bg) + as.matrix(as_sparse(x$h)) %*% z$p)
  z <- fixture(TRUE)
  before <- cost()
  expect_identical(cc_reassign_singletons(z), 0L)
  expect_equal(cost(), before)
  expect_equal(nrow(z$p), 4L)
})
