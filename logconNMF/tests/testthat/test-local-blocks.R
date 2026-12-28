test_that("a local sweep preserves conditional means and leaves the proposal unchanged", {
  t <- seq_len(22)
  h <- cbind(round(2200 * dnorm(t, 7, 1.8)), round(3400 * dnorm(t, 12, 2)))
  p <- rbind(c(.7, .3, 0), c(0, .4, .6))
  off <- matrix(2.5, length(t), 3)
  m <- off + h %*% p
  b <- list(y = round(m), t = t, off = off, phi = 3)
  input <- serialize(list(b, h, p, m), NULL)
  z <- cc_coordinate_profiles(b, h, p, m, price = 3, ord = 1L)
  u <- cc_local_profile(t, b$y[, 1:2], off[, 1:2] +
    tcrossprod(h[, 2], p[2, 1:2]), p[1, 1:2], h[, 1], 3, 3)
  expect_equal(z$v[, 1], u)
  expect_equal(z$v[, 2], h[, 2])
  expect_equal(z$m, off + z$v %*% p)
  # A component can be absent from an injection. Only positive rows
  # contribute to its update, each divided by the sample dispersion.
  blocks <- list(b, within(b, phi <- 1))
  profiles <- list(h[, 1, drop = FALSE], h[, 2, drop = FALSE])
  q <- p[1, , drop = FALSE]
  means <- lapply(profiles, function(x) off + x %*% q)
  update <- cc_local_spectra(blocks, profiles, q, means, 3)
  i <- h[, 1] > 0
  j <- h[, 2] > 0
  expected <- cc_local_spectrum(rbind(b$y[i, ]/3, b$y[j, ]),
    rbind(off[i, ]/3, off[j, ]), c(h[i, 1]/3, h[j, 2]), q[1, ], 3)
  expect_equal(update$p[1, ], expected/sum(expected))
  for (s in 1:2) {
    expect_equal(update$v[[s]], profiles[[s]] * sum(expected))
    expect_equal(update$m[[s]], off + update$v[[s]] %*% update$p)
  }
  blank <- cc_local_spectra(list(b), list(h * 0), p, list(off), 3)
  expect_equal(blank$p, p * 0)
  expect_identical(serialize(list(b, h, p, m), NULL), input)
  expect_error(cc_coordinate_profiles(b, h, p, m, 3, ord = 3L), "index")
  expect_error(cc_local_spectra(list(b), list(h), p, list(m[,1:2]), 3), "Incompatible")
})
