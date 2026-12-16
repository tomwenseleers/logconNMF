test_that("single-sample fits restore the caller's matrix product setting", {
  old <- options(matprod = "blas")
  on.exit(options(old), add = TRUE)
  set.seed(1216)
  X <- convMatrix(convKernel("gaussian", 9L, list(sigma = 1)), 60L)
  mu <- as.matrix(X[, c(15L,42L)] %*% rbind(c(8000,4000,2000), c(1000,3000,6000))) + 5
  Y <- matrix(rpois(length(mu), mu), nrow(mu))
  fit <- function() logconNMF(Y, X, family = quasipoisson("identity"),
    dispersion = 2, correlation = "none", background = matrix(1, nrow(Y), 1L), ncores = 1L)
  a <- fit()
  expect_identical(getOption("matprod"), "blas")
  expect_error(splogconNMF(X, Y, correlation = "invalid", ncores = 1L))
  expect_identical(getOption("matprod"), "blas")
  options(matprod = "internal")
  b <- fit()
  expect_identical(getOption("matprod"), "internal")
  expect_identical(a$H, b$H)
  expect_identical(a$S, b$S)
})

test_that("registration uses the original ions if grouping erases all angles", {
  # Both groups are requested. The reserved unknown group has no observed ions.
  ref <- rbind(c(8,4,2,1,3), c(1,3,6,4,2))
  axis <- as.character(40:44)
  groups <- channelGroups(ref, 2L, axis, ncores = 1L)
  paths <- c(tempfile(), tempfile())
  on.exit(unlink(paths), add = TRUE)
  saveRDS(list(S = ref), paths[1L])
  saveRDS(list(S = ref[2:1,] * c(2,3)), paths[2L])
  parts <- lapply(1:2, function(i) {
    t <- if (i == 1L) c(1,1.3) else c(1.32,1.02)
    list(start_file=paths[i], n=2L, anchors=data.frame(anchor=t, area=c(18,16)))
  })
  for (method in c("cosine", "hellinger")) {
    maps <- sinmf_store_alignment(parts, rep(list(list(edges=c(0,2))), 2L),
                                  groups, axis, method, TRUE, 0.5)
    expect_identical(maps$anchors[[2L]]$sample, 1:2)
    expect_identical(maps$anchors[[2L]]$reference, 2:1)
    expect_equal(maps$maps[[2L]]$evaluate(1.02), 1, tolerance=1e-12)
  }
})

test_that("angular distances have exact single-channel ties and ignore empty spectra", {
  x <- cbind(c(18103.69,15934.68,0), 0)
  y <- cbind(c(18177.49,15976.36,0), 0)
  for (h in c(TRUE,FALSE)) {
    a <- slcn_anchor_matches(x,y,1:3,1:3,2,h)
    expect_identical(a$sample,1L)
    expect_identical(a$reference,1L)
    expect_identical(a$distance,0)
    x1 <- c(1,3,5)
    y1 <- c(2,1,7)
    d <- if (h) sqrt(1-sum(sqrt(x1/sum(x1)*y1/sum(y1)))) else
      1-sum(x1*y1)/sqrt(sum(x1^2)*sum(y1^2))
    expect_equal(slcn_anchor_matches(rbind(x1),rbind(y1),1,1,0,h)$distance,d,
                 tolerance=1e-12)
  }
})
