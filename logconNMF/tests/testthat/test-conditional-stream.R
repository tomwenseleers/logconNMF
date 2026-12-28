test_that("the automatic policy reserves space beyond the rectangular arrays", {
  old <- options(logconNMF.storage = "auto", logconNMF.memory_MiB = NULL,
                 logconNMF.stripe_MiB = NULL, logconNMF.profile_MiB = NULL)
  on.exit(options(old))
  parts <- rep(list(list(time = seq_len(10000L))), 1000)
  large <- cc_storage_plan(parts, 550L, available = 38 * 1024^3)
  expect_equal(large$array_bytes, 44e9)
  expect_identical(large$mode, "recompute")
  expect_equal(large$stripe_MiB, 4096)
  expect_identical(cc_storage_plan(parts[1:100], 550L, 38 * 1024^3)$mode, "cache")
  expect_identical(cc_storage_plan(parts[1:100], 550L, NA_real_)$mode, "recompute")
  options(logconNMF.memory_MiB = 256)
  plan <- cc_storage_plan(parts[1:16], 550L, 38 * 1024^3)
  expect_identical(plan$mode, "recompute")
  expect_lte(plan$profile_MiB, 256*.15)
  expect_lte(plan$stripe_MiB, 256*.15)
  options(logconNMF.storage = "cache")
  expect_identical(cc_storage_plan(parts, 550L, 1024)$mode, "cache")
  options(logconNMF.storage = "recompute")
  expect_identical(cc_storage_plan(parts[1], 550L, 38 * 1024^3)$mode, "recompute")
  options(logconNMF.memory_MiB = -1)
  expect_error(cc_storage_plan(parts, 550L), "memory_MiB")
  options(logconNMF.storage = "invalid")
  expect_error(cc_storage_plan(parts, 550L), "logconNMF.storage")
})

test_that("reconstruction includes fixed neighbours on sparse and dense bases", {
  d <- tempfile()
  dir.create(d)
  d <- normalizePath(d, winslash = "/")
  on.exit({disk_close_scratch(d); unlink(d, recursive = TRUE)})
  t <- seq_len(181L)
  p <- rbind(c(.7,.3,0), c(0,.1,.9))
  h <- cbind(ifelse(abs(t-64)<8, 240*exp(-.10*(t-64)^2), 0),
             ifelse(abs(t-68)<7, 480*exp(-.16*(t-68)^2), 0))
  alpha <- matrix(seq(2, 4, length.out = 90L), 30L)
  basis <- unclass(splines::bs(t, df = 30L, intercept = TRUE))
  bg <- basis %*% alpha + 1e-8
  mu <- bg + h %*% p
  x <- list2env(list(h = profiles_from(h), z = basis, alpha = alpha, directory = d,
    t = as.double(t), warp = as.double(t), phi = 1, width = 6, threads = 1L))
  bind_matrix(x, "y", mu)
  z <- list2env(list(p = p, data = list(x), bands = rbind(c(56,72), c(62,74)),
    price = 3, threads = 1L, storage = list(mode = "recompute")))
  if (isTRUE(attr(x$y$ptr, "mapped"))) {
    cached <- new_disk(mu, directory = d)
    views <- list(list(x$h$ptr, x$y$ptr, cached$ptr, x$phi))
  }
  files <- list.files(d)
  cc_bind_predictions(x, NULL, z)
  rows <- c(179, 2, 63, 128, 64, 64, 65)
  cols <- c(2, 1, 3, 2)
  for (b in list(basis, as(basis, "dgCMatrix"))) {
    x$z <- b
    expect_equal(as.matrix(x$bg), bg, ignore_attr = TRUE)
    expect_equal(as.matrix(x$mu), mu, ignore_attr = TRUE)
    expect_equal(x$mu[rows, cols], mu[rows, cols], ignore_attr = TRUE)
    expect_equal(x$mu[60:71, cols], mu[60:71, cols], ignore_attr = TRUE)
    expect_equal(dim(x$mu[integer(), cols, drop = FALSE]), c(0L, 4L))
    expect_equal(cc_D(z$data), 0, tolerance = 1e-7)
    if (exists("views", inherits = FALSE)) {
      rebuilt <- list(list(x$h$ptr, x$y$ptr, x, x$phi))
      for (cost in c(0, 3, 1e5))
        expect_identical(mapped_excludes_fusion(rebuilt, p, 1L, 2L, 3:1, cost),
                         mapped_excludes_fusion(views, p, 1L, 2L, 3:1, cost))
    }
    a <- cc_region_state(z, 1L)
    part <- a$data[[1L]]
    expect_equal(as.matrix(part$mu), mu, ignore_attr = TRUE)
    expect_equal(as.matrix(part$bg), bg + h[,2,drop = FALSE] %*% p[2,,drop = FALSE],
                 ignore_attr = TRUE)
    a$p <- a$p*.75
    expect_equal(as.matrix(part$mu), mu - .25*(h[,1,drop = FALSE] %*% p[1,,drop = FALSE]),
                 ignore_attr = TRUE)
    expect_equal(as.matrix(x$mu), mu, ignore_attr = TRUE)
    expect_equal(list.files(d), files)
  }
})

test_that("a low memory allowance changes storage without changing peaks or scores", {
  old <- options(logconNMF.storage = "cache", logconNMF.memory_MiB = .10,
                 logconNMF.stripe_MiB = .03, logconNMF.profile_MiB = .1)
  on.exit(options(old))
  t <- seq_len(160L)
  s <- cbind(diag(c(11000,9500,12000)), matrix(550,3L,5L))
  profiles <- lapply(1:4, function(i) {
    h <- exp(-.5 * (outer(t, c(32, 90, 146)+i-2, "-")/(2+i/5))^2)
    if (i == 2L) h[,2L] <- 0
    h
  })
  samples <- lapply(profiles, function(h) list(y = round(3 + h %*% s), time = t))
  paths <- c(tempfile(), tempfile())
  on.exit(unlink(paths, recursive = TRUE), add = TRUE)
  run <- function(path) logconNMF(samples, family = poisson("identity"), precluster = FALSE,
    ncores = 1L, path = path, objective.trace = TRUE, truth.profiles = profiles)
  a <- run(paths[1L])
  options(logconNMF.storage = "auto")
  b <- run(paths[2L])
  expect_identical(a$storage$mode, "cache")
  expect_identical(b$storage$mode, "recompute")
  expect_equal(dim(a$P), c(3L, ncol(s)))
  expect_identical(is.na(b$areas), is.na(a$areas))
  expect_equal(b$areas, a$areas, tolerance = 1e-7)
  expect_equal(b$P, a$P, tolerance = 1e-7)
  expect_equal(as.numeric(GIC(b)), as.numeric(GIC(a)), tolerance = 1e-7)
  expect_equal(gicGap(b)$reference_gic, gicGap(a)$reference_gic, tolerance = 1e-7)
  expect_true(all(diff(b$history$objective) <= 1e-5))
})
