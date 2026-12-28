test_that("triplets own each sample exactly once and respect supplied fits", {
  for (n in c(3L, 4L, 5L, 6L, 16L, 100L, 1000L)) {
    jobs <- triplet_jobs(n)
    expect_true(all(vapply(jobs, function(b)
      length(b$ids) == 3L && all(diff(b$ids) == 1L), TRUE)))
    expect_identical(unlist(lapply(jobs, function(b) b$ids[b$save])), seq_len(n))
  }
  x <- rep(list(list(time = seq_len(30L))), 3L)
  ctl <- list(conditional = TRUE, triplets = TRUE)
  expect_true(triplet_eligible(x, ctl))
  expect_true(triplet_eligible(x[1:2], ctl))
  expect_identical(triplet_jobs(2L), list(list(ids = 1:2, save = 1:2)))
  expect_false(triplet_eligible(x[1], ctl))
  for (key in c("X", "fit", "alternate_design", "weights", "offset")) {
    y <- x
    y[[2L]][[key]] <- 1
    expect_false(triplet_eligible(y, ctl))
  }
  expect_false(triplet_eligible(x, c(ctl, list(initial = list(initial_solver = list(solver = "autoSelect"))))))
  x[[3L]]$time[2L] <- 1.5
  expect_false(triplet_eligible(x, ctl))
  x[[3L]]$time <- 16:45
  expect_false(triplet_eligible(x, ctl))
})

test_that("the three profiles can move, change width or be absent", {
  t <- seq_len(88L)
  background <- array(3, c(88, 4, 3))
  y <- background
  for (s in seq_len(3L)) {
    a <- cbind(exp(-.5*((t-24-s)/(1.5+s/4))^2),
               (s!=2L) * exp(-.5*((t-69+s)/2)^2))
    y[, , s] <- round(3 + a %*% rbind(c(6400, 0, 3800, 100), c(0, 8300, 50, 450)))
  }
  m <- triplet_atoms(y, background, 14L, 3L, 2L, 6, 25)
  expect_true(all(diff(m$objective) <= 1e-6))
  expect_equal(m$error, 0, tolerance = 1e-6)
  expect_equal(colSums(m$C), rep(1, ncol(m$C)))
  expect_equal(apply(m$H, c(2, 3), sum), 1 * (m$S > 0), tolerance = 1e-10)
  first <- which.max(m$C[1, ])
  second <- which.max(m$C[2, ])
  expect_true(first != second)
  expect_true(all(m$S[, first] > 0))
  expect_equal(m$S[2, second], 0)
  expect_true(all(m$S[c(1, 3), second] > 0))
  expect_equal(apply(m$H[, , first], 2L, which.max), 25:27)
  pair <- triplet_atoms(y[, , 1:2], background[, , 1:2], 14L, 3L, 2L, 6, 25)
  expect_true(all(diff(pair$objective) <= 1e-6))
  expect_equal(pair$error, 0, tolerance = 1e-6)
  expect_equal(apply(pair$H, c(2, 3), sum), 1 * (pair$S > 0), tolerance = 1e-10)
  expect_equal(apply(pair$H[, , which.max(pair$C[1, ])], 2L, which.max), 25:26)
  expect_equal(pair$S[2, which.max(pair$C[2, ])], 0)
  for (j in seq_len(ncol(pair$C))) {
    intensity <- sweep(pair$H[, , j], 2L, pair$S[, j], "*")
    expect_equal(pair$apex[j], 1L + (which.max(intensity)-1L) %% nrow(intensity))
  }
  expect_error(triplet_atoms(y[, , 1, drop=FALSE], background[, , 1, drop=FALSE],
                             14L, 3L, 2L, 6, 25), "Invalid doublet")
  empty <- triplet_atoms(background, background, 14L, 3L, 2L, 6, 25)
  expect_equal(ncol(empty$C), 0L)
  expect_error(triplet_atoms(y, background*0, 14L, 3L, 2L, 6, 25), "Invalid doublet")
})

test_that("a joint triplet start restores original channels across core boundaries", {
  t <- seq_len(400L)
  p <- cbind(diag(c(11000,9500,12000,5700,23000,16000,22000)), diag(7)*300, rep(4200,7))
  samples <- lapply(1:4, function(s) {
    z <- vapply(c(34,91,128,201,245,258,355), function(i)
      exp(-.5*((t-i-(s-3)*.65)/(2.2+s/7))^2), numeric(length(t)))
    if (s < 3) z[, 4] <- 0
    list(y = round(3 + z %*% p), time = t)
  })
  seen <- new.env()
  check_files <- function(manifest) {
    seen$count <- nrow(manifest)
    expect_true(all(file.exists(file.path(manifest$directory, "observed.bin"))))
  }
  path <- tempfile()
  on.exit(unlink(path, recursive = TRUE))
  a <- logconNMF(samples, family = poisson("identity"), precluster = 10L,
                 path = path, ncores = 1L, control = list(after_store = check_files),
                 objective.trace = TRUE)
  expect_equal(seen$count, 4L)
  expect_null(a$control$after_store)
  expect_true(all(a$initial_selection$method == "triplet"))
  expect_identical(a$initial_selection$triplet_start, c(1L,1L,1L,2L))
  expect_equal(dim(a$P), c(7L, ncol(p)))
  expect_equal(rowSums(!is.na(a$areas)), setNames(c(6,6,7,7), rownames(a$areas)))
  expect_true(all(diff(a$history$objective) < 1e-4))
  expect_error(logconNMF(samples, control = list(triplets = NA)), "triplets")
})

test_that("the file backend never owns a borrowed observation checkpoint", {
  d <- tempfile()
  dir.create(d)
  d <- normalizePath(d, winslash = "/")
  obs <- tempfile(fileext = ".bin")
  on.exit({disk_close_scratch(d); unlink(d, recursive = TRUE); unlink(obs)})
  a <- matrix(as.double(1:91), 13, 7)
  sinmf_write_matrix_file(a, obs)
  x <- observed_disk(obs, a, d, stream = TRUE)
  if (isTRUE(attr(x$ptr, "mapped"))) expect_true(isTRUE(attr(x$ptr, "streamed")))
  expect_identical(disk_stripe(x$ptr, 3L, 2L), a[, 3:4])
  expect_identical(as.matrix(x), a)
  expect_identical(x[c(2L, 7L), c(3L, 5L)], a[c(2L, 7L), c(3L, 5L)])
  if (isTRUE(attr(x$ptr, "mapped")))
    expect_error(disk_store_stripe(x$ptr, 1L, a), "observation")
  disk_close_scratch(d)
  expect_identical(sinmf_read_matrix_file(obs, 13L, 7L), a)
  expect_length(list.files(d), 0L)
})

test_that("sparse and dense background coordinates give the same conditional update", {
  n <- 177L
  tt <- seq_len(n)
  Z <- unclass(splines::bs(tt, df = 30L, intercept = TRUE))
  h <- matrix(170*exp(-.5*((tt-91)/5)^2), n, 1L)
  h[h < 1e-5] <- 0
  b <- matrix(seq(2, 5, length.out = 90L), 30L)
  p0 <- matrix(c(.4,.1,.5),1L)
  y <- round(Z %*% b + h %*% p0)
  run <- function(z) {
    p <- p0 + 0
    ptr <- profiles_from(h)
    a <- list2env(list(t = tt, warp = tt, phi = 1.2, width = 4,
      ptr = ptr$ptr, z = z, y = y, bg = Z %*% (b*1.1) + 1e-8, alpha = b*1.1))
    a$mu <- a$bg + h %*% p
    gain <- span_spectral_stripe(list(a), p, 1L, 1.5, TRUE, 1L, TRUE)
    list(gain = gain, p = p, alpha = a$alpha, mu = a$mu, bg = a$bg)
  }
  expect_identical(run(Z), run(as(Z, "dgCMatrix")))
})

test_that("a local proposal reuses scratch files and restores the original-ion means", {
  d <- tempfile()
  dir.create(d)
  d <- normalizePath(d, winslash = "/")
  on.exit({disk_close_scratch(d); unlink(d, recursive = TRUE)})
  t <- seq_len(75L)
  p <- rbind(c(.7,.3,0), c(0,.1,.9))
  h <- cbind(ifelse(abs(t-19)<8, 240*exp(-.1*(t-19)^2), 0),
             ifelse(abs(t-48)<7, 480*exp(-.16*(t-48)^2), 0))
  alpha <- matrix(rep(3,3), 1L)
  x <- list2env(list(h = profiles_from(h), z = matrix(1, length(t), 1),
    alpha = alpha, directory = d, t = as.double(t), warp = as.double(t),
    phi = 1, width = 6, threads = 1L))
  bg <- x$z %*% alpha + 1e-8
  mu <- bg + h %*% p
  bind_matrix(x, "y", mu)
  bind_matrix(x, "bg", bg)
  bind_matrix(x, "mu", mu)
  z <- list2env(list(p = p, data = list(x), bands = rbind(c(12,26), c(42,54)),
    price = 3, threads = 1L))
  files <- list.files(d)
  a <- cc_region_state(z, 1L)
  expect_equal(list.files(d), files)
  expect_identical(x$mu$ptr, a$data[[1]]$mu$ptr)
  expect_equal(as.matrix(a$data[[1]]$bg), bg + h[,2,drop = FALSE] %*% p[2,,drop = FALSE])
  expect_equal(as.matrix(a$data[[1]]$mu), mu)
  cc_rebuild_means(x, p)
  expect_equal(as.matrix(x$bg), bg)
  expect_equal(as.matrix(x$mu), mu)
  expect_gte(cc_refine_region(z, 1L, TRUE), 1L)
  expect_equal(list.files(d), files)
  expect_equal(as.matrix(x$bg), x$z %*% x$alpha + 1e-8)
  expect_equal(as.matrix(x$mu), as.matrix(x$bg) + as.matrix(as_sparse(x$h) %*% z$p))
})

test_that("a doublet is fitted once and retains signals specific to either injection", {
  t <- seq_len(220L)
  p <- cbind(diag(c(11000,9500,12000,5700)), diag(4)*300, rep(4200,4))
  samples <- lapply(1:2, function(s) {
    z <- vapply(c(34,91,128,201), function(i)
      exp(-.5*((t-i-(s-1)*.65)/(2.2+s/7))^2), numeric(length(t)))
    z[, s + 2L] <- 0
    list(y = round(3 + z %*% p), time = t)
  })
  paths <- vapply(seq_len(5L), function(i) tempfile(), "")
  on.exit(unlink(paths, recursive = TRUE))
  run <- function(x, id, together = TRUE) {
    logconNMF(x, family = poisson("identity"), precluster = 6L,
              path = paths[id], ncores = 1L, control = list(triplets = together),
              objective.trace = TRUE)
  }
  a <- run(samples, 1L)
  expect_identical(a$initial_selection$method, rep("doublet",2L))
  expect_identical(a$initial_selection$triplet_start, c(1L,1L))
  expect_equal(dim(a$P), c(4L, ncol(p)))
  expect_equal(sort(unname(colSums(!is.na(a$areas)))), c(1,1,2,2))
  expect_equal(unname(rowSums(!is.na(a$areas))), c(3,3))
  expect_true(all(diff(a$history$objective) <= 1e-4))
  b <- run(samples, 2L, FALSE)
  expect_true(all(b$initial_selection$method == "PSF"))
  # A shared dictionary need not contain any shared peaks. Each
  # chromatogram below contributes one distinct component.
  distinct <- samples
  for (i in 1:2) distinct[[i]]$y[t < 110, ] <- 3
  disjoint <- run(distinct, 4L)
  expect_identical(disjoint$initial_selection$method, rep("doublet", 2L))
  expect_equal(disjoint$rank, 2L)
  expect_equal(unname(colSums(!is.na(disjoint$areas))), c(1,1))
  blank <- samples
  blank[[2L]]$y[,] <- 3
  # No spikes in the blank for a PSF estimate.
  one <- suppressWarnings(run(blank, 5L))
  expect_identical(one$initial_selection$method, c("doublet", "PSF"))
  expect_equal(unname(rowSums(!is.na(one$areas))), c(3,0))
  samples[[2L]]$time <- t[-1L]
  samples[[2L]]$y <- samples[[2L]]$y[-1L, ]
  alt <- run(samples, 3L)
  expect_true(all(alt$initial_selection$method == "PSF"))
})
