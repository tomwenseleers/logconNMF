test_that("unified ic = prediction and support criteria work across presetLambda and NMF", {
  p <- 80L; n <- 100L
  lam_pred <- presetLambda("prediction", p = p, n = n)
  lam_supp05 <- presetLambda("support", p = p, n = n, alpha = 0.05)
  lam_supp01 <- presetLambda("support", p = p, n = n, alpha = 0.01)
  expect_equal(lam_pred, 2 + log(p), tolerance = 1e-12)
  expect_equal(lam_supp05, stats::qchisq(0.05 / p, df = 1, lower.tail = FALSE), tolerance = 1e-12)
  expect_gt(lam_supp01, lam_supp05)
  expect_gt(lam_supp05, lam_pred)

  set.seed(811)
  k <- convKernel("gaussian", 15L, list(sigma = 2))
  X <- convMatrix(k, 80L)
  H_true <- cbind(as.numeric(X[, 25L]), as.numeric(X[, 58L]))
  S_true <- matrix(c(8000, 1500, 4000, 500,
                     1000, 9000, 2000, 7000), 2L, 4L, byrow = TRUE)
  Y <- matrix(rpois(80L * 4L, H_true %*% S_true + 10), 80L, 4L)

  fit_pred <- splogconNMF(X, Y, family = poisson("identity"),
                          background = matrix(1, 80L, 1L),
                          ic = "prediction", correlation = "none", ncores = 1L)
  fit_supp <- splogconNMF(X, Y, family = poisson("identity"),
                          background = matrix(1, 80L, 1L),
                          ic = "support", alpha = 0.05, correlation = "none", ncores = 1L)
  expect_equal(fit_pred$rank, 2L)
  expect_equal(fit_supp$rank, 2L)
  expect_gt(fit_supp$lambda, fit_pred$lambda)

  fit_hl <- logconNMF(Y, family = poisson("identity"), X = X,
                      background = matrix(1, 80L, 1L),
                      ic = "support", alpha = 0.05, correlation = "none", ncores = 1L)
  expect_equal(fit_hl$rank, 2L)
})

test_that("inverse.gaussian identity-link family works across NMF, noise estimation, residuals, and sparseDeco", {
  set.seed(812)
  n <- 90L; m <- 4L
  k <- convKernel("gaussian", 15L, list(sigma = 2))
  X <- convMatrix(k, n)
  H_true <- cbind(as.numeric(X[, 25L]), as.numeric(X[, 65L]))
  S_true <- matrix(c(40, 10, 25, 8,
                     8, 45, 12, 35), 2L, m, byrow = TRUE)
  mu_true <- H_true %*% S_true + 1.5
  phi_true <- 0.002
  # Exact inverse-Gaussian sampling (Michael-Schucany-Haas)
  rinvgauss <- function(mu, phi) {
    v <- rnorm(length(mu))^2
    lam <- 1 / phi
    x <- mu + (mu^2 * v) / (2 * lam) - (mu / (2 * lam)) * sqrt(4 * mu * lam * v + mu^2 * v^2)
    u <- runif(length(mu))
    ifelse(u <= mu / (mu + x), x, mu^2 / x)
  }
  Y <- matrix(rinvgauss(as.numeric(mu_true), phi_true), n, m)

  fit_ig <- splogconNMF(X, Y, family = stats::inverse.gaussian("identity"),
                        background = matrix(1, n, 1L), dispersion = phi_true,
                        ic = "support", correlation = "none", ncores = 1L)
  expect_equal(fit_ig$rank, 2L)
  expect_equal(fit_ig$spec$name, "inverse.gaussian")
  expect_true(is.finite(as.numeric(logLik(fit_ig))))
  expect_lt(sqrt(mean((fit_ig$mu - mu_true)^2)) / mean(mu_true), 0.15)

  res_ig <- residuals(fit_ig, type = "pearson")
  expect_equal(dim(res_ig), dim(Y))
  expect_true(all(is.finite(res_ig)))
  res_ig_r <- residuals(fit_ig, type = "response")
  expect_equal(dim(res_ig_r), dim(Y))

  ns_ig <- estimateSignalNoise(Y, family = stats::inverse.gaussian("identity"))
  expect_equal(ns_ig$spec$name, "inverse.gaussian")
  expect_true(is.finite(ns_ig$spec$dispersion) && ns_ig$spec$dispersion > 0)

  dec_ig <- sparseDeco(Y, family = stats::inverse.gaussian("identity"),
                       kernel = k, baseline = "intercept",
                       ic = "support", dispersion = phi_true)
  expect_s4_class(dec_ig$coef_spikes, "sparseMatrix")
  expect_true(is.finite(dec_ig$deviance))
})

test_that("autoSelect/autoCluster family interop, autoSelect init engine, and modern aliases work", {
  set.seed(813)
  n <- 80L; m <- 3L
  k <- convKernel("gaussian", 15L, list(sigma = 2))
  X <- convMatrix(k, n)
  H_true <- cbind(as.numeric(X[, 22L]), as.numeric(X[, 58L]))
  S_true <- matrix(c(5000, 1200, 3000,
                     800, 6000, 4500), 2L, m, byrow = TRUE)
  mu_true <- H_true %*% S_true + 15
  Y_nb <- matrix(rnbinom(n * m, mu = mu_true, size = 12), n, m)

  fit_as_nb <- splogconNMF(X, Y_nb, family = autoSelect::select_nb(theta = 12, link = "identity"),
                           background = matrix(1, n, 1L),
                           ic = "prediction", correlation = "none", ncores = 1L)
  expect_equal(fit_as_nb$spec$name, "nb")
  expect_equal(fit_as_nb$rank, 2L)

  fit_ac_nb <- splogconNMF(X, Y_nb, family = autoCluster::cluster_nb(theta = 12),
                           background = matrix(1, n, 1L),
                           ic = "prediction", correlation = "none", ncores = 1L)
  expect_equal(fit_ac_nb$spec$name, "nb")
  expect_equal(fit_ac_nb$rank, 2L)

  # Optional autoSelect initialization engine inside splogconNMF
  Y_p <- matrix(rpois(n * m, mu_true), n, m)
  fit_init_as <- splogconNMF(X, Y_p, family = poisson("identity"),
                             background = matrix(1, n, 1L),
                             ic = "support", correlation = "none", ncores = 1L,
                             control = list(initial_solver = list(solver = "autoSelect")))
  expect_equal(fit_init_as$rank, 2L)

  # Clean renamed deconvolution functions exported without legacy l0glm* aliases
  expect_true(is.function(sparseDeco))
  expect_true(is.function(estimateKernel))
  expect_true(is.function(blindDeco))
  expect_false(exists("l0glmSparseDeco", envir = asNamespace("logconNMF"), inherits = FALSE))
  expect_false(exists("l0glmDecoEstKernel", envir = asNamespace("logconNMF"), inherits = FALSE))
  expect_false(exists("l0glmBlindDeco", envir = asNamespace("logconNMF"), inherits = FALSE))
})
