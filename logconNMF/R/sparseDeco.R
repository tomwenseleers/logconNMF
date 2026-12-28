#' @name sparseDeco
#' @title Sparse deconvolution with a fixed PSF via L0-penalised GLMs
#'
#' @description
#' Estimates the \emph{latent}, un-blurred single or multichannel spike train
#' \eqn{a} from an observed signal \eqn{y} under the convolution model
#' \deqn{y = X(g)\,a + \varepsilon,}
#' where \eqn{X(g)} is a Toeplitz design matrix holding shifted copies of a
#' known point-spread function \eqn{g} (PSF) and errors follow an identity-link
#' exponential-family noise model (Gaussian, Poisson, quasi-Poisson, negative
#' binomial, Gamma, or inverse Gaussian). Best-subset or best-subset-of-groups
#' selection is solved via \code{\link[autoSelect]{gselect}}.
#'
#' @param y Numeric vector or matrix; the observed (blurred) signal.
#' @param family Identity-link GLM \link[stats]{family} object (or [signal_families]).
#' @param kernel Fixed PSF vector in forward time order, or `NULL` with `L` and
#'   `kernelfunc`.
#' @param kernelfunc Generator returning a length-`L` PSF when `kernel` is `NULL`.
#' @param L Desired kernel length when `kernel` is `NULL`.
#' @param X Optional sparse or dense design matrix overriding `convMatrix()`.
#' @param baseline Optional baseline basis: `NULL`, `"intercept"`, or `"bspline"`.
#' @param nknots Number of B-spline basis functions when `baseline = "bspline"`.
#' @param IC Information criterion (`"gic"`, `"prediction"`, `"support"`, `"aic"`,
#'   `"bic"`, `"ebic"`, `"mbic"`) or numeric per-df penalty.
#' @param grouped Logical; perform grouped best-subset selection across channels
#'   when `y` is multichannel (default `TRUE`).
#' @param control.solver Optional legacy solver control list (accepted for
#'   backward compatibility; `tol` is forwarded to [autoSelect::gselect()]).
#' @param offset Optional known additive offset (scalar, vector, or `n x m` matrix).
#' @param ic Optional unified alias for `IC` (`"prediction"`, `"support"`, etc.).
#' @param alpha Nominal FWER level in `(0, 1)` when `ic = "support"` (default `0.05`).
#' @param ... Additional controls forwarded to [autoSelect::gselect()] (such as
#'   `weights`, `dispersion`, `ncores`, `tol`).
#'
#' @return A list with `coef_spikes`, `coef_baseline`, `fitted_values`,
#'   `fitted_baseline`, `deviance`, `X_spikes`, `X_baseline`, `offset`, and `fit`
#'   (supporting `logLik()`, `GIC()`, `EBIC()`, `MBIC()`, `AIC()`, `BIC()`,
#'   `coef()`, and `nobs()`).
#' @seealso [estimateKernel()], [blindDeco()], [convMatrix()], [convKernel()]
#' @example examples/sparseDeco.R
#' @importFrom Matrix Matrix Diagonal
#' @importFrom splines bs
#' @export
sparseDeco <- function(y,
                            family = poisson(identity),
                            kernel = NULL,
                            kernelfunc = function(x)
                              convKernel("gaussian",
                                         L = length(x),
                                         params = list(sigma = 6),
                                         perc = 0),
                            L = if (!is.null(kernel)) length(kernel) else 51,
                            X = NULL,
                            baseline = NULL,
                            nknots = max(4L, floor(nrow(as.matrix(y)) / 500)),
                            IC = "gic",
                            grouped = TRUE,
                            control.solver = NULL,
                            offset = NULL,
                            ic = NULL,
                            alpha = 0.05,
                            ...) {
  if (!is.null(ic)) IC <- ic
  response <- deco_response(y, family)
  y <- response$y; family <- response$family
  n <- nrow(y); m <- ncol(y)
  offset <- nmf_matrix(offset, n, m, 0, "offset")

  ## ---------- PSF design ----------
  if (is.null(X)) {
    if (is.null(kernel)) {
      deco_length(L, "L", 3L)
      kernel <- kernelfunc(seq_len(L))
    }
    kernel <- deco_kernel(kernel)
    X <- convMatrix(kernel = kernel, n = n)
  } else {
    if (!is.matrix(X) && !inherits(X, "Matrix")) X <- as.matrix(X)
    values <- if (inherits(X, "sparseMatrix")) X@x else X
    if (nrow(X) != n || ncol(X) < 1L || !is.numeric(values) ||
        any(!is.finite(values)) || any(values < 0))
      stop("X must be a finite nonnegative design with nrow(X) equal to nrow(y).", call. = FALSE)
  }
  p_spk <- ncol(X)

  ## ---------- baseline design ----------
  if (!is.null(baseline)) baseline <- match.arg(baseline, c("intercept", "bspline"))
  if (identical(baseline, "bspline")) {
    deco_length(nknots, "nknots", 1L)
    if (nknots < 4L) baseline <- "intercept"
  }
  if (!is.null(baseline)) {
    if (baseline == "intercept") {
      X_base <- Matrix::Matrix(1, n, 1, sparse = TRUE)
    } else if (baseline == "bspline") {
      X_base <- splines::bs(seq_len(n), df = nknots, degree = 3, intercept = TRUE)
      X_base <- Matrix::Matrix(X_base, sparse = TRUE)
    }
  } else {
    X_base <- NULL
  }
  k_base <- if (is.null(X_base)) 0L else ncol(X_base)

  ## ---------- final model matrix ----------
  X_full <- if (is.null(X_base)) X else cbind(X_base, X)
  if (inherits(X_full, "sparseMatrix")) {
    X_full <- methods::as(X_full, "dgCMatrix")
  }
  col_nms <- c(if (k_base) paste0("bg", seq_len(k_base)) else character(0),
               paste0("s", seq_len(p_spk)))
  colnames(X_full) <- col_nms

  ## ---------- parse execution controls ----------
  dots <- list(...)
  ncores <- if (!is.null(dots$ncores)) nmf_threads(dots$ncores) else
    if (!is.null(dots$nthreads)) nmf_threads(dots$nthreads) else 1L
  wt <- dots$weights
  if (!is.null(wt)) wt <- nmf_matrix(wt, n, m, 1, "weights")
  disp <- dots$dispersion
  tol <- if (!is.null(dots$tol)) as.numeric(dots$tol) else
    if (is.list(control.solver) && !is.null(control.solver$tol)) as.numeric(control.solver$tol) else 1e-6

  spec <- slcn_family(family, dispersion = if (length(disp) == 1L) disp else NULL)
  censor <- if (is.list(family) && !is.null(family$scalar)) family$scalar$censor else 0.5
  if (is.null(spec$dispersion)) {
    if (spec$name %in% c("poisson", "nb")) spec$dispersion <- 1
    else if (!is.null(disp)) spec$dispersion <- as.numeric(disp)
  }
  if (is.null(spec$theta)) spec$theta <- 1

  scalar_pen <- if (is.character(IC)) presetLambda(IC, p = p_spk, n = n, alpha = alpha) else as.numeric(IC)
  if (!is.finite(scalar_pen) || scalar_pen < 0)
    stop("IC must be a valid criterion name or finite nonnegative penalty.", call. = FALSE)
  m_eff <- if (isTRUE(grouped)) m else 1L
  pen_vec <- rep(scalar_pen * m_eff, p_spk)

  ## ---------- autoSelect::gselect fit ----------
  gs_family <- family
  gs_weights <- wt
  gs_disp <- if (!is.null(disp)) as.numeric(disp) else spec$dispersion
  need_exact_refit <- FALSE

  if (spec$name %in% c("nb1", "Gamma_scale")) {
    gs_family <- stats::quasipoisson("identity")
    gs_disp <- rep_len(spec$dispersion, m)
    need_exact_refit <- TRUE
  } else if (spec$name == "Gamma") {
    if (any(y <= 0)) {
      # Censored Gamma allows exact zeros; screen with variance-matched Poisson
      pilot <- pmax(y, censor, 1e-4)
      w_match <- pmin(1e12, pmax(1e-12, 1 / pmax(spec$dispersion * pilot, 1e-20)))
      gs_weights <- if (is.null(wt)) w_match else wt * w_match
      gs_family <- stats::poisson("identity")
      gs_disp <- rep(1, m)
    } else {
      gs_family <- stats::Gamma("identity")
      gs_disp <- rep_len(spec$dispersion, m)
    }
    need_exact_refit <- TRUE
  } else if (spec$name == "nb") {
    gs_family <- autoSelect::select_nb(theta = spec$theta, link = "identity")
    gs_disp <- rep(1, m)
  } else if (spec$name == "inverse.gaussian") {
    gs_family <- stats::inverse.gaussian("identity")
  }

  # Avoid exact 2^p enumeration when X has many columns
  use_exact <- if (p_spk <= 10L && !inherits(X_full, "sparseMatrix")) "auto" else FALSE

  # Preserve zero offset cleanly for Poisson identity when baseline is present
  off_in <- if (all(offset == 0) && spec$kind == 1L && k_base > 0L) matrix(1e-8, n, m) else offset

  gs_fit <- autoSelect::gselect(
    X = X_full,
    y = y,
    family = gs_family,
    always = if (k_base > 0L) seq_len(k_base) else NULL,
    intercept = FALSE,
    nonnegative = TRUE,
    grouped = grouped,
    ordered = if (is.null(dots$ordered)) FALSE else dots$ordered,
    weights = gs_weights,
    offset = off_in,
    dispersion = gs_disp,
    ic = "custom",
    custom_penalty = pen_vec,
    exact = use_exact,
    ncores = ncores,
    tol = tol
  )

  beta <- Matrix::Matrix(as.matrix(gs_fit$coefficients), sparse = TRUE)
  if (need_exact_refit) {
    active <- which(Matrix::rowSums(beta) > 0)
    if (k_base > 0L) active <- sort(unique(c(seq_len(k_base), active)))
    if (length(active)) {
      X_act <- methods::as(Matrix::Matrix(X_full[, active, drop = FALSE], sparse = TRUE), "dgCMatrix")
      B_act <- as.matrix(beta[active, , drop = FALSE])
      mu0 <- as.matrix(X_act %*% B_act) + offset
      if (spec$kind != 0L) mu0 <- pmax(mu0, 1e-8)
      w_vec <- if (is.null(wt)) 1 else as.numeric(wt)
      ref <- slcn_spectral(y, mu0, X_act, t(B_act), spec$kind,
        rep_len(spec$dispersion, m), rep_len(spec$theta, m), w_vec, n, 0L,
        sweeps = 8L, nthreads = as.integer(ncores), maxit = 20L, tol = 1e-8, censor = censor)
      beta_dense <- matrix(0, ncol(X_full), m)
      beta_dense[active, ] <- t(ref$S)
      beta <- Matrix::Matrix(beta_dense, sparse = TRUE)
    }
  }

  beta_base <- if (k_base > 0L) beta[seq_len(k_base), , drop = FALSE] else NULL
  beta_spk  <- if (k_base > 0L) beta[-seq_len(k_base), , drop = FALSE] else beta

  y_hat  <- X_full %*% beta + offset
  y_base <- if (!is.null(X_base)) X_base %*% beta_base else Matrix::Matrix(0, ncol = ncol(y_hat), nrow = nrow(y_hat), sparse = TRUE)
  dev <- deco_deviance(y, y_hat, family)

  # Wrap fitted object with logLik / GIC / EBIC / MBIC methods for full compatibility
  fit_obj <- structure(list(
    coefficients = beta,
    fitted.values = as.matrix(y_hat),
    deviance = dev,
    y = y,
    offset = offset,
    weights = if (is.null(wt)) 1 else wt,
    family = family,
    spec = spec,
    censor = censor,
    n = n,
    p = p_spk,
    m = m,
    ncores = ncores,
    dispersion = gs_fit$dispersion,
    engine = gs_fit$engine,
    gselect = gs_fit
  ), class = c("logcon_deco_fit", "autoSelect"))

  list(coef_spikes     = beta_spk,
       coef_baseline   = beta_base,
       fitted_values   = y_hat,
       fitted_baseline = y_base,
       deviance        = dev,
       X_spikes        = X,
       X_baseline      = X_base,
       offset          = offset,
       fit             = fit_obj)
}

#' @export
coef.logcon_deco_fit <- function(object, ...) object$coefficients

#' @export
nobs.logcon_deco_fit <- function(object, ...) object$n

#' @export
logLik.logcon_deco_fit <- function(object, ..., mu_floor = 0) {
  mu <- as.matrix(object$fitted.values)
  if (mu_floor > 0 && object$spec$kind != 0L) mu <- pmax(mu, mu_floor)
  phi <- if (!is.null(object$spec$dispersion)) object$spec$dispersion else object$dispersion
  if (is.null(phi) || any(!is.finite(phi)) || any(phi <= 0)) phi <- 1
  ll <- slcn_loglik(object$y, mu, object$spec$kind, rep_len(phi, object$m),
    rep_len(object$spec$theta, object$m), as.numeric(object$weights),
    as.integer(max(1L, object$ncores)), object$censor)
  df <- sum(as.matrix(object$coefficients) != 0)
  structure(ll, class = "logLik", df = df, nobs = object$n,
            quasi = identical(object$spec$name, "quasipoisson"))
}

#' @export
AIC.logcon_deco_fit <- function(object, ..., k = 2, mu_floor = 0) {
  ll <- stats::logLik(object, mu_floor = mu_floor)
  -2 * as.numeric(ll) + k * attr(ll, "df")
}

#' @export
BIC.logcon_deco_fit <- function(object, ..., mu_floor = 0) {
  AIC.logcon_deco_fit(object, k = log(object$n), mu_floor = mu_floor)
}

#' @export
GIC.logcon_deco_fit <- function(object, ..., mu_floor = 0) {
  AIC.logcon_deco_fit(object, k = presetLambda("gic", p = max(1, object$p), n = object$n), mu_floor = mu_floor)
}

#' @export
EBIC.logcon_deco_fit <- function(object, ..., mu_floor = 0) {
  AIC.logcon_deco_fit(object, k = presetLambda("ebic", p = max(1, object$p), n = object$n), mu_floor = mu_floor)
}

#' @export
MBIC.logcon_deco_fit <- function(object, ..., mu_floor = 0) {
  AIC.logcon_deco_fit(object, k = presetLambda("mbic", p = max(1, object$p), n = object$n), mu_floor = mu_floor)
}

# Shared input and scoring contracts for the three deconvolution steps.
deco_response <- function(y, family) {
  if (is.function(family)) family <- family()
  if (!inherits(family, "family") || !identical(family$link, "identity"))
    stop("Deconvolution requires a GLM family with an identity link.", call. = FALSE)
  y <- as.matrix(y)
  if (!is.numeric(y) || !nrow(y) || !ncol(y) || any(!is.finite(y)))
    stop("y must be a finite numeric vector or matrix with nonzero dimensions.", call. = FALSE)
  storage.mode(y) <- "double"
  list(y = y, family = family)
}

deco_length <- function(value, name, minimum) {
  if (!is.numeric(value) || length(value) != 1L || !is.finite(value) ||
      value < minimum || value != floor(value))
    stop(name, " must be an integer >= ", minimum, ".", call. = FALSE)
}

deco_kernel <- function(kernel, normalize = FALSE) {
  kernel <- as.numeric(kernel)
  if (length(kernel) < 3L || any(!is.finite(kernel)) || any(kernel < 0) || sum(kernel) <= 0)
    stop("The kernel must contain at least three finite nonnegative values with positive sum.", call. = FALSE)
  if (normalize) kernel / sum(kernel) else kernel
}

deco_deviance <- function(y, mu, family) {
  mu <- as.numeric(mu)
  if (!is.null(family$validmu) && !isTRUE(family$validmu(0)))
    mu <- pmax(mu, .Machine$double.eps)
  sum(family$dev.resids(as.numeric(y), mu, 1))
}
