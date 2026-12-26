#' @name estimateKernel
#' @title Estimate the PSF given a spike train estimate via nonnegative penalized GLMs
#'
#' @description Solves the \emph{transpose} deconvolution problem: given an
#' estimated latent single- or multichannel spike train \eqn{a} and observed
#' signal \eqn{y}, estimate the nonnegative PSF \eqn{g} minimizing the
#' identity-link exponential-family deviance of \eqn{y \approx X(g)\,a + \text{offset}}
#' using native damped nonnegative IRLS with optional shrinkage toward a prior
#' PSF guess, optional log-concave smoothing, and recentering.
#'
#' @inheritParams sparseDeco
#' @param y_deconv Matrix or vector with estimated latent spikes.
#' @param offset Optional model offset matching `y`.
#' @param kernel_est Optional prior PSF guess (L1-normalized internally).
#' @param L Length of the PSF to estimate (ignored when `kernel_est` is given).
#' @param kernel_smoothfun Optional smoothing function (default [logConcSmooth()]).
#' @param perc Passed to [shiftKernel()] (`"mean"` or percentile in `[0, 1]`).
#' @param weights Optional nonnegative observation weights.
#' @param dispersion Optional fixed dispersion scalar or per-channel vector.
#'
#' @return A list with `kernel`, `kernels`, and `informative`.
#' @seealso [sparseDeco()], [shiftKernel()], [logConcSmooth()]
#' @example examples/estimateKernel.R
#' @importFrom Matrix Matrix Diagonal colSums
#' @export
estimateKernel <- function(y,
                               y_deconv,
                               offset = NULL,
                               kernel_est = NULL,
                               L = ifelse(!is.null(kernel_est), length(kernel_est), 51),
                               family = poisson(identity),
                               kernel_smoothfun = function(y) logConcSmooth(y),
                               perc = "mean",
                               IC = "gic",
                               weights = NULL,
                               dispersion = NULL) {
  response <- deco_response(y, family)
  y <- response$y; family <- response$family
  n <- nrow(y); m <- ncol(y)
  offset <- nmf_matrix(offset, n, m, 0, "offset")
  W <- if (is.null(weights)) matrix(1, n, m) else nmf_matrix(weights, n, m, 1, "weights")
  y_deconv <- as.matrix(y_deconv)
  if (!is.numeric(y_deconv) || !identical(dim(y_deconv), dim(y)) ||
      any(!is.finite(y_deconv)) || any(y_deconv < 0))
    stop("y_deconv must be finite, nonnegative and have the same dimensions as y.", call. = FALSE)

  if (!is.null(kernel_est)) {
    kernel_est <- deco_kernel(kernel_est, normalize = TRUE)
    L <- length(kernel_est)
  }
  deco_length(L, "L", 3L)

  cs <- Matrix::colSums(y_deconv)
  informative <- cs > 0
  fallback <- if (is.null(kernel_est)) rep(1 / L, L) else kernel_est
  if (!any(informative)) {
    warning("No nonzero spikes are available to estimate the PSF; returning the supplied or uniform kernel.", call. = FALSE)
    return(list(kernels = matrix(rep(fallback, each = m), m, L),
                kernel = fallback, informative = informative))
  }
  y_deconv_scalings <- ifelse(cs > 0, 1 / cs, 1)
  y_deconv <- y_deconv %*% Diagonal(x = y_deconv_scalings)

  spec_base <- slcn_family(family, dispersion = if (length(dispersion) == 1L) dispersion else NULL)
  censor <- if (is.list(family) && !is.null(family$scalar)) family$scalar$censor else 0.5
  phi_vec <- if (!is.null(dispersion)) rep_len(as.numeric(dispersion), m) else
    rep_len(if (is.null(spec_base$dispersion)) 1 else spec_base$dispersion, m)
  theta_vec <- rep_len(if (is.null(spec_base$theta)) 1 else spec_base$theta, m)
  has_prior <- !is.null(kernel_est)

  kernels <- do.call(rbind, lapply(seq_len(m), function(col) {
    if (!informative[col]) return(fallback)
    X <- as.matrix(convMatrix(kernel = y_deconv[, col],
                              n = n,
                              shape = "same",
                              n_cols = L,
                              origin = (L + 1L) %/% 2L))
    scale_c <- 1 / y_deconv_scalings[col]
    prior_vec <- if (has_prior) kernel_est * scale_c else rep(0, L)
    start_vec <- if (has_prior) pmax(prior_vec, max(prior_vec) * 1e-6) else rep(scale_c / L, L)
    # Mild scale-invariant ridge toward prior stabilizes uninformative outer tails
    # without biasing peaks away from the data MLE.
    pen_scale <- if (has_prior) 1e-6 / max(1, scale_c) else 1e-10
    ridge_vec <- rep(pen_scale, L)
    ridge_vec[seq(1L, L, by = 2L)] <- pen_scale * 0.1

    kernel <- slcn_kernel_fit_cpp(
      X = X,
      y = y[, col],
      offset = offset[, col],
      wt = W[, col],
      start = start_vec,
      prior_mean = prior_vec,
      ridge_pen = ridge_vec,
      has_prior = has_prior,
      family = as.integer(spec_base$kind),
      phi = phi_vec[col],
      theta = theta_vec[col],
      censor = censor,
      maxit = 45L,
      tol = 1e-7
    )
    kernel <- as.numeric(kernel)
    if (!all(is.finite(kernel)) || sum(kernel) <= 0) return(fallback)
    if (!is.null(kernel_smoothfun)) {
      kernel <- kernel_smoothfun(y = kernel)
      if (length(kernel) != L)
        stop("kernel_smoothfun must return a length-L kernel.", call. = FALSE)
      kernel <- deco_kernel(kernel, normalize = TRUE)
    }
    kernel <- shiftKernel(kernel, perc = perc, method = "linear")
    deco_kernel(kernel, normalize = TRUE)
  }))
  kernel <- colMeans(kernels[informative, , drop = FALSE])
  list(kernels = kernels, kernel = kernel, informative = informative)
}
