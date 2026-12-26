#' Scalar noise models for nonnegative signals
#'
#' Exact fixed-parameter NB1, common-scale Gamma and censored Gamma families for
#' [logconNMF()], [splogconNMF()], [estimatePSF()], and [sparseDeco()].
#'
#' @param dispersion Known variance-to-mean ratio for `nb1()` (at least one),
#'   or known Gamma dispersion for `gammaCensored()` (strictly positive).
#' @param scale Known positive common Gamma scale.
#' @param link Link name. Defaults to `"identity"` (or `"log"`).
#' @param censor Detection limit for Gamma observations. A recorded zero means
#'   the latent intensity is below this limit. Positive observations must be
#'   at least the limit. Use zero for uncensored, strictly positive Gamma data.
#'
#' @return A `family` object containing its fixed noise parameter, likelihood
#'   score, and native likelihood/deviance functions.
#' @name signal_families
#' @examples
#' f_nb1 <- nb1(dispersion = 2.5, link = "identity")
#' f_gam <- gammaCensored(dispersion = 0.2, link = "identity", censor = 0.5)
#' f_gs  <- gammaScale(scale = 2.0, link = "identity", censor = 0.5)
NULL

#' @rdname signal_families
#' @export
nb1 <- function(dispersion = 1, link = "log") {
  .logcon_scalar_family(5L, dispersion, .logcon_scalar_link(link, substitute(link)), 0, "NB1")
}

#' @rdname signal_families
#' @export
gammaScale <- function(scale = 1, link = "log", censor = 0) {
  .logcon_scalar_family(6L, scale, .logcon_scalar_link(link, substitute(link)), censor, "Gamma_scale")
}

#' @rdname signal_families
#' @export
gammaCensored <- function(dispersion = 1, link = "log", censor = 0.5) {
  .logcon_scalar_family(4L, dispersion, .logcon_scalar_link(link, substitute(link)), censor, "Gamma_censored")
}

.logcon_scalar_link <- function(value, expression) {
  if (is.symbol(expression) && as.character(expression) %in%
      c("identity", "log", "sqrt", "inverse", "logit", "probit", "cloglog", "cauchit"))
    as.character(expression) else value
}

.logcon_scalar_family <- function(kind, parameter, link, censor, name) {
  if (!is.numeric(parameter) || length(parameter) != 1L || !is.finite(parameter) ||
      parameter <= 0 || (kind == 5L && parameter < 1))
    stop("The fixed noise parameter must be positive (at least one for NB1).", call. = FALSE)
  if (!is.numeric(censor) || length(censor) != 1L || !is.finite(censor) || censor < 0)
    stop("censor must be a finite nonnegative detection limit.", call. = FALSE)
  if (!is.character(link) || length(link) != 1L) stop("Supply a link name.", call. = FALSE)
  lk <- stats::make.link(link)
  terms <- function(y, mu, deviance = FALSE)
    logcon_scalar_terms_cpp(as.numeric(y), as.numeric(mu), kind, parameter, censor, deviance)
  valid <- function(y) all(is.finite(y) & y >= 0) && if (kind == 5L)
    all(abs(y - round(y)) <= 1e-7) else all(ifelse(y == 0, censor > 0, y >= censor))
  initialize <- substitute({
    if (!VALID(y)) stop("Response outside the scalar family domain.")
    n <- rep.int(1, nobs)
    mustart <- pmax(y + 0.1, 0.1)
  }, list(VALID = valid))
  structure(c(list(family = name, link = link), lk,
    list(variance = if (kind == 4L) function(mu) parameter * mu^2 else function(mu) parameter * mu,
      dev.resids = function(y, mu, wt) { z <- terms(y, mu, TRUE)[, 4L]; z[wt == 0] <- 0; wt * z },
      aic = function(y, n, mu, wt, dev) { z <- terms(y, mu)[, 1L]; -2 * sum(wt[wt > 0] * z[wt > 0]) },
      initialize = initialize, validmu = function(mu) all(is.finite(mu) &
        if (kind == 5L || censor > 0) mu >= 0 else mu > 0),
      valideta = function(eta) all(is.finite(eta)), dispersion = 1,
      scalar = list(kind = kind, parameter = parameter, censor = censor),
      score = function(y, mu) terms(y, mu)[, 2:3, drop = FALSE],
      log_density = function(y, mu) terms(y, mu)[, 1L], validate_response = valid,
      random = function(mu) {
        mu <- as.numeric(mu)
        live <- which(mu > 0); y <- numeric(length(mu))
        y[live] <- if (kind == 5L) {
          if (parameter == 1) stats::rpois(length(live), mu[live]) else
            stats::rnbinom(length(live), mu = mu[live], size = mu[live] / (parameter - 1))
        } else if (kind == 6L) stats::rgamma(length(live), shape = mu[live] / parameter, scale = parameter) else
          stats::rgamma(length(live), shape = 1 / parameter, scale = mu[live] * parameter)
        if (kind != 5L && censor > 0) y[y < censor] <- 0
        y
      })), class = "family")
}
