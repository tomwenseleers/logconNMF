#' Test a shared candidate against local count-model residuals
#'
#' A measured donor spectrum or a library spectrum proposes a component in
#' one or more sample windows. The fitted mean in window s is O + h p',
#' where O includes the background and every retained component. Each h has
#' contiguous support and is log-concave on that sample's scan grid.
#' @param windows A list of windows, one per sample, each a list with numeric
#'   matrices y (nonnegative observations) and offset (current fitted mean,
#'   including neighbours), time (strictly increasing coordinates, optional),
#'   and dispersion (positive quasi-Poisson dispersion, default one).
#'   All windows use the same channels in the same order. Supply disjoint
#'   observations across windows. Unit dispersion uses Poisson deviance.
#' @param spectrum Nonnegative seed, in the same order as the observed channels.
#' @param price GIC cost per degree of freedom from the parent model.
#' @param update_spectrum Estimate a sparse shared spectrum from the observations.
#'   FALSE conditions on a known external spectrum. When comparing proposals
#'   derived from the observations, use TRUE to charge for the estimated spectrum.
#' @param cycles Maximum number of profile and spectrum sweeps.
#' @param ncores Thread budget for the spectrum update.
#' @return A list with accepted, spectrum (unit sum for an accepted component),
#'   profiles (scan totals on input grids), delta_gic relative to the supplied
#'   offsets, and trace (accepted objective changes relative to the null).
#'   For a rejected candidate all fitted contributions are zero.
#' @details The change in criterion is the sum of changes in original-channel
#'   scaled Poisson deviance plus price times the profile face dimensions and,
#'   for an estimated spectrum, its positive channel count less one.
#'   The offset is held fixed. The seed guides optimisation and does not
#'   establish chemical identity. The comparison conditions on the proposed
#'   windows and on the supplied dispersion and price.
#' @examples
#' t <- seq(-3, 3, length.out = 41)
#' p <- c(0.7, 0.3)
#' o <- matrix(2, length(t), 2)
#' y <- round(o + tcrossprod(300 * exp(-t^2), p))
#' refitCandidate(list(list(y = y, offset = o, time = t)), p, price = 8)$accepted
#' @export
refitCandidate <- function(windows, spectrum, price, update_spectrum = TRUE,
                           cycles = 4L, ncores = 1L) {
  scalar <- function(x) is.numeric(x) && length(x) == 1L && is.finite(x)
  if (!is.list(windows) || !length(windows) || !is.numeric(spectrum) ||
      !length(spectrum) || any(!is.finite(spectrum) | spectrum < 0) ||
      !is.finite(sum(spectrum)) || sum(spectrum) <= 0 ||
      !scalar(price) || price < 0 || !scalar(cycles) || cycles < 1 ||
      cycles != floor(cycles) || cycles > .Machine$integer.max ||
      !is.logical(update_spectrum) || length(update_spectrum) != 1L || is.na(update_spectrum))
    stop("Supply windows, a positive spectral total, a nonnegative price and valid sweep options.")
  threads <- sinmf_core_count(ncores)
  channel_names <- names(spectrum)
  for (b in windows) {
    if (!is.null(colnames(b$y))) {
      if (is.null(channel_names)) channel_names <- colnames(b$y)
      if (!identical(channel_names, colnames(b$y))) stop("Channel order differs across inputs.")
    }
  }
  windows <- lapply(windows, function(b) {
    y <- as.matrix(b$y)
    o <- as.matrix(b$offset)
    if (!is.numeric(y) || !is.numeric(o) || !identical(dim(y), dim(o)) ||
        (!is.null(colnames(o)) && !is.null(channel_names) && !identical(colnames(o), channel_names)) ||
        nrow(y) < 1L || ncol(y) != length(spectrum) ||
        any(!is.finite(y) | y < 0) || any(!is.finite(o) | o < 0))
      stop("Each window needs finite nonnegative observations and offsets on the same scan and channel grid.")
    time <- if (is.null(b$time)) seq_len(nrow(y)) else b$time
    phi <- if (is.null(b$dispersion)) 1 else b$dispersion
    if (!is.numeric(time) || length(time) != nrow(y) || any(!is.finite(time)) ||
        any(diff(time) <= 0) || !scalar(phi) || phi <= 0)
      stop("Invalid time grid or dispersion.")
    list(y = y, offset = pmax(o, 1e-8), time = time, phi = phi)
  })
  p <- spectrum / sum(spectrum)
  h <- lapply(windows, function(b) numeric(nrow(b$y)))
  best <- list(accepted = FALSE, spectrum = spectrum * 0, profiles = h, delta_gic = 0, trace = 0)
  for (cycle in seq_len(cycles)) {
    h <- Map(function(b, v) cc_local_profile(b$time, b$y, b$offset, p, v, b$phi, price), windows, h)
    if (!any(vapply(h, function(v) any(v > 0), logical(1)))) break
    if (update_spectrum) {
      used <- which(vapply(h, function(v) any(v > 0), logical(1)))
      stack <- function(field) do.call(rbind, lapply(used, function(i)
        windows[[i]][[field]][h[[i]] > 0, , drop = FALSE] / windows[[i]]$phi))
      rates <- unlist(lapply(used, function(i) h[[i]][h[[i]] > 0] / windows[[i]]$phi), use.names = FALSE)
      q <- cc_local_spectrum(stack("y"), stack("offset"), rates, p, price, threads)
      scale <- sum(q)
      if (scale <= 0) break
      p <- q / scale
      h <- lapply(h, function(v) v * scale)
    }
    change <- sum(unlist(Map(function(b, v) {
      cc_diff(b$y, b$offset + tcrossprod(v, p), b$offset, b$phi) +
        price * cc_matrix_faces(b$time, matrix(v), TRUE)
    }, windows, h))) + if (update_spectrum) price * (sum(p > 0) - 1L) else 0
    if (change >= best$delta_gic) break
    names(p) <- channel_names
    best <- list(accepted = TRUE, spectrum = p, profiles = h, delta_gic = change,
                 trace = c(best$trace, change))
  }
  best
}
