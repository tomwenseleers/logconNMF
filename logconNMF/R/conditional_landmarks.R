# Work on the nonempty columns of one sparse profile matrix at a time.
# Endpoints are inclusive, including ties at half the maximum.
cc_apices <- function(x) {
  h <- as_sparse(x$h)
  ids <- which(diff(h@p) > 0L)
  v <- vapply(ids, function(k) {
    j <- seq.int(h@p[k] + 1L, h@p[k + 1L])
    y <- h@x[j]
    at <- which.max(y)
    rows <- h@i[j] + 1L
    c(rows[at], range(rows[y >= y[at] / 2]), sum(y))
  }, numeric(4))
  data.frame(k = ids, scan = v[1, ], lo = v[2, ], hi = v[3, ], area = v[4, ])
}

cc_half_height <- function(x) {
  b <- span_ranges(x$h$ptr, 0.5)
  k <- which(is.finite(b[, 1L]))
  list(k = k, lo = b[k, 1L], hi = b[k, 2L])
}

cc_aligned_ranges <- function(z, half = TRUE) {
  lo <- rep(Inf, nrow(z$p))
  hi <- -lo
  for (x in z$data) {
    b <- span_ranges(x$h$ptr, if (half) 0.5 else 0)
    k <- which(is.finite(b[, 1L]))
    lo[k] <- pmin(lo[k], x$warp[b[k, 1L]])
    hi[k] <- pmax(hi[k], x$warp[b[k, 2L]])
  }
  cbind(lo, hi)
}

cc_neighbours <- function(z, half = TRUE) {
  if (!nrow(z$p)) return(list())
  bands <- cc_aligned_ranges(z, half)
  index <- index_bands(bands)
  lapply(seq_len(nrow(bands)), function(k) query_bands(index, bands[k, 1L], bands[k, 2L]))
}

# Interpolate displacement on scan centres and edges. A constant shift at
# each end avoids extrapolating an estimated drift slope beyond its anchors.
cc_shift_function <- function(t, delta) {
  f <- stats::approxfun(t, delta, rule = 2L, ties = "ordered")
  function(t) t + f(t)
}

cc_batch_alignment <- function(z, registration) {
  a <- registration$alignment
  if (is.null(a) || identical(a$method, "none")) return(a)
  w <- registration$window
  samples <- seq_along(z$data)
  axis <- lapply(samples, function(i) sort(unique(c(z$data[[i]]$t, registration$edges[[i]]))))
  u <- do.call(rbind, lapply(samples, function(i) {
    x <- z$data[[i]]
    d <- cc_apices(x)
    data.frame(d, sample = rep.int(i, nrow(d)), time = x$t[d$scan])
  }))
  freq <- tabulate(u$k, nbins = nrow(z$p))
  u <- u[freq[u$k] > 1L, , drop = FALSE]
  if (!nrow(u)) return(a)

  # Fit to the batch median. Log area is a nuisance covariate for the apex
  # shift associated with broadening, and is omitted from the time warp.
  u$center <- stats::ave(u$time, u$k, FUN = median)
  u$typical <- stats::ave(u$area, u$k, FUN = median)
  maps <- lapply(samples, function(i) {
    d <- u[u$sample == i & abs(u$time - u$center) <= w, , drop = FALSE]
    d <- d[!duplicated(d$time), , drop = FALSE]
    if (!nrow(d)) return(NULL)
    wt <- sqrt(pmin(d$area, d$typical))
    wt <- pmin(wt / median(wt), 4)
    t <- axis[[i]]
    map <- sinmf_area_adjusted_map(d$time, d$center, wt, log(d$area / d$typical), range(t))
    map$anchors$input_factor_id <- d$k[match(map$anchors$x, d$time)]
    inside <- pmax(min(d$time), pmin(t, max(d$time)))
    shift <- map$evaluate(inside) - inside
    map$evaluate <- cc_shift_function(t, pmin(w, pmax(-w, shift)))
    map$derivative <- NULL
    map
  })
  ref <- a$reference
  if (is.null(maps[[ref]])) return(a)
  t <- axis[[ref]]
  y <- maps[[ref]]$evaluate(t)
  inverse <- cc_shift_function(y, t - y)
  for (i in samples) {
    t <- axis[[i]]
    if (is.null(maps[[i]])) {
      maps[[i]] <- a$maps[[i]]
      shift <- maps[[i]]$evaluate(t) - t
    } else {
      shift <- if (i == ref) numeric(length(t)) else inverse(maps[[i]]$evaluate(t)) - t
      maps[[i]]$method <- if (i == ref) "reference" else "bounded_batch_landmarks"
    }
    # Clipping to t +/- w preserves monotonicity of the composed map.
    delta <- pmin(w, pmax(-w, shift))
    if (any(!is.finite(delta)) || any(diff(t + delta) <= 0))
      stop("Non-monotone batch alignment.")
    maps[[i]]$evaluate <- cc_shift_function(t, delta)
    x <- z$data[[i]]
    x$warp <- maps[[i]]$evaluate(x$t)
    x$width <- max(cc_width(x), 3 * median(diff(x$warp)))
  }
  a$method <- "batch_landmarks"
  a$maps <- maps
  a$anchors <- lapply(maps, `[[`, "anchors")
  z$bands <- cc_aligned_ranges(z, FALSE)
  a
}
