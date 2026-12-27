# Allocate a fixed total among two observed spectra. At each scan the
# Poisson score decreases with the amount assigned to the first spectrum.
# Check the endpoints and bisect the interior root before imposing shape.
cc_split_total <- function(b, v, p) {
  h <- rowSums(v)
  cols <- which(p[1, ] != p[2, ])
  if (!any(h > 0) || !length(cols)) return(v)
  d <- p[1, cols] - p[2, cols]
  base <- b$off[, cols, drop = FALSE] + tcrossprod(h, p[2, cols])
  y <- b$y[, cols, drop = FALSE]
  score <- function(q) drop((y / (base + tcrossprod(q, d)) - 1) %*% d)
  lo <- numeric(length(h))
  hi <- h
  left <- score(lo) <= 0
  right <- score(hi) >= 0 & !left
  hi[left] <- 0
  lo[right] <- h[right]
  for (iter in seq_len(32L)) {
    q <- (lo + hi) / 2
    advance <- score(q) > 0
    lo[advance] <- q[advance]
    hi[!advance] <- q[!advance]
  }
  q <- (lo + hi) / 2
  split <- cbind(q, h - q)
  for (k in 1:2)
    if (any(split[, k] > 0)) split[, k] <- cc_log_shape(b$t, split[, k])
  split
}

# Search each sample conditionally on the shared spectra. Either member of
# a pair may occur alone, both may be present, or an update may drop both.
cc_pair_support <- function(b, v, p, price) {
  m <- b$off + v %*% p
  value <- function(s) {
    mu <- b$off + s %*% p
    cc_diff(b$y, mu, m, b$phi) + price * sum(cc_faces(b$t, s))
  }
  best <- value(v)
  chosen <- v
  h <- rowSums(v)
  if (all(colSums(v) > 0)) h <- cc_log_shape(b$t, h)
  starts <- list(cbind(h, 0), cbind(0, h), v, cc_split_total(b, v, p))
  for (q in starts) {
    if (!any(q > 0)) next
    fit <- cc_allocated_profiles(b, q, p, b$off + q %*% p, price)
    for (s in list(q, fit$v)) {
      cost <- value(s)
      if (cost < best - 1e-6) {
        chosen <- s
        best <- cost
      }
    }
  }
  list(v = chosen, m = b$off + chosen %*% p)
}

# Compare a single component with a pair. For disjoint sample sets, refit
# other local profiles from both their current values and a fresh start.
cc_compare_models <- function(z, ids, bs, merge, reset = FALSE) {
  p <- z$p[ids, , drop = FALSE]
  if (merge) {
    w <- Reduce("+", lapply(bs, function(b) colSums(b$h)))[1:2]
    p[1, ] <- drop(w %*% p[1:2, , drop = FALSE]) / sum(w)
    p[2, ] <- 0
  }
  initialise <- function(b) {
    v <- b$h
    if (merge) {
      total <- v[, 1] + v[, 2]
      v[, 1] <- if (all(colSums(v[, 1:2, drop = FALSE]) > 0))
        cc_log_shape(b$t, total) else total
      v[, 2] <- 0
    }
    if (reset && any(v[, 1:2] > 0)) {
      for (j in setdiff(order(-colSums(v)), 1:2)) {
        if (!any(v[, j] > 0)) next
        off <- b$off + v[, -j, drop = FALSE] %*% p[-j, , drop = FALSE]
        v[, j] <- cc_local_profile(b$t, b$y, off, p[j, ], numeric(nrow(v)), b$phi, z$price)
      }
    }
    v
  }
  fit <- cc_proposal(z, ids, bs, p, initialise, 24L)
  if (length(ids) > 2L && !reset) {
    other <- cc_compare_models(z, ids, bs, merge, TRUE)
    if (other$cost < fit$cost) fit <- other
  }
  fit
}

# Reuse samples containing just one of these two compounds to initialise
# both spectra. The joint fit can change both spectra and all occurrences.
cc_paired_starts <- function(z, ids, bs, best) {
  starts <- list(z$p[ids, , drop = FALSE])
  single <- Filter(function(b) sum(colSums(b$h) > 0) == 1L, bs)
  if (length(single) && all(Reduce("+", lapply(single, function(b) colSums(b$h))) > 0)) {
    donor <- cc_compare_models(z, ids, single, FALSE)
    if (all(rowSums(donor$p) > 0)) starts[[2L]] <- donor$p
  }
  for (p in starts) {
    fit <- cc_proposal(z, ids, bs, p, function(b) b$h, 24L, "support")
    if (fit$cost < best$cost) best <- fit
  }
  best
}

cc_pair_neighbours <- function(z, ids) {
  others <- lapply(z$data, function(x) {
    a <- cc_half_height(x)
    focus <- which(a$k %in% ids)
    unlist(lapply(focus, function(j) a$k[a$lo <= a$hi[j] & a$hi >= a$lo[j]]))
  })
  sort(setdiff(as.integer(unlist(others)), ids))
}

# The cosine only screens candidates. Require a change of support and a
# lower cost than both the current fit and a refit on the original support.
cc_check_pairs <- function(z, disjoint) {
  count <- 0L
  repeat {
    m <- cc_mass(z$data)
    p <- cc_unit(z$p)
    near <- cc_neighbours(z)
    changed <- FALSE
    for (i in seq_along(near)) {
      for (j in near[[i]][near[[i]] > i]) {
        if (any(m[, i] > 0 & m[, j] > 0) == disjoint ||
            sum(p[i, ] * p[j, ]) <= 0.9) next
        ids <- c(i, j)
        if (disjoint) ids <- c(ids, cc_pair_neighbours(z, ids))
        bs <- cc_blocks(z, ids)
        if (!length(bs)) next
        support <- function(vs) do.call(rbind, lapply(vs, function(v) colSums(v) > 0))
        was <- support(lapply(bs, `[[`, "h"))
        if (!disjoint && !any(rowSums(was) == 2L)) next
        free <- cc_compare_models(z, ids, bs, FALSE)
        best <- cc_compare_models(z, ids, bs, TRUE)
        if (!disjoint) best <- cc_paired_starts(z, ids, bs, best)
        if (best$cost < min(free$cost, 0) - 1e-5 && any(was != support(best$v))) {
          cc_commit_block(z, bs, ids, best)
          count <- count + 1L
          changed <- TRUE
          if (disjoint) break
        }
      }
      if (changed && disjoint) break
    }
    cc_trim(z)
    z$bands <- cc_aligned_ranges(z, FALSE)
    if (!disjoint || !changed || nrow(z$p) < 2L) break
  }
  count
}
