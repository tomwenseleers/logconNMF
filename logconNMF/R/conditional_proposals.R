# Local models use the original responses, dispersion and penalty. A proposal
# never changes the disk store until its full block has passed the cost test.
cc_proposal <- function(z, ids, bs, p, init, steps, update = "paired") {
  old <- z$p[ids, , drop = FALSE]
  vs <- lapply(bs, init)
  ms <- Map(function(b, v) b$off + v %*% p, bs, vs)
  best <- list(cost = Inf)
  if (update == "paired")
    best <- c(list(v = vs, p = p, m = ms), cc_trial_cost(bs, vs, p, ms, old, z$price))
  for (s in seq_len(steps)) {
    for (i in seq_along(bs)) {
      b <- bs[[i]]
      a <- switch(update,
        conditional = cc_coordinate_profiles(b, vs[[i]], p, ms[[i]], z$price, only_present = TRUE),
        paired = cc_allocated_profiles(b, vs[[i]], p, ms[[i]], z$price),
        support = cc_pair_support(b, vs[[i]], p, z$price))
      vs[[i]] <- a$v
      ms[[i]] <- a$m
    }
    fit <- cc_local_spectra(bs, vs, p, ms, z$price)
    vs <- fit$v
    p <- fit$p
    ms <- fit$m
    d <- cc_trial_cost(bs, vs, p, ms, old, z$price)
    tol <- if (update == "conditional") 0 else 1e-6
    if (!is.finite(d$cost) || d$cost >= best$cost - tol) break
    best <- c(fit, d)
    if (update == "support" && any(!rowSums(p))) break
  }
  best
}

cc_try_proposal <- function(z, ids, q, initialise) {
  bs <- cc_blocks(z, ids)
  if (!length(bs)) return(0)
  best <- cc_proposal(z, ids, bs, q, initialise, 12L, "conditional")
  if (best$cost >= -1e-5) return(0)
  cc_commit_block(z, bs, ids, best)
  best$cost
}

# One starting shape allocates each observation in proportion to the
# component's fitted signal. Score both starts with the original criterion.
cc_allocated_profiles <- function(b, v, p, m, price) {
  for (j in order(-colSums(v))) {
    h <- v[, j]
    a <- which(p[j, ] > 0)
    if (!any(h > 0) || !length(a)) next
    u <- p[j, a]
    y <- b$y[, a, drop = FALSE]
    old <- m[, a, drop = FALSE]
    off <- pmax(old - tcrossprod(h, u), b$off[, a, drop = FALSE])
    df <- cc_matrix_faces(b$t, matrix(h), TRUE)
    allocated <- h * drop((y / old) %*% u) / sum(u)
    best <- 0
    starts <- list(cc_local_profile(b$t, y, off, u, h, b$phi, price), cc_log_shape(b$t, allocated))
    for (w in starts) {
      if (any(w > 0)) w <- cc_local_profile(b$t, y, off, u, w, b$phi, price, TRUE)
      mu <- off + tcrossprod(w, u)
      d <- cc_diff(y, mu, old, b$phi) + price * (cc_matrix_faces(b$t, matrix(w), TRUE) - df)
      if (d < best) {
        best <- d
        v[, j] <- w
        m[, a] <- mu
      }
    }
  }
  list(v = v, m = m)
}

# The interval sweep visits profiles in order within an injection. Only
# separate injections are processed concurrently.
cc_refit_intervals <- function(z) {
  disk_refit_intervals(z$data, z$p, z$price, z$threads)
}
