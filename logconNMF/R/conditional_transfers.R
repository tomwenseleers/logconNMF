# Screen by similarity after nonnegative regression on the other neighbours.
cc_residual_cosine <- function(p) {
  r <- p[1:2, , drop = FALSE]
  if (nrow(p) > 2L) {
    a <- t(p[-(1:2), , drop = FALSE])
    for (i in 1:2) r[i, ] <- r[i, ] - drop(a %*% cc_cone(a, r[i, ]))
  }
  sum(r[1, ]*r[2, ]) / max(prod(sqrt(rowSums(r*r))), 1e-120)
}

# Remove only the differential contamination in a candidate pair. Projection
# is a starting guess. Its signed coefficients never enter the fitted model.
cc_shared_ray <- function(p) {
  if (nrow(p) == 2L) return(colSums(p)/2)
  a <- t(p[-(1:2), , drop = FALSE])
  if (ncol(a) >= nrow(a)) return(NULL)
  f <- qr(a)
  norms <- sqrt(colSums(qr.resid(f, t(p[1:2, , drop = FALSE]))^2))
  if (any(norms <= .Machine$double.eps)) return(NULL)
  x <- p[1, ]/norms[1L]
  y <- p[2, ]/norms[2L]
  w <- qr.coef(f, x-y)
  w[is.na(w)] <- 0
  u <- pmax(x+y-drop(a %*% abs(w)), 0)
  if (sum(u) <= 0) return(NULL)
  u/sum(u)
}

# Use logconNMF's existing nearby-pair threshold, only for proposing moves.
cc_fuse_residuals <- function(z, threshold = 0.9) {
  count <- 0L
  repeat {
    nb <- cc_neighbours(z)
    pairs <- unlist(lapply(seq_along(nb), function(i)
      lapply(nb[[i]][nb[[i]] < i], function(j)
        c(j, i, sort(setdiff(union(nb[[i]], nb[[j]]), c(i, j)))))), recursive = FALSE)
    if (!length(pairs)) break
    scores <- vapply(pairs, function(ids) cc_residual_cosine(z$p[ids, , drop = FALSE]), 0)
    delta <- 0
    for (l in order(-scores)) {
      if (scores[l] <= threshold) break
      ids <- pairs[[l]]
      live <- rowSums(z$p[ids, , drop = FALSE]) > 0
      if (!all(live[1:2])) next
      ids <- ids[live]
      p <- z$p[ids, , drop = FALSE]
      if (cc_residual_cosine(p) <= threshold) next
      u <- cc_shared_ray(p)
      if (is.null(u)) next
      q <- p
      q[1, ] <- u
      q[2, ] <- 0
      W <- diag(nrow(p))
      for (i in 1:2) {
        W[i, 2] <- 0
        W[i, -2] <- cc_cone(t(q[-2, , drop = FALSE]), p[i, ])
      }
      affected <- which(colSums(W[1:2, , drop = FALSE]) > 0)
      move <- cc_try_proposal(z, ids, q, function(b) {
        v <- b$h %*% W
        for (j in affected) if (any(v[, j] > 0)) v[, j] <- cc_area_shape(b$t, v[, j])
        v
      })
      if (move < 0) {
        count <- count + 1L
        delta <- delta+move
      }
    }
    if (!delta) break
    cc_trim(z)
    z$bands <- cc_aligned_ranges(z, FALSE)
    if (nrow(z$p) < 2L) break
  }
  count
}

# A short factor seen in a single run may be part of a long tail. Test
# deleting it with the full overlapping profiles free, preserving real
# singletons whenever removing them does not improve the joint objective.
cc_full_tail <- function(z) {
  m <- cc_mass(z$data)
  single <- which(colSums(m > 0) == 1L)
  if (!length(single)) return(0L)
  nb <- cc_neighbours(z, FALSE)
  count <- 0L
  for (k in single) {
    if (!any(z$p[k, ] > 0)) next
    i <- which(m[, k] > 0)
    j <- setdiff(nb[[k]], k)
    ids <- c(k, j[m[i, j] > 0 & rowSums(z$p[j, , drop = FALSE])>0])
    q <- z$p[ids, , drop = FALSE]
    q[1, ] <- 0
    move <- cc_try_proposal(z, ids, q, function(b) {
      v <- b$h
      v[, 1] <- 0
      v
    })
    if (move < 0) count <- count + 1L
  }
  cc_trim(z)
  count
}

# Check whether a sample would pay the spectral cost of using a separate
# spectrum. Its estimate proposes a different *shared* spectrum and transfer
# to a neighbour. The temporary, sample-only estimate is never returned.
cc_rotate_shared <- function(z) {
  m <- cc_mass(z$data)
  nb <- cc_neighbours(z)
  shared <- colSums(m > 0) > 1L & lengths(nb) > 1L
  proposals <- disk_spectral_offers(z$data, z$p, which(shared), z$price, z$threads)
  if (!length(proposals)) return(0L)
  count <- 0L
  for (a in proposals[order(-vapply(proposals, function(a) a$gain, 0))]) {
    k <- a$k
    j <- setdiff(nb[[k]], k)
    j <- j[rowSums(z$p[j, , drop = FALSE])>0]
    if (!length(j) || !any(z$p[k, ] > 0)) next
    w <- cc_cone(t(rbind(a$q, z$p[j, , drop = FALSE])), z$p[k, ])[-1L]
    if (!any(w > 0)) next
    ids <- c(k, j[which.max(w)])
    q <- z$p[ids, , drop = FALSE]
    q[1L, ] <- a$q
    w <- cc_cone(t(q), z$p[k, ])
    move <- cc_try_proposal(z, ids, q, function(b) {
      v <- b$h
      if (b$si == a$si) {
        v[, 1] <- a$ratio*v[, 1]
      } else if (any(v[, 1] > 0)) {
        if (w[2L] > 0) v[, 2] <- cc_area_shape(b$t, v[, 2]+w[2L]*v[, 1])
        v[, 1] <- v[, 1]*w[1L]
      }
      v
    })
    if (move < 0) count <- count + 1L
  }
  cc_trim(z)
  count
}


# Two directions for nested sample supports. The largest common transfer
# leaving every area nonnegative is min_s area_i(s) / area_j(s). For the
# reverse direction, regress spectrum j on i by least absolute deviations.
cc_nested_transfer <- function(z, reverse = FALSE) {
  near <- cc_neighbours(z)
  m <- cc_mass(z$data)
  count <- 0L
  for (j in seq_len(nrow(z$p))) {
    for (i in setdiff(near[[j]], j)) {
      s <- which(m[, j] > 0)
      if (length(s) < 2L || !all(m[s, i] > 0)) next
      ids <- c(i, j)
      q <- z$p[ids, , drop = FALSE]
      if (!all(rowSums(q) > 0)) next
      if (reverse) {
        k <- which(q[1, ] > 0)
        weights <- q[1, k]
        ratios <- q[2, k] / weights
        ord <- order(ratios)
        amount <- ratios[ord[which(cumsum(weights[ord]) >= sum(weights) / 2)[1L]]]
        if (amount <= 0 || amount >= 1) next
        amount <- -amount
      } else {
        r <- m[s, i] / m[s, j]
        amount <- min(r)
        limiting <- s[which.min(r)]
      }
      q[2, ] <- pmax(q[2, ] + amount * q[1, ], 0)
      if (sum(q[2, ]) <= 0) next
      q[2, ] <- q[2, ] / sum(q[2, ])
      move <- cc_try_proposal(z, ids, q, function(b) {
        v <- b$h
        if (!any(v[, 2] > 0)) return(v)
        residual <- pmax(v[, 1] - amount * v[, 2], 0)
        if (reverse) {
          v[, 1] <- cc_area_shape(b$t, residual)
        } else {
          area <- sum(v[, 1]) - amount * sum(v[, 2])
          if (b$si == limiting || area <= 0) v[, 1] <- 0 else {
            h <- cc_area_shape(b$t, residual)
            if (any(h > 0)) v[, 1] <- h * (area / sum(h))
          }
        }
        v[, 2] <- v[, 2] * (1 + amount)
        v
      })
      if (move < 0) {
        count <- count + 1L
        m <- cc_mass(z$data)
      }
    }
  }
  cc_trim(z)
  count
}
