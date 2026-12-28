# A singleton can contain signal from a recurring spectrum and only part
# of a neighbouring tail. Compare the joint conditional replacement with
# the whole singleton using the original penalty on all changed profiles.
cc_reassign_singletons <- function(z) {
  m <- cc_mass(z$data)
  frequency <- colSums(m > 0)
  single <- which(frequency == 1L)
  if (!length(single)) return(0L)
  unit <- cc_unit(z$p)
  near <- cc_neighbours(z)
  count <- 0L
  for (k in single) {
    i <- which(m[, k] > 0)
    if (length(i) != 1L) next
    x <- z$data[[i]]
    ranges <- span_ranges(x$h$ptr, 0)
    overlap <- which(ranges[, 1L] <= ranges[k, 2L] & ranges[, 2L] >= ranges[k, 1L])
    shared <- frequency > 1L
    active <- overlap[shared[overlap]]
    absent <- near[[k]]
    absent <- absent[shared[absent] & m[i, absent] == 0]
    # Include the complete tails of all overlapping, recurring neighbours
    # even if they make only a small contribution to this spectrum.
    choices <- cc_choices(k, union(active, absent), unit)
    if (!length(choices)) next
    fits <- lapply(choices, function(rec) cc_exchange_trial(z, i, k, union(rec, active)))
    f <- fits[[which.min(vapply(fits, `[[`, 0, "cost"))]]
    # Removing its last occurrence also saves the free spectral coordinates.
    if (f$cost >= z$price * (sum(z$p[k, ] > 0) - 1L) - 1e-5) next
    cc_set_h(x, f$r, c(k, f$rec), cbind(0, f$v))
    cc_set_mu(x, f$r, f$ion, f$m)
    m[i, k] <- 0
    m[i, f$rec] <- colSums(f$v)
    frequency[f$rec] <- colSums(m[, f$rec, drop = FALSE] > 0)
    count <- count + 1L
  }
  if (count) {
    cc_trim(z)
    z$bands <- cc_aligned_ranges(z, FALSE)
  }
  count
}

# Among shared occurrences with intersecting half-height intervals, screen
# first by the cost of removing one profile with its neighbours held fixed.
cc_weakest_overlap <- function(z) {
  shared <- colSums(cc_mass(z$data) > 0) > 1L
  best <- Inf
  out <- NULL
  for (i in seq_along(z$data)) {
    x <- z$data[[i]]
    a <- cc_half_height(x)
    if (length(a$k) < 2L) next
    for (j in which(shared[a$k])) {
      k <- a$k[j]
      near <- a$k[a$lo <= a$hi[j] & a$hi >= a$lo[j] & a$k != k]
      if (!length(near)) next
      ions <- which(z$p[k, ] > 0)
      b <- cc_local_window(x, z$p, k, ions, i, TRUE)
      d <- cc_diff(b$y, b$off, b$old, b$phi) - z$price * cc_faces(b$t, b$h)
      if (d < best) {
        best <- d
        out <- list(ids = c(k, near), sample = i)
      }
    }
  }
  out
}

cc_revisit_support <- function(z) {
  count <- 0L
  repeat {
    w <- cc_weakest_overlap(z)
    if (is.null(w)) break
    ids <- w$ids
    p <- z$p[ids, , drop = FALSE]
    bs <- cc_blocks(z, ids)
    free <- cc_proposal(z, ids, bs, p, function(b) b$h, 48L)
    absent <- cc_proposal(z, ids, bs, p, function(b) {
      v <- b$h
      if (b$si == w$sample) v[, 1L] <- 0
      v
    }, 48L)
    best <- if (absent$cost < free$cost) absent else free
    id <- which(vapply(bs, function(b) b$si == w$sample, FALSE))
    if (best$cost >= -1e-5 || any(best$v[[id]][, 1L] > 0)) break
    cc_commit_block(z, bs, ids, best)
    cc_trim(z)
    z$bands <- cc_aligned_ranges(z, FALSE)
    count <- count + 1L
  }
  count
}

# Search once on the current disk store. Revisit all channels after changes
# to the support, with the original penalty throughout. No sample is resampled.
cc_batch_search <- function(z, objective, registration, selective) {
  moves <- integer()
  record <- function(block, changed) {
    force(changed)
    moves[block] <<- changed
    if (z$trace && changed) cc_history(z, "batch search", 1L, block, cc_D(z$data))
    changed
  }
  polish <- function(stage) {
    if (!nrow(z$p)) return()
    z$bands <- cc_aligned_ranges(z, FALSE)
    cc_optimize(z, 12L, stage, TRUE, selective)
    cc_trim(z)
    score <- cc_dimension(z$data, z$p, cc_D(z$data), z$price)
    cc_local_search(z, score$objective, selective)
  }
  # Refresh the profile widths before computing local neighbourhoods.
  idx <- order(rowMeans(z$bands))
  z$p <- z$p[idx, , drop = FALSE]
  for (x in z$data) {
    x$h <- select_h(x$h, idx)
    ids <- which(cc_column_mass(x$h) > 0)
    if (length(ids)) {
      x$grid <- conditional_windows(as_sparse(select_h(x$h, ids)))
      x$width <- max(cc_width(x), 3 * median(diff(x$warp)))
    }
  }
  z$bands <- cc_aligned_ranges(z, FALSE)
  alignment <- cc_batch_alignment(z, registration)
  record("singleton reassignment", cc_reassign_singletons(z))
  record("conditional fusion", cc_fuse_residuals(z))
  record("overlapping tails", cc_full_tail(z))
  record("shared spectrum", cc_rotate_shared(z))
  if (sum(moves)) polish("shared spectrum refit")
  record("area transfer", cc_nested_transfer(z))
  record("spectral transfer", cc_nested_transfer(z, TRUE))
  if (record("profile intervals", cc_refit_intervals(z))) {
    polish("interval refit")
    record("interval fusion", cc_fuse_residuals(z))
  }
  record("aligned fusion", cc_check_pairs(z, TRUE))
  record("occurrence support", cc_revisit_support(z))
  # A new assignment changes the cost of retaining the weaker member.
  if (record("paired assignment", cc_check_pairs(z, FALSE)))
    record("paired support", cc_revisit_support(z))
  record("absent occurrences", cc_reenter(z))
  current <- cc_dimension(z$data, z$p, cc_D(z$data), z$price)
  if (current$objective > objective$objective + 1e-5 + 1e-10 * abs(objective$objective))
    stop("Batch search increased the joint objective.")
  list(objective = current, moves = moves, alignment = alignment)
}

# A weak occurrence can become supported once the batch has resolved its
# spectrum. Admit it at the original price, then refit its local neighbours.
cc_reenter <- function(z, steps = 24L) {
  if (!nrow(z$p)) return(0L)
  ord <- cc_factor_order(z, seq_len(nrow(z$p)))
  mapped <- all(vapply(z$data, function(x)
    isTRUE(attr(x$mu$ptr, "mapped")) && isTRUE(attr(x$y$ptr, "mapped")), TRUE))
  before <- lapply(z$data, function(x) which(cc_column_mass(x$h)>0))
  if (!is.null(z$data[[1L]]$implicit)) {
    cc_profile_sweep(z$data, z$p, ord, z$bands, z$price, TRUE, z$threads, missing_only = TRUE)
  } else if (mapped) {
    tile_profile_sweep(z$data, z$p, ord, z$bands, z$price, TRUE,
                       min(length(z$data), z$threads), missing_only = TRUE)
  } else {
    for (s in seq_along(z$data)) {
      missing <- setdiff(ord, before[[s]])
      cc_profile_sweep(z$data[s], z$p, missing, z$bands, z$price, TRUE, 1L)
    }
  }
  added <- lapply(seq_along(z$data), function(s) {
    ids <- setdiff(which(cc_column_mass(z$data[[s]]$h)>0), before[[s]])
    cbind(s = rep.int(s, length(ids)), k = ids)
  })
  plus <- do.call(rbind, added)
  for (j in order(plus[,2L], plus[,1L])) {
    s <- plus[j,1L]
    k <- plus[j,2L]
    pos <- span_ranges(z$data[[s]]$h$ptr, 0)
    if (!is.finite(pos[k,1L])) next
    ids <- which(is.finite(pos[,1L]) & pos[,1L]<=pos[k,2L] & pos[,2L]>=pos[k,1L])
    blocks <- cc_blocks(z, ids)
    if (!length(blocks)) next
    best <- cc_proposal(z, ids, blocks, z$p[ids,,drop=FALSE],
                        function(b) b$h, steps, "conditional")
    if (is.finite(best$cost) && best$cost < -1e-5) cc_commit_block(z, blocks, ids, best)
  }
  if (nrow(plus)) {
    cc_trim(z)
    z$bands <- cc_aligned_ranges(z, FALSE)
  }
  nrow(plus)
}
