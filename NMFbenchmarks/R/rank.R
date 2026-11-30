singular_values <- function(x) {
  gram <- if (nrow(x) < ncol(x)) tcrossprod(x) else crossprod(x)
  sqrt(pmax(eigen(gram, symmetric = TRUE, only.values = TRUE)$values, 0))
}

nmfRankDiagnostics <- function(Y, type = c("svd", "parallel", "parallel_cor", "efa"),
                               permutations = 19L, seed = 1L, step = 10L) {
  x <- matrices(Y)
  type <- match.arg(type)
  if (type == "efa") {
    step <- whole_number(step, "step")
    return(lapply(x, function(a) {
      n <- nrow(a)
      at <- sort(unique(c(seq.int(1L, n, by = step), n)))
      list(scan = at,
           forward = lapply(at, function(i) singular_values(a[seq_len(i), , drop = FALSE])),
           backward = lapply(at, function(i) singular_values(a[i:n, , drop = FALSE])))
    }))
  }
  if (type == "svd") return(list(singular = singular_values(do.call(rbind, x)),
                                 ceiling = min(sum(vapply(x, nrow, 0L)), ncol(x[[1L]]))))
  b <- whole_number(permutations, "permutations", 2L)
  seed <- whole_number(seed, "seed", 0L)
  old <- get0(".Random.seed", .GlobalEnv, inherits = FALSE)
  on.exit(if (!is.null(old)) assign(".Random.seed", old, .GlobalEnv) else
    if (exists(".Random.seed", .GlobalEnv, inherits = FALSE)) rm(".Random.seed", envir = .GlobalEnv))
  set.seed(seed)
  x <- lapply(x, scale, center = TRUE, scale = FALSE)
  if (type == "parallel_cor") {
    norms <- sqrt(Reduce("+", lapply(x, function(a) colSums(a^2))))
    x <- lapply(x, function(a) sweep(a, 2L, ifelse(norms > 0, norms, 1), "/"))
  }
  obs <- singular_values(do.call(rbind, x))
  null <- vapply(seq_len(b), function(i) {
    z <- lapply(x, function(a) {
      for (j in seq_len(ncol(a))) a[, j] <- a[sample.int(nrow(a)), j]
      a
    })
    singular_values(do.call(rbind, z))
  }, numeric(length(obs)))
  null <- matrix(null, nrow = length(obs))
  limit <- apply(null, 1L, stats::quantile, probs = .95, names = FALSE, type = 1)
  first <- which(obs <= limit)[1L]
  rank <- if (is.na(first)) length(obs) else first - 1L
  list(rank = rank, singular = obs, cutoff = limit, permutations = b, seed = seed)
}

nndsvd_profiles <- function(x, r) {
  a <- do.call(rbind, x)
  v <- svd(pmax(a, 0), nu = r, nv = r)
  h <- matrix(0, nrow(a), r)
  h[, 1L] <- sqrt(v$d[1L]) * abs(v$u[, 1L])
  for (j in seq_len(r)[-1L]) {
    u <- v$u[, j]; w <- v$v[, j]
    up <- pmax(u, 0); un <- pmax(-u, 0)
    np <- sqrt(sum(up^2)); nn <- sqrt(sum(un^2))
    sp <- np * sqrt(sum(pmax(w, 0)^2)); sn <- nn * sqrt(sum(pmax(-w, 0)^2))
    if (sp >= sn && np > 0) h[, j] <- sqrt(v$d[j] * sp) * up / np
    else if (nn > 0) h[, j] <- sqrt(v$d[j] * sn) * un / nn
  }
  if (any(colSums(h) == 0)) stop("NNDSVD produced an empty component at the requested rank.")
  split_rows(h, vapply(x, nrow, 0L))
}

split_rows <- function(x, n) {
  end <- cumsum(n)
  Map(function(a, b) x[seq.int(a, b), , drop = FALSE], end - n + 1L, end)
}
