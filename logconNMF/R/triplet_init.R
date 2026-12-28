# Use one doublet for two samples. Otherwise, each triplet contributes
# proposals for each new sample once, borrowing neighbours for a short tail.
triplet_jobs <- function(n) {
  lapply(seq.int(1L, n, by = 3L), function(first) {
    ids <- seq.int(max(1L, min(first, n-2L)), min(n, first+2L))
    list(ids = ids, save = which(ids >= first))
  })
}

# The pilot works in scan coordinates. Leave irregular grids, supplied
# designs and starts, and explicit solver choices on the individual path.
triplet_eligible <- function(samples, ctl) {
  if (!isTRUE(ctl$conditional) || !isTRUE(ctl$triplets) || length(samples) < 2L ||
      length(ctl$initial$initial_solver) || isTRUE(ctl$initial$initial_relaxed))
    return(FALSE)
  t <- samples[[1L]]$time
  if (length(t)<9L || !is.numeric(t) || any(!is.finite(t)) || any(diff(t)<=0)) return(FALSE)
  step <- median(diff(t))
  all(vapply(samples, function(x) {
    u <- x$time
    is.null(x$X) && is.null(x$fit) && is.null(x$alternate_design) &&
      is.null(x$weights) && is.null(x$offset) &&
      length(t)==length(u) && is.numeric(u) && all(is.finite(u)) &&
      all(abs(diff(u) / step - 1) < 0.1) && max(abs(u-t)) <= 14*step
  }, TRUE))
}

# Quiet scans define a provisional offset only. The final fit re-estimates
# the unpenalised background on all scans at original channel resolution.
triplet_background <- function(B, Y, phi) {
  if (!ncol(B)) return(matrix(0, 0L, ncol(Y)))
  n <- nrow(B)
  total <- rowSums(Y)
  quiet <- rep(TRUE, n)
  for (iter in seq_len(50L)) {
    qrB <- qr(B[quiet, , drop = FALSE])
    if (qrB$rank < ncol(B)) break
    mu <- pmax(1e-10, drop(B %*% pmax(qr.coef(qrB, total[quiet]), 0)))
    keep <- total <= mu | stats::poisson()$dev.resids(total, mu, 1) <= phi * log(n)
    if (identical(as.logical(keep), quiet))
      return(pmax(qr.coef(qrB, Y[quiet, , drop = FALSE]), 0))
    if (sum(keep) < ncol(B)) break
    quiet <- as.logical(keep)
  }
  # Few quiet scans or aliased columns. Robust weighted fits keep the
  # background feasible even if a basis column is entirely unsupported.
  vapply(seq_len(ncol(Y)), function(j) {
    w <- rep(1, n)
    y <- Y[, j]
    for (iter in seq_len(8L)) {
      b <- pmax(stats::lm.wfit(B, y, w)$coefficients, 0)
      b[is.na(b)] <- 0
      mu <- drop(B %*% b)
      w <- ifelse(y <= mu, 1, 1/pmax(1, (y-mu)^2/(phi*pmax(mu, 1))))
    }
    b
  }, numeric(ncol(B))) |> matrix(nrow = ncol(B))
}

triplet_input <- function(task) {
  x <- task$x
  y <- as.matrix(if (is.character(x$y)) readRDS(x$y) else x$y)
  b <- if (!is.null(x$design_file)) readRDS(x$design_file)$background else x$background
  b <- if (is.null(b)) matrix(1, nrow(y), 1L) else as.matrix(b)
  if (nrow(y)!=length(x$time) || ncol(y)!=length(task$axis) ||
      any(!is.finite(y) | y < 0)) stop("Invalid pilot observations or times.")
  if (nrow(b)!=nrow(y) || any(!is.finite(b) | b < 0)) stop("Invalid background basis.")
  spec <- x$noise_spec
  if (is.null(spec)) {
    dispersion <- if (is.null(x$dispersion)) task$dispersion else x$dispersion
    spec <- estimateSignalNoise(y, task$family, dispersion = dispersion,
      correlation = task$ctl$correlation, ncores = task$threads)$spec
  }
  phi <- spec$dispersion
  if (length(phi)!=1L || !is.finite(phi) || phi<=0) stop("Invalid count dispersion.")
  a <- if (is.null(task$groups)) y else aggregateChannels(y, task$groups)
  alpha <- triplet_background(b, a, phi)
  list(Y = a/phi, bg = (b %*% alpha + 1e-8)/phi, background = b, alpha = alpha, spec = spec)
}

# Each 128-scan core has two proposal radii of context on both sides.
# The shared spectrum has unit sum. Each positive profile has its own
# mode and shape. Restore areas in unscaled count units before pooling.
triplet_dictionary <- function(data, radius = 14L, core = 128L) {
  n <- nrow(data[[1L]]$Y)
  m <- ncol(data[[1L]]$Y)
  b <- length(data)
  price <- presetLambda("support", p = b*n, n = b*n)
  chunks <- lapply(seq.int(1L, n, by = core), function(left) {
    right <- min(n, left+core-1L)
    idx <- seq.int(max(1L, left-2L*radius), min(n, right+2L*radius))
    slice <- function(key) {
      y <- vapply(data, function(x) x[[key]][idx, , drop = FALSE],
                  matrix(0, length(idx), m), USE.NAMES = FALSE)
      dim(y) <- c(length(idx), m, b)
      y
    }
    a <- triplet_atoms(slice("Y"), slice("bg"), radius, 3L, 2L, 6, price)
    if (any(!is.finite(a$objective)) ||
        any(diff(a$objective) > 1e-6 + 1e-10*abs(utils::head(a$objective, -1L))) ||
        a$error > 1e-6) stop("Invalid local count factorisation.")
    # Using the strongest apex assigns each proposal to a single core.
    apex <- idx[a$apex]
    keep <- which(apex >= left & apex <= right)
    if (!length(keep)) return(NULL)
    H <- lapply(seq_along(data), function(s) {
      h <- matrix(a$H[, s, keep, drop = FALSE], length(idx), length(keep))
      ij <- which(h>0, arr.ind = TRUE)
      Matrix::sparseMatrix(i = idx[ij[,1L]], j = ij[,2L], x = h[ij],
                           dims = c(n, length(keep)))
    })
    list(H = H, C = a$C[,keep,drop=FALSE], S = a$S[,keep,drop=FALSE])
  })
  chunks <- Filter(Negate(is.null), chunks)
  if (!length(chunks)) return(vector("list", length(data)))
  C <- do.call(cbind, lapply(chunks, "[[", "C"))
  S <- do.call(cbind, lapply(chunks, "[[", "S"))
  lapply(seq_along(data), function(s) {
    live <- which(S[s,] > 0)
    if (!length(live)) return(NULL)
    H <- do.call(cbind, lapply(chunks, function(a) a$H[[s]]))
    H <- H[, live, drop = FALSE]
    ord <- order(sinmf_landmarks(H, seq_len(n))$windows[, 3L], live)
    k <- live[ord]
    z <- data[[s]]
    list(H = H[, ord, drop = FALSE],
         S = t(C[, k, drop = FALSE]) * (S[s, k]*z$spec$dispersion),
         background = z$background, alpha = z$alpha, spec = z$spec,
         grouped_dictionary = TRUE, staged_background = NA)
  })
}

sinmf_prepare_triplet <- function(job) {
  start <- triplet_dictionary(lapply(job$batch, triplet_input))
  lapply(job$save, function(i) {
    task <- job$batch[[i]]
    # Preserve the individual initializer for a weak or empty sample.
    if (!is.null(start[[i]])) {
      task$triplet <- start[[i]]
      task$block_size <- length(job$batch)
      task$triplet_start <- job$batch[[1L]]$s
    }
    sinmf_prepare_sample(task)
  })
}
