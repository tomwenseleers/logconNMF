nmfBenchmark <- function(Y, method = c("ALS", "MCR-ALS", "PARAFAC2", "CP"),
                         rank = "parallel", start = "auto", background = NULL,
                         unimodal = FALSE, maxiter = 100L, tolerance = NULL,
                         permutations = 19L, seed = 1L, matlab = Sys.which("matlab"),
                         toolbox = NULL, threads = 1L, timeout = 1800,
                         weak_coupling = FALSE) {
  method <- match.arg(method)
  y <- matrices(Y)
  n <- vapply(y, nrow, 0L)
  m <- ncol(y[[1L]])
  maxiter <- whole_number(maxiter, "maxiter")
  threads <- whole_number(threads, "threads")
  seed <- whole_number(seed, "seed", 0L)
  if (!is.numeric(timeout) || length(timeout) != 1L || !is.finite(timeout) || timeout <= 0)
    stop("timeout must be positive seconds.")
  if (!is.logical(unimodal) || length(unimodal) != 1L || is.na(unimodal) ||
      !is.logical(weak_coupling) || length(weak_coupling) != 1L || is.na(weak_coupling))
    stop("unimodal and weak_coupling must be TRUE or FALSE.")
  if (weak_coupling && method != "PARAFAC2") stop("weak_coupling requires PARAFAC2.")
  tensor <- method %in% c("PARAFAC2", "CP")
  if (tensor && (length(n) < 2L || length(unique(n)) != 1L))
    stop("The tensor implementations require multiple equal-length scan grids.")
  if (tensor && unimodal) stop("The tensor implementations do not offer unimodality.")
  if (!is.null(tolerance) && (tensor || !is.numeric(tolerance) || length(tolerance) != 1L ||
      !is.finite(tolerance) || tolerance <= 0))
    stop("Set a positive tolerance for ALS or MCR-ALS.")
  tic <- proc.time()[["elapsed"]]
  x <- y
  if (!is.null(background)) {
    b <- matrices(background)
    if (!identical(lapply(unname(b), dim), lapply(unname(x), dim)))
      stop("Supply a background of the same shape as each sample.")
    x <- Map("-", x, b)
  }
  source <- "supplied"
  diag <- NULL
  if (is.character(rank)) {
    rank <- match.arg(rank, c("parallel", "parallel_cor", "native"))
    if (rank == "native") {
      diag <- nmfRankDiagnostics(x)
      return(list(status = "rank_required", method = method, diagnostics = diag,
                  message = switch(method,
                    "MCR-ALS" = "Choose a rank from the toolbox SVD or EFA display, then pass that integer; the toolbox offers pure-variable or EFA starting estimates.",
                    "ALS" = "ALS requires starting concentration matrices whose column count fixes the rank.",
                    "The tensor routine requires a component count.")))
    }
    source <- rank
    diag <- nmfRankDiagnostics(x, rank, permutations, seed)
    rank <- diag$rank
  }
  r <- whole_number(rank, "rank", 0L)
  if (r == 0L && source == "supplied") stop("Supply a positive integer rank.")
  mode <- if (is.list(start)) "supplied" else match.arg(start, c("auto", "native", "nndsvd"))
  if (mode == "auto") mode <- switch(method, "MCR-ALS" = "native",
                                      "PARAFAC2" = "native", "nndsvd")
  if (mode == "native" && method %in% c("ALS", "CP"))
    stop(method, " requires starting factors. Use start='nndsvd' or supply a list.")
  if ((method == "MCR-ALS" || mode == "nndsvd") && r > min(sum(n), m))
    stop("The requested rank exceeds the dimension available to the SVD.")
  if (method == "PARAFAC2" && r > min(n, m))
    stop("PARAFAC2 needs enough scans and channels for its orthogonal factors.")
  clock <- function() proc.time()[["elapsed"]]
  scale <- max(vapply(y, function(a) max(abs(a)), 0.))
  if (scale == 0) scale <- 1
  x <- lapply(x, "/", scale)
  h <- s <- NULL
  if (mode == "supplied") {
    s <- start$S
    if (!is.matrix(s) || !is.numeric(s) || !identical(dim(s), c(r, m)) ||
        any(!is.finite(s)) || any(s < 0) || any(rowSums(s) == 0))
      stop("start$S must contain one finite, nonnegative, nonempty spectrum per factor.")
    h <- start$H
    if (!is.null(h)) {
      h <- matrices(h)
      if (length(h) != length(n) || any(vapply(h, nrow, 0L) != n) ||
          any(vapply(h, ncol, 0L) != r) || any(vapply(h, min, 0.) < 0))
        stop("start$H must have the same scan rows as Y and one column per factor.")
      h <- lapply(h, "/", scale)
    } else if (tensor) stop("Supply both H and S for a warm tensor fit.")
  }
  if (mode == "nndsvd" && r) h <- nndsvd_profiles(x, r)
  if (r == 0L) {
    h <- lapply(n, function(a) matrix(numeric(), a, 0L))
    ans <- list(S = matrix(numeric(), 0L, m), H = h, iterations = 0L, solver_s = 0)
  } else if (method == "ALS") {
    if (!requireNamespace("ALS", quietly = TRUE)) stop("Install the R package ALS.")
    if (is.null(h)) h <- lapply(n, matrix, data = 0, ncol = r)
    if (unimodal && length(unique(n)) > 1L)
      stop("ALS uses one ordering vector for unimodality. Supply equal-length scan grids.")
    args <- list(CList = h, PsiList = x, S = matrix(0, m, r),
                 maxiter = maxiter, uniC = unimodal)
    if (length(unique(n)) > 1L) args$WList <- lapply(n, matrix, data = 1, ncol = m)
    if (!is.null(s)) { args$S <- t(s); args$optS1st <- FALSE }
    if (!is.null(tolerance)) args$thresh <- tolerance
    t0 <- clock()
    fit <- do.call(ALS::als, args)
    ans <- list(S = t(fit$S), H = fit$CList, iterations = fit$iter - 1L, solver_s = clock() - t0)
  } else {
    ans <- matlab_fit(x, method, r, h, s, mode, maxiter, tolerance, unimodal, weak_coupling,
                      matlab, toolbox, threads, timeout, seed)
  }
  total <- rowSums(ans$S)
  if (any(!is.finite(total)) || any(ans$S < 0) ||
      any(vapply(ans$H, function(a) any(!is.finite(a)) || any(a < 0), TRUE)))
    stop("The solver returned invalid factors.")
  ans$S <- ans$S / ifelse(total > 0, total, 1)
  if (r) ans$H <- lapply(ans$H, function(a) sweep(a, 2L, total * scale, "*"))
  names(ans$H) <- names(y)
  ans$rank <- r
  ans$rank_source <- source
  ans$start <- mode
  ans$method <- method
  ans$diagnostics <- diag
  ans$status <- "ok"
  ans$elapsed_s <- clock() - tic
  ans
}
