matlab_fit <- function(x, method, r, h, s, mode, maxiter, tol, uni, weak,
                       matlab, toolbox, threads, timeout, seed) {
  for (pkg in c("R.matlab", "processx"))
    if (!requireNamespace(pkg, quietly = TRUE)) stop("Install ", pkg, " for MATLAB fits.")
  if (length(matlab) != 1L || !nzchar(matlab) || !file.exists(matlab))
    stop("Set matlab to the installed MATLAB executable.")
  if (method != "CP") {
    info <- tool_info(method)
    if (is.null(toolbox)) toolbox <- Sys.getenv(info$env, file.path(tool_cache(), method))
    toolbox <- tool_path(toolbox, info$target)
    if (is.null(toolbox)) stop("Run installNMFtoolbox('", method, "') or set toolbox.")
  } else toolbox <- ""
  work <- tempfile("nmf-matlab-")
  dir.create(work)
  on.exit(unlink(work, recursive = TRUE), add = TRUE)
  n <- vapply(x, nrow, 0L)
  path <- function(name) file.path(work, name)
  write <- list(con = path("input.mat"), X = do.call(rbind, x), rows = as.double(n),
                rankGiven = as.double(r), iterations = as.double(maxiter),
                threads = as.double(threads), seed = as.double(seed),
                tolerance = if (is.null(tol)) .001 else tol,
                unimodal = as.double(uni), weak = as.double(weak))
  if (!is.null(h)) write$H0 <- do.call(rbind, h)
  if (!is.null(s)) write$S0 <- s
  do.call(R.matlab::writeMat, write)
  quote_mat <- function(z) paste0("'", gsub("'", "''", z, fixed = TRUE), "'")
  path_script <- system.file("matlab", package = "NMFbenchmarks", mustWork = TRUE)
  cmd <- sprintf("addpath(%s); nmf_backend(%s,%s,%s,%s)", quote_mat(path_script),
                 quote_mat(normalizePath(work, winslash = "/")), quote_mat(method),
                 quote_mat(toolbox), quote_mat(mode))
  proc <- processx::run(matlab, c("-batch", cmd), timeout = timeout, error_on_status = FALSE)
  if (proc$status != 0L || !file.exists(path("fit.mat")))
    stop("MATLAB fit failed: ", paste(utils::tail(strsplit(paste(proc$stdout, proc$stderr),
         "\n", fixed = TRUE)[[1L]], 15L), collapse = "\n"))
  res <- R.matlab::readMat(path("fit.mat"), fixNames = FALSE)
  list(S = matrix(res$S, r, ncol(x[[1L]])), H = split_rows(matrix(res$H, sum(n), r), n),
       iterations = as.integer(res$iter), solver_s = as.numeric(res$sec),
       matlab_init_s = as.numeric(res$initSec))
}
