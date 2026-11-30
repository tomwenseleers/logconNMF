writeMCRProject <- function(Y, directory, toolbox = NULL) {
  x <- matrices(Y)
  if (!requireNamespace("R.matlab", quietly = TRUE)) stop("Install R.matlab to export a MATLAB project.")
  if (is.null(toolbox)) toolbox <- Sys.getenv("MCR_ALS_TOOLBOX", file.path(tool_cache(), "MCR-ALS"))
  routines <- tool_path(toolbox, "alsOptimization.m")
  if (is.null(routines)) stop("Run installNMFtoolbox('MCR-ALS') or set toolbox.")
  main <- tool_path(dirname(routines), "mcr_main.m")
  if (is.null(main)) stop("Select the complete GUI distribution of MCR-ALS 2.0.")
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
  directory <- normalizePath(directory, winslash = "/", mustWork = TRUE)
  script <- file.path(directory, "open_window.m")
  data <- file.path(directory, "window.mat")
  if (any(file.exists(c(script, data)))) stop("Choose a directory without open_window.m or window.mat.")
  temp <- tempfile("mcr-", tmpdir = directory, fileext = ".mat")
  on.exit(unlink(temp), add = TRUE)
  n <- vapply(x, nrow, 0L)
  R.matlab::writeMat(temp, D = do.call(rbind, x), row_end = cumsum(n))
  if (!file.rename(temp, data)) stop("Could not publish window.mat.")
  quote_path <- function(p) paste0("'", gsub("'", "''", p, fixed = TRUE), "'")
  writeLines(c(sprintf("addpath(genpath(%s));", quote_path(main)),
               "load(fullfile(fileparts(mfilename('fullpath')), 'window.mat'));",
               "% Select D in the toolbox. row_end gives the last scan of each injection.",
               "mcr_main;"), script)
  invisible(c(script = script, data = data))
}
