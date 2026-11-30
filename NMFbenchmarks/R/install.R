tool_info <- function(method) {
  switch(method,
    "MCR-ALS" = list(target = "alsOptimization.m", env = "MCR_ALS_TOOLBOX",
      url = "https://zenodo.org/records/6334791/files/mcr_toolbox2_updated_070721.rar?download=1",
      sha = "d904bafecf63f80cb740a1971544c50041806a9f24b6806564d74a306512a0d4"),
    "PARAFAC2" = list(target = "Parafac2_flex.m", env = "PARAFAC2_TOOLBOX",
      url = paste0("https://raw.githubusercontent.com/cohenjer/Tensor_codes/",
        "a7452a7dd5a431a904d918abae9f875d2ada86ad/Coupled_Decomposition/NNP2/Parafac2_flex.m"),
      sha = "ae5aaacb4aca6fa28593d047efc0fee3fcac9db631e4c8ac91d2c932d34d71de"))
}

tool_path <- function(root, target) {
  if (length(root) != 1L || is.na(root) || !nzchar(root)) return(NULL)
  if (file.exists(file.path(root, target))) return(normalizePath(root, winslash = "/"))
  if (!dir.exists(root)) return(NULL)
  paths <- list.files(root, recursive = TRUE, full.names = TRUE)
  paths <- paths[basename(paths) == target]
  if (length(paths) > 1L) stop("Multiple copies of ", target, " found. Specify the desired folder.")
  if (length(paths)) normalizePath(dirname(paths), winslash = "/")
}

tool_cache <- function() getOption("NMFbenchmarks.toolbox_dir",
                                  tools::R_user_dir("NMFbenchmarks", "data"))

installNMFtoolbox <- function(method = c("MCR-ALS", "PARAFAC2"), dest = tool_cache(),
                              file = NULL) {
  method <- match.arg(method)
  spec <- tool_info(method)
  target <- file.path(dest, method)
  for (root in c(Sys.getenv(spec$env), target)) {
    found <- tool_path(root, spec$target)
    if (!is.null(found)) return(invisible(found))
  }
  if (file.exists(target)) stop("An incomplete installation already exists in ", target, ".")
  if (!requireNamespace("digest", quietly = TRUE)) stop("Install digest to verify the download.")
  dir.create(dest, recursive = TRUE, showWarnings = FALSE)
  stage <- tempfile("stage-", tmpdir = dest)
  if (!dir.create(stage)) stop("Cannot write in ", dest)
  on.exit(unlink(stage, recursive = TRUE), add = TRUE)
  contents <- file.path(stage, "contents")
  dir.create(contents)
  if (is.null(file)) {
    file <- file.path(stage, "download")
    utils::download.file(spec$url, file, mode = "wb", quiet = TRUE)
  }
  if (!identical(digest::digest(file = file, algo = "sha256"), spec$sha))
    stop("The file differs from the tested upstream release (SHA-256 mismatch).")
  if (method == "PARAFAC2") {
    if (!file.copy(file, file.path(contents, spec$target))) stop("Could not copy the script.")
  } else {
    seven <- unname(Sys.which("7z"))
    if (!nzchar(seven) && .Platform$OS.type == "windows") {
      candidate <- file.path(Sys.getenv("ProgramFiles"), "7-Zip", "7z.exe")
      if (file.exists(candidate)) seven <- candidate
    }
    extractors <- unname(Sys.which(c("bsdtar", "unar", "tar")))
    for (exe in unique(c(extractors, seven))) {
      if (!nzchar(exe)) next
      args <- switch(tolower(tools::file_path_sans_ext(basename(exe))),
        "7z" = c("x", "-y", paste0("-o", contents), file),
        "unar" = c("-f", "-o", contents, file), c("-xf", file, "-C", contents))
      status <- suppressWarnings(system2(exe, vapply(args, shQuote, ""), stdout = TRUE, stderr = TRUE))
      if (is.null(attr(status, "status")) && !is.null(tool_path(contents, spec$target))) break
    }
  }
  if (is.null(tool_path(contents, spec$target))) stop("Install a RAR-capable bsdtar, 7-Zip or unar, then retry.")
  if (!file.rename(contents, target) && is.null(tool_path(target, spec$target)))
    stop("Could not finish the installation in ", target)
  invisible(tool_path(target, spec$target))
}
