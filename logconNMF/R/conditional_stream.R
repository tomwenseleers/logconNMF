# Estimate the three rectangular working arrays before the first lift.
# Compact profiles, spectra, spline bases, workers and the operating system
# still need headroom. The optional budget can lower the available amount.
cc_storage_plan <- function(parts, channels, available = cc_available_memory()) {
  request <- getOption("logconNMF.storage", "auto")
  if (!is.character(request) || length(request) != 1L ||
      !request %in% c("auto", "cache", "recompute"))
    stop("logconNMF.storage must be 'auto', 'cache' or 'recompute'.", call. = FALSE)
  cap <- getOption("logconNMF.memory_MiB")
  if (!is.null(cap) && (!is.numeric(cap) || length(cap) != 1L ||
      !is.finite(cap) || cap <= 0))
    stop("logconNMF.memory_MiB must be a positive finite number.", call. = FALSE)
  if (length(available) != 1L || !is.finite(available) || available < 0)
    available <- NA_real_
  bytes <- 8 * as.double(channels) * sum(vapply(parts, function(x) length(x$time), 0))
  MiB <- 1024^2
  usable <- if (is.na(available)) 4096 * MiB else available
  if (!is.null(cap)) usable <- min(usable, cap * MiB)
  recompute <- request == "recompute" || (request == "auto" && 3 * bytes > .60 * usable)
  workspace <- function(name, default) {
    value <- getOption(paste0("logconNMF.", name, "_MiB"), default)
    if (recompute) min(value, max(1, .15 * usable / MiB)) else value
  }
  list(requested = request, mode = if (recompute) "recompute" else "cache",
       array_bytes = bytes, available_bytes = available, budget_bytes = usable,
       profile_MiB = workspace("profile", 1536),
       stripe_MiB = workspace("stripe", if (recompute) 4096 else 768))
}

# The compact model always contains the current coefficients. All changes to
# the prediction must follow those coefficients, including restores, fusions
# and fixed neighbours of a regional proposal. No input data are modified.
cc_bind_predictions <- function(x, background, state) {
  if (is.null(state)) {
    bind_matrix(x, "bg", background)
    bind_matrix(x, "mu", background)
  } else {
    x$implicit <- state
    x$bg <- structure(list(dim = dim(x$y), model = x, background = TRUE),
                      class = "ooc_matrix")
    x$mu <- structure(list(dim = dim(x$y), model = x, background = FALSE),
                      class = "ooc_matrix")
  }
}

cc_read_sweep <- function(data, buffers, first, width, profiles, threads) {
  if (!is.null(data[[1L]]$implicit))
    cc_stream_io(data, buffers, first, width, profiles, threads)
  else
    disk_sweep_io(data, buffers, first, width, profiles, FALSE, threads)
}

cc_budget <- function(x, key, default) {
  if (is.null(x$implicit)) getOption(paste0("logconNMF.", key), default)
  else x$implicit$storage[[key]]
}
