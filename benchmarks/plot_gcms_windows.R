# These are the direct logconNMF fits in benchmark_gcms_windows.R.
# The plot method reads the observed traces from a temporary CDF.
plot_gcms_window <- function(model, Y, name) {
  library(GCMSprime)
  library(Matrix)
  cdf <- tempfile(fileext = ".cdf")
  on.exit(unlink(cdf), add = TRUE)
  writeGCMSCDF(Y, cdf)
  raw <- GCMSprime:::GCMS_read_cdf(cdf, NULL)
  # The separate alkane reference attached to Y is not part of this CDF.
  stopifnot(identical(dim(raw$Y), dim(Y)),
            all(raw$Y == Y),
            identical(as.numeric(raw$mass), as.numeric(colnames(Y))),
            isTRUE(all.equal(as.numeric(raw$time), as.numeric(rownames(Y)))))
  x <- structure(list(model = model, time = raw$time, mass = raw$mass,
                      sample_name = name, cdf_file = cdf, ion_threshold = 0.001),
                 class = "GCMSdeco")
  image <- function(suffix, height, ...) {
    path <- file.path("logconNMF/man/figures",
                      paste0("gcms-data", substr(name, 9L, 9L), "-", suffix, ".png"))
    ragg::agg_png(path, width = 1800, height = height, res = 180)
    on.exit(grDevices::dev.off())
    plot(x, ...)
  }
  image("traces", 600, type = "lines", nrows = 1L,
        minutes_per_panel = diff(range(x$time)) + .01, labels = TRUE)
  image("heatmaps", 2200, type = "heatmap")
  H <- as.matrix(model$H)
  at <- colSums(H * x$time)
  width <- sqrt(colSums(H * outer(x$time, at, "-")^2))
  show <- head(order(-rowSums(as.matrix(model$S))), 6L)
  if (!which.max(width) %in% show) show[length(show)] <- which.max(width)
  image("profiles-spectra", 2200, type = "profiles", which = sort(show), nrows = 6L)
}
