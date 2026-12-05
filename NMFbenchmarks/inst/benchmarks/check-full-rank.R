# Supply a directory produced by GCMSbenchmark's prepareFullBenchmark().
checkFullRank <- function(directory) {
  reference <- readRDS(file.path(directory, "reference-library.rds"))
  files <- sort(list.files(file.path(directory, "input"), "[.]cdf$", full.names = TRUE))
  stopifnot(length(files) == 16L, nrow(reference$P) == 1000L)
  mass <- 30:579
  read_scans <- function(file) {
    nc <- ncdf4::nc_open(file)
    on.exit(ncdf4::nc_close(nc))
    count <- ncdf4::ncvar_get(nc, "point_count")
    first <- ncdf4::ncvar_get(nc, "mass_values", start = 1, count = length(mass))
    stopifnot(length(count) == 10000L, all(count == length(mass)), identical(as.integer(first), mass))
    matrix(ncdf4::ncvar_get(nc, "intensity_values"), ncol = length(mass), byrow = TRUE)
  }
  # Positive controls use a feasible, supplied rank in one benchmark window.
  local <- NMFbenchmarks::nmfBenchmarkWindow(2L)
  matrices <- local$Y
  dimnames(matrices[[1L]]) <- list(as.character(local$time[[1L]]), as.character(local$mass))
  als <- alsace::doALS(matrices, PureS = alsace::opa(matrices, ncomp = 8L))
  ica <- osd::osd(matrices[[1L]], k = 8L, y.profile = NULL, res.method = "ica.osd")
  stopifnot(identical(dim(als$S), c(550L, 8L)), identical(dim(ica$S), c(550L, 8L)),
            all(is.finite(als$S)), all(is.finite(ica$S)))

  samples <- lapply(files, read_scans)
  spectra <- matrix(0, length(mass), nrow(reference$P))
  spectra[match(reference$mass, mass), ] <- t(as.matrix(reference$P))
  stopifnot(all(colSums(spectra) > 0))
  outcome <- function(expr) tryCatch({force(expr); "completed"}, error = function(e) conditionMessage(e))
  als_result <- outcome(alsace::doALS(samples, PureS = spectra))
  stacked <- do.call(rbind, samples)
  rm(samples)
  invisible(gc())
  ica_result <- outcome(osd::osd(stacked, k = nrow(reference$P), y.profile = NULL, res.method = "ica.osd"))
  data.frame(package = c("alsace", "osd"),
    version = vapply(c("alsace", "osd"), function(p) as.character(utils::packageVersion(p)), ""),
    samples = length(files), scans_per_sample = 10000L, ions = length(mass),
    requested_components = nrow(reference$P), result = c(als_result, ica_result), row.names = NULL)
}
