# The native GCMSprime comparator on the same observed count matrices.
runGCMSprimeWindow <- function(samples = 1:16, directory, ncores = 4L) {
  d <- NMFbenchmarks::nmfBenchmarkWindow(samples)
  if (!dir.create(directory)) stop("Choose a fresh directory for CDFs and exports.")
  inputs <- file.path(directory, "input")
  dir.create(inputs)
  files <- file.path(inputs, paste0(names(d$Y), ".cdf"))
  for (i in seq_along(files))
    GCMSprime::writeGCMSCDF(d$Y[[i]], files[i], time = d$time[[i]], mass = d$mass,
      acquired_at = as.POSIXct("2026-11-01", tz = "UTC") + samples[i]*3600)
  standard <- readRDS(system.file("extdata", "standard-psf.rds", package = "NMFbenchmarks",
                                  mustWork = TRUE))
  set.seed(171117L)
  if (length(files) == 1L)
    GCMSprime::gcmsDeco(files, msp_file = file.path(directory, "peaks.msp"), ncores = ncores,
                        psf_control = list(standard = standard))
  else GCMSprime::gcmsDeco(inputs, output_dir = file.path(directory, "analysis"),
                           ncores = ncores, psf_control = list(standard = standard),
                           batch = list(workers = 1L, coupling = list(penalty_search = TRUE)))
}
