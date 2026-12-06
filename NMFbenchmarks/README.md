# NMFbenchmarks

Compare multiset multivariate curve resolution (MCR), nonnegative CANDECOMP/PARAFAC (CP) and flexible PARAFAC2 on the same scan-by-ion measurements. **CANDECOMP and PARAFAC are two names for the same decomposition.** CP shares the time profile and ion spectrum of each factor across injections, with one amplitude per injection. Flexible PARAFAC2 allows sample-specific time profiles coupled towards a common shape after an orthogonal transformation. MCR shares the spectra and estimates a separate profile in each sample. [Cohen & Bro](https://doi.org/10.1007/978-3-319-93764-9_9) · [Kolda & Bader](https://doi.org/10.1137/07070111X)

## Fit the published window

~~~r
remotes::install_github("tomwenseleers/logconNMF", subdir = "NMFbenchmarks",
                        dependencies = TRUE)
library(NMFbenchmarks)

one   <- benchmarkNMFWindow(2,    "ALS", rank = "parallel_cor", unimodal = TRUE)
batch <- benchmarkNMFWindow(1:16, "ALS", rank = "parallel_cor", unimodal = TRUE)
one$summary
batch$occurrences
~~~

The package includes the 150 scans around compound 250 in the full simulated benchmark, all 550 nominal masses, the simulated profiles and the spectra of compounds whose tails extend into the crop. Sample 002 contains eight interior compounds. Across all 16 injections, 15 interior compounds each occur eight times. The first acid and its flanking scans were chosen from the simulation design. Blind fits receive only the observed matrices. The evaluator uses the known spectra, profiles and sample-specific areas after fitting.

The measured comparison includes rank, recovered occurrences, unassigned calls, area error, acid recovery and timings for every run. [Results and acid elution profiles](BENCHMARK.md)

## Use the original MATLAB implementations

With a licensed MATLAB installation on the machine, run the two installers once. They fetch the authors' code, check its SHA-256 digest and save it to the user's R data directory. R ALS can run on its own. The original MCR-ALS distribution is a RAR archive and needs a RAR-capable bsdtar, 7-Zip or unar. [MCR-ALS 2.0 release](https://zenodo.org/records/6334791) · [Cohen's PARAFAC2 code](https://github.com/cohenjer/Tensor_codes/blob/a7452a7dd5a431a904d918abae9f875d2ada86ad/Coupled_Decomposition/NNP2/Parafac2_flex.m)

~~~r
installNMFtoolbox("MCR-ALS")
installNMFtoolbox("PARAFAC2")

tauler <- benchmarkNMFWindow(2, "MCR-ALS", rank = 8, unimodal = TRUE)
cp     <- benchmarkNMFWindow(1:16, "CP",       rank = 19, start = "psf")
pf2    <- benchmarkNMFWindow(1:16, "PARAFAC2", rank = 19, start = "psf")
~~~

To reuse an existing installation, set `MCR_ALS_TOOLBOX` or `PARAFAC2_TOOLBOX` to its directory. A custom installation root can also be set with `options(NMFbenchmarks.toolbox_dir = path)`. The `file` argument accepts a previously downloaded official archive or script for offline installation. Use the fit's `matlab` argument if the executable is outside the search path.

## Choose the rank and starting factors

- `rank = "native"` returns the singular values and explains how the selected implementation receives its component count. In Tauler's MATLAB GUI the analyst can inspect SVD and EFA, choose a count and initialise from pure variables or evolving factors. To open the same raw window there, run `writeMCRProject(nmfBenchmarkWindow(2)$Y, "mcr-project")`, open the generated `open_window.m` in MATLAB, run it and select `D`. For multiple injections, `row_end` gives the augmentation boundaries.
- `rank = 8`, for example, reproduces a chosen count. `rank = "parallel"` estimates it by within-sample channel permutations on the covariance scale. `rank = "parallel_cor"` gives every variable channel unit pooled variance for that diagnostic. Both use the original intensities for the subsequent fit. `nmfRankDiagnostics(Y, "efa")` gives forward and backward spectra on the original scan order of each sample.
- `start = "auto"` selects Tauler's original pure-variable routine with the GUI's 10% noise setting for MCR-ALS. The R ALS function requires initial estimates, so the adapter supplies NNDSVD concentration estimates and lets ALS update the spectra first. The flexible PARAFAC2 adapter uses the authors' seeded random starting scheme with the specified rank. `start = "psf"` uses GCMSprime’s fitted spectra, profiles and background. Its single-sample dictionary was estimated from sample 002 alone, using a separate PSF standard. These GCMSprime-assisted controls measure the subsequent solver refinement. The standalone comparisons use `start = "auto"` on raw counts.
- To fit other data, pass a matrix or list to `nmfBenchmark(Y, ...)`. To supply your own warm start, use `start = list(S = spectra, H = profiles)` and optionally `background = backgrounds`. Columns must represent the same ions in the same order. The tensor methods need common scan grids. `GCMSbenchmark()` in the companion package accepts ANDI-MS files and exports the resulting profiles and spectra. [GCMSbenchmark](https://github.com/tomwenseleers/GCMSprime/tree/master/GCMSbenchmark)

The returned spectra sum to one, with abundance in the scan-wise total-ion profiles. `elapsed_s` measures the full fitting call, including rank selection, initialisation and MATLAB startup where applicable. `solver_s` measures the numerical solver. Loading a saved PSF dictionary, computing that dictionary and truth scoring are outside those two timers.

~~~r
source(system.file("benchmarks/run-window.R", package = "NMFbenchmarks"))
all_methods <- runWindowComparison()
all_methods$summary
~~~

To run the calibrated GCMSprime comparison on the same counts, source
`system.file("benchmarks/run-gcmsprime.R", package = "NMFbenchmarks")` and call
`runGCMSprimeWindow(1:16, tempfile())` with GCMSprime installed. The recipe
includes the PSF calibration from the independent standard.

## Direct fits at rank 1,000 in alsace and osd

Both packages fitted eight supplied components to the 150-scan window from sample 002. On the full batch, we passed all 16 matrices and the 1,000 true spectra to `alsace::doALS()` (1.30.0). Its initialisation takes one ion column per supplied spectrum and stopped at 550 available columns. We also passed all 160,000 scans stacked on the same 550 ions to `osd` (0.1). Its ICA-OSD solver rejected the requested 1,000 components because ICA requires at least that many ion columns. These limits apply to a single direct fit. The full-chromatogram benchmark fitted unimodal MCR-ALS in overlapping windows and joined reciprocal spectral matches across neighbouring windows. It returned 1,506 aligned groups for a true rank of 1,000. [Full benchmark](https://tomwenseleers.github.io/GCMSprime/articles/benchmarks.html) [Reproducible R check](https://github.com/tomwenseleers/logconNMF/blob/master/NMFbenchmarks/inst/benchmarks/check-full-rank.R) · [Recorded results](https://github.com/tomwenseleers/logconNMF/blob/master/NMFbenchmarks/inst/benchmarks/full-rank-eligibility.csv)

The check uses the CDFs and reference library written by `prepareFullBenchmark()` in the GCMSbenchmark 16-chromatogram recipe. It uses alsace 1.30.0 from the Bioconductor 3.14 archive, osd 0.1 and ncdf4. [Archived alsace source](https://github.com/bioc/alsace/tree/d0e09b283da2b4869d5d6e6801399676246bc5bc) · [GCMSbenchmark recipe](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/inst/benchmarks/simulated-16.R)

~~~r
source(system.file("benchmarks/check-full-rank.R", package = "NMFbenchmarks"))
checkFullRank("full-chromatograms")
~~~
