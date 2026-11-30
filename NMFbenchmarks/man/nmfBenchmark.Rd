\name{nmfBenchmark}
\alias{nmfBenchmark}
\alias{benchmarkNMFWindow}
\alias{nmfBenchmarkWindow}
\alias{nmfBenchmarkStart}
\alias{nmfRankDiagnostics}
\alias{scoreNMFBenchmark}
\title{Fit and score chromatographic matrix and tensor factorisations}
\description{Fit one or more scan-by-ion matrices, inspect the component count
or reproduce the 150-scan window around a shark-fin acid.}
\usage{
benchmarkNMFWindow(samples = 1:16, method = "ALS", rank = "parallel",
  start = "auto", ...)
nmfBenchmark(Y, method = c("ALS", "MCR-ALS", "PARAFAC2", "CP"),
  rank = "parallel", start = "auto", background = NULL,
  unimodal = FALSE, maxiter = 100L, tolerance = NULL, permutations = 19L,
  seed = 1L, matlab = Sys.which("matlab"), toolbox = NULL, threads = 1L,
  timeout = 1800, weak_coupling = FALSE)
nmfBenchmarkWindow(samples = 1:16)
nmfBenchmarkStart(rank, samples = 1:16)
nmfRankDiagnostics(Y, type = c("svd", "parallel", "parallel_cor", "efa"),
  permutations = 19L, seed = 1L, step = 10L)
scoreNMFBenchmark(fit, window, cosine = .70, occurrence = .01)
}
\arguments{
\item{Y}{One numeric matrix or a list with the same ordered ion channels.}
\item{samples}{Indices in the published 16-sample window. Sample 002 is the first with the acid.}
\item{method}{R package \pkg{ALS}, the original MATLAB MCR-ALS 2.0 toolbox,
the Cohen--Bro MATLAB flexible PARAFAC2 implementation, or a nonnegative CP control implemented in MATLAB. CANDECOMP and PARAFAC are two names for CP.}
\item{rank}{A positive component count, \code{"parallel"} for the benchmark's permutation rule,
\code{"parallel_cor"} for the same rule after standardising channel variances,
or \code{"native"} to return the SVD diagnostic and the decisions required by the original software.}
\item{start}{\code{"auto"} chooses NNDSVD for R ALS and CP, the toolbox pure-variable routine
for MATLAB MCR-ALS, and a seeded random initialisation for PARAFAC2. \code{"native"} requests
an upstream initialisation. R ALS requires starting factors. Alternatively supply \code{"nndsvd"}
or a list with nonnegative \code{S} (factors by ions) and optional \code{H} (scans by factors per
sample). A warm tensor fit requires both. For \code{benchmarkNMFWindow} only, \code{"psf"} loads the
measured starting factors and estimated background for all 16 samples or for sample 002 alone.}
\item{background}{Optional matrix or list to subtract from the observations before fitting.}
\item{unimodal}{Apply per-sample unimodality in the two MCR implementations.
R ALS uses a common scan ordering of equal length for this constraint.}
\item{maxiter}{Maximum number of updates in the chosen implementation.}
\item{tolerance}{Native stopping parameter, in the units of the particular MCR implementation.
The R default is 0.001 relative RSS change. The toolbox benchmark uses 0.001 percent sigma change.}
\item{permutations,seed}{Number of null replicates and reproducible random seed. The seed also controls random MATLAB starts.}
\item{matlab,toolbox}{MATLAB executable and directory holding the selected author's code.
See \code{\link{installNMFtoolbox}}.}
\item{threads,timeout}{Maximum MATLAB computational threads and seconds per MATLAB process, including startup.}
\item{weak_coupling}{Use fixed weak coupling (initial level 0.01 and multiplier 1) in flexible PARAFAC2.}
\item{type,step}{Uncentred singular values, within-sample permutation parallel analysis,
or forward and backward uncentred singular values at every \code{step} scans and the endpoints of each sample.}
\item{fit,window}{A completed benchmark fit and its labelled validation window.}
\item{cosine,occurrence}{Minimum spectral cosine and the relative area threshold within each factor
across the selected samples. Zero profiles never generate calls.}
\item{...}{Other arguments to \code{nmfBenchmark}.}
}
\details{
The R ALS function requires initial concentration estimates. The toolbox SVD and EFA
workflows require the analyst to choose a component count. To reproduce a manual selection,
inspect \code{nmfRankDiagnostics} and pass the chosen integer. The optional automatic
rule centres each channel within sample, independently permutes scan order within each
sample and channel, and retains consecutive singular values exceeding their corresponding
95th-percentile null values. An empty selected model has rank zero. Ordered EFA diagnostics
are computed separately for each sample. The simulated truth is used only by the scorer.
A packaged PSF start uses spectra, elution profiles and an estimated background from
GCMSprime. For the single-sample control all three were estimated from sample 002 alone.
These controls time refinement from prepared factors. The standalone comparisons
use data-only starts on the raw counts.

The scorer first assigns shared spectra to interior reference spectra by maximum cardinality
above the cutoff, breaking ties by total cosine. It then checks sample presence. Additional
calls earn credit for an outside-window tail only when both spectral and profile cosines
reach the cutoff and the true tail contributes at least one count. Missed spectral
identities contribute zero area in the all-occurrence median
\code{median_area_error_pct}. For detected true occurrences,
\code{median_tp_area_error_pct}, \code{q25_tp_area_error_pct} and
\code{q75_tp_area_error_pct} report the median and quartiles of the absolute
percentage area error \eqn{100 |\hat A/A-1|}. The observed range is returned
in \code{min_tp_area_error_pct} and \code{max_tp_area_error_pct}. These five
summaries are missing when there are no true positives.
}
\value{The fit includes unit-sum spectra \code{S}, total-ion profiles \code{H},
the requested/selected \code{rank}, \code{rank_source}, \code{iterations} when available,
\code{solver_s} and \code{elapsed_s}. The last includes rank selection, initialisation and MATLAB
startup. A native rank inquiry returns \code{status="rank_required"} and diagnostics.
The window helper returns the fit, summary, assignments and per-occurrence measurements.
The data reader returns observations, scan times in minutes, nominal masses, interior and
edge truth, acid ID and the original scan indices. The PSF helper returns starting
factors and background suitable for \code{do.call}.}
\examples{
d <- nmfBenchmarkWindow(2)
head(nmfRankDiagnostics(d$Y)$singular)
if (requireNamespace("ALS", quietly = TRUE)) {
  b <- benchmarkNMFWindow(2, "ALS", rank = 3, unimodal = TRUE, maxiter = 4)
  b$summary
}
}
