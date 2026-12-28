#' Fit a log-concave factorization with automatic rank selection
#'
#' Estimate ordered, nonnegative log-concave profiles and channel loadings from
#' one signal or several related samples. The information criterion selects the
#' number of components. Simultaneous fits share spectra while retaining the
#' original scan grids and estimating a separate profile and area for each
#' occurrence.
#'
#' @name logconNMF
#' @order 1
#' @param y A numeric scans-by-channels matrix or vector for one sample, or a
#'   list of at least two sample descriptions for a simultaneous fit. Each
#'   description contains `y` and increasing `time`, with optional `X`,
#'   `background`, `fit`, `weights`, `offset`, `exposure`, `dispersion`,
#'   `theta`, `sample_id`, `group`, `small_width` and `edges`. Supply
#'   observations, weights, offsets or initial fits as RDS paths to
#'   read them from disk. Samples share channel names and order. List names
#'   supply sample IDs when the descriptions omit `sample_id`.
#' @param X Candidate profile matrix for a single sample, such as the sparse
#'   design from [estimatePSF()]. In a simultaneous fit, supply it in each sample
#'   description or let the simultaneous initializer estimate it.
#' @param lambda An information criterion (`"gic"`, `"aic"`, `"bic"`,
#'   `"ebic"` or `"mbic"`) or a nonnegative numeric penalty per selection
#'   degree of freedom, before any temporal information adjustment. With the general solver and
#'   \eqn{m} channels, a single component incurs \eqn{m\lambda}; in a
#'   simultaneous fit a shared spectrum incurs \eqn{(m-1)\lambda} and an
#'   occurrence incurs \eqn{\lambda}.
#' @param precluster Maximum channel groups or a saved [channelGroups()] map.
#'   `"auto"` uses the original channels for a single sample and up to 32
#'   common groups for a simultaneous fit. `FALSE` or `NULL` disables aggregation.
#'   Final fits use every original channel.
#' @param correlation Lag-one working information adjustment. `NULL` uses the
#'   fitter's default (`"auto"` for one sample and `"none"` for simultaneous fits),
#'   or `control$correlation` if supplied for a simultaneous fit.
#' @param control Named controls. In both fitting modes, `refinement_sweeps`
#'   (default 0) requests extra alternating updates. With `selective=TRUE`,
#'   long refinements revisit every component on the first, every tenth and the
#'   final sweep. Between these audits they update components whose relative
#'   profiles or spectra changed by at least 0.0001 on the last audit.
#'   The local search also schedules initial and post-matching sweeps this
#'   way. Set `selective=TRUE` explicitly for early scheduling with other
#'   controls. Partial sweeps hold the background fixed. Native count fits
#'   check apparent convergence with a full update. `selective=FALSE` uses
#'   full alternating sweeps throughout.
#'   `penalty_search=TRUE` proposes deletions at four times the fitted penalty
#'   and refits at the original penalty. The count solver also tests occurrence
#'   re-entry. The retained model must improve the original-channel criterion.
#'   A doublet or triplet enables this search when both `penalty_search` and
#'   `refinement_sweeps` are omitted. Set `penalty_search=FALSE` to skip it.
#'   Other starts require an explicit request. With zero extra sweeps and one
#'   starting dictionary, count fits first try removing a weak occurrence
#'   and refitting up to two overlapping log-concave profiles. If a shared
#'   spectrum still qualifies for removal at the higher penalty, the solver
#'   refines the connected profiles with the remaining compounds in the offset.
#'   Across samples it also tests one shared spectrum for similar identities
#'   with overlapping aligned half-height intervals, refitting their neighbours.
#'   In a batch, the count solver also revisits the support of each profile,
#'   estimates bounded shifts from shared peaks when `align=TRUE` and compares
#'   one- and two-component fits for overlapping pairs. It tests whether
#'   nearby shared spectra and the tails of recurring peaks account for
#'   components seen in a single sample. Only changes that reduce
#'   the original-channel criterion are accepted. `fit$refinement$batch_moves`
#'   counts accepted proposals by type.
#'   `alternative_X` enables a second blind PSF initialization. Supply a PSF
#'   design, one design per sample in input order, or TRUE for blind estimation.
#'   Joint conditional count fits pool total signal on a common time grid,
#'   estimate a time-varying PSF and transfer it to each native grid. Other
#'   fits estimate the alternate PSF per sample. Both runs use the primary noise specification,
#'   original data and price. The general solver keeps the better complete fit.
#'   The conditional count solver also exchanges overlapping groups of factors
#'   between fits, across all samples, when the original criterion decreases.
#'   `fit$restart` records both scores and the final score. The default NULL
#'   incurs no second fit. Disk-backed fits share one store of observations.
#'   See [splogconNMF()] for one matrix. The conditional count solver uses up to
#'   12 initial sweeps, stopping at a relative improvement of 0.001. For a
#'   general simultaneous fit, `cycles=10L` and `initial_cycles=5L` set refinement limits,
#'   `rounds=3L` sets the number of grouping rounds, and `q=64L` sets the
#'   initial profile update resolution. After a cross-sample match, each
#'   local profile is refined on all original channels using the hard shape
#'   constraint of [fitLogConcaveProfile()]. Its window extends two local
#'   PSF full widths at half maximum on either side of the initial support.
#'   The default `rt_tolerance=NULL` and
#'   `alignment_window=NULL` derive matching windows from the narrow-peak
#'   widths. `ridge=TRUE` checks the profile ridge across samples. The
#'   remaining defaults are `censor=0.5`, `correlation="none"`,
#'   `workers=NULL` and `cache=FALSE`. `initial` controls independent fits.
#'   `triplets=TRUE` starts compatible Poisson and quasi-Poisson batches
#'   with simultaneous fits to consecutive triplets in local windows.
#'   Two samples form one doublet. Each component shares a spectrum and
#'   may have a different profile and area in each sample or be absent.
#'   In a doublet, both apices may overlap nearby peaks. The solver tests
#'   spectra estimated across whole profiles as additional candidates after
#'   grouping the apex spectra. Only the original data enter the final fit.
#'   A short final block in a larger batch borrows preceding samples as
#'   context. Each observation enters the joint likelihood once.
#'   A sample without a usable candidate retains its individual start.
#'   The joint start requires grids of equal length with at least nine scans, spacing
#'   within 10% of the first grid's median step and times within 14 steps of
#'   that grid. Supplied designs or fits, weights, offsets, alternate starts
#'   and explicit initial solver choices retain the individual start.
#'   Use `triplets=FALSE` to request it directly. The individual conditional
#'   count start uses [autoSelect::gselect()] for grouped PSF regression,
#'   with a provisional quiet-scan background when needed. For a single
#'   matrix the default is the banded solver in [splogconNMF()].
#'   `after_store` is an optional function of the completed sample manifest.
#'   It runs once on the coordinator before refinement. Leave the sample
#'   store intact so that the fit can still access its observations.
#'   General batches retain `initial=list(initial_relaxed=FALSE)` and single
#'   matrices use a relaxed grouped fit. `workers` limits concurrent samples
#'   within `ncores`. Conditional grouped regressions use a memory-aware worker cap.
#'   Both batch solvers store original observations on disk. The general solver
#'   can optionally cache aggregated observations with `cache=TRUE`. Supplying
#'   `cache=FALSE` explicitly selects general likelihood updates for count data.
#'   `workers=1L` processes one initialisation job at a time.
#'   The number of workers only affects the initial fits.
#' @param ncores Total core budget. `NULL` uses physical cores for one sample
#'   and logical cores for simultaneous fits. Initialisation divides the budget
#'   between concurrent groups and native threads. The conditional count solver
#'   reuses it for sample-specific profile and background updates and disjoint
#'   ion columns of the shared spectra, with one BLAS thread per worker. Set
#'   `ncores=1L` for a serial fit.
#' @param path New directory for the sample store and fitted factors in a
#'   simultaneous fit. `NULL` uses a temporary directory.
#' @param align Estimate monotone time warps for a simultaneous fit.
#' @param method Spectral distance for matching simultaneous samples, either
#'   `"cosine"` or `"hellinger"`.
#' @param object A fitted model returned by `logconNMF()`.
#'   `sampleNMF()` takes a simultaneous model.
#' @param x A fitted simultaneous model for plotting.
#' @param sample Sample index or ID. For a single matrix use `1L` or
#'   `"sample1"`. In `coef()`, `NULL` returns the common spectra for a
#'   simultaneous fit. In `plot()`, `NULL` displays all samples.
#' @param normalize `"none"` returns amplitude-scaled loadings. `"l1"`
#'   returns unit-sum rows.
#' @param type Plot sample areas, common spectra or aligned compound profiles.
#' @param compounds Compound indices to display in a simultaneous plot.
#' @param ... Further arguments passed to the underlying extractor.
#' @inheritParams splogconNMF
#' @aliases simultaneousNMF
#' @details
#' **Rank-selection objective.** The fit approximately minimizes
#' \deqn{-2\sum_s \ell_{\nu_s}(M_s;Y_s) + \kappa\lambda d.}
#' The weighted log-likelihood \eqn{\ell_{\nu_s}} uses the fitted mean
#' \eqn{M_s} on the original channels of sample \eqn{s}. For quasipoisson
#' it is the Poisson log score divided by the sample's estimated or supplied
#' dispersion. The optional working temporal adjustment is \eqn{\kappa},
#' equal to one under independence. A numeric `lambda` sets the penalty per
#' selection degree of freedom. The GIC preset uses \eqn{\log(p)\log\log(n)},
#' with the PSF dictionary width and number of scans for a single matrix.
#' For a sample list the preset uses \eqn{p=n=\sum_s n_s}.
#'
#' For the conditional count solver the complexity is the sum of the number of
#' positive ions minus one per normalized spectrum and the dimension of every
#' positive log-profile face (two endpoints plus interior slope changes).
#' \code{fit$conditional_objective} reports quasi-deviance and both dimensions.
#' An absent occurrence has zero cost. Finite support proposals and alternating
#' conditional updates give a local optimum candidate. For the general solver,
#' for one matrix with \eqn{m} channels and \eqn{K} components,
#' \eqn{d=mK}. For a simultaneous model, \eqn{d=(m-1)G+L}, where \eqn{G} is
#' the number of shared unit-sum spectra and \eqn{L} counts the detected
#' sample-specific component occurrences. Each spectrum contributes \eqn{m-1}
#' coordinates and each occurrence contributes one amplitude. Setting
#' \eqn{G=L=K} gives the single-sample count. Profiles have contiguous
#' support and a concave logarithm on the positive interval. Profile shapes
#' and smooth backgrounds carry no additional rank charge.
#'
#' The simultaneous `objective` and reported information criteria such as [GIC()]
#' also count estimated noise parameters. The single-sample `objective`
#' drops that constant charge for a fixed noise specification. Local
#' refinement and fusion, deletion or addition of candidate components
#' provide the approximate rank search.
#' Final single-sample refinement also tries broader local starts for nearly
#' coincident profiles. Compatible Poisson/quasipoisson fits use their existing
#' channel groups for preliminary screening; completed candidates and controls
#' are always refined and checked on every original channel. Other cases retain
#' full-channel screening. This is enabled
#' by default. For one matrix, `control=list(profile_restarts=FALSE)` disables
#' the pass; simultaneous fits pass this option through `control$initial`.
#'
#' For a simultaneous fit, put `background`, `weights`, `offset` and any initial
#' `fit` in the sample descriptions. `path = NULL` uses a new temporary
#' sample store. Supply a persistent path when saving a simultaneous fit for later
#' use, and retain the store with the fitted object.
#'
#' Numeric penalties in `logconNMF()` have the same scale in both modes.
#' To reproduce a single-sample [splogconNMF()] call using a numeric compound
#' penalty, divide that penalty by the number of channels.
#'
#' @section Simultaneous models:
#' Ignoring backgrounds, exposures and offsets, the sample means have the
#' shared-factor form \eqn{M_s = Q_s P}, with one common spectral factor
#' \eqn{P} and sample-specific profile/area factors \eqn{Q_s}. This follows the
#' simultaneous-NMF terminology of
#' [Cichocki et al. (2009)](https://doi.org/10.1002/9780470747278) and
#' [Lee et al. (2012)](https://doi.org/10.1371/journal.pone.0048238).
#'
#' Samples can supply separate background bases, known exposures and noise
#' parameters. With a time warp \eqn{u=w_s(t)}, binwise Jacobian \eqn{J},
#' and exposure \eqn{e}, the fitted mean on the original grid is
#' \deqn{\mu_{sij}=e_{si}\{J_{si}\sum_g a_{sg}h_{sg}(u_{si})p_{gj}
#' +(B_sA_s)_{ij}\}+o_{sij}.}
#' Spectra sum to one and the profiles integrate to one on the aligned grid.
#' Unit exposure models the supplied intensities. Use known integration
#' durations as exposures for integrated counts. Scan spacing and
#' `small_width` use the same time units.
#'
#' Reciprocal spectral matches provide leading-edge alignment anchors.
#' Compatible occurrences share spectra after checking overlap and profile
#' shape in area order. At most one occurrence of a compound enters each
#' sample. Local profile, spectral and background updates compare the
#' full original-channel likelihood. Undetected occurrences have `NA`
#' areas. Noise scales are held fixed when comparing groupings. A negative
#' NB2 `theta` allows bounded, likelihood-improving shape updates.
#'
#' The common channel map is learned from samples aggregated on common time
#' bins. The count solver lifts each candidate to the original channels,
#' registers the samples and groups compatible spectra in overlapping time
#' intervals. It reads candidates from disk in order of estimated purity.
#' The joint fit shares one spectrum per component across the entire batch.
#' An occurrence can disappear or enter during refinement.
#' The conditional count fit keeps observations on disk. At the start of
#' joint refinement, `options(logconNMF.storage="auto")`, the default, compares
#' the space for the observations, fitted means and background with 60% of
#' the available memory. If the three arrays would exceed this allowance,
#' the solver reconstructs fitted means and backgrounds from the factors
#' for each block. Otherwise it caches them in two temporary files.
#' Select `"cache"` or `"recompute"` to force either mode. A positive
#' `logconNMF.memory_MiB` option can lower the available memory used in
#' this calculation. The estimate defaults to 4 GiB if unavailable.
#' These are planning estimates. The factors, active intervals, workers
#' and export tables need additional memory.
#'
#' On 64-bit Windows the solver maps files into virtual memory where
#' possible. With recomputation it releases each temporary view after
#' reading a block of counts. Use `options(logconNMF.map=FALSE)` for explicit reads and
#' writes, also used when mapping is unavailable. The option
#' `logconNMF.scratch` selects an existing directory for scratch files.
#' `logconNMF.profile_MiB` and `logconNMF.stripe_MiB` target 1536 and
#' 768 MiB for explicit blocks in cache mode. With recomputation, the
#' default spectral target is 4096 MiB and each target is capped at 15%
#' of available memory, with a minimum allowance of 1 MiB. A block always
#' includes at least one sample for profiles or one channel for spectra.
#' The general identity-link solver retains its family-specific likelihood and
#' streams original-channel blocks in multisample models. A general-family fit
#' called with a single matrix uses that matrix in memory. An individual PSF
#' initialisation can load one sample per active worker. Absolute likelihoods retain their normalizers.
#' Keep the store with the saved fitted object for reconstruction and plots.
#'
#' @section Extract one sample:
#' `sampleNMF(object, sample)` returns a single-sample factorization view.
#' The view contains unit-sum original-grid profiles in `H`, matching
#' amplitude-scaled spectra in `S`, its fitted background, integrated areas
#' in `integrated_area`, and consensus IDs in `compound_id`. Alignment and
#' exposure are included in the profiles and spectra. Use `coef()`,
#' `fitted()` and `GIC()` on the returned view. The view carries no observed
#' matrix.
#'
#' @return A fitted object with estimated `rank`, the number of single-sample
#'   components or shared components. Use [coef()], [fitted()] and [GIC()] in
#'   either mode. `fitted()` returns one sample on its original grid. A
#'   simultaneous fit includes consensus spectra `P`, sample-by-compound `areas`,
#'   `compounds`, `alignment`, `paths`, `store`, `channel_groups` and
#'   `parallel` thread allocation. Conditional batch fits report the number of
#'   candidates per sample in `initial_selection`. Its `method` column records
#'   `"doublet"`, `"triplet"`, `"PSF"` or `"supplied"`. `triplet_start` is the
#'   one-based index of the first sample of the doublet or triplet, or `NA`
#'   for an individual start.
#'   `staged_background` records an autoSelect retry with the quiet-scan
#'   background and is `NA` for starts that do not use that selection step.
#'   For conditional count fits, `storage$mode` records `"cache"` or
#'   `"recompute"` and `storage$mapped_observations` records whether
#'   all the observations were mapped.
#' @examples
#' X <- convMatrix(convKernel("gaussian", 9L), 50L)
#' signal <- cbind(700 * X[, 16L] + 350 * X[, 35L],
#'                 150 * X[, 16L] + 500 * X[, 35L])
#' set.seed(12)
#' Y <- matrix(rpois(length(signal), signal), nrow(signal))
#' fit <- logconNMF(Y, X = X, ncores = 1L)
#' fit$rank
#' coef(fit, normalize = "l1")
#'
#' second <- matrix(rpois(length(signal), 1.4 * signal), nrow(signal))
#' samples <- list(first = list(y = Y, time = seq_len(nrow(Y)), X = X),
#'   second = list(y = second, time = seq_len(nrow(Y)), X = X))
#' joint <- logconNMF(samples, ncores = 1L)
#' joint$rank
#' joint$areas
#' fitted(joint, sample = "second")[1:3, ]
#' second_fit <- sampleNMF(joint, sample = "second")
#' second_fit$compound_id
#' coef(second_fit)
#' @md
#' @section Automatic solver selection:
#' Poisson and quasi-Poisson fits with unit weights and exposure and zero
#' observation offset use conditional updates of profiles, spectra and background.
#' Other noise families, weighted or offset models, and joint fits requesting
#' `control = list(cache = FALSE)` use the general identity-link solver.
#' @param time Increasing scan coordinates for a single sample. Defaults to scan
#'   index. Supply native time in each descriptor for a simultaneous fit.
#' @param objective.trace Record the penalized quasi-deviance after each
#'   conditional block. The default avoids the cost of those measurements.
#' @param truth.profiles Optional simulation diagnostic for the conditional
#'   Poisson and quasi-Poisson solver. For one sample supply a scan-by-compound
#'   matrix or a simulation record with `H`, compound `id` and optional `time`.
#'   For multiple samples supply one such entry per sample, in input order or
#'   named by sample ID. Match compounds across samples with column names or
#'   `id`. Unnamed matrices must have the same columns in the same order.
#'   A [simulateGCMSSamples()] result can be passed directly. Zero columns
#'   indicate absence. Each positive column is normalized to unit
#'   area. To satisfy the same constraint as the fit, the reference uses the
#'   least concave majorant of its log heights on the native scan grid and
#'   normalizes the result. This preserves log-concave input shapes.
#'   Areas, spectra and backgrounds are estimated from the observations.
#'   Both fits record their block traces. An active reference receives at least
#'   as many full profile and spectrum sweeps as the blind fit. Retrieve the empirical optimality gap
#'   in GIC relative to the truth-initialised fit and plot both trajectories with
#'   `fit$gic_gap` and `plot(fit$gic_gap)`. See [gicGap()].
#' @param ic Optional unified information criterion (`"prediction"` for minimax
#'   predictive risk, `"support"` for FWER-calibrated support recovery at level
#'   `alpha`, or `"gic"`, `"bic"`, `"ebic"`, `"mbic"`, `"aic"`). Overrides
#'   `lambda` when supplied.
#' @param alpha Nominal FWER level in `(0, 1)` used when `ic = "support"` or
#'   `lambda = "support"` (default `0.05`).
#' @export
logconNMF <- function(y, X = NULL, family = poisson("identity"), lambda = "gic",
                      background = NULL, dispersion = NULL, theta = NULL,
                      precluster = "auto", weights = NULL, offset = NULL,
                      correlation = NULL, ncores = NULL, control = list(),
                      start = NULL, path = NULL, align = TRUE,
                      method = c("cosine", "hellinger"), verbose = FALSE,
                      time = NULL, objective.trace = FALSE, truth.profiles = NULL,
                      ic = NULL, alpha = 0.05) {
  if (!is.null(ic)) lambda <- ic
  if (!is.logical(objective.trace) || length(objective.trace) != 1L || is.na(objective.trace))
    stop("objective.trace must be TRUE or FALSE.")
  begun <- proc.time()[["elapsed"]]
  if (is.numeric(lambda) && (length(lambda) != 1L || is.complex(lambda) ||
      !is.finite(lambda) || lambda < 0)) {
    stop("Use one finite, nonnegative penalty or an information criterion.", call. = FALSE)
  }
  if (!is.list(control)) stop("Use a named control list.", call. = FALSE)
  auto_search <- is.null(control$penalty_search) && is.null(control$refinement_sweeps)
  refinement <- nmf_refinement_control(control)
  control[names(refinement)] <- NULL
  alternate <- control$alternative_X
  if (isFALSE(alternate)) alternate <- NULL
  control$alternative_X <- NULL
  simultaneous <- is.list(y) && !is.data.frame(y)
  if (identical(precluster, "auto")) precluster <- if (simultaneous) 32L else NULL
  if (simultaneous) {
    if (!is.null(time)) stop("Supply time in each sample description.")
    if (length(y) < 2L) stop("Supply a matrix for one sample or at least two sample descriptions.", call. = FALSE)
    if (!is.null(X) || !is.null(background) || !is.null(weights) ||
        !is.null(offset) || !is.null(start)) {
      stop("Supply X, background, weights, offset and initial fits in the sample descriptions.",
        call. = FALSE)
    }
    designs <- if (!is.null(alternate)) {
      if (is.list(alternate) && !inherits(alternate, "Matrix")) {
        if (length(alternate) != length(y) || any(vapply(alternate,is.null,FALSE)))
          stop("Supply one alternative_X design per sample.")
        alternate
      } else rep(list(alternate),length(y))
    }
    samples <- lapply(seq_along(y), function(i) {
      sample <- y[[i]]
      if (!is.list(sample) || is.null(sample$y) || is.null(sample$time)) {
        stop("Each sample description needs y and time.", call. = FALSE)
      }
      sample$alternate_design <- designs[[i]]
      name <- names(y)[i]
      if (is.null(sample$sample_id) && length(name) && !is.na(name) && nzchar(name)) {
        sample$sample_id <- name
      }
      sample
    })
    if (!is.null(correlation)) control$correlation <- correlation
    if (is.null(path)) path <- tempfile("logconNMF_")
    conditional <- !isFALSE(control$cache) && !any(c("rounds", "initial_cycles", "ridge", "q") %in% names(control)) &&
      conditional_route(family, dispersion, theta, samples)
    if (!is.null(truth.profiles)) {
      if (!conditional) stop("truth.profiles requires the conditional count solver.",call.=FALSE)
      ids <- vapply(seq_along(samples),function(i) {
        id <- samples[[i]]$sample_id
        if (is.null(id)) paste0("sample",i) else as.character(id)
      },"")
      truth.profiles <- cc_truth_profiles(truth.profiles,lapply(samples,"[[","time"),ids)
    }
    refinement$auto_search <- auto_search
    fit <- simultaneousNMF(samples, family = family, lambda = lambda, path = path,
      precluster = precluster, dispersion = dispersion, theta = theta,
      method = match.arg(method), align = align, ncores = ncores, control = control,
      verbose = verbose, conditional = conditional, trace = objective.trace, reference = truth.profiles,
      refinement = refinement, alpha = alpha)
  } else {
    if (is.null(X)) stop("Supply X for a single-sample fit.", call. = FALSE)
    if (!is.null(path) || !missing(align) || !missing(method)) {
      stop("path, align and method apply to simultaneous fits.", call. = FALSE)
    }
    scalar <- lambda
    conditional <- conditional_route(family, dispersion, theta, list(list(weights=weights, offset=offset)))
    if (!is.null(truth.profiles)) {
      if (!conditional) stop("truth.profiles requires the conditional count solver.",call.=FALSE)
      grid <- if (is.null(time)) seq_len(NROW(y)) else time
      truth.profiles <- cc_truth_profiles(truth.profiles,list(grid),"sample1")
    }
    if (is.numeric(lambda)) lambda <- lambda * NCOL(y)
    if (is.null(correlation)) correlation <- "auto"
    fit <- splogconNMF(X, y, family = family, background = background, lambda = lambda,
      dispersion = dispersion, theta = theta, precluster = precluster, weights = weights,
      offset = if (conditional && is.null(background)) 1e-8 else offset,
      correlation = correlation, ncores = ncores, control = control,
      start = start, verbose = verbose, alpha = alpha)
    challenger <- if (!is.null(alternate)) {
      design <- nmf_restart_basis(alternate,y,if (is.null(time)) seq_len(NROW(y)) else time,family,ncores)
      nmf_alternate_single(design,as.matrix(y),fit,family,lambda,precluster,weights,fit$offset,control,ncores)
    }
    if (conditional) {
      price <- fit$spec$information_factor * if (is.numeric(scalar)) scalar else
        presetLambda(scalar, p = fit$p, n = fit$n, alpha = alpha)
      fit <- conditional_single(fit, as.matrix(y), time, price, objective.trace, truth.profiles, refinement, challenger)
      fit$seconds["total"] <- proc.time()[["elapsed"]] - begun
    } else if (refinement$refinement_sweeps || refinement$penalty_search) {
      fit <- slcn_end_refine(fit, as.matrix(y), refinement)
      fit$seconds["total"] <- proc.time()[["elapsed"]] - begun
    }
    if (!conditional && !is.null(challenger)) {
      fit <- slcn_restart(fit,challenger,as.matrix(y),refinement)
      fit$seconds["total"] <- proc.time()[["elapsed"]] - begun
    }
  }
  if (is.null(fit$algorithm)) fit$algorithm <- "general"
  class(fit) <- c("logconNMF_fit", class(fit))
  fit
}

logconNMF_check_sample <- function(sample) {
  if (!is.null(sample) && !isTRUE(sample %in% c("1", "sample1"))) {
    stop("Select sample 1 or 'sample1' for a single-sample fit.", call. = FALSE)
  }
}

#' @rdname logconNMF
#' @export
coef.logconNMF_fit <- function(object, sample = NULL, normalize = c("none", "l1"), ...) {
  normalize <- match.arg(normalize)
  if (inherits(object, "simultaneousNMF")) {
    return(coef.simultaneousNMF(object, sample = sample, normalize = normalize, ...))
  }
  logconNMF_check_sample(sample)
  loadings <- coef.splogconNMF(object, ...)
  if (normalize == "l1" && nrow(loadings)) {
    totals <- rowSums(loadings)
    totals[totals == 0] <- 1
    loadings <- loadings / totals
  }
  loadings
}

#' @rdname logconNMF
#' @export
fitted.logconNMF_fit <- function(object, sample = 1L, ...) {
  if (inherits(object, "simultaneousNMF")) return(fitted.simultaneousNMF(object, sample = sample, ...))
  logconNMF_check_sample(sample)
  fitted.splogconNMF(object, ...)
}
