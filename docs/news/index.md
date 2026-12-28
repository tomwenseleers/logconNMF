# Changelog

## logconNMF 0.2.4

- Correct the description of the broad acid peak in `gcmsData2`. The
  fitted profile in the reference analysis peaks at 22.30 min.
- Include the alkane calibration traces in the online format
  descriptions of both example matrices. Data, fitting code and
  benchmarks are unchanged.

## logconNMF 0.2.3

- Reconstruct predictions in blocks when available memory is low.
  Inspect `storage$mode` for the choice made at the start of conditional
  refinement.
- Speed up local rank search by updating overlapping profiles and
  spectra in C++ on their active scans and ion channels.
- Initialise compatible count batches from simultaneous log-concave fits
  to consecutive triplets or a doublet for two samples. Group aligned
  spectra on the original channels and refine the whole batch with local
  rank search by default. `initial_selection` records the start used for
  each sample.
- Read candidate spectra from disk, map the original observations
  read-only on 64-bit Windows where possible and store sparse spline
  bases compactly. Temporary views release observation pages after each
  bulk read in low-memory mode. `options(logconNMF.map = FALSE)` selects
  block I/O.
- Retain individual grouped PSF starts for incompatible grids or
  `control = list(triplets = FALSE)`. Preserve single-matrix fits and
  the family-specific likelihoods for other response distributions.

## logconNMF 0.2.2

- Simultaneous Poisson and quasi-Poisson fits with unit weights and
  exposures and no offset now initialise with grouped selection in
  autoSelect 0.1.2. `fit$initial_selection` reports the size of each
  dictionary and whether the fit re-estimated the background from quiet
  scans.
- With `control = list(penalty_search = TRUE)` the conditional batch
  solver also refines profile limits, shared spectra, alignment and the
  assignment of overlapping peaks. `fit$refinement$batch_moves` records
  accepted moves. Single-matrix and general likelihood workflows retain
  their existing initialisation.
- The full 16-sample fit recovered the exact rank of 1,000 and all 8,000
  peaks with zero false positives on Windows R 4.5.0 and R 4.6.2. Median
  absolute area error was 0.088% on R 4.5.0. On 100 samples the fit
  selected 5,000 factors for 5,000 compounds and recovered all 50,000
  peaks with zero false positives.

## logconNMF 0.2.1

- Repeated the full chromatogram benchmarks. The 16-sample fit recovered
  the exact rank of 1,000 and all 8,000 peaks with zero false positives
  in 22.19 s per sample on Windows R 4.5.0. The independent R 4.6.2 run
  took 22.47 s per sample and recovered the same compounds and peaks.
- The 100-sample fit selected 5,002 components for 5,000 generating
  compounds, recovered 49,999 of 50,000 peaks with only 5 false
  positives and took 54.53 s per sample (12.13 GiB peak process-tree
  working set).
- Independent windows in the blind PSF refinement can now be fitted in
  parallel. Set `control = list(workers = 2L)` in
  [`estimatePSF()`](https://tomwenseleers.github.io/logconNMF/reference/estimatePSF.md)
  to use two workers. The default is one worker. All workers share the
  `ncores` budget.
- Joint fits now read and write independent sample files concurrently
  within the existing memory and thread limits. On Windows, the solver
  requests deferred writes and uncompressed temporary files to avoid
  recompressing every update on an NTFS-compressed drive. It leaves the
  source files and directory settings unchanged.
- For candidate mergers, independent profile updates share the thread
  budget. The merge test and its acceptance criterion are unchanged.
- Updated the 16- and 100-sample benchmarks and the Windows binaries for
  R 4.5 and 4.6.

## logconNMF 0.2.0

- **Harmonised `auto`-suite integration and removal of `L0glm`
  dependency:** `logconNMF` is now completely independent of `L0glm`.
  Sparse fixed-PSF and blind deconvolution are powered by
  [`autoSelect::gselect()`](https://tomwenseleers.github.io/autoSelect/reference/gselect.html)
  via the cleaned-up functions
  [`sparseDeco()`](https://tomwenseleers.github.io/logconNMF/reference/sparseDeco.md),
  [`estimateKernel()`](https://tomwenseleers.github.io/logconNMF/reference/estimateKernel.md),
  and
  [`blindDeco()`](https://tomwenseleers.github.io/logconNMF/reference/blindDeco.md)
  (replacing the former `l0glm*` names), and channel preclustering
  delegates to
  `autoCluster::gcluster(margin = 2L, engine = "agglomerative", offset = "size")`.
- **Unified penalised-deviance criteria (`prediction` vs `support`):**
  [`logconNMF()`](https://tomwenseleers.github.io/logconNMF/reference/logconNMF.md),
  [`splogconNMF()`](https://tomwenseleers.github.io/logconNMF/reference/splogconNMF.md),
  [`sparseDeco()`](https://tomwenseleers.github.io/logconNMF/reference/sparseDeco.md),
  [`blindDeco()`](https://tomwenseleers.github.io/logconNMF/reference/blindDeco.md),
  and
  [`presetLambda()`](https://tomwenseleers.github.io/logconNMF/reference/presetLambda.md)
  now accept `ic = "prediction"` (minimax predictive risk `2 + log(p)`)
  and `ic = "support"` (FWER-calibrated chi-squared threshold at nominal
  `alpha = 0.05`) alongside classic `"gic"`, `"bic"`, `"ebic"`,
  `"mbic"`, and `"aic"`.
- **Eight identity-link noise families:** Added
  `inverse.gaussian("identity")` across factorization, PSF estimation,
  noise calibration, residuals, and deconvolution, and added direct
  family interoperability with
  [`autoSelect::select_nb()`](https://tomwenseleers.github.io/autoSelect/reference/select_nb.html),
  [`autoCluster::cluster_nb()`](https://tomwenseleers.github.io/autoCluster/reference/cluster_nb.html),
  [`mgcv::nb()`](https://rdrr.io/pkg/mgcv/man/negbin.html), and
  [`MASS::negative.binomial()`](https://rdrr.io/pkg/MASS/man/negative.binomial.html).
- **Self-contained C++17 optimisations:** Added a lean OpenMP banded
  adaptive-ridge Poisson initializer (`slcn_banded_init_cpp`, with
  matrix-free CG fallback and optional
  `initial_solver = list(solver = "autoSelect")`), precomputed CSR/CSC
  background Newton updates (`nuisance_bg.cpp`), cached Poisson
  log-factorials, IC-checked geometric over-relaxation in
  [`blindDeco()`](https://tomwenseleers.github.io/logconNMF/reference/blindDeco.md),
  native
  [`temporalDispersion()`](https://tomwenseleers.github.io/logconNMF/reference/temporalDispersion.md),
  [`logconThreads()`](https://tomwenseleers.github.io/logconNMF/reference/logconThreads.md),
  [`GIC()`](https://tomwenseleers.github.io/logconNMF/reference/model_criteria.md)/[`EBIC()`](https://tomwenseleers.github.io/logconNMF/reference/model_criteria.md)/[`MBIC()`](https://tomwenseleers.github.io/logconNMF/reference/model_criteria.md),
  [`plotMat()`](https://tomwenseleers.github.io/logconNMF/reference/plotMat.md),
  and bundled `simulatedSpectra`.

## logconNMF 0.1.0.9018

- Use consistent matrix products for the single-sample start and
  conditional fit, restoring the caller’s setting on exit. Together with
  the two-order dispersion calculation in L0glm, this gives the same 36
  fitted peaks in `gcmsData2` under Windows R 4.5.0 and 4.6.2.
- Compute cosine and Hellinger distances from normalised spectral
  differences. If only one ion group carries signal, use the original
  spectra for alignment whenever both samples retain them.

## logconNMF 0.1.0.9017

- Test a shared donor or reference spectrum in local sample windows with
  [`refitCandidate()`](https://tomwenseleers.github.io/logconNMF/reference/refitCandidate.md).
  Each fitted profile is log-concave and the original-channel
  conditional GIC decides whether to add the component.

## logconNMF 0.1.0.9016

- The conditional count solver now stores original observations,
  backgrounds and fitted means on disk throughout shared dictionary
  construction, factor updates and local rank search. Sample-list fits
  for Gaussian, negative-binomial and Gamma families read original-ion
  blocks from disk by default.

## logconNMF 0.1.0.9015

- When true profiles are supplied, the reference fit now completes at
  least as many profile and spectrum sweeps as the blind fit while it
  retains active factors. The optional GIC trace labels the additional
  full sweeps.

## logconNMF 0.1.0.9014

- The shared benchmark compares seven workflows on 16 full chromatograms
  with 1,000 compounds, including ten shark-fin acids. Timings are
  reported in seconds per sample.

## logconNMF 0.1.0.9013

- Simultaneous fits limit BLAS to one thread while parallelizing across
  samples. The native L0glm thread controller restores the caller’s
  previous thread limits.

## logconNMF 0.1.0.9012

The optional local rank search uses the original-ion criterion after the
initial fit.

## logconNMF 0.1.0.9011

- For Poisson and quasi-Poisson fits,
  `control = list(penalty_search = TRUE)` screens occurrence deletions
  and transfers to overlapping profiles. It refines connected profiles
  when a shared factor remains ambiguous. The original-channel criterion
  decides every accepted support change.
- Early selective sweeps recheck every factor after a support change and
  before declaring convergence. Restricted sweeps reuse the fitted
  background.

## logconNMF 0.1.0.9010

- Optional terminal sweeps concentrate on changing factors between full
  sweeps. A temporary fourfold penalty proposes deletions, and a second
  blind PSF can propose different groups of peaks. The original
  criterion selects the retained fit.

## logconNMF 0.1.0.9009

- [`logconNMF()`](https://tomwenseleers.github.io/logconNMF/reference/logconNMF.md)
  selects the fitting method from the family, observation weights,
  offset, exposure and joint fit controls. Use
  `control = list(cache = FALSE)` for disk-backed joint refinement.
- The GIC plot marks the final value from the true-profile start with a
  dotted red line on both scales.

## logconNMF 0.1.0.9008

- `truth.profiles` compares a conditional count fit with a second fit
  initialized from matched simulation profiles.
  [`gicGap()`](https://tomwenseleers.github.io/logconNMF/reference/gicGap.md)
  reports the signed empirical GIC gap and its plot shows both
  trajectories.

## logconNMF 0.1.0.9007

- The conditional count solver runs within R using compiled C++ and
  OpenMP. It uses the same penalized original-ion objective for profile,
  spectral and local support updates. The general identity-link solver
  supports the other noise families, weights, offsets and exposures.
- Sparse retention profiles provide the interpolated 1%-height onsets
  for alignment. Reciprocal spectral comparisons use the retention
  window directly. Original-ion spectral regression, local offsets and
  support changes are evaluated in compiled code.

## logconNMF 0.1.0.9006

- Multisample count fits can resolve a mixed spectrum into several
  independently observed spectra. Overlapping profiles are refitted on
  original channels, with each change checked against the same penalized
  objective.

## logconNMF 0.1.0.9005

- The joint count solver uses the requested core budget for independent
  sample profiles and background updates, and for ion columns of each
  shared spectrum. Spectral coordinates retain their update order within
  each ion. Original-channel GIC and log-concavity checks also apply to
  threaded fits.

## logconNMF 0.1.0.9004

- The default Poisson and quasi-Poisson count fit alternates
  original-ion updates of hard log-concave profiles and sparse spectra.
  The GIC counts fitted profile and spectrum dimensions. A single matrix
  and registered sample lists use the same criterion.
  `objective.trace=TRUE` records the accepted objective values.
- Grouped PSF regressions in large batches cap their worker count using
  available memory. The conditional solver releases the worker pool
  before refining the factors.

## logconNMF 0.1.0.9003

- [`splogconNMF()`](https://tomwenseleers.github.io/logconNMF/reference/splogconNMF.md)
  and single-sample
  [`logconNMF()`](https://tomwenseleers.github.io/logconNMF/reference/logconNMF.md)
  accept `control$initial_solver`, a named list of
  [`L0glm::controlSolverGen()`](https://tomwenseleers.github.io/L0glm/reference/controlSolverGen.html)
  arguments for component selection.
- Cholesky workspace-budget failures during initialization automatically
  retry with diagonally preconditioned Eigen CG and report the switch.
  The retry preserves the workspace budget, data and selection settings.
  Unrelated errors propagate; `control$initial_fallback=FALSE` disables
  the retry.
- `cache=FALSE` also disables temporary whole-sample observation caches
  in coupled profile refinement, retaining local-window disk reads.

## logconNMF 0.1.0.9002

- Bundled `gcmsData1` channels use nominal m/z 30:699; experimental mass
  axes are checked against the source data.

### PSF estimation and deconvolution

- [`convKernel()`](https://tomwenseleers.github.io/logconNMF/reference/convKernel.md),
  [`shiftKernel()`](https://tomwenseleers.github.io/logconNMF/reference/convKernel.md)
  and
  [`convMatrix()`](https://tomwenseleers.github.io/logconNMF/reference/convMatrix.md)
  construct PSFs and convolution designs, including asymmetric
  bigaussian and EMG responses.
- [`estimatePSF()`](https://tomwenseleers.github.io/logconNMF/reference/estimatePSF.md)
  estimates constant or smoothly time-varying point spread functions
  from standards or overlapping signals and returns a sparse design.
- Alternating spike-train and kernel estimation supports single or
  multiple channels, smooth backgrounds and information-criterion
  checkpoints.

### Sparse log-concave matrix factorization

- [`logconNMF()`](https://tomwenseleers.github.io/logconNMF/reference/logconNMF.md)
  estimates nonnegative profiles and loadings with hard log-concavity
  constraints and automatic best rank tuning.
- Local profile, spectrum and background updates, algebraic candidate
  fusion, conditional deletion and residual additions use
  original-channel criteria.
- Native profile fits use banded Cholesky systems with residual checks,
  iterative correction and a rank-revealing fallback. Cached local
  workspaces and continued active sets accelerate profile, spectral and
  background fits.
- Gaussian, Poisson, quasipoisson, NB2, NB1, censored Gamma and
  common-scale Gamma models, with pooled noise calibration and optional
  temporal adjustment.
- Optional channel aggregation accelerates initialization; final
  refinement retains every original outcome channel.
- Permissive initialization and native fine-scale profile/spectrum
  refinement preserve candidate components for final correlation-aware
  rank selection.
- Likelihood-checked local width restarts resolve signal allocation
  between nearly coincident profiles. Compatible Poisson/quasi-Poisson
  proposal screens reuse channel aggregates; completed candidates and
  matched controls always use every original channel. Scalar
  control-score caches are invalidated after each accepted move.
- Contained broad-peak fragments are compared with equally refined
  unmerged controls. Complete local supports, reconstructed
  original-channel means and separate initialization/final-criterion
  ledgers make each decision auditable.
- Nested stage timing avoids forced garbage collection between local
  fits; ordinary R memory management remains active.

### Simultaneous multisample models

- [`fitLogConcaveProfile()`](https://tomwenseleers.github.io/logconNMF/reference/fitLogConcaveProfile.md)
  estimates a rate profile for a fixed spectrum, background and exposure
  under any of the seven identity-link noise models. After cross-sample
  matching, coupled fits use this update on the original channels and
  evaluate shared spectra with the joint information criterion.

- [`logconNMF()`](https://tomwenseleers.github.io/logconNMF/reference/logconNMF.md)
  with a sample list shares spectra across samples with sample-specific
  profiles, areas and backgrounds, allowing compounds to be absent from
  individual samples.

- Monotone alignment, area-ordered profile compatibility and
  exposure-aware likelihoods retain each sample’s original irregular
  scan grid.

- Disk-backed observations, batched native spectral scores, shared row
  inputs, sparse profiles and OpenMP support efficient fitting.

- A total logical-core budget schedules independent fits and
  simultaneous sample updates concurrently, with deterministic spectral
  reductions and restored BLAS settings. Automatic sample-list budgets
  use logical cores, while single samples use physical cores. Native
  block reads retain bounded original-channel buffers.

- Common saved channel maps, a compact aggregate cache and full-channel
  acceptance checks support reusable, memory-efficient multisample
  analyses.

- Incremental fusion candidates retain the same greedy order while
  refreshing only edges affected by a merge.

- Coupled refinement reuses baseline likelihoods, local scaled spectra
  and derivative-only kernels. Eligible count workers retain one
  original matrix up to 64 MiB plus its likelihood normalizers; larger
  samples stream blocks. Runtime-scoped caches are released on success
  or error, and `cache=FALSE` disables persistent input buffers.
  Absolute scores keep all likelihood constants, and original-channel
  acceptance checks are retained.

- Coupled background updates recognize starts satisfying the existing
  KKT tolerance; initialization retains its original Newton-update
  sequence; unchanged noise parameters avoid redundant passes. Iteration
  budgets, grouping rules and the statistical objective are unchanged.

- Algebraic grouping caches sparse profiles without observations,
  updates only changed root centers, and restricts ridge integrals to
  their nonzero local supports while preserving complete-grid scores and
  greedy decisions.

### Simulation and interpretation

- Single- and multisample simulations include drifting retention times,
  concentration-dependent width/tailing, broad profiles and missing
  compounds.
- Optional retention-index calibration places reference spectra along
  the chromatogram. Concentration-dependent broadening preserves leading
  edges, and each sample records its generating retention-time–RI map.
- Simulation baselines can be supplied as common levels,
  channel-specific intensities or smooth reference matrices on the
  original intensity scale.
- Experimental multichannel signals, profile and spectral plots, factor
  extraction, likelihood and information-criterion methods.
- Tutorials follow PSF estimation, single-sample factorization and
  simultaneous factorization; a separate mathematical article gives
  objectives and pseudocode.
