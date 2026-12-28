## Multiset MCR and tensor fits on the same chromatographic window

How much does a compound gain from sharing its spectrum across injections? We cut scans 2,445–2,594 from each of the 16 full benchmark chromatograms around the first shark-fin acid (compound 250). These 150 scans include 550 ions, **15 distinct compounds with an apex in the window and 120 occurrences**, plus tails from neighbouring compounds. Sample 002 is the first injection containing the acid. Eight compounds have their apex inside its window. The simulation determined which window to study. Rank estimation and data-only initialisation used only the observed counts in the selected injections.

In chemometric terminology, the shared-spectrum fit is a form of **multiset multivariate curve resolution**. It estimates a separate elution profile on each sample’s scan grid and a common mass spectrum per compound. Historical names for this approach to resolving mixtures include *self-modelling curve resolution* (SMCR) and *self-modelling mixture analysis* (SMMA). The fit here uses log-concave profiles, allows retention-time drift and selects compounds, sample occurrences and spectral ions by GIC. These simulated counts use quasi-Poisson noise. [Camp](https://pages.nist.gov/pyMCR/) · [Lawton & Sylvestre](https://doi.org/10.1080/00401706.1971.10488823)

**CANDECOMP (canonical decomposition) and PARAFAC (parallel factor analysis) are two names for the same tensor decomposition**, usually abbreviated CP. Each compound contributes one time profile, one spectrum and an injection-specific amplitude. Flexible PARAFAC2 allows sample-specific profiles and penalises deviations from a common profile matrix after orthogonal transformation. [Cohen & Bro](https://doi.org/10.1007/978-3-319-93764-9_9) · [Kolda & Bader](https://doi.org/10.1137/07070111X)

The R ALS package takes starting concentrations. Its data-only runs here used NNDSVD and the package's spectra-first update and stopping tolerance. The original MATLAB toolbox gives the analyst SVD and EFA diagnostics for choosing the rank. Its data-only runs used the authors' pure-variable initialisation. Both MCR solvers used nonnegativity and per-injection unimodality. For a reproducible automatic comparison we applied the same permutation rule to both. We permuted scan order independently within each sample and ion 19 times and retained consecutive singular values above their pointwise 95th-percentile null values. We compared the covariance and correlation versions. Channel standardisation affects only this rank diagnostic. [R ALS manual](https://cran.r-project.org/web/packages/ALS/ALS.pdf) · [MCR-ALS 2.0 toolbox](https://mcrals.wordpress.com/download/mcr-als-2-0-toolbox/)

### Sample 002 on its own

| Rank and start | Solver | Rank | Interior TP | Real tails | Unassigned (FP) | Median absolute area error, % [P25, P75] | Range, % | Acid area / truth | Seconds |
| :-- | :-- | --: | --: | --: | --: | --: | --: | --: | --: |
| Automatic, calibrated PSF | GCMSprime | 8 | 8/8 | 0 | 0 | 0.782 [0.270, 2.32] | 0.0647–10.17 | 99.94% | 4.39 |
| Covariance, data-only | R ALS | 4 | 4/8 | 0 | 0 | 32.79 [25.38, 71.93] | 4.89–187.58 | 0.00% | 0.46 |
| Covariance, data-only | MCR-ALS 2.0 | 4 | 4/8 | 0 | 0 | 19.78 [7.63, 60.07] | 3.72–148.43 | 0.00% | 34.92 |
| Correlation, data-only | R ALS | 7 | 6/8 | 0 | 1 | 29.11 [11.15, 30.99] | 4.06–147.76 | 0.00% | 0.31 |
| Correlation, data-only | MCR-ALS 2.0 | 7 | 7/8 | 0 | 0 | 4.09 [1.99, 13.80] | 0.702–30.54 | 0.00% | 27.63 |
| Interior count supplied, data-only | R ALS | 8 | 7/8 | 0 | 1 | 30.22 [15.14, 32.20] | 1.86–136.96 | 66.61% | 0.11 |
| Interior count supplied, data-only | MCR-ALS 2.0 | 8 | 8/8 | 0 | 0 | 7.14 [2.64, 9.20] | 0.920–110.77 | 210.77% | 28.83 |

Area errors are percentages of the true area for the correctly detected interior peaks in the TP column. Brackets give the 25th and 75th percentiles. The range gives the smallest and largest errors. Real tails come from identified compounds with an apex outside the window. GCMSprime times cover CDF import, fitting and export using the supplied PSF calibration. They exclude preparing the files and scoring the results.

With eight components supplied, MCR-ALS 2.0 identified 8 of eight compounds. It assigned **210.77%** of the true acid area to the acid factor. GCMSprime chose rank 8 automatically and assigned **99.94%**. The two permutation diagnostics estimated ranks 4 and 7.

### All 16 samples fitted together

| Rank and start | Solver | Rank | Interior TP | Real tails | Unassigned (FP) | Median absolute area error, % [P25, P75] | Range, % | Acid area / truth | Seconds |
| :-- | :-- | --: | --: | --: | --: | --: | --: | --: | --: |
| Automatic, triplet | GCMSprime | 19 | 120/15 | 20 | 0 | 0.174 [0.0914, 0.475] | 0.00176–2.29 | 99.67% | 13.31 |
| Covariance, data-only | R ALS | 6 | 48/120 | 0 | 45 | 24.43 [7.06, 69.56] | 0.529–571.78 | 0.00% | 9.89 |
| Covariance, data-only | MCR-ALS 2.0 | 6 | 48/120 | 0 | 45 | 21.71 [14.19, 44.85] | 0.315–399.49 | 0.00% | 37.08 |
| Correlation, data-only | R ALS | 16 | 120/120 | 11 | 57 | 2.68 [0.812, 4.89] | 0.0353–34.78 | 101.62% | 64.24 |
| Correlation, data-only | MCR-ALS 2.0 | 16 | 120/120 | 5 | 16 | 2.03 [1.18, 4.27] | 0.118–16.04 | 101.95% | 96.32 |
| Interior count supplied, data-only | R ALS | 15 | 120/120 | 7 | 49 | 2.40 [1.10, 5.41] | 0.0394–35.35 | 102.88% | 59.38 |
| Interior count supplied, data-only | MCR-ALS 2.0 | 15 | 120/120 | 4 | 13 | 1.99 [1.09, 3.82] | 0.0230–16.10 | 102.57% | 92.95 |

Standardising ion variances before rank selection changed the estimated count from **6 to 16**. With this choice R ALS recovered 120 interior peaks and left 57 calls unassigned. MCR-ALS 2.0 recovered 120 and left 16 unassigned. With the interior rank of 15 supplied, the two solvers gave median errors of 2.40% and 1.99%, respectively.

GCMSprime selected **19 factors** for the 15 compounds with an apex inside the window and the additional tails. It matched **120/120** interior peaks and 20 identifiable tails, leaving **0 unassigned**. Median absolute area error was **0.174%** for matched interior peaks. The median fitted acid area was **99.67%** of truth. For the eight peaks in sample 002 the median error was **0.782%** when fitted alone and **0.942%** when fitted jointly with the other 15 injections. With the interior count supplied, R ALS and MCR-ALS 2.0 gave joint-fit errors of 4.09% and 1.74% for those peaks. [Reference fits, settings and timing scopes](https://github.com/tomwenseleers/logconNMF/tree/master/NMFbenchmarks/inst/benchmarks)

![Fitted and true shark-fin profiles for the same injection, analysed alone and jointly using a calibrated PSF for both GCMSprime fits and triplet initialisation for the batch and data-only starts at the supplied interior ranks for the two MCR methods.](inst/benchmarks/window-acid.png)

The acid in sample 002 illustrates the change in recovered area from a single injection to a joint fit. GCMSprime recovered 99.94% and 97.95% of its true area, R ALS 66.61% and 110.33%, and MCR-ALS 2.0 210.77% and 102.40%, respectively. The tables summarise the acid ratio across the positive injections in each fit. We matched shared spectra to interior identities one-to-one at cosine ≥0.70, then called an occurrence above 1% of that factor's largest area across the selected injections. In the single sample this includes each positive factor. An extra call counted as a real tail if both its spectral and temporal cosines reached 0.70 against a distinct outside-window compound contributing at least one count. Area accuracy is scored on true-positive interior occurrences. Acid area recovery is scored across all injections in which the acid was present. Timings are single serial measurements on the benchmark laptop (R 4.5.0, ALS 0.0.7, MATLAB R2025b, four MATLAB computational threads). They include rank diagnostics for automatic runs and process startup for MATLAB. [Per-occurrence results and solver-only timings](https://github.com/tomwenseleers/logconNMF/tree/master/NMFbenchmarks/inst/benchmarks)

### Solver controls using GCMSprime initialisation

How much does the choice of starting spectrum and background affect the subsequent fit? For this control, GCMSprime supplied the starting factors. For sample 002 it used an independently measured PSF standard and the observed counts of that injection alone. Its grouped PSF fit (`splogconNMF`) produced **eight candidate spectra**, their elution profiles and an estimated background. All eight spectra were passed to the MCR methods. For the batch, GCMSprime constructed **27 cross-sample candidates** before shared-factor refinement. We supplied **19** to each solver, choosing successively by total area times the squared length of the unit spectrum after projection away from the spectra already chosen. Simulated spectra and true areas were used only for scoring.

Each solver fitted the observed counts after subtracting the GCMSprime background. R ALS used the initial spectra and profiles and updated profiles first. MCR-ALS 2.0 started from the supplied spectra. We initialised the tensor models with the same spectra and profiles. These controls reuse the fixed starting factors distributed with `NMFbenchmarks`. Timings cover refinement only, excluding preparation of those factors.

| Data passed to GCMSprime | Refinement solver | Rank supplied | Interior TP | Real tails | Unassigned (FP) | Median absolute area error, % [P25, P75] | Range, % | Acid area / truth | Refinement (s) |
| :-- | :-- | --: | --: | --: | --: | --: | --: | --: | --: |
| Sample 002 | R ALS | 8 | 8/8 | 0 | 0 | 1.91 [0.244, 3.50] | 0.0802–8.55 | 104.69% | 0.06 |
| Sample 002 | MCR-ALS 2.0 | 8 | 8/8 | 0 | 0 | 0.440 [0.166, 1.66] | 0.110–8.80 | 100.52% | 24.64 |
| 16 samples | R ALS | 19 | 120/120 | 22 | 34 | 1.36 [0.633, 2.72] | 0.0159–18.29 | 98.35% | 7.72 |
| 16 samples | MCR-ALS 2.0 | 19 | 120/120 | 20 | 15 | 1.21 [0.711, 2.68] | 0.0198–56.27 | 96.94% | 54.69 |
| 16 samples | CP | 19 | 115/120 | 5 | 29 | 8.62 [4.40, 17.08] | 0.157–93.76 | 74.40% | 6.19 |
| 16 samples | Flexible PARAFAC2 | 19 | 120/120 | 6 | 50 | 17.05 [7.25, 27.20] | 0.00323–62.26 | 75.90% | 12.84 |

In sample 002, MCR-ALS 2.0 refined the supplied starting factors to give **0.440%** median absolute area error and **100.52%** acid area recovery. Starting from its own pure-variable estimates at the same rank, the corresponding values were **7.14%** and **210.77%**. Giving the solver a background, component count and starting spectra changes the question to how well it refines the proposed solution.

### Covering a full chromatogram

Covering 10,000 scans at a stride of 75 takes **133 windows** of 150 scans, with the last one flush with the chromatogram end. Extrapolating the supplied-rank, data-only fits gives **14.6 s for R ALS and 63.9 min for MCR-ALS 2.0** for one injection at rank eight. The corresponding projections for 16 injections fitted jointly at rank 15 are **2.19 h and 3.43 h** per batch. These projections assume the same convergence time in every window, serial processing and no time for stitching. They include a fresh MATLAB process per window. Counting only its pure-variable initialisation and numerical solve gives 21.4 min for one injection and 2.70 h for the joint batch.

We also timed a complete **10,000 × 550** chromatogram (sample 002) directly. With rank **100** and the spectrum of the brightest scan in each of 100 equal scan intervals as a start, **both R ALS and MCR-ALS 2.0 exceeded a 60-second fitting deadline** on this machine. The clock began with the observed matrix and starting spectra already in memory. The MATLAB measurement includes startup. [Deadline results and reproducible test](https://github.com/tomwenseleers/logconNMF/tree/master/NMFbenchmarks/inst/benchmarks)

There is a separate algebraic limit to rank selection by SVD. Stacking 16 chromatograms gives a **160,000 × 550** matrix with at most **550** singular directions. Tauler's toolbox uses the requested number of columns of the economy SVD in its PCA reproduction step. Asking its original `pcarep` for rank 1,000 on a 600 × 550 matrix failed when the requested index range exceeded 550. The same dimension bound holds on the full stack. Local elution support and cross-sample matching can distinguish **1,000 chemical identities** even when the augmented matrix has at most 550 independent spectral directions. This bound applies specifically to an SVD-derived count and to this toolbox PCA step. It places no universal ceiling of 550 on a structured, overcomplete factorisation. [Recorded toolbox diagnostic](https://github.com/tomwenseleers/logconNMF/blob/master/NMFbenchmarks/inst/benchmarks/toolbox-pca-rank-limit.txt)

### Reproduce the window comparisons in R

~~~r
remotes::install_github("tomwenseleers/logconNMF", subdir = "NMFbenchmarks",
                        dependencies = TRUE)
library(NMFbenchmarks)
one <- benchmarkNMFWindow(2,    "ALS", rank = "parallel_cor", unimodal = TRUE)
joint <- benchmarkNMFWindow(1:16, "ALS", rank = "parallel_cor", unimodal = TRUE)
one$summary
joint$summary

installNMFtoolbox("MCR-ALS")  # once, with MATLAB installed
benchmarkNMFWindow(2, "MCR-ALS", rank = 8, unimodal = TRUE)$summary
~~~

To use the authors' SVD or EFA workflow interactively, export the observed matrices with `writeMCRProject()` and open the generated script in MATLAB. The companion package also includes the original flexible PARAFAC2 adapter, the nonnegative CP control, supplied PSF starts and scripts for the full comparison. GCMSbenchmark accepts all four methods for user-supplied ANDI-MS files. [NMFbenchmarks](https://github.com/tomwenseleers/logconNMF/tree/master/NMFbenchmarks) · [GCMSbenchmark](https://github.com/tomwenseleers/GCMSprime/tree/master/GCMSbenchmark)
