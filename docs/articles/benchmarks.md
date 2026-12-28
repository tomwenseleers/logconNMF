# Benchmarks and scalability

This page summarizes measured timings, automatic rank recovery,
quantification accuracy and memory use for
[`logconNMF()`](https://tomwenseleers.github.io/logconNMF/reference/logconNMF.md)
on single-sample windows, 16-sample full chromatograms (**88 million**
measurements), a 150-scan multiset MCR/tensor window, and a 100-sample
batch (**550 million** measurements).

## Single-sample deconvolution timings

Measured on an Intel Core i9-11950H (eight OpenMP threads, one BLAS
thread) for the two bundled GC–MS windows in the [single-sample
tutorial](https://tomwenseleers.github.io/logconNMF/articles/log-concave-nmf.md).
Constructing the PSF dictionary and background spline basis is outside
the timed factorization.

| Dataset | Scans | Channels | Recovered rank | Quasi-GIC | Wall time (s) |
|:---|---:|---:|---:|---:|---:|
| `gcmsData1` (hydrocarbon window) | 119 | 670 | 6 | 214,702 | 1.78 |
| `gcmsData2` (beer volatiles) | 1,764 | 518 | 43 | 1,003,853 | 30.78 |

The [benchmark
script](https://github.com/tomwenseleers/logconNMF/blob/master/benchmarks/benchmark_gcms_windows.R)
writes its results to
[`benchmarks/results/gcms_windows.csv`](https://github.com/tomwenseleers/logconNMF/blob/master/benchmarks/results/gcms_windows.csv).

## Automatic rank recovery on 16 full chromatograms

We simulated **16 full chromatograms** of **10,000 scans × 550 ion
channels** (m/z 30–579), about 50 minutes per injection. Each of the
**1,000 compounds** occurred in eight randomly chosen samples, giving
**8,000 peaks** in total. Of these compounds, 990 had exponentially
modified Gaussian (EMG) peaks and ten had shark-fin acid peaks. Both
broadened with increasing concentration. The simulation included
overdispersed quasi-Poisson counts, a smooth background, up to 2.93
seconds of retention drift and about 2% variation in scan spacing.

**[`logconNMF()`](https://tomwenseleers.github.io/logconNMF/reference/logconNMF.md)
(via `GCMSprime`) recovered all 1,000 compounds at the exact shared rank
and called all 8,000 peaks with zero false positives**, including all 80
acid peaks. Each fitted identity matched the same compound in all eight
injections in which it occurred. On a 64 GB Windows laptop with eight
physical cores and 16 logical processors, the fit took **10.64 seconds
per sample** for the 88 million ion measurements and peaked at **6.70
GiB** of sampled process-tree working memory. [Stage
times](https://github.com/tomwenseleers/logconNMF/blob/master/benchmarks/results/batch16-gcmsprime-stages.csv)
· [Timing and peak
memory](https://github.com/tomwenseleers/logconNMF/blob/master/benchmarks/results/batch-summary.csv)

GCMSprime and GNPS/MSHub estimate rank by counting fitted spectral
factors. GNPS/MSHub estimated 1,414, or 41.4% above the true rank. For
MS-DIAL, mzmine and the windowed alsace workflow, the rank column counts
aligned peak groups before library matching. A dash in the rank column
denotes an unreported estimate.

| Workflow | Seconds/sample | Estimated rank (true 1,000) | True compounds recovered / 1,000 | TP (sensitivity) | FP | FN | Acid TP / 80 | Median absolute area error, % \[P25, P75\] |
|----|---:|---:|---:|---:|---:|---:|---:|---:|
| GCMSprime (`logconNMF`) | 10.64 | **1,000 (exact)** | 1,000 | 8,000 (100%) | 0 | 0 | 80 / 80 | 0.095 \[0.043, 0.191\] |
| MS-DIAL | 10.58 | 1,199 (aligned groups) | 1,000 (989 aligned) | 7,728 (96.6%) | 2,168 | 272 | 77 / 80 | 11.87 \[4.39, 23.22\] |
| mzmine GC-EI (Wavelet) | 5.59 | 1,626 (aligned groups) | 1,000 | 7,570 (94.6%) | 832 | 430 | 66 / 80 | 3.59 \[1.46, 9.56\] |
| eRah | 21.62 | — | 1,000 | 7,172 (89.7%) | 5,615 | 828 | 70 / 80 | 12.03 \[5.62, 25.70\] |
| AMDIS | 22.59 | — | 1,000 | 7,878 (98.5%) | 9,122 | 122 | 80 / 80 | 20.74 \[14.34, 33.82\] |
| xcms + CAMERA (per sample) | 3.51 | — | 998 | 7,261 (90.8%) | 890 | 739 | 31 / 80 | 29.70 \[23.15, 38.41\] |
| xcms + CAMERA (multisample) | 8.76 | 4,167 (1,904 with calls) | 698 | 4,682 (58.5%) | 11,401 | 3,318 | 18 / 80 | 50.87 \[40.10, 61.17\] |
| MSHub | 14.21 | 1,414 | 928 | 7,179 (89.7%) | 12,184 | 821 | 50 / 80 | 15.42 \[5.96, 35.47\] |
| alsace (unimodal windowed MCR-ALS) | 188.85 | 1,506 (aligned groups) | 973 | 7,732 (96.7%) | 4,361 | 268 | 74 / 80 | 16.81 \[12.81, 21.72\] |

Ron Wehrens and colleagues’ **alsace** fits multiset multivariate curve
resolution by alternating least squares (MCR-ALS). We fitted a shared
nonnegative spectrum for each local component and a separate unimodal
elution profile in each injection using `ALS::als(uniC = TRUE)`. We
joined reciprocal spectral matches across neighbouring windows, allowing
retention time to drift between injections. When two windows assigned an
injection conflicting peak apices, we kept the higher fitted total-ion
peak. [Benchmark
recipe](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/inst/benchmarks/alsace-windows.R)

A compound counts as recovered if it matched in at least one injection.
Area errors are absolute percentage errors among correctly matched
peaks. Brackets give their 25th and 75th percentiles.

### Cross-sample compound grouping

We linked each reported group to every true compound with a correct
reciprocal match in at least one injection (spectral cosine ≥0.70 within
±30 RI). A **one-to-one** pair means that all verified members of the
group matched one compound and that compound appeared in no other group.
The next column requires all eight true occurrences as well. A **split**
counts one compound found in two or more groups. A **mixed group**
contains verified peaks from two or more compounds. Unmatched peaks
provide no evidence about group identity.

| Workflow | Reported groups | True compounds in groups | One-to-one | One-to-one, all 8 peaks | Split compounds | Mixed groups | Groups with no correct match |
|:---|---:|---:|---:|---:|---:|---:|---:|
| GCMSprime (`logconNMF`) | 1,000 | 1,000 | 1,000 | 1,000 | 0 | 0 | 0 |
| MS-DIAL | 1,199 | 989 | 453 | 335 | 151 | 288 | 390 |
| mzmine GC-EI (Wavelet) | 1,626 | 1,000 | 961 | 715 | 32 | 6 | 597 |
| GNPS/MSHub | 1,414 | 928 | 788 | 659 | 140 | 0 | 342 |
| xcms + CAMERA (multisample) | 4,167 | 698 | 564 | 393 | 59 | 56 | 3,453 |
| alsace (unimodal windowed MCR-ALS) | 1,506 | 973 | 907 | 895 | 56 | 5 | 467 |

The windowed alsace fit placed 907 true compounds in one-to-one groups,
split 56 compounds and mixed different compounds in 5 groups. MS-DIAL
detected 1,000 true compounds in individual injections, with 989
represented in aligned groups. In separate runs CAMERA returned 8,151
pseudospectra without cross-sample IDs. In multisample mode it formed
4,167 pseudospectra, of which 1,904 had four or more detected ions in at
least one sample and 714 matched a true compound. The plots use the
per-sample CAMERA result, which had the higher occurrence F1 (0.899
versus 0.389). [Group
summary](https://github.com/tomwenseleers/logconNMF/blob/master/benchmarks/results/batch16-group-recovery.csv)
· [Per-sample
results](https://github.com/tomwenseleers/logconNMF/blob/master/benchmarks/results/batch16-by-sample.csv)

[![Time per sample, sensitivity and precision across eight GC–MS
programs](../reference/figures/simulated-16-performance.png)](https://tomwenseleers.github.io/logconNMF/reference/figures/simulated-16-performance.png)

Compare peak areas, spectra and elution profiles for all eight programs

[![Estimated versus true peak
areas](../reference/figures/simulated-16-area-predictions.png)](https://tomwenseleers.github.io/logconNMF/reference/figures/simulated-16-area-predictions.png)

[![Reciprocal spectral
similarity](../reference/figures/simulated-16-spectral-violin.png)](https://tomwenseleers.github.io/logconNMF/reference/figures/simulated-16-spectral-violin.png)

[![Ion-support
F1](../reference/figures/simulated-16-spectral-support.png)](https://tomwenseleers.github.io/logconNMF/reference/figures/simulated-16-spectral-support.png)

[![EMG elution
profiles](../reference/figures/simulated-16-regular-profiles.png)](https://tomwenseleers.github.io/logconNMF/reference/figures/simulated-16-regular-profiles.png)

[![Shark-fin acid elution
profiles](../reference/figures/simulated-16-acid-profiles.png)](https://tomwenseleers.github.io/logconNMF/reference/figures/simulated-16-acid-profiles.png)

For alsace the solid curves show the unimodal concentration profile for
the retained peak in each injection, scaled to total-ion counts. Its
reported peak area uses the fitted height and full width at half
maximum.

All eight programs received the same CDFs. We ran GCMSprime 0.2.3,
logconNMF 0.2.3, autoSelect 0.1.3 and autoCluster 0.1.1. The comparison
uses the saved scores and timings of the seven other programs, including
both xcms + CAMERA workflows. The time for each is one full run divided
by 16, including required input conversion and native analysis. For
GCMSprime this included PSF calibration and results export. Simulation
and accuracy scoring ran separately.

We calibrated the time-varying PSF with a separately generated 20-peak
standard and refined it in ten windows
(`psf_control = list(standard = standard, workers = 10L)`). We used 16
threads with up to eight workers for the starts
(`batch = list(workers = 8L)`). The 6 triplets supplied 19,388 initial
occurrences using 32 ion groups. The solver then matched spectra on all
550 channels and refined the whole batch. The local search adjusted the
limits of 2,246 profiles. The final original-ion GIC was
**32,409,390.18**. The fit received neither the number of compounds nor
their spectra. [Accepted
changes](https://github.com/tomwenseleers/logconNMF/blob/master/benchmarks/results/batch-search.csv)

Here the shared rank counts distinct compounds across injections. At a
detection height of 1% of each peak’s own apex, the median number of
co-eluting peaks per scan was one, the 95th percentile was three and the
maximum was five. The fitted model separates compounds by their elution
times as well as their spectra. The unrestricted nonnegative rank of the
stacked scan-by-ion matrix is at most 550, its number of ion columns.

Across all 8,000 matched peaks the median elution-profile cosine was
**0.999994**, the median absolute peak area error was **0.095% \[0.043%,
0.191%\]** and the ordinary adjusted R² for log₁₀ peak area was
**0.999985**.

To compare whole elution profiles, we chose the EMG compound and the
acid with the largest total simulated area in their respective classes
before examining any fit. Solid curves show fitted profiles and dashed
curves the simulated profiles, in total-ion intensity per scan. Colours
run from low to high simulated area. Each compound occurred in eight
samples and had zero true intensity in the other eight. The mean profile
cosine includes all eight positive occurrences, with a missed peak
scoring zero.

[![EMG and shark-fin acid profiles in all 16
samples](../reference/figures/simultaneous-benchmark-elution-profiles.png)](https://tomwenseleers.github.io/logconNMF/reference/figures/simultaneous-benchmark-elution-profiles.png)

[Results for the eight
programs](https://github.com/tomwenseleers/logconNMF/blob/master/benchmarks/results/batch16-benchmark.csv)
· [Benchmark
scripts](https://github.com/tomwenseleers/GCMSprime/tree/master/GCMSbenchmark/inst/benchmarks)

### Reproducibility across R versions

We fitted the same 16 full chromatograms twice on the same Windows
laptop, once with R 4.5.0 and once with R 4.6.2. Both fits recovered
**all 1,000 compounds**. Each fitted factor corresponded to exactly one
compound and accounted for all eight of its occurrences. Neither fit
split a compound or mixed different compounds in one factor.

| Measure | R 4.5.0 | R 4.6.2 |
|:---|---:|---:|
| Estimated rank / true rank | 1,000 / 1,000 | 1,000 / 1,000 |
| True positives / false positives / misses | 8,000 / 0 / 0 | 8,000 / 0 / 0 |
| Shark-fin acid peaks recovered | 80 / 80 | 80 / 80 |
| Original-ion GIC | 32,409,390.176 | 32,383,259.777 |
| Absolute peak area error (%) | 0.09481 \[0.04268, 0.19136\] | 0.09619 \[0.04212, 0.19809\] |
| Median absolute acid area error (%) | 0.15778 | 0.14951 |
| Adjusted R² for log₁₀ areas | 0.99998549 | 0.99998492 |
| Standard calibration and other overhead (s/sample) | 0.42 | 0.42 |
| CDF import, pooled PSF and ion grouping (s/sample) | 3.23 | 3.31 |
| Triplets, joint fit and rank search (s/sample) | 6.05 | 9.78 |
| Result construction and export (s/sample) | 0.94 | 1.14 |
| Wall time (seconds per sample) | **10.64** | **14.65** |
| Peak private memory (GiB) | 7.05 | 6.65 |
| Peak working set (GiB) | 6.70 | 6.28 |

The 8,000 assignments agreed in both installations. The median absolute
difference in peak area was **0.03066%** of the R 4.5.0 estimate. For 56
peaks the difference exceeded 1%. The largest difference was **5.649%**
for compound 768 in sample 015. The GICs differed by 0.08063%. Errors
against simulation truth are medians \[25th, 75th percentiles\]. The
adjusted R² comes from an ordinary least-squares regression of log₁₀
estimated area on log₁₀ true area.

The comparison uses the R 4.5.0 run. Both installations used ten workers
for the pooled PSF windows and up to eight workers for initialisation.
We timed calibration on a separate standard, CDF import, fitting, rank
selection and native export. We scored the saved results separately. The
memory figures are the largest sampled sums across the R process tree.
Private memory excludes the mapped files. The working set includes their
resident pages and can count shared pages more than once. We ran each
configuration once, with Matrix 1.7-8 and 1.7-6 respectively. [Paired
results and times by
stage](https://github.com/tomwenseleers/logconNMF/blob/master/benchmarks/results/batch16-gcmsprime-r-versions.csv).

### Convergence behaviour

In a separate run on the 16 chromatograms, the original-ion GIC
decreased monotonically from 53,701,161 to 32,409,390 over 13 sweeps.
The blind fit finished within **0.73%** of the GIC obtained after the
same 13 sweeps from the true elution profiles and identities. Both runs
estimated spectra, peak shapes, areas and background from the observed
counts.

[![Original-ion GIC over 13 sweeps of the blind fit on 16 full
chromatograms](../reference/figures/full-benchmark-gic-gap.png)](https://tomwenseleers.github.io/logconNMF/reference/figures/full-benchmark-gic-gap.png)

The curve joins 47 recorded values. Each sweep can update several blocks
of the model. We divide the absolute difference in final GIC by the
magnitude of the GIC from the truth-initialised fit. This empirical gap
measures agreement between two starts.

[Block-level GIC
trace](https://github.com/tomwenseleers/logconNMF/blob/master/benchmarks/results/gic-trace.csv)
· [Final GIC
values](https://github.com/tomwenseleers/logconNMF/blob/master/benchmarks/results/gic-gap.csv).

### Earlier attempts at automatic NMF or NTF best rank recovery

We first fitted consecutive triplets of chromatograms in local windows
using 32 groups of ion channels. Each candidate had one spectrum and a
separate log-concave elution profile in each sample where it occurred.
We then matched candidates across the batch and alternated between
shared spectra and sample-specific profiles on all 550 ion channels.
Local refits tested changes in peak limits, assignment and rank on these
same ion counts. The [original-channel
criterion](https://tomwenseleers.github.io/logconNMF/articles/algorithm.html#conditional-count-objective)
charges for the free positive spectral proportions and the dimension of
each positive profile, including its amplitude.

Among the published tests of conventional NMF on noisy simulated data
that we reviewed, the largest rank recovered exactly was **150**, which
Squires et al. selected by minimum description length on a 1,000 × 2,000
matrix. [Squires et al., Figs.
1–2](https://doi.org/10.1162/NECO_a_00980)

In chromatographic applications of MCR-ALS, PARAFAC and PARAFAC2,
analysts typically specify candidate ranks and inspect the fitted
spectra, elution profiles and residuals. A common practice is to divide
the chromatogram into windows containing roughly one to ten components.
[Bro & Kiers](https://doi.org/10.1002/cem.801) · [Johnsen et
al.](https://doi.org/10.1016/j.chroma.2017.04.052) · [van Stokkum et
al.](https://doi.org/10.1016/j.chemolab.2008.10.004)

We found no earlier published demonstration of a simultaneous
chromatographic factorisation that selected 1,000 distinct compounds and
verified their identities across all 8,000 occurrences. For example, the
PARAFAC2-based GC–MS workflow PARADISe fits one retention window at a
time. By default it evaluates models with one to eight components per
window, including any components used for the baseline. The user can
raise that upper limit. The rank of **1,000** recovered across the full
batch is **125 times** the default upper rank for a single PARADISe
window. [Johnsen et al.](https://doi.org/10.1016/j.chroma.2017.04.052) ·
[PARADISe protocol,
§12.1](https://doi.org/10.17504/protocols.io.261ge5r3wg47/v1)

## Multiset MCR and tensor fits on the same chromatographic window

How much does a compound gain from sharing its spectrum across
injections? We cut scans 2,445–2,594 from each of the 16 full benchmark
chromatograms around the first shark-fin acid (compound 250). These 150
scans include 550 ions, **15 distinct compounds with an apex in the
window and 120 occurrences**, plus tails from neighbouring compounds.
Sample 002 is the first injection containing the acid. Eight compounds
have their apex inside its window. The simulation determined which
window to study. Rank estimation and data-only initialisation used only
the observed counts in the selected injections.

In chemometric terminology, the shared-spectrum fit is a form of
**multiset multivariate curve resolution**. It estimates a separate
elution profile on each sample’s scan grid and a common mass spectrum
per compound. Historical names for this approach to resolving mixtures
include *self-modelling curve resolution* (SMCR) and *self-modelling
mixture analysis* (SMMA). The fit here uses log-concave profiles, allows
retention-time drift and selects compounds, sample occurrences and
spectral ions by GIC. These simulated counts use quasi-Poisson noise.
[Camp](https://pages.nist.gov/pyMCR/) · [Lawton &
Sylvestre](https://doi.org/10.1080/00401706.1971.10488823)

**CANDECOMP (canonical decomposition) and PARAFAC (parallel factor
analysis) are two names for the same tensor decomposition**, usually
abbreviated CP. Each compound contributes one time profile, one spectrum
and an injection-specific amplitude. Flexible PARAFAC2 allows
sample-specific profiles and penalises deviations from a common profile
matrix after orthogonal transformation. [Cohen &
Bro](https://doi.org/10.1007/978-3-319-93764-9_9) · [Kolda &
Bader](https://doi.org/10.1137/07070111X)

The R ALS package takes starting concentrations. Its data-only runs here
used NNDSVD and the package’s spectra-first update and stopping
tolerance. The original MATLAB toolbox gives the analyst SVD and EFA
diagnostics for choosing the rank. Its data-only runs used the authors’
pure-variable initialisation. Both MCR solvers used nonnegativity and
per-injection unimodality. For a reproducible automatic comparison we
applied the same permutation rule to both. We permuted scan order
independently within each sample and ion 19 times and retained
consecutive singular values above their pointwise 95th-percentile null
values. We compared the covariance and correlation versions. Channel
standardisation affects only this rank diagnostic. [R ALS
manual](https://cran.r-project.org/web/packages/ALS/ALS.pdf) · [MCR-ALS
2.0 toolbox](https://mcrals.wordpress.com/download/mcr-als-2-0-toolbox/)

### Sample 002 on its own

| Rank and start | Solver | Rank | Interior TP | Real tails | Unassigned (FP) | Median absolute area error, % \[P25, P75\] | Range, % | Acid area / truth | Seconds |
|:---|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| Automatic, calibrated PSF | GCMSprime | 8 | 8/8 | 0 | 0 | 0.782 \[0.270, 2.32\] | 0.0647–10.17 | 99.94% | 4.39 |
| Covariance, data-only | R ALS | 4 | 4/8 | 0 | 0 | 32.79 \[25.38, 71.93\] | 4.89–187.58 | 0.00% | 0.46 |
| Covariance, data-only | MCR-ALS 2.0 | 4 | 4/8 | 0 | 0 | 19.78 \[7.63, 60.07\] | 3.72–148.43 | 0.00% | 34.92 |
| Correlation, data-only | R ALS | 7 | 6/8 | 0 | 1 | 29.11 \[11.15, 30.99\] | 4.06–147.76 | 0.00% | 0.31 |
| Correlation, data-only | MCR-ALS 2.0 | 7 | 7/8 | 0 | 0 | 4.09 \[1.99, 13.80\] | 0.702–30.54 | 0.00% | 27.63 |
| Interior count supplied, data-only | R ALS | 8 | 7/8 | 0 | 1 | 30.22 \[15.14, 32.20\] | 1.86–136.96 | 66.61% | 0.11 |
| Interior count supplied, data-only | MCR-ALS 2.0 | 8 | 8/8 | 0 | 0 | 7.14 \[2.64, 9.20\] | 0.920–110.77 | 210.77% | 28.83 |

Area errors are percentages of the true area for the correctly detected
interior peaks in the TP column. Brackets give the 25th and 75th
percentiles. The range gives the smallest and largest errors. Real tails
come from identified compounds with an apex outside the window.
GCMSprime times cover CDF import, fitting and export using the supplied
PSF calibration. They exclude preparing the files and scoring the
results.

With eight components supplied, MCR-ALS 2.0 identified 8 of eight
compounds. It assigned **210.77%** of the true acid area to the acid
factor. GCMSprime chose rank 8 automatically and assigned **99.94%**.
The two permutation diagnostics estimated ranks 4 and 7.

### All 16 samples fitted together

| Rank and start | Solver | Rank | Interior TP | Real tails | Unassigned (FP) | Median absolute area error, % \[P25, P75\] | Range, % | Acid area / truth | Seconds |
|:---|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| Automatic, triplet | GCMSprime | 19 | 120/15 | 20 | 0 | 0.174 \[0.0914, 0.475\] | 0.00176–2.29 | 99.67% | 13.31 |
| Covariance, data-only | R ALS | 6 | 48/120 | 0 | 45 | 24.43 \[7.06, 69.56\] | 0.529–571.78 | 0.00% | 9.89 |
| Covariance, data-only | MCR-ALS 2.0 | 6 | 48/120 | 0 | 45 | 21.71 \[14.19, 44.85\] | 0.315–399.49 | 0.00% | 37.08 |
| Correlation, data-only | R ALS | 16 | 120/120 | 11 | 57 | 2.68 \[0.812, 4.89\] | 0.0353–34.78 | 101.62% | 64.24 |
| Correlation, data-only | MCR-ALS 2.0 | 16 | 120/120 | 5 | 16 | 2.03 \[1.18, 4.27\] | 0.118–16.04 | 101.95% | 96.32 |
| Interior count supplied, data-only | R ALS | 15 | 120/120 | 7 | 49 | 2.40 \[1.10, 5.41\] | 0.0394–35.35 | 102.88% | 59.38 |
| Interior count supplied, data-only | MCR-ALS 2.0 | 15 | 120/120 | 4 | 13 | 1.99 \[1.09, 3.82\] | 0.0230–16.10 | 102.57% | 92.95 |

Standardising ion variances before rank selection changed the estimated
count from **6 to 16**. With this choice R ALS recovered 120 interior
peaks and left 57 calls unassigned. MCR-ALS 2.0 recovered 120 and left
16 unassigned. With the interior rank of 15 supplied, the two solvers
gave median errors of 2.40% and 1.99%, respectively.

GCMSprime selected **19 factors** for the 15 compounds with an apex
inside the window and the additional tails. It matched **120/120**
interior peaks and 20 identifiable tails, leaving **0 unassigned**.
Median absolute area error was **0.174%** for matched interior peaks.
The median fitted acid area was **99.67%** of truth. For the eight peaks
in sample 002 the median error was **0.782%** when fitted alone and
**0.942%** when fitted jointly with the other 15 injections. With the
interior count supplied, R ALS and MCR-ALS 2.0 gave joint-fit errors of
4.09% and 1.74% for those peaks. [Reference fits, settings and timing
scopes](https://github.com/tomwenseleers/logconNMF/tree/master/NMFbenchmarks/inst/benchmarks)

![Fitted and true shark-fin profiles in sample 002, analysed alone and
with 15 other injections. Both GCMSprime fits used a calibrated PSF. The
batch fit started with triplets. The two MCR fits used data-only starts
at the supplied interior ranks.](figures/window-acid-mcr.png)

Fitted and true shark-fin profiles in sample 002, analysed alone and
with 15 other injections. Both GCMSprime fits used a calibrated PSF. The
batch fit started with triplets. The two MCR fits used data-only starts
at the supplied interior ranks.

The acid in sample 002 illustrates the change in recovered area from a
single injection to a joint fit. GCMSprime recovered 99.94% and 97.95%
of its true area, R ALS 66.61% and 110.33%, and MCR-ALS 2.0 210.77% and
102.40%, respectively. The tables summarise the acid ratio across the
positive injections in each fit. We matched shared spectra to interior
identities one-to-one at cosine ≥0.70, then called an occurrence above
1% of that factor’s largest area across the selected injections. In the
single sample this includes each positive factor. An extra call counted
as a real tail if both its spectral and temporal cosines reached 0.70
against a distinct outside-window compound contributing at least one
count. Area accuracy is scored on true-positive interior occurrences.
Acid area recovery is scored across all injections in which the acid was
present. Timings are single serial measurements on the benchmark laptop
(R 4.5.0, ALS 0.0.7, MATLAB R2025b, four MATLAB computational threads).
They include rank diagnostics for automatic runs and process startup for
MATLAB. [Per-occurrence results and solver-only
timings](https://github.com/tomwenseleers/logconNMF/tree/master/NMFbenchmarks/inst/benchmarks)

### Solver controls using GCMSprime initialisation

How much does the choice of starting spectrum and background affect the
subsequent fit? For this control, GCMSprime supplied the starting
factors. For sample 002 it used an independently measured PSF standard
and the observed counts of that injection alone. Its grouped PSF fit
(`splogconNMF`) produced **eight candidate spectra**, their elution
profiles and an estimated background. All eight spectra were passed to
the MCR methods. For the batch, GCMSprime constructed **27 cross-sample
candidates** before shared-factor refinement. We supplied **19** to each
solver, choosing successively by total area times the squared length of
the unit spectrum after projection away from the spectra already chosen.
Simulated spectra and true areas were used only for scoring.

Each solver fitted the observed counts after subtracting the GCMSprime
background. R ALS used the initial spectra and profiles and updated
profiles first. MCR-ALS 2.0 started from the supplied spectra. We
initialised the tensor models with the same spectra and profiles. These
controls reuse the fixed starting factors distributed with
`NMFbenchmarks`. Timings cover refinement only, excluding preparation of
those factors.

| Data passed to GCMSprime | Refinement solver | Rank supplied | Interior TP | Real tails | Unassigned (FP) | Median absolute area error, % \[P25, P75\] | Range, % | Acid area / truth | Refinement (s) |
|:---|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| Sample 002 | R ALS | 8 | 8/8 | 0 | 0 | 1.91 \[0.244, 3.50\] | 0.0802–8.55 | 104.69% | 0.06 |
| Sample 002 | MCR-ALS 2.0 | 8 | 8/8 | 0 | 0 | 0.440 \[0.166, 1.66\] | 0.110–8.80 | 100.52% | 24.64 |
| 16 samples | R ALS | 19 | 120/120 | 22 | 34 | 1.36 \[0.633, 2.72\] | 0.0159–18.29 | 98.35% | 7.72 |
| 16 samples | MCR-ALS 2.0 | 19 | 120/120 | 20 | 15 | 1.21 \[0.711, 2.68\] | 0.0198–56.27 | 96.94% | 54.69 |
| 16 samples | CP | 19 | 115/120 | 5 | 29 | 8.62 \[4.40, 17.08\] | 0.157–93.76 | 74.40% | 6.19 |
| 16 samples | Flexible PARAFAC2 | 19 | 120/120 | 6 | 50 | 17.05 \[7.25, 27.20\] | 0.00323–62.26 | 75.90% | 12.84 |

In sample 002, MCR-ALS 2.0 refined the supplied starting factors to give
**0.440%** median absolute area error and **100.52%** acid area
recovery. Starting from its own pure-variable estimates at the same
rank, the corresponding values were **7.14%** and **210.77%**. Giving
the solver a background, component count and starting spectra changes
the question to how well it refines the proposed solution.

### Covering a full chromatogram

For the alsace comparison we fitted all 16 injections in each of 133
overlapping windows of 150 scans, with a stride of 75 scans and the
final window ending at scan 10,000. After baseline correction of each
ion trace, we selected the local rank by parallel analysis of the
correlation matrix, using 19 permutations of scan order within each ion
and sample. We initialised the spectra by orthogonal projection (OPA)
and fitted nonnegative spectra and unimodal concentration profiles.
Local ranks ranged from 13 to 19 (median 16), and 12 windows reached 100
ALS iterations.

Within each component we called peaks with at least 1% of its largest
peak area across samples, then aligned them with
`alsace::getPeakTable()` using complete linkage and a 0.2-minute RT
tolerance. We assigned each group to the window whose central region
contained its median apex. Across adjacent windows we joined disjoint
reciprocal best matches with full-spectrum cosine ≥0.90. Window
adjacency allowed for intersample RT drift. When both groups called an
injection and the apices differed by more than half the narrower peak’s
full width at half maximum, we retained the higher fitted total-ion
peak. For closer apices we retained the fit farther from its window
edge. Each retained call supplied its own spectrum, area and profile.
Including window merging, the workflow took 188.85 seconds per sample
with eight workers. [Benchmark
recipe](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/inst/benchmarks/alsace-windows.R)
· [Local ranks and
iterations](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/inst/benchmarks/results/alsace-window-ranks.csv)

**osd** accepts one time-by-ion matrix. Its ICA-OSD, ICR and MCR methods
take a component count, and direct OSD takes a supplied elution profile.
[osd
manual](https://cran.r-project.org/web/packages/osd/refman/osd.html)

Both packages fitted eight supplied components to the 150-scan window
from sample 002. On the full batch, we passed all 16 matrices and the
1,000 true spectra to `alsace::doALS()` (1.30.0). Its initialisation
takes one ion column per supplied spectrum and stopped at 550 available
columns. We also passed all 160,000 scans stacked on the same 550 ions
to `osd` (0.1). Its ICA-OSD solver rejected the requested 1,000
components because ICA requires at least that many ion columns. The
windowed alsace benchmark produced 1,506 aligned groups across the
chromatogram. The 550-column limit applies to a single direct fit.
[Reproducible R
check](https://github.com/tomwenseleers/logconNMF/blob/master/NMFbenchmarks/inst/benchmarks/check-full-rank.R)
· [Recorded
results](https://github.com/tomwenseleers/logconNMF/blob/master/NMFbenchmarks/inst/benchmarks/full-rank-eligibility.csv)

Covering 10,000 scans at a stride of 75 takes **133 windows** of 150
scans, with the last one flush with the chromatogram end. Extrapolating
the supplied-rank, data-only fits gives **14.6 s for R ALS and 63.9 min
for MCR-ALS 2.0** for one injection at rank eight. The corresponding
projections for 16 injections fitted jointly at rank 15 are **2.19 h and
3.43 h** per batch. These projections assume the same convergence time
in every window, serial processing and no time for stitching. They
include a fresh MATLAB process per window. Counting only its
pure-variable initialisation and numerical solve gives 21.4 min for one
injection and 2.70 h for the joint batch.

We also timed a complete **10,000 × 550** chromatogram (sample 002)
directly. With rank **100** and the spectrum of the brightest scan in
each of 100 equal scan intervals as a start, **both R ALS and MCR-ALS
2.0 exceeded a 60-second fitting deadline** on this machine. The clock
began with the observed matrix and starting spectra already in memory.
The MATLAB measurement includes startup. [Deadline results and
reproducible
test](https://github.com/tomwenseleers/logconNMF/tree/master/NMFbenchmarks/inst/benchmarks)

There is a separate algebraic limit to rank selection by SVD. Stacking
16 chromatograms gives a **160,000 × 550** matrix with at most **550**
singular directions. Tauler’s toolbox uses the requested number of
columns of the economy SVD in its PCA reproduction step. Asking its
original `pcarep` for rank 1,000 on a 600 × 550 matrix failed when the
requested index range exceeded 550. The same dimension bound holds on
the full stack. Local elution support and cross-sample matching can
distinguish **1,000 chemical identities** even when the augmented matrix
has at most 550 independent spectral directions. This bound applies
specifically to an SVD-derived count and to this toolbox PCA step. It
places no universal ceiling of 550 on a structured, overcomplete
factorisation. [Recorded toolbox
diagnostic](https://github.com/tomwenseleers/logconNMF/blob/master/NMFbenchmarks/inst/benchmarks/toolbox-pca-rank-limit.txt)

### Reproduce the window comparisons and 16-sample benchmark in R

``` r

# Window comparison against ALS / MCR-ALS 2.0 / CP / Flexible PARAFAC2
remotes::install_github("tomwenseleers/logconNMF", subdir = "NMFbenchmarks",
                        dependencies = TRUE)
library(NMFbenchmarks)
one <- benchmarkNMFWindow(2,    "ALS", rank = "parallel_cor", unimodal = TRUE)
joint <- benchmarkNMFWindow(1:16, "ALS", rank = "parallel_cor", unimodal = TRUE)
one$summary
joint$summary

installNMFtoolbox("MCR-ALS")  # once, with MATLAB installed
benchmarkNMFWindow(2, "MCR-ALS", rank = 8, unimodal = TRUE)$summary
```

``` r

# 16-sample full-chromatogram benchmark and GIC gap diagnostic
bench <- system.file("benchmarks", package = "GCMSbenchmark", mustWork = TRUE)
source(file.path(bench, "simulated-16.R"))
directory <- "full-chromatograms"
prepareFullBenchmark(directory)
fitFullBenchmark(directory, "GCMSprime", ncores = 16L)
fit <- readRDS(file.path(directory, "runs", "GCMSprime", "native.rds"))$result$coupled
fit$rank
fit$initial_selection
fit$refinement$batch_moves

source(file.path(bench, "full-gic.R"))
gap <- runFullBenchmarkGIC(directory, file.path(directory, "diagnostic"), ncores = 16L)
plotFullBenchmarkGIC(gap$trace, file.path(directory, "diagnostic", "blind-gic.png"))
```

## 100-sample scalability benchmark

The 100 full chromatograms contained 10,000 scans and 550 channels each.
Every one of the 5,000 distinct simulated compounds occurred in ten
randomly chosen samples. This held the mean density at 500 peaks per
sample (452–539) while reducing the proportion of samples containing
each compound from 50% to 10%. The fitter received the CDFs and an
independent PSF standard. The spectral library, retention-index scoring
key and true profiles were reserved for simulation and validation. It
used 32 initial mass-channel groups, original-ion refinement and
automatic local rank search.

| Quantity | Result |
|:---|---:|
| Estimated / true shared rank | **5,000 / 5,000 (exact)** |
| True compounds with at least one reciprocal detection | 5,000 / 5,000 |
| One-to-one matches with all ten true occurrences and no extra calls | 5,000 / 5,000 |
| True positive / false positive / missed occurrences | 50,000 / 0 / 0 |
| Sensitivity / precision | 100% / 100% |
| Shark-fin acid occurrences recovered | 500 / 500 |
| Median absolute peak area error, matched peaks (% \[P25, P75\]) | 0.061 \[0.027, 0.117\] |
| Median absolute peak area error, matched acids (% \[P25, P75\]) | 0.067 \[0.031, 0.130\] |
| Adjusted R² for log₁₀ areas | 0.999997 |
| Original-ion quasi-GIC | 242,693,176.0 |
| Standard calibration and other overhead (s/sample) | 0.16 |
| CDF import, pooled PSF and ion grouping (s/sample) | 2.41 |
| Triplets, joint fit and rank search (s/sample) | 21.62 |
| Result construction and export (s/sample) | 1.07 |
| Elapsed time per sample / whole batch | 25.26 s / 42.11 min |
| Peak private memory / working set | 7.65 / 13.83 GiB |

We timed the complete analysis on a 64 GB Windows laptop with 16 logical
processors. Ten workers refined the PSF in separate windows. Up to eight
workers fitted triplets before the joint fit and local rank search. Wall
time includes calibration on the independent standard and native export.
The solver mapped the working files into virtual memory. The working set
includes the pages resident in RAM. We scored the saved spectra
separately, allowing one reciprocal match per compound and sample within
±30 retention-index units at cosine ≥0.70.

The 34 local triplet fits proposed 107,044 occurrences across the 100
chromatograms. Grouping and refinement selected exactly **5,000 shared
spectra**. The search refined the limits of 14,720 profiles. Each factor
matched a different compound in precisely its ten injections. No
compound split across factors and no factor combined two identities. All
500 shark-fin acid peaks were recovered. The 95th percentile of the
absolute peak area error was 0.271% and the largest error was 2.65%.

**Memory and speed.** On the same laptop we repeated the fit with
`options(logconNMF.memory_MiB = 16384)`. This lowers the memory budget
used to choose a storage mode. It left the CPU settings unchanged. The
solver reconstructed fitted values as needed. Peak resident memory fell
from 13.83 to 8.27 GiB and time rose from 25.26 to 32.14 seconds per
sample. Both fits recovered the same 5,000 compounds and the same 50,000
peaks. Every peak area agreed to within 0.00014%. [Results for both
storage modes on 16 and 100
samples](https://github.com/tomwenseleers/logconNMF/blob/master/benchmarks/results/batch-storage.csv)

[Simulation and
fit](https://github.com/tomwenseleers/GCMSprime/tree/master/benchmarks/rank5000)
· [Results by
sample](https://github.com/tomwenseleers/logconNMF/blob/master/benchmarks/results/batch100-by-sample.csv)
· [Batch
summaries](https://github.com/tomwenseleers/logconNMF/blob/master/benchmarks/results/batch-summary.csv)
