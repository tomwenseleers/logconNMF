# Simultaneous log-concave NMF for large multi-sample batches

[`logconNMF()`](https://tomwenseleers.github.io/logconNMF/reference/logconNMF.md)
estimates which compounds occur in a batch of chromatograms, their
common mass spectra and a separate elution profile and area for each
occurrence. In the 16-sample benchmark it recovered the true rank of
**1,000** from **88 million ion measurements**, with **8,000 true
positives and zero false positives**. Fitting took **29.03 seconds per
sample** on a 64 GB laptop with 16 logical processors. The peak working
set of the process tree, sampled every half second, was **6.77 GiB**.
[Stage
times](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/inst/benchmarks/results/gcmsprime-stages.csv)
· [Timing and peak
memory](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/inst/benchmarks/results/run-order.csv)

## Fitting shared spectra on the original scan grids

For sample s, the expected signal at unit exposure and zero offset is
\mu_s = B_s A_s + Q_s P . The rows of P are unit-sum mass spectra shared
across samples. Column k of Q_s is the total-ion elution profile of
compound k in sample s, with area, width and tail specific to that
injection. The column is zero when the compound is absent. B_s A_s
models the smooth, ion-specific background. Sharing P makes this a
simultaneous NMF.
[Badea](https://psb.stanford.edu/psb-online/proceedings/psb08/badea.pdf)
· [Cichocki et al.](https://doi.org/10.1002/9780470747278) · [Lee et
al.](https://doi.org/10.1371/journal.pone.0048238)

Monotone alignment maps account for retention drift. The fit evaluates
the model at the observed scan times in each injection, with the change
in bin width preserving integrated peak area. Each positive profile has
contiguous support and nonincreasing log slopes. Its area is reported as
`NA` for an undetected occurrence.

Known exposure can be supplied as a scalar or as a vector over scans for
each sample. Exposure multiplies the mean and an identity-link offset
adds known signal. Unit exposure preserves the units of the input data.
Supported families are Gaussian, Poisson, quasi-Poisson, negative
binomial (NB1 and NB2), censored Gamma and common-scale Gamma. Noise
parameters are shared across channels within each sample. A positive
`dispersion` or `theta` fixes the corresponding parameter. For NB2, a
negative `theta` starts at its absolute value and allows bounded
likelihood-improving updates.

The initial sample regressions share a core budget, with
`control = list(workers = 4L)` setting an explicit worker cap. The joint
count fit stores observations and fitted means on disk. OpenMP
parallelises local profile updates across samples and shared spectrum
updates across blocks of ions. The other identity-link families can also
read the original channels in blocks. Keep the fitted store alongside a
saved fit. [Model, likelihoods and
updates](https://tomwenseleers.github.io/logconNMF/articles/algorithm.html#simultaneous-model)

## Automatic rank recovery on full chromatograms

We simulated **16 full chromatograms** of **10,000 scans × 550 ion
channels** (m/z 30–579), about 50 minutes per injection. Each of the
**1,000 compounds** occurred in eight randomly chosen samples, giving
**8,000 peaks** in total. Of these compounds, 990 had exponentially
modified Gaussian (EMG) peaks and ten had shark-fin acid peaks. Both
broadened with increasing concentration. The simulation included
overdispersed counts, a smooth background, up to 2.93 seconds of
retention drift and about 2% variation in scan spacing.

GNPS/MSHub estimated 1,414 shared components, 41.4% above the generating
rank. The other five workflows report per-sample peaks or aligned
feature groups. A dash indicates that the workflow reports no common
factorisation rank.

| Workflow | Seconds/sample | Estimated rank (true 1,000) | TP (sensitivity) | FP | FN | Acid TP / 80 |
|----|---:|---:|---:|---:|---:|---:|
| GCMSprime | 29.03 | **1,000 (exact)** | 8,000 (100%) | 0 | 0 | 80 / 80 |
| MS-DIAL | 16.02 | — | 7,728 (96.6%) | 11,685 | 272 | 73 / 80 |
| mzmine GC-EI | 6.92 | — | 4,202 (52.5%) | 185 | 3,798 | 29 / 80 |
| eRah | 25.94 | — | 7,172 (89.7%) | 5,615 | 828 | 70 / 80 |
| AMDIS | 28.99 | — | 7,878 (98.5%) | 9,122 | 122 | 80 / 80 |
| xcms + CAMERA | 4.22 | — | 7,261 (90.8%) | 890 | 739 | 31 / 80 |
| MSHub | 15.05 | 1,414 | 7,179 (89.7%) | 12,184 | 821 | 50 / 80 |

All seven workflows received the same CDFs. The time for each is one
full run divided by 16, including required input conversion and native
analysis. For GCMSprime this included PSF calibration and results
export. Simulation and accuracy scoring ran separately.

We calibrated the PSF against a separately generated 20-peak standard,
grouped the ions into 32 channels for initial screening and allowed up
to eight parallel sample initialisations. The benchmark enabled local
rank search with
`batch = list(workers = 8L, coupling = list(penalty_search = TRUE))`.
The blind fit used the observed data throughout. Its final original-ion
GIC was **32,610,830**.

Here the shared rank counts distinct compounds across injections. At a
detection height of 1% of each peak’s own apex, the median number of
co-eluting peaks per scan was one, the 95th percentile was three and the
maximum was five. The fitted model separates compounds by their elution
times as well as their spectra. The unrestricted nonnegative rank of the
stacked scan-by-ion matrix is at most 550, its number of ion columns.

Across all 8,000 matched peaks the median elution-profile cosine was
**0.999994**, the median absolute relative area error was **0.095%**,
and the ordinary adjusted R² for log₁₀ peak area was **0.999982**.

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

[Seven-workflow comparison and reproduction
code](https://tomwenseleers.github.io/GCMSprime/articles/benchmarks.html).

### Convergence behaviour

On the 16 chromatograms the blind fit showed smooth, monotonic descent
in the original-ion GIC over eight sweeps. Its final GIC differed by
only **0.19%** from that of a second fit started at the true elution
profiles and compound identities and run for the same eight sweeps. Both
fits estimated spectra, areas, elution profiles and background from the
observed counts.

[![Original-ion GIC over eight sweeps of the blind fit on 16 full
chromatograms](../reference/figures/full-benchmark-gic-gap.png)](https://tomwenseleers.github.io/logconNMF/reference/figures/full-benchmark-gic-gap.png)

The curve joins 29 recorded updates. Several can occur within the same
sweep as the active factors change. The percentage gap is the absolute
difference in final GIC divided by the magnitude of the
truth-initialised fit’s GIC. It is an empirical comparison of two
attainable solutions.

[Block-level GIC
trace](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/inst/benchmarks/results/gic-trace.csv)
· [Final GIC
values](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/inst/benchmarks/results/gic-gap.csv).

### Earlier attempts at automatic NMF or NTF best rank recovery

logconNMF estimates the rank from the ion data in two stages. First,
L0glm regresses each chromatogram on shifted copies of the time-varying
PSF. It selects peak positions jointly across ions with a grouped L₀
penalty, solving a sequence of convex, adaptively weighted ridge
subproblems. After alignment, logconNMF alternates updates of the shared
spectra and the sample-specific log-concave profiles. Its active-set
search can drop a weak component, add a residual-supported candidate or
fuse overlapping neighbours. A change is accepted only if it lowers the
generalised information criterion (GIC) on the original ion channels.
Each shared spectrum incurs a charge for its free positive ion
proportions and each positive profile for the dimension of its fitted
log-concave shape, including scale. The background spline basis is
fixed. [Rank-selection
objective](https://tomwenseleers.github.io/logconNMF/articles/algorithm.html#conditional-count-objective)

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

## Reproduce and inspect the 16-sample fit

The GCMSbenchmark scripts generate the same 16 CDF files and a separate
calibration standard. The standard run estimates rank blind. The
optional diagnostic reuses those files and fits both starts.

``` r

bench <- system.file("benchmarks", package = "GCMSbenchmark", mustWork = TRUE)
source(file.path(bench, "simulated-16.R"))
directory <- "full-chromatograms"
prepareFullBenchmark(directory)
fitFullBenchmark(directory, "GCMSprime", ncores = 16L)
fit <- readRDS(file.path(directory, "runs", "GCMSprime", "native.rds"))$result$coupled
fit$rank

source(file.path(bench, "full-gic.R"))
gap <- runFullBenchmarkGIC(directory, file.path(directory, "diagnostic"), ncores = 16L)
plotFullBenchmarkGIC(gap$trace, file.path(directory, "diagnostic", "blind-gic.png"))
```

The fitted object contains the area table, compound identities and
alignment maps. To inspect a single sample and its factors, use
[`sampleNMF()`](https://tomwenseleers.github.io/logconNMF/reference/logconNMF.md).

``` r

fit$areas
fit$compounds
fit$alignment
single <- sampleNMF(fit, sample=1L)
dim(single$H)
dim(coef(single))
plot(fit, type="areas")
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
| True / estimated shared rank | 5,000 / 5,003 |
| True compounds with at least one reciprocal detection | 5,000 / 5,000 |
| True positive / false positive / missed occurrences | 50,000 / 1 / 0 |
| Sensitivity / precision | 100% / 99.998% |
| Shark-fin acid occurrences recovered | 500 / 500 |
| Median absolute relative area error, matched peaks / matched acids | 0.062% / 0.066% |
| Original-ion quasi-GIC | 243,809,331.9 |
| Elapsed time per sample / whole batch | 80.15 s / 133.58 min |
| Sampled peak process-tree working set | 8.095 GiB |

The run used 16 logical processors and included PSF calibration, reading
the CDFs, building the dictionary, rank search and native exports. Truth
scoring ran afterwards. The GCMSbenchmark scorer compared every called
spectrum to all 5,000 references in each of the 100 samples and awarded
one credit per reciprocal match within ±30 retention-index units at
cosine ≥0.70. The shared rank counts fitted spectral factors across the
batch. For 4,997 compounds, a single fitted factor accounted for all ten
occurrences. The other three compounds each received two identities
across their ten positive samples (9 + 1, 9 + 1 and 8 + 2). The one
false-positive occurrence was a call for compound 4,886 in sample 29,
where it was absent. [Simulation, code and measured
results](https://github.com/tomwenseleers/GCMSprime/tree/master/benchmarks/rank5000)
