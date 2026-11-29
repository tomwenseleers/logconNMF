# Simultaneous log-concave NMF on 16 full chromatograms

[`logconNMF()`](https://tomwenseleers.github.io/logconNMF/reference/logconNMF.md)
combines related multichannel samples into a common spectral library
while fitting each sample’s own compound areas, peak shapes and smooth
background. Samples retain their measured time grids. The model
accommodates retention-time drift, concentration-dependent widths and
tails, and compounds that occur in only some samples.

Ignoring backgrounds and offsets, the model is Y_s\approx Q_sP, with one
shared nonnegative spectral factor P and sample-specific profile/area
factors Q_s. This is **simultaneous NMF** in the terminology of
[Cichocki et al.](https://doi.org/10.1002/9780470747278),
[Badea](https://psb.stanford.edu/psb-online/proceedings/psb08/badea.pdf)
and [Lee et al.](https://doi.org/10.1371/journal.pone.0048238). It is an
exact shared-factor model.

## Sixteen full chromatograms

The same 16 simulated chromatograms were supplied to every program. Each
contains **10,000 scans × 550 nominal mass channels** (m/z 30–579),
covering approximately 50 minutes. Together they contain **88 million
simulated ion intensities**. Each of the **1,000 distinct compounds**
occurs in eight randomly chosen samples. The design therefore contains
**8,000 positive sample–compound pairs**. Rank here counts the distinct
generating compounds across the batch, each with a time-local elution
profile in each positive sample. Of the compounds, 990 have
exponentially modified Gaussian (EMG) peaks and ten have a rising
shark-fin profile with an abrupt trailing edge. Higher concentrations
broaden both types. The acquisition clock allows a smooth retention
shift of up to 2.93 seconds between the first and last injections and
approximately 2% variation in scan spacing.

GCMSprime, using simultaneous logconNMF, **recovered the true rank of
1,000 exactly** in **29.03 seconds per sample**. It recovered **8,000 of
8,000** compound occurrences and made **no false-positive calls**. The
recovered peaks included **80 of the 80 acid occurrences**. MSHub
returned **1,414 deconvolved components**, 41.4% above the true rank.
The other five workflows produce peak lists or aligned feature groups.
Their outputs do not define a common factorisation rank.

| Workflow | Seconds/sample | Estimated rank (true 1,000) | TP (sensitivity) | FP | FN | Acid TP / 80 |
|----|---:|---:|---:|---:|---:|---:|
| GCMSprime | 29.03 | **1,000 (exact)** | 8,000 (100%) | 0 | 0 | 80 / 80 |
| MS-DIAL | 16.02 | — | 7,728 (96.6%) | 11,685 | 272 | 73 / 80 |
| mzmine GC-EI | 6.92 | — | 4,202 (52.5%) | 185 | 3,798 | 29 / 80 |
| eRah | 25.94 | — | 7,172 (89.7%) | 5,615 | 828 | 70 / 80 |
| AMDIS | 28.99 | — | 7,878 (98.5%) | 9,122 | 122 | 80 / 80 |
| xcms + CAMERA | 4.22 | — | 7,261 (90.8%) | 890 | 739 | 31 / 80 |
| MSHub | 15.05 | 1,414 | 7,179 (89.7%) | 12,184 | 821 | 50 / 80 |

The 1,000 shared factors matched the 1,000 generating compounds
one-to-one across all eight occurrences of each compound. This is exact
automatic recovery of the chemical component count from 550 measured ion
channels. Scan order distinguishes compounds that elute at different
times, and each compound contributes a shared spectrum wherever it
occurs.

Across the 160,000 scans, the median number of simultaneously eluting
true peaks was one, the 95th percentile was three and the maximum was
five, counting a peak wherever it reached 1% of its own apex. Thus 1,000
measures the number of distinct compounds across the chromatograms. An
unrestricted nonnegative factorisation of the stacked scan-by-ion matrix
has nonnegative rank at most 550, since the 550 ion columns themselves
provide a nonnegative basis.

The largest exact rank recovery we found in a published benchmark of
conventional NMF with added noise was **150 factors**. Squires,
Prügel-Bennett and Niranjan selected that rank on a 1,000 × 2,000 matrix
using minimum description length. They also recovered 50, 80 and 120
factors exactly. The 16 full chromatograms here contain **88 million ion
measurements**, compared with **2 million matrix entries** in their
rank-150 example. The simultaneous fit recovered **6.7 times** as many
generating components from **44 times** as many observations. [Squires
et al., Figs. 1–2](https://doi.org/10.1162/NECO_a_00980)

Eswar et al. compared rank selectors on simulated matrices with true
rank 10, testing candidate ranks from 1 to 20. Under Gaussian noise only
cross-validation and singular-value hard thresholding ever recovered the
planted rank in their experiment. Cai et al.’s Poisson NMF benchmark
rarely extended beyond rank 10, with just one higher rank (30) among the
six they tested. [Eswar et
al.](https://doi.org/10.1109/BigData62323.2024.10825324) · [Cai et
al.](https://doi.org/10.1002/sim.9934)

Chennupati et al. recovered seven planted factors in a one-terabyte
matrix using distributed NMF. Fu et al. tested nonnegative tensor rank
selection at true ranks 15–40. [Chennupati et
al.](https://doi.org/10.1007/s11227-020-03181-6) · [Fu et
al.](https://doi.org/10.3390/e21070632)

### Evidence for automatic rank recovery

An experiment tests exact rank recovery when the generating component
count is known to the evaluator, the method selects the count from the
observations, and the reported estimate equals the generating count.
Verifying the identities of the recovered components is a further test.
The distinction matters when several components can explain a similar
signal.

| Method | What the experiment established |
|:---|:---|
| Minimum description length for NMF | On a noisy 1,000 × 2,000 synthetic matrix, the minimum description length selected exactly 150 factors. Across five planted ranks, the method recovered 50, 80, 120 and 150 exactly and slightly missed 25. [Squires et al., Figs. 1–2](https://doi.org/10.1162/NECO_a_00980) |
| Automatic relevance determination (ARD-NMF) | Starting with 32 candidate components, the method recovered the 16 limb positions in the *swimmer* images under Poisson noise. Recovery depended on the prior hyperparameter. [Tan and Févotte, §VI-B](https://doi.org/10.1109/TPAMI.2012.240) |
| Separable multinomial factorisation | With 30 planted topics and words specific to each topic, TOP recovered the topic count in 100% of trials in Table 1. A separate experiment used 120 topics and reported factor estimation error and runtime. [Bing, Bunea and Wegkamp, Tables 1–2](https://doi.org/10.3150/19-BEJ1166) |
| Bayesian nonnegative tensor factorisation | On simulated count tensors the estimated rank was close to the planted value of 20. The authors also inferred about 120 active components in real event data, where the true count is unknown. [Hu et al., §6](https://arxiv.org/abs/1508.04211) |
| Minimum description length for nonnegative tensors | Simulations covered true ranks 15–40. The authors scored how close each estimate was to the truth. Their reported score gives partial credit for a near miss. [Fu et al., §5.2](https://doi.org/10.3390/e21070632) |
| Spectral estimation of tensor rank (FastRank) | The rank estimates were exact on all 300 noiseless three-way tensors with planted ranks up to 50. On 300 noisy tensors, the mean absolute error was 7.08 components. The larger simulations in Table 5 report runtime. [Bougiatiotis and Paliouras, Tables 1, 2 and 5](https://proceedings.mlr.press/v300/bougiatiotis26a.html) |

We found no earlier published demonstration of a simultaneous
chromatographic factorisation that selected 1,000 distinct compounds and
verified their identities across all 8,000 occurrences.

### Measured scalability

The 16 full chromatograms each contained 10,000 scans and 550 ion
channels. The joint analysis took **29.03 seconds per sample** on a 64
GB laptop with eight physical cores and 16 logical processors. Its
sampled peak working set was **6.77 GiB**. Initial PSF regressions ran
in parallel across samples. The joint fit restricted profile updates to
local retention windows, shared each compound’s spectrum across samples
and used OpenMP across samples or ions. [Benchmark
timings](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/inst/benchmarks/results/benchmark.csv)
· [Measured peak
memory](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/inst/benchmarks/results/run-order.csv)

### 100-sample scalability benchmark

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
batch. 4,997 true compounds were recovered in all ten samples by a
single factor. The other three compounds each received two identities
across their ten positive samples (9 + 1, 9 + 1 and 8 + 2). The one
false-positive occurrence was a call for compound 4,886 in sample 29,
where it was absent. [Simulation, code and measured
results](https://github.com/tomwenseleers/GCMSprime/tree/master/benchmarks/rank5000)

### Local search for the shared rank

GCMSprime calibrated the time-varying PSF on a separately generated
20-peak standard. It used a 16-thread budget with up to eight
simultaneous sample initialisations, 32 pooled mass-channel groups and
the final local rank search
(`batch = list(workers = 8L, coupling = list(penalty_search = TRUE))`).
The search compares changes to the original-ion GIC. It receives neither
the expected number of compounds nor their spectra. The other programs
used their local GC–EI workflows. The settings and software versions
accompany the results.

Each program was timed in isolation on the same 64 GB Windows laptop
with eight physical cores and 16 logical processors. Seconds per sample
means wall time divided by 16 for the whole batch. The comparison
includes any required input conversion or staging and the program’s
native analysis. GCMSprime’s time includes reading and fitting an
independent PSF standard, the coupled fit and native results export.
Simulation, common-format result extraction and accuracy scoring are
outside the timed comparison. One run per program gives a descriptive
timing for these files and this machine. The observed peak summed
working set of the GCMSprime process tree was 6.77 GiB, sampled every
0.5 seconds. The final original-ion GIC was 32,610,830. [Stage times per
sample](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/inst/benchmarks/results/gcmsprime-stages.csv).

Among GCMSprime’s 8,000 matched occurrences, the median absolute
relative area error was **0.095%** and ordinary adjusted R² on the log₁₀
scale was **0.999982**.

The examples are the EMG compound and the acid with the greatest total
true area in their respective classes. Both were selected from the
simulation before comparing any fits. Each occurs in eight samples.
Solid curves show inferred profiles, dashed curves show the true
profiles, and the eight absent true profiles coincide at zero. Colours
order the 16 samples by true area. Heights retain original total-ion
intensity per scan. The mean cosine in each example uses all eight
positive occurrences, with a missing recovered profile scoring zero. The
all-acid tally covers all ten acids.

[![EMG and shark-fin acid profiles in all 16
samples](../reference/figures/simultaneous-benchmark-elution-profiles.png)](https://tomwenseleers.github.io/logconNMF/reference/figures/simultaneous-benchmark-elution-profiles.png)

[Seven-workflow comparison and reproduction
code](https://tomwenseleers.github.io/GCMSprime/articles/benchmarks.html).

## Convergence behaviour

The blind fit converged to a solution very close to the simulated ground
truth. It recovered **all 1,000 compounds and all 8,000 peak
occurrences**, with a median elution-profile cosine of **0.999994** and
a median absolute relative area error of **0.095%**. GIC showed smooth,
monotonic descent over eight sweeps. Its final value differed by only
**0.19%** from that of a fit initialised with the true elution profiles
and run for the same eight sweeps.

[![Original-ion GIC over eight sweeps of the blind fit on 16 full
chromatograms](../reference/figures/full-benchmark-gic-gap.png)](https://tomwenseleers.github.io/logconNMF/reference/figures/full-benchmark-gic-gap.png)

The figure connects all 29 recorded checkpoints of the blind fit.
Multiple updates can occur at the same sweep number when the set of
active components changes. The reference fit started with the true
unit-area profiles and compound identities. Both fits estimated spectra,
areas, profiles and background from the same noisy counts. The reported
percentage is the absolute difference in final GIC divided by the
magnitude of the reference GIC. This measures agreement with an
empirical reference solution.

[Block-level GIC
trace](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/inst/benchmarks/results/gic-trace.csv)
· [Final GIC
values](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/inst/benchmarks/results/gic-gap.csv).

### Reproduce the full example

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

## Original scan grids, shared spectra and missing compounds

Each sample retains its measured time grid, background and noise
parameters. Monotone alignment changes profile coordinates and bin
widths; observations are evaluated directly without resampling. Each
detected occurrence has its own log-concave shape and amplitude, while
its spectrum is shared.

The count-model GIC charges each shared spectrum once for its free
positive ion proportions. Each positive elution profile contributes its
fitted log-concave face dimension, including its scale. The background
uses a fixed spline basis.

``` r

fit$areas
fit$compounds
fit$alignment
single <- sampleNMF(fit, sample=1L)
dim(single$H)
dim(coef(single))
plot(fit, type="areas")
```

An absent occurrence stays `NA`; this model does not fill undetected
compounds. The [simultaneous model and
algorithm](https://tomwenseleers.github.io/logconNMF/articles/algorithm.html#simultaneous-model)
give the exact likelihood, Jacobian, normalization, pooled spectral
updates and rank charge.

## Noise, exposure and disk-backed fitting

Gaussian, Poisson, quasipoisson, NB2, NB1, censored Gamma and
common-scale Gamma are supported. Noise parameters are shared over
channels within each sample. Use positive `dispersion`/`theta` to fix
known parameters; negative NB2 `theta` enables bounded
likelihood-improving updates from its absolute starting value.

Known observation exposure can be given as a scalar or scan vector in
each sample description. It multiplies the mean; the identity-link
`offset` adds known signal. The default unit exposure preserves the
units of supplied data. Alignment’s change in bin widths preserves
integrated occurrence areas.

Grouped PSF regressions divide the core budget between independent
samples and native threads. The scheduler estimates how many regressions
fit in available memory, including Windows commit headroom. After those
workers exit, the joint count solver keeps original ion counts and
fitted means on disk and reads the blocks needed for each update. OpenMP
updates elution profiles across samples. It fits each ion’s shared
spectrum and sample-specific background coefficients independently,
keeping a fixed component order within each ion. The general
identity-link solver can stream original-channel blocks from disk. Use
`control=list(workers=4L)` for an explicit sample-worker cap. Keep the
fitted store alongside saved objects.

For sample-group directories, acquisition ordering, alkane standards and
Excel/MSP reports, use the workflow in
[GCMSprime](https://tomwenseleers.github.io/GCMSprime/articles/multisample.html).
