# Multi-sample simultaneous log-concave NMF

When multiple chromatograms contain overlapping subsets of compounds,
fitting them together lets
[`logconNMF()`](https://tomwenseleers.github.io/logconNMF/reference/logconNMF.md)
pool signal across injections to recover a **single shared matrix of
mass spectra** P while retaining a **separate log-concave elution
profile and integrated area** in every sample where each compound
occurs.

For sample s at unit exposure and zero offset, the expected count matrix
is

\mu_s = B_s A_s + Q_s P,

where the rows of P are unit-sum shared spectra, column k of Q_s is
compound k’s total-ion elution profile on sample s’s native scan grid
(zero if absent), and B_s A_s is a smooth, ion-specific background.
Retention-time drift, concentration-dependent broadening and tailing,
and missing compounds are handled automatically without interpolating
observed intensities.

## Quick multi-sample GC–MS example

The self-contained example below simulates a four-sample GC–MS series
with **10 distinct compounds** (each randomly absent from some
injections), inter-sample retention drift, concentration-dependent peak
broadening and quasi-Poisson count noise, then fits the batch with a
single call to
[`logconNMF()`](https://tomwenseleers.github.io/logconNMF/reference/logconNMF.md).

``` r

library(logconNMF)

sim <- simulateGCMSSamples(
  samples = 4L, n = 240L, k = 10L,
  presence = 0.75, drift = 0.6, width_area = 0.35, tail_area = 1.0,
  family = "quasipoisson", seed = 11L
)

samples <- lapply(sim$samples, function(s) {
  list(y = s$Y, time = s$time, sample_id = s$sample_id)
})

t0 <- proc.time()[["elapsed"]]
fit <- logconNMF(samples, family = quasipoisson("identity"), ncores = 4L,
                control = list(penalty_search = TRUE))
elapsed <- proc.time()[["elapsed"]] - t0

true_rank <- sum(rowSums(sim$present) > 0)
data.frame(
  true_rank = true_rank,
  estimated_rank = fit$rank,
  rank_exact = (fit$rank == true_rank),
  seconds = round(elapsed, 2)
)
#>   true_rank estimated_rank rank_exact seconds
#> 1        10             10       TRUE    7.66
```

The fit selected **10 components** for a true rank of **10**. The
generating rank and spectra are used only for scoring. For each sample,
[`autoSelect::gselect()`](https://tomwenseleers.github.io/autoSelect/reference/gselect.html)
first selects candidate peaks jointly across channel groups.
`fit$initial_selection` gives the number of candidates and shows whether
a background estimated from quiet scans was needed. The joint fit then
uses all channels. The optional search checks the limits of each profile
and tests whether neighbouring peaks should share a spectrum.

``` r

fit$initial_selection
#>       sample candidates staged_background
#> 1 sample_001         23             FALSE
#> 2 sample_002         16             FALSE
#> 3 sample_003         22             FALSE
#> 4 sample_004         28             FALSE
fit$refinement$batch_moves
#> singleton reassignment     conditional fusion      overlapping tails
#>                      0                      0                      0
#>        shared spectrum          area transfer      spectral transfer
#>                      0                      0                      0
#>      profile intervals        interval fusion         aligned fusion
#>                     17                      0                      0
#>     occurrence support      paired assignment
#>                      0                      0
```

## Inspect shared spectra, areas and per-sample profiles

The returned simultaneous fit provides the consensus spectra
(`coef(fit)`), the sample-by-compound integrated area table
(`fit$areas`, with `NA` where a compound is absent), compound metadata
(`fit$compounds`), and the monotone retention alignment
(`fit$alignment`). Use `sampleNMF(fit, sample)` to extract any
individual sample’s elution profiles on its native scan grid.

``` r

# Consensus spectra (rows = compounds, cols = ions)
S_shared <- coef(fit)
dim(S_shared)
#> [1]  10 258

# Sample-by-compound integrated peak areas (NA = compound absent)
round(fit$areas, 0)
#>            compound1 compound2 compound3 compound4 compound5 compound6
#> sample_001      2176      5662      8192        NA      1355      1345
#> sample_002      2057      5512        NA      2909       930      1094
#> sample_003        NA      5807     12353      2341      1478       738
#> sample_004      1717      1590      8073      5424      2053      3739
#>            compound7 compound8 compound9 compound10
#> sample_001        NA      1144      3609       1932
#> sample_002      1515        NA      1059       1047
#> sample_003      2892      2729        NA         NA
#> sample_004      2350       918        NA       2028

# Extract sample 1 on its native scan grid
s1 <- sampleNMF(fit, sample = 1L)
dim(s1$H)
#> [1] 240   8
```

## Visualise aligned profiles and area recovery

``` r

cols <- c("#087e83", "#2d6cdf", "#d04a78", "#e07a1f", "#6a4c93",
          "#2a9d8f", "#c0392b", "#3d5a80", "#8d99ae", "#bc6c25")

par(mfrow = c(2, 2), mar = c(3.6, 4.0, 2.4, 0.8), mgp = c(2.2, 0.6, 0), family = "sans")
for (i in seq_len(length(samples))) {
  si <- sampleNMF(fit, sample = i)
  H_i <- as.matrix(si$H)
  t_i <- samples[[i]]$time
  ymax <- max(rowSums(samples[[i]]$y)) * 1.05
  plot(t_i, rowSums(samples[[i]]$y), type = "l", col = "grey75", lwd = 1.1,
       ylim = c(0, ymax), xlab = "Scan time", ylab = "Total ion count",
       main = sprintf("Sample %d (%d detected peaks)", i, ncol(H_i)))
  for (j in seq_len(ncol(H_i))) {
    cid <- si$compound_id[j]
    col_j <- cols[(cid - 1L) %% length(cols) + 1L]
    lines(t_i, H_i[, j] * sum(si$S[j, ]), col = col_j, lwd = 1.8)
  }
}
```

![Sample-specific log-concave elution profiles recovered across all four
injections on their native scan grids (grey: total ion count; colours:
shared compound identities across samples, showing retention drift,
variable peak widths and missing
compounds).](simultaneous-nmf_files/figure-html/plot-multisample-1.png)

Sample-specific log-concave elution profiles recovered across all four
injections on their native scan grids (grey: total ion count; colours:
shared compound identities across samples, showing retention drift,
variable peak widths and missing compounds).

## Practical options for real batches

- **Noise families, exposures and offsets:** Pass
  `family = poisson("identity")`, `quasipoisson("identity")`,
  `gaussian("identity")`, `mgcv::nb(link = "identity")`,
  [`nb1()`](https://tomwenseleers.github.io/logconNMF/reference/signal_families.md),
  [`gammaCensored()`](https://tomwenseleers.github.io/logconNMF/reference/signal_families.md),
  [`gammaScale()`](https://tomwenseleers.github.io/logconNMF/reference/signal_families.md)
  or `inverse.gaussian("identity")`. Each sample entry in `samples` can
  also carry an optional `exposure`, `offset`, `weights` or smooth
  `background` spline basis.
- **Memory and parallelism:** The default conditional count solver
  stores original observations and fitted means in tiled disk-backed
  scratch files, reading only the blocks needed for each update. Set
  `ncores` to control the total thread budget and
  `control = list(workers = 4L)` to cap concurrent sample
  initialisations.
- **Local rank search:** For large chromatograms with dense co-elution,
  enable the post-refinement local rank search via
  `control = list(penalty_search = TRUE)` (enabled in both batch
  benchmarks).
- **End-to-end GC–MS workflows:** For direct ANDI-MS `.cdf` input,
  alkane retention-index calibration, NIST/MoNA library search and
  Excel/MSP export, use the companion package
  [GCMSprime](https://tomwenseleers.github.io/GCMSprime/).

## Scalability and software benchmarks

We fitted both simulated GC–MS batches through GCMSprime with logconNMF
0.2.2, autoSelect 0.1.2 and autoCluster 0.1.0. Each chromatogram
contained 10,000 scans and 550 channels. The same 64 GB laptop processed
both batches.

| Batch | Estimated / true rank | True positives | False positives | Median absolute area error | Seconds/sample | Peak RAM |
|:---|---:|---:|---:|---:|---:|---:|
| [16 samples](https://tomwenseleers.github.io/logconNMF/articles/benchmarks.html#benchmark-scales) | **1,000 / 1,000 (exact)** | 8,000 / 8,000 | 0 | 0.088% | 26.40 | 6.56 GiB |
| [100 samples](https://tomwenseleers.github.io/logconNMF/articles/benchmarks.html#rank5000) | **5,000 / 5,000 (exact)** | 50,000 / 50,000 | 0 | 0.062% | 67.65 | 12.02 GiB |

[Compare rank, GIC, area accuracy and run time under R 4.5.0 and
4.6.2](https://tomwenseleers.github.io/logconNMF/articles/benchmarks.html#r-versions).

See the
**[Benchmarks](https://tomwenseleers.github.io/logconNMF/articles/benchmarks.md)**
page for the full comparison against MS-DIAL, mzmine, eRah, AMDIS,
xcms+CAMERA, GNPS/MSHub, alsace, MCR-ALS, CP and flexible PARAFAC2, and
**[Algorithm &
theory](https://tomwenseleers.github.io/logconNMF/articles/algorithm.html#simultaneous-model)**
for the mathematical formulation.
