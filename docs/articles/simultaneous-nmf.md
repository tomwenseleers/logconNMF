# Simultaneous log-concave NMF for large multi-sample batches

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
  presence = 0.75, irregular = 0.02, drift = 0.6, width_area = 0.35, tail_area = 1.0,
  family = "quasipoisson", seed = 11L
)

samples <- lapply(sim$samples, function(s) {
  list(y = s$Y, time = s$time, sample_id = s$sample_id)
})

t0 <- proc.time()[["elapsed"]]
fit <- logconNMF(samples, family = quasipoisson("identity"), ncores = 4L)
elapsed <- proc.time()[["elapsed"]] - t0

true_rank <- sum(rowSums(sim$present) > 0)
data.frame(
  true_rank = true_rank,
  estimated_rank = fit$rank,
  rank_exact = (fit$rank == true_rank),
  seconds = round(elapsed, 2)
)
#>   true_rank estimated_rank rank_exact seconds
#> 1        10             10       TRUE    3.52
```

The fit selected **10 components** for a true rank of **10**. The
generating rank and spectra are used only for scoring. With 2% scan
spacing variation, the grids are comparable. The first fit uses windows
of three consecutive samples. Inspect `fit$initial_selection` for the
number of proposals in each sample and the first sample of its doublet
or triplet. Spectra are then estimated on the original channels, matched
across the batch and refined jointly. The local search tests which peaks
can share a spectrum and which occurrences are supported by their own
scans.

``` r

fit$initial_selection
#>       sample candidates  method triplet_start staged_background
#> 1 sample_001         11 triplet             1                NA
#> 2 sample_002          9 triplet             1                NA
#> 3 sample_003          8 triplet             1                NA
#> 4 sample_004         10 triplet             2                NA
fit$refinement$batch_moves
#> singleton reassignment     conditional fusion      overlapping tails
#>                      0                      0                      0
#>        shared spectrum          area transfer      spectral transfer
#>                      0                      0                      1
#>      profile intervals        interval fusion         aligned fusion
#>                     16                      0                      0
#>     occurrence support      paired assignment     absent occurrences
#>                      0                      0                      0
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
#> sample_001      2126      5593      8132        NA      1325      1398
#> sample_002      2107      5730        NA      2949       926      1077
#> sample_003        NA      5722     12367      2290      1495       748
#> sample_004      1683      1574      8047      5380      2032      3640
#>            compound7 compound8 compound9 compound10
#> sample_001        NA      1156      3675       1947
#> sample_002      1510        NA      1074       1052
#> sample_003      2817      2752        NA         NA
#> sample_004      2385       901        NA       2074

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

- **Noise and exposure.** Supply `poisson("identity")`,
  `quasipoisson("identity")`, `gaussian("identity")`,
  `mgcv::nb(link = "identity")`,
  [`nb1()`](https://tomwenseleers.github.io/logconNMF/reference/signal_families.md),
  [`gammaCensored()`](https://tomwenseleers.github.io/logconNMF/reference/signal_families.md),
  [`gammaScale()`](https://tomwenseleers.github.io/logconNMF/reference/signal_families.md)
  or `inverse.gaussian("identity")`. Each sample can also have its own
  `exposure`, `offset`, `weights` or smooth `background` basis.
- **Memory.** For large batches, supply paths to RDS files in `y` and
  keep the sample store on a fast local disk. If memory is tight, the
  solver [reconstructs predictions in
  blocks](https://tomwenseleers.github.io/logconNMF/articles/algorithm.html#working-storage).
  Check `fit$storage$mode` after fitting. Set the total thread budget
  with `ncores` and limit concurrent initial fits with
  `control = list(workers = 4L)`.
- **Starting method.** For compatible count matrices on comparable
  grids, two samples form a doublet and larger batches use consecutive
  triplets. For individual grouped PSF regressions use
  `control = list(triplets = FALSE)`. Incompatible grids use individual
  starts automatically.
- **Rank search.** The default doublet or triplet fit searches locally
  for additions, removals and mergers. Use
  `control = list(penalty_search = FALSE)` to skip this step or
  `penalty_search = TRUE` to include it explicitly with other count
  starts.
- **GC–MS analysis.**
  [GCMSprime](https://tomwenseleers.github.io/GCMSprime/) reads ANDI-MS
  files, calibrates retention indices, searches spectral libraries and
  exports Excel and MSP results.

## Scalability and software benchmarks

We fitted both simulated GC–MS batches through GCMSprime with logconNMF
0.2.3, autoSelect 0.1.3 and autoCluster 0.1.1. Each chromatogram
contained 10,000 scans and 550 channels. The same 64 GB laptop processed
both batches.

| Batch | Estimated / true rank | True positives | False positives | Median absolute area error | Seconds/sample | Peak private memory | Peak working set |
|:---|---:|---:|---:|---:|---:|---:|---:|
| [16 samples](https://tomwenseleers.github.io/logconNMF/articles/benchmarks.html#benchmark-scales) | **1,000 / 1,000 (exact)** | 8,000 / 8,000 | 0 | 0.095% | 10.64 | 7.05 GiB | 6.70 GiB |
| [100 samples](https://tomwenseleers.github.io/logconNMF/articles/benchmarks.html#rank5000) | **5,000 / 5,000 (exact)** | 50,000 / 50,000 | 0 | 0.061% | 25.26 | 7.65 GiB | 13.83 GiB |

The working set includes resident pages of the mapped files. Private
memory excludes them.

[Compare rank, GIC, area accuracy and run time under R 4.5.0 and
4.6.2](https://tomwenseleers.github.io/logconNMF/articles/benchmarks.html#r-versions).

See the
**[Benchmarks](https://tomwenseleers.github.io/logconNMF/articles/benchmarks.md)**
page for the full comparison against MS-DIAL, mzmine, eRah, AMDIS,
xcms+CAMERA, GNPS/MSHub, alsace, MCR-ALS, CP and flexible PARAFAC2, and
**[Algorithm &
theory](https://tomwenseleers.github.io/logconNMF/articles/algorithm.html#simultaneous-model)**
for the mathematical formulation.
