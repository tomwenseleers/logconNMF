# Reproduce the examples

Run `Rscript benchmarks/benchmark_gcms_windows.R --figures` with the installed package
and GCMSprime on the R library path to fit both bundled matrices directly. The
[single-sample tutorial](https://tomwenseleers.github.io/logconNMF/articles/log-concave-nmf.html)
reports elapsed fitting time, component counts and quasi-GIC. The
[simultaneous-NMF tutorial](https://tomwenseleers.github.io/logconNMF/articles/simultaneous-nmf.html)
covers automatic rank and peak-profile recovery in 16 full chromatograms and the [100-sample scalability benchmark](https://github.com/tomwenseleers/GCMSprime/tree/master/benchmarks/rank5000).

We ran GCMSprime 0.2.1, logconNMF 0.2.1, autoSelect 0.1.1 and autoCluster 0.1.0 with R 4.5.0 on an Intel Core i9-11950H.
The two direct fits use eight OpenMP threads and one BLAS thread. They exclude
PSF construction and plotting. Omitting `--figures` skips the plots and
the dependency on GCMSprime for drawing them.

- [Three unequal scan grids](benchmark_three_samples.R) reproduce the
  [complete and partial occurrence examples](results/three_samples.csv).
  The timer excludes simulation and the evaluation against the generating spectra.
- The [window controls](../NMFbenchmarks/BENCHMARK.md) compare one and sixteen
  injections with the same local MCR and tensor methods.

## Full chromatograms

For both batches use GCMSprime 0.2.1, logconNMF 0.2.2, autoSelect 0.1.2
and autoCluster 0.1.0. See the [16-sample R example](https://tomwenseleers.github.io/logconNMF/articles/benchmarks.html)
and the [100-sample protocol](https://github.com/tomwenseleers/GCMSprime/tree/master/benchmarks/rank5000).
Use the same simulated CDFs and independent standard to reproduce the scores.
Each run used a total of 16 threads with ten independent PSF windows,
eight sample workers and `batch = list(workers = 8L, coupling = list(penalty_search = TRUE))`.
The 100-sample fit used `options(logconNMF.stripe_MiB = 4096L)`.
The timed fits use only the chromatograms and the standard. Score the
exported factors after fitting. The [GIC trace](results/gic-trace.csv)
uses a separate 16-sample run.

- [Both batches](results/batch-summary.csv) and [accepted proposals](results/batch-search.csv)
- [16 samples on two R versions](results/batch16-gcmsprime-r-versions.csv),
  [software comparison](results/batch16-benchmark.csv) and
  [cross-sample groups](results/batch16-group-recovery.csv)
- [100-sample timing](results/batch100-timing.csv) and
  [validation](results/batch100-validation.csv)

In `batch-summary.csv`, `complete_no_extra` counts a compound only if one
factor recovered exactly its set of true injections and no other compound
received credit for that factor. `median_pct` and the other area errors use
matched peaks. The raw 100-sample validation file reports errors as fractions.
