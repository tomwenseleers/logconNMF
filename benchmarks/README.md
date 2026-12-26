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
- The [16-sample comparison](https://github.com/tomwenseleers/GCMSprime/tree/master/GCMSbenchmark/inst/benchmarks/results)
  includes the Windows R 4.6.2 rerun, a separate GIC trace and the peak-level
  scores used to draw the figures.
