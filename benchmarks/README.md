# Reproduce the examples

Run `Rscript benchmarks/benchmark_gcms_windows.R` with the installed package
on the R library path to fit both bundled matrices directly. The
[single-sample tutorial](https://tomwenseleers.github.io/logconNMF/articles/log-concave-nmf.html)
reports elapsed fitting time, component counts and quasi-GIC. The
[simultaneous-NMF tutorial](https://tomwenseleers.github.io/logconNMF/articles/simultaneous-nmf.html)
covers automatic rank and peak-profile recovery in 16 full chromatograms and the [100-sample scalability benchmark](https://github.com/tomwenseleers/GCMSprime/tree/master/benchmarks/rank5000).

The direct fits used R 4.5.0 on an Intel Core i9-11950H with one BLAS thread,
logconNMF 0.2.0, autoSelect 0.1.0, and autoCluster 0.1.0 with native banded
OpenMP initialization and CSR background updates.
The scripts record thread budgets and package versions alongside the results.
