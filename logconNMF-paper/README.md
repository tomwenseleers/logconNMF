# `logconNMF` Manuscript (*IEEE Transactions on Signal Processing*)

LaTeX source, reproducible figure-generation script, benchmark CSV inputs, and compiled PDF for:

> **Sparse Log-Concave Nonnegative Matrix Factorization with Automatic Rank Recovery for Ordered Multichannel Signals**  
> Tom Wenseleers & Christophe Vanderaa (KU Leuven)

## Contents

- `logconNMF.tex` — Complete two-column IEEE TSP manuscript (`\documentclass[journal]{IEEEtran}`).
- `logconNMF.bib` — IEEE BibTeX references (`IEEEtran.bst`).
- `IEEEtran.cls`, `IEEEtran.bst` — Official IEEE Transactions LaTeX style files.
- `generate_figures.R` — Reproducible R script generating vector `cairo_pdf` figures (`fig_gcms_real.pdf`, `fig_calcium.pdf`, `fig_hplc_dad.pdf`, `fig_multisample_bench.pdf`) from live `logconNMF` fits, `data/` and the window controls in `../NMFbenchmarks/inst/benchmarks/`.
- `data/` — 16-sample GIC trace and comparison (`gic-trace.csv`, `gic-gap.csv`), experimental fit summaries and application results.
- `figures/` — Publication-ready vector PDF and high-resolution PNG figures.
- `build.R` — One-command reproducible build script.
- `logconNMF.pdf` — Compiled PDF manuscript ($\le 13$ pages, IEEE TSP initial submission limit).

## Reproducing the results

Use the complete repository and run the commands below from `logconNMF-paper/`.
We fitted both simulations with GCMSprime 0.2.3, logconNMF 0.2.3, autoSelect
0.1.3 and autoCluster 0.1.1 on Windows x64 under R 4.5.0. We also ran
the 16-sample example under R 4.6.2. See the [benchmark protocol](../benchmarks/README.md)
and [results](../benchmarks/results/batch-summary.csv). The figure script reads
the saved full-batch results and reruns the small examples.
## Building from source

```sh
# Regenerate all figures and compile logconNMF.pdf
Rscript build.R --figures

# Recompile PDF only (using existing figures)
Rscript build.R
```
