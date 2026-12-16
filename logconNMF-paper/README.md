# `logconNMF` Manuscript (*IEEE Transactions on Signal Processing*)

LaTeX source, reproducible figure-generation script, benchmark CSV inputs, and compiled PDF for:

> **Sparse Log-Concave Nonnegative Matrix Factorization with Automatic Rank Recovery for Ordered Multichannel Signals**  
> Tom Wenseleers & Christophe Vanderaa (KU Leuven)

## Contents

- `logconNMF.tex` — Complete two-column IEEE TSP manuscript (`\documentclass[journal]{IEEEtran}`).
- `logconNMF.bib` — IEEE BibTeX references (`IEEEtran.bst`).
- `IEEEtran.cls`, `IEEEtran.bst` — Official IEEE Transactions LaTeX style files.
- `generate_figures.R` — Reproducible R script generating vector `cairo_pdf` figures (`fig_gcms_real.pdf`, `fig_calcium.pdf`, `fig_hplc_dad.pdf`, `fig_multisample_bench.pdf`) from live `logconNMF` fits and `data/`.
- `data/` — Self-contained 16-sample full-chromatogram GIC convergence trace (`gic-trace.csv`, `gic-gap.csv`).
- `figures/` — Publication-ready vector PDF and high-resolution PNG figures.
- `build.R` — One-command reproducible build script.
- `logconNMF.pdf` — Compiled PDF manuscript ($\le 13$ pages, IEEE TSP initial submission limit).

## Building from Source

```r
# Regenerate all figures and compile logconNMF.pdf
Rscript build.R --figures

# Recompile PDF only (using existing figures)
Rscript build.R
```
