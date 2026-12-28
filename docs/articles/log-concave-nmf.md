# Single-sample log-concave NMF

A GC–MS chromatogram—or any ordered multichannel recording—can contain
several overlapping components at the same time point.
[`logconNMF()`](https://tomwenseleers.github.io/logconNMF/reference/logconNMF.md)
decomposes an n \times m nonnegative matrix Y (scans or time frames in
rows, channels or wavelengths in columns) into a low-rank product of
**log-concave profiles** H, **full-channel loadings/spectra** S, and an
optional smooth **background** B A:

M = H S + B A + O,\qquad H\in\mathbb{R}\_+^{n\times K},\quad
S\in\mathbb{R}\_+^{K\times m}.

Each column of H has contiguous positive support, sums to one, and obeys
discrete log-concavity on its native time grid (allowing symmetric
Gaussian peaks, tailed exponentially modified Gaussians, shark-fin
overloaded peaks, and bi-exponential transients). The number of
components K is inferred automatically by penalized likelihood (GIC /
quasi-GIC), starting from a grouped L_0-penalized PSF dictionary and
refining every component shape and spectrum on all original channels.

## Installation

Install `logconNMF` together with its companion `autoSelect` and
`autoCluster` packages from GitHub (Windows source builds require
[Rtools](https://cran.r-project.org/bin/windows/Rtools/)):

``` r

install.packages("remotes")
remotes::install_github(c(
  "tomwenseleers/autoSelect/autoSelect",
  "tomwenseleers/autoCluster/autoCluster",
  "tomwenseleers/logconNMF/logconNMF"
))
library(logconNMF)
```

## Example 1: Six co-eluting hydrocarbons (`gcmsData1`)

The bundled `gcmsData1` window (119 scans × 670 mass channels) contains
six overlapping components in an ant cuticular extract on a flat
baseline. Supply a quick starting Gaussian PSF
([`estimatePSF()`](https://tomwenseleers.github.io/logconNMF/reference/estimatePSF.md)),
a constant background column, and fit with
[`logconNMF()`](https://tomwenseleers.github.io/logconNMF/reference/logconNMF.md):

``` r

library(logconNMF)

data(gcmsData1)
Y <- gcmsData1
t_scan <- as.numeric(rownames(Y))

g   <- convKernel("gaussian", 65L, list(sigma = 9))
psf <- estimatePSF(Y, time = t_scan, standard = NULL, nwindows = 1L,
                   precluster = 1L, control = list(kernel_est = g, maxiter = 0L))
B   <- matrix(1, nrow(Y), 1L)

fit <- logconNMF(Y, X = psf$X, time = t_scan, background = B,
                 family = quasipoisson("identity"), precluster = 7L,
                 correlation = "auto", ncores = 8L,
                 control = list(initial_relaxed = FALSE, fusion_passes = 0L))

fit$rank            # 6 recovered components
dim(fit$H)          # 119 x 6 unit-sum log-concave elution profiles
dim(coef(fit))      # 6 x 670 integrated mass spectra
GIC(fit)            # 214,702 (quasi-GIC, 1.78 s on 8 threads)
```

When the initial peak shape is unknown or varies across retention time,
omit `kernel_est` / `maxiter = 0L` so
[`estimatePSF()`](https://tomwenseleers.github.io/logconNMF/reference/estimatePSF.md)
learns a smoothly time-varying PSF automatically (see the [PSF
estimation
tutorial](https://tomwenseleers.github.io/logconNMF/articles/estimate-psf.md)).

### Inspect the recovered components

``` r

matplot(as.matrix(fit$H), type = "l", lty = 1, xlab = "Scan", ylab = "Profile")
matplot(t(coef(fit)), type = "h", lty = 1, xlab = "Channel", ylab = "Loading")
spectra <- coef(fit) / rowSums(coef(fit))   # unit-L1 normalized spectra
bg_hat  <- as.matrix(fit$background) %*% as.matrix(fit$alpha)
```

![Background-corrected ion traces, six resolved log-concave profiles and
a 2 by 3 panel of recovered
spectra](../reference/figures/gcms-data1-decomposition.png)

Background-corrected ion traces, six resolved log-concave profiles and a
2 by 3 panel of recovered spectra

All 670 channels are retained, and components are returned in increasing
apex order.

## Example 2: Broad asymmetric acid peak and spline baseline (`gcmsData2`)

The bundled beer-headspace window (`gcmsData2`, 1,764 scans × 518 ions)
mixes narrow co-eluting peaks with a broad, sharply asymmetric shark-fin
acid peak on a drifting baseline. Replacing the constant column `B` with
a low-dimensional B-spline basis handles the baseline automatically
while log-concave profile refinement adapts to both narrow and shark-fin
shapes. In the
[benchmark](https://tomwenseleers.github.io/logconNMF/articles/benchmarks.html#single-sample-deconvolution-timings),
the fit selected 43 components in 30.78 s on eight threads. The broadest
fitted profile peaked at 22.30 min. At 1% of its maximum height it
spanned 2.61 min and overlapped the apices of 21 other components.

``` r

data(gcmsData2)
Y2 <- gcmsData2
t2 <- as.numeric(rownames(Y2))

psf2 <- estimatePSF(Y2, family = quasipoisson("identity"), time = t2,
                    standard = NULL, nwindows = 1L, precluster = 1L, ncores = 8L,
                    control = list(kernel_est = convKernel("gaussian", 65L, list(sigma = 6)),
                                   maxiter = 0L))
B2 <- splines::bs(t2, df = 6L, intercept = TRUE)

fit2 <- logconNMF(Y2, X = psf2$X, time = t2, background = B2,
                  family = quasipoisson("identity"), precluster = 32L,
                  correlation = "auto", ncores = 8L,
                  control = list(initial_relaxed = TRUE, fusion_passes = 0L))

fit2$rank
GIC(fit2)  # 1,003,853 in the reference fit

# Width at 1% of each component's own maximum
H <- as.matrix(fit2$H)
width <- apply(H, 2L, function(h) diff(range(t2[h >= 0.01 * max(h)])))
broadest <- which.max(width)
c(apex_min = t2[which.max(H[, broadest])], width_min = unname(width[broadest]))
```

![Log-concave profiles and full-channel spectra, including the broad
component](../reference/figures/gcms-data2-profiles-spectra.png)

Log-concave profiles and full-channel spectra, including the broad
component

## Supported noise models and key options

All eight identity-link noise models work on the original observation
scale:

| Model | R specification | Variance at mean \mu |
|:---|:---|:---|
| Gaussian | `gaussian("identity")` | \phi |
| Poisson | `poisson("identity")` | \mu |
| Quasipoisson | `quasipoisson("identity")` | \phi\mu |
| NB2 | `mgcv::nb(link="identity")` or [`autoSelect::select_nb()`](https://tomwenseleers.github.io/autoSelect/reference/select_nb.html) | \mu+\mu^2/\theta |
| NB1 | `nb1(dispersion=2, link="identity")` | \phi\mu |
| Censored Gamma | `gammaCensored(dispersion=.2, link="identity")` | \phi\mu^2 before censoring |
| Common-scale Gamma | `gammaScale(scale=2, link="identity")` | \sigma\mu before censoring |
| Inverse Gaussian | `inverse.gaussian("identity")` | \phi\mu^3 |

- **`precluster = 32L`** accelerates the initial grouped PSF screening
  in up to 32 aggregated channel groups before lifting back to every
  original channel for likelihood refinement and rank selection.
- **`correlation = "auto"`** estimates a lag-one temporal information
  adjustment \kappa from high-order temporal differences while keeping
  marginal variance in the likelihood.
- **`background`, `offset`, `weights`** handle smooth spline baselines
  (unpenalized), known additive signals, and observation weights.

## Where to go next

- **[Multi-sample simultaneous log-concave
  NMF](https://tomwenseleers.github.io/logconNMF/articles/simultaneous-nmf.md)**
  — fit shared spectra and sample-specific elution profiles across a
  batch of chromatograms.
- **[Two-photon calcium
  imaging](https://tomwenseleers.github.io/logconNMF/articles/calcium-imaging.md)**
  & **[HPLC-DAD UV-Vis
  spectroscopy](https://tomwenseleers.github.io/logconNMF/articles/hplc-dad.md)**
  — non-GC–MS applications using Poisson photon counts and Gaussian
  absorbance spectra.
- **[Benchmarks](https://tomwenseleers.github.io/logconNMF/articles/benchmarks.md)**
  — timings and comparisons against MS-DIAL, mzmine, eRah, AMDIS,
  xcms+CAMERA, MSHub, alsace, MCR-ALS, CP and PARAFAC2.
- **[Algorithm &
  theory](https://tomwenseleers.github.io/logconNMF/articles/algorithm.md)**
  — complete likelihoods, log-concave cone geometry, rank penalties and
  pseudocode.
- **[GCMSprime](https://tomwenseleers.github.io/GCMSprime/)** — full
  CDF-to-MSP/Excel GC–MS pipeline with alkane RI calibration and
  NIST/MoNA library search.
