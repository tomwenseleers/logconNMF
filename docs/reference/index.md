# Package index

## Estimate point spread functions and deconvolve signals

- [`convKernel()`](https://tomwenseleers.github.io/logconNMF/reference/convKernel.md)
  [`shiftKernel()`](https://tomwenseleers.github.io/logconNMF/reference/convKernel.md)
  : Generate normalised 1-D convolution kernels (point-spread functions)
- [`convMatrix()`](https://tomwenseleers.github.io/logconNMF/reference/convMatrix.md)
  : Make banded or rectangular convolution design matrices
- [`estimatePSF()`](https://tomwenseleers.github.io/logconNMF/reference/estimatePSF.md)
  : Estimate constant or time-varying point spread functions
- [`estimatePSFFromStd()`](https://tomwenseleers.github.io/logconNMF/reference/estimatePSFFromStd.md)
  : Estimate a time-varying PSF matrix from an alkane ladder TIC
- [`blindDeco()`](https://tomwenseleers.github.io/logconNMF/reference/blindDeco.md)
  : Alternating sparse L0 glm powered blind deconvolution
- [`sparseDeco()`](https://tomwenseleers.github.io/logconNMF/reference/sparseDeco.md)
  : Sparse deconvolution with a fixed PSF via L0-penalised GLMs
- [`estimateKernel()`](https://tomwenseleers.github.io/logconNMF/reference/estimateKernel.md)
  : Estimate the PSF given a spike train estimate via nonnegative
  penalized GLMs

## Sparse and simultaneous factorization

- [`logconNMF()`](https://tomwenseleers.github.io/logconNMF/reference/logconNMF.md)
  [`conditionalSolverAvailable()`](https://tomwenseleers.github.io/logconNMF/reference/logconNMF.md)
  [`coef(`*`<logconNMF_fit>`*`)`](https://tomwenseleers.github.io/logconNMF/reference/logconNMF.md)
  [`fitted(`*`<logconNMF_fit>`*`)`](https://tomwenseleers.github.io/logconNMF/reference/logconNMF.md)
  [`plot(`*`<simultaneousNMF>`*`)`](https://tomwenseleers.github.io/logconNMF/reference/logconNMF.md)
  [`sampleNMF()`](https://tomwenseleers.github.io/logconNMF/reference/logconNMF.md)
  : Fit a log-concave factorization with automatic rank selection
- [`gicGap()`](https://tomwenseleers.github.io/logconNMF/reference/gicGap.md)
  [`plot(`*`<logconNMF_gap>`*`)`](https://tomwenseleers.github.io/logconNMF/reference/gicGap.md)
  [`print(`*`<logconNMF_gap>`*`)`](https://tomwenseleers.github.io/logconNMF/reference/gicGap.md)
  : Empirical optimality gap in GIC from matched reference profiles
- [`residuals(`*`<splogconNMF>`*`)`](https://tomwenseleers.github.io/logconNMF/reference/splogconNMF.md)
  [`splogconNMF()`](https://tomwenseleers.github.io/logconNMF/reference/splogconNMF.md)
  [`fitted(`*`<splogconNMF>`*`)`](https://tomwenseleers.github.io/logconNMF/reference/splogconNMF.md)
  [`nobs(`*`<splogconNMF>`*`)`](https://tomwenseleers.github.io/logconNMF/reference/splogconNMF.md)
  [`coef(`*`<splogconNMF>`*`)`](https://tomwenseleers.github.io/logconNMF/reference/splogconNMF.md)
  [`logLik(`*`<splogconNMF>`*`)`](https://tomwenseleers.github.io/logconNMF/reference/splogconNMF.md)
  [`AIC(`*`<splogconNMF>`*`)`](https://tomwenseleers.github.io/logconNMF/reference/splogconNMF.md)
  [`BIC(`*`<splogconNMF>`*`)`](https://tomwenseleers.github.io/logconNMF/reference/splogconNMF.md)
  [`GIC(`*`<splogconNMF>`*`)`](https://tomwenseleers.github.io/logconNMF/reference/splogconNMF.md)
  [`EBIC(`*`<splogconNMF>`*`)`](https://tomwenseleers.github.io/logconNMF/reference/splogconNMF.md)
  [`MBIC(`*`<splogconNMF>`*`)`](https://tomwenseleers.github.io/logconNMF/reference/splogconNMF.md)
  [`print(`*`<splogconNMF>`*`)`](https://tomwenseleers.github.io/logconNMF/reference/splogconNMF.md)
  : Sparse log-concave nonnegative matrix factorization
- [`channelGroups()`](https://tomwenseleers.github.io/logconNMF/reference/channelGroups.md)
  [`aggregateChannels()`](https://tomwenseleers.github.io/logconNMF/reference/channelGroups.md)
  : Learn and reuse a common channel aggregation

## Noise calibration, criteria, and profile constraints

- [`estimateSignalNoise()`](https://tomwenseleers.github.io/logconNMF/reference/estimateSignalNoise.md)
  : Estimate a shared noise model for ordered multichannel signals
- [`temporalDispersion()`](https://tomwenseleers.github.io/logconNMF/reference/temporalDispersion.md)
  : Estimate noise dispersion from temporal differences
- [`nb1()`](https://tomwenseleers.github.io/logconNMF/reference/signal_families.md)
  [`gammaScale()`](https://tomwenseleers.github.io/logconNMF/reference/signal_families.md)
  [`gammaCensored()`](https://tomwenseleers.github.io/logconNMF/reference/signal_families.md)
  : Scalar noise models for nonnegative signals
- [`GIC()`](https://tomwenseleers.github.io/logconNMF/reference/model_criteria.md)
  [`EBIC()`](https://tomwenseleers.github.io/logconNMF/reference/model_criteria.md)
  [`MBIC()`](https://tomwenseleers.github.io/logconNMF/reference/model_criteria.md)
  : Information-criterion generics for fitted log-concave NMF models
- [`presetLambda()`](https://tomwenseleers.github.io/logconNMF/reference/presetLambda.md)
  : Information-criterion penalty presets
- [`fitLogConcaveProfile()`](https://tomwenseleers.github.io/logconNMF/reference/fitLogConcaveProfile.md)
  : Fit a log-concave rate profile to an ordered multichannel signal
- [`refitCandidate()`](https://tomwenseleers.github.io/logconNMF/reference/refitCandidate.md)
  : Test a shared candidate against local count-model residuals
- [`logConcSmooth()`](https://tomwenseleers.github.io/logconNMF/reference/logConcSmooth.md)
  : Log-concave spline smoothing of a discrete convolution kernel
  estimate
- [`logconThreads()`](https://tomwenseleers.github.io/logconNMF/reference/logconThreads.md)
  : Query or set BLAS and OpenMP thread limits
- [`plotMat()`](https://tomwenseleers.github.io/logconNMF/reference/plotMat.md)
  : Plot a (Possibly Sparse) Matrix as a False-Colour Image

## Simulations and experimental data

- [`simulateGCMS()`](https://tomwenseleers.github.io/logconNMF/reference/simulateGCMS.md)
  : Simulate synthetic GC-MS chromatograms with ground-truth signal +
  background
- [`simulateGCMSSamples()`](https://tomwenseleers.github.io/logconNMF/reference/simulateGCMSSamples.md)
  : Simulate related chromatograms with shared compound spectra
- [`gcmsData1`](https://tomwenseleers.github.io/logconNMF/reference/gcmsData1.md)
  : GC/MS Chromatogram Section - Cuticular Hydrocarbon Profile of a
  Cataglyphis iberica Ant Queen
- [`gcmsData2`](https://tomwenseleers.github.io/logconNMF/reference/gcmsData2.md)
  : GC/MS Chromatogram Section - Beer Headspace Volatiles
- [`simulatedSpectra`](https://tomwenseleers.github.io/logconNMF/reference/simulatedSpectra.md)
  : Reference Mass Spectral Library for GC/MS Simulation Benchmarks

## Package overview

- [`logconNMF-package`](https://tomwenseleers.github.io/logconNMF/reference/logconNMF-package.md)
  : Log-Concave Nonnegative Matrix Factorization with Automatic Rank
  Selection
