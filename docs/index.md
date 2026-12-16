Log-concave NMF.\
Automatic rank selection.
=========================

SPARSE NONNEGATIVE MATRIX FACTORIZATION · LOG-CONCAVE PROFILES

Log-concave NMF.\
Automatic rank selection.
=========================

A structured sparse nonnegative factorisation framework for ordered
multichannel data, combining automatic rank selection, hard log-concave
profiles, flexible likelihoods supporting different noise models and
simultaneous multisample models that do not require trilinearity.

[Get started
↗](https://tomwenseleers.github.io/logconNMF/articles/log-concave-nmf.md)[Explore
the
methods](https://tomwenseleers.github.io/logconNMF/reference/index.md)

R · Grouped L0 discovery · Penalised likelihood · Flexible multisample
sharing

![logconNMF hex logo with log-concave profiles and corresponding
spectra](logo-dark.svg)

[**Automatic rank selection**Score additions, deletions and fusions by
penalised likelihood to obtain the most parsimonious
rank](https://tomwenseleers.github.io/logconNMF/reference/logconNMF.md)
[**Hard log-concavity**Component- and sample-specific asymmetric, tailed
or bi-exponential
profiles](https://tomwenseleers.github.io/logconNMF/articles/algorithm.html#log-concave-profiles)
[**Flexible noise families**Gaussian, Poisson, quasi-Poisson, Negative
Binomial and Gamma
models](https://tomwenseleers.github.io/logconNMF/articles/log-concave-nmf.md)

## Applications across ordered multichannel data

Whenever an ordered signal is an additive mixture of nonnegative,
single-peaked events plus a smooth baseline,
[`logconNMF()`](https://tomwenseleers.github.io/logconNMF/reference/logconNMF.md)
recovers the number of components, their individual log-concave
waveforms, their channel loadings and the smooth background under the
appropriate noise likelihood:

01 · GC–MS

#### [Single & multisample GC–MS](https://tomwenseleers.github.io/logconNMF/articles/log-concave-nmf.md)

Separate co-eluting volatiles and broad shark-fin acids across 500+ mass
channels (quasi-Poisson counts). Simultaneous multisample fits recover
rank 1,000 across 16 full chromatograms (8,000 / 8,000 peaks, 0 false
positives) without trilinearity.

02 · NEUROSCIENCE

#### [Two-photon calcium imaging](https://tomwenseleers.github.io/logconNMF/articles/calcium-imaging.md)

Bi-exponential calcium transients are strictly log-concave for any rise
and decay constants. Under Poisson photon-count noise,
[`logconNMF()`](https://tomwenseleers.github.io/logconNMF/reference/logconNMF.md)
separates fast and slow overlapping neural events, spatial footprints
and photobleaching baselines (8 / 8 events in 0.6 s, cosine \> 0.99).

03 · CHEMOMETRICS

#### [HPLC-DAD UV-Vis spectroscopy](https://tomwenseleers.github.io/logconNMF/articles/hplc-dad.md)

By Prékopa’s theorem, tailed EMG chromatographic peaks are strictly
log-concave. Under Gaussian absorbance noise,
[`logconNMF()`](https://tomwenseleers.github.io/logconNMF/reference/logconNMF.md)
resolves co-eluting analytes, continuous multi-band UV-Vis spectra and
solvent-gradient baselines (6 / 6 analytes in 1.4 s, cosine \> 0.999).

## Nonnegative matrix and tensor factorisation to separate overlapping peaks

Hyphenated chromatography is a demanding test case for structured NMF
and tensor decomposition. In GC–MS, chromatographic separation is rarely
complete: when compounds co-elute, the spectrum observed at one scan is
an additive mixture of their spectra. In matrix notation,

\mathbf{Y}\_{i\boldsymbol{\cdot}} \approx \sum\_{r=1}^{R}
H\_{ir}\mathbf{S}\_{r\boldsymbol{\cdot}} +
\mathbf{B}\_{i\boldsymbol{\cdot}},

where \mathbf{H}\_{\boldsymbol{\cdot}r} is the elution-mode factor,
\mathbf{S}\_{r\boldsymbol{\cdot}} is the spectral-mode factor for
component r, and \mathbf{B}\_{i\boldsymbol{\cdot}} represents the smooth
background at scan i. Recovering the latent components is therefore a
constrained nonnegative factorisation problem: model order must be
identified while chemically meaningful structure is imposed on both
modes.

Chemometricians have long used nonnegative matrix and tensor
factorisations to resolve co-eluting compounds. Examples include
unimodal NMF, PARAFAC2 models that allow retention shifts, MCR-ALS, NMF
for overlapping GC–MS spectra, the PARADISe workflow, shift-invariant
trilinear models and parametric analysis of multiple chromatograms. They
exploit the fact that even partly overlapping compounds can have
different spectra or different elution profiles. [Ang et
al.](https://doi.org/10.1109/ICASSP39728.2021.9414631) · [Bro et
al.](https://doi.org/10.1002/%28SICI%291099-128X%28199905/08%2913%3A3/4%3C295%3A%3AAID-CEM547%3E3.0.CO%3B2-Y)
· [de Juan et al.](https://doi.org/10.1039/C4AY00571F) · [Gao et
al.](https://doi.org/10.1016/j.talanta.2004.09.017) · [Johnsen et
al.](https://doi.org/10.1016/j.chroma.2017.04.052) · [Schneide et
al.](https://doi.org/10.1002/cem.3501) · [van Stokkum et
al.](https://doi.org/10.1016/j.chemolab.2008.10.004)

### What standard formulations leave unresolved

- **Optimisation and chemical rank.** Bilinear and multilinear
  factorisations are nonconvex. Different starts can give different
  stationary solutions, while ALS algorithms may enter long *swamps* or
  stop at a poor local fit ([Boutsidis & Gallopoulos,
  2008](https://doi.org/10.1016/j.patcog.2007.09.010); [Tomasi & Bro,
  2006](https://doi.org/10.1016/j.csda.2004.11.013)). The number of
  components is usually supplied or selected outside the main fit.
  Useful diagnostics and automated classifiers exist for
  PARAFAC/PARAFAC2 ([Bro & Kiers,
  2003](https://doi.org/10.1002/cem.801); [Johnsen et al.,
  2014](https://doi.org/10.1002/cem.2575)), but require fitting and
  comparing a sequence of prespecified ranks.

- **Peak geometry.** Nonnegativity alone permits multimodal or jagged
  elution profiles. MCR-ALS can impose unimodality ([Bro & Sidiropoulos,
  1998](https://doi.org/10.1002/%28SICI%291099-128X%28199807/08%2912%3A4%3C223%3A%3AAID-CEM511%3E3.0.CO%3B2-2)),
  but unimodality by itself permits shoulders, plateaus and irregular
  tails. A more appropriate peak-shape constraint would be
  log-concavity, which is stronger: when imposed on the positive
  support,

  \Delta^2\log h_i = \log h\_{i+1}-2\log h_i+\log h\_{i-1}\leq 0,

  which implies unimodality while still allowing asymmetric and
  long-tailed peaks.

- **Instrument response, background and noise.** Standard factorisations
  do not jointly estimate a constant or smoothly time-varying
  point-spread function (PSF) and a smooth nonnegative background. Least
  squares also imposes a constant-variance Gaussian working model. Ion
  production and arrival motivate count models, while detector gain,
  aggregation and chemical variability can produce overdispersion or
  approximately Gaussian intensities ([Ipsen,
  2015](https://doi.org/10.1021/ac503554u)). Although Poisson MCR has
  been proposed—in the NMF literature, the corresponding
  Poisson-likelihood formulation is known as Kullback–Leibler NMF
  ([Cichocki et al., 2009](https://doi.org/10.1002/9780470747278);
  [Lavoie et al.,
  2016](https://doi.org/10.1016/j.chemolab.2016.02.006))—it is a
  specialised extension that has not been routinely used in the
  chemometrics literature and does not account for overdispersion.

- **Multiple samples.** PARAFAC assumes trilinearity: apart from an
  amplitude, each compound has the same elution profile in every sample.
  Shifted PARAFAC adds translations but not compound- and
  concentration-specific broadening or tailing. Classical PARAFAC2 is
  more flexible, but still requires \mathbf{H}\_s^{\mathsf
  T}\mathbf{H}\_s=\boldsymbol{\Phi} for every sample s. Retention shifts
  can preserve these cross-products; changing widths, tails and pairwise
  overlaps generally do not. Flexible and fully constrained PARAFAC2
  variants relax important parts of this restriction ([Cohen & Bro,
  2018](https://doi.org/10.1007/978-3-319-93764-9_9); [Roald et al.,
  2022](https://doi.org/10.1137/21M1450033)).

| Method (typical cited formulation) | Rank selection | Chromatographic profile | Nonnegativity | Joint component selection across channels | Optimal spectral sparsity | Noise objective | Multiple samples | Rank and scope in the cited formulation |
|:---|:---|:---|:---|:---|:---|:---|:---|:---|
| [MCR-ALS / NMF](https://doi.org/10.6028/jres.124.018)^(†) ([GC–MS NMF](https://doi.org/10.1016/j.talanta.2004.09.017); [unimodal NMF](https://doi.org/10.1109/ICASSP39728.2021.9414631)) | Supplied; external EFA/PCA diagnostics | Optional unimodality and other constraints, but no hard log-concavity | Both factors in standard NMF and NNLS-constrained MCR; optional in broader MCR | No | No | Least squares is usual; generalized KL and specialised Poisson extensions exist | Separate, augmented or shared-factor multiset fits | Chosen for the mixture or interval being resolved |
| PARAFAC / shifted PARAFAC | Supplied; external diagnostics | One shared profile per compound; shifted variant adds translation | Optional | No | No | Least squares in standard algorithms | Exact trilinearity, or sample shifts only | Chosen for the sample tensor or interval |
| [Classical PARAFAC2 / PARADISe](https://doi.org/10.1016/j.chroma.2017.04.052) | Usually supplied; multi-rank diagnostic automation has been proposed | Sample-specific profiles with a constant cross-product constraint; no hard chromatographic shape | Historically not on every mode | No | No | Least squares | Retention drift and restricted shape variation | PARADISe compares candidate ranks within each chromatographic interval |
| Flexible / [fully constrained PARAFAC2](https://doi.org/10.1137/21M1450033) | Supplied externally | Optional nonnegativity, smoothness or unimodality; relaxed/flexible coupling | Can constrain every mode | No | No | Least squares in the cited formulation | More flexible drift and shape variation, with an explicit coupling penalty or constraint | Fitted at the chosen order |
| [Shift-invariant trilinearity](https://doi.org/10.1002/cem.3501) | Supplied externally | A shared peak shape up to translation; cannot model sample-specific shape changes | Can constrain all modes | No | No | Least squares | Retention shifts under shift-invariant trilinearity | Evaluated on low-rank windows; whole chromatograms still require many separate models |

^(†) When both factors are constrained nonnegative and each alternating
least-squares step uses nonnegative least squares under a squared-error
loss, MCR-ALS and standard least-squares NMF solve the same constrained
bilinear factorisation ([Camp,
2019](https://doi.org/10.6028/jres.124.018)). **MCR-ALS** remains the
established name in chemometrics and is the broader framework because
its regressors and constraints need not be nonnegative least squares.

The cited chromatographic workflows choose rank for a matrix or
retention interval. In PARADISe, intervals are selected to contain
preferably fewer than six peaks. Baccolo et al. subsequently automated
the PARADISe workflow. The rank of a whole chromatogram counts distinct
compounds across all intervals. [Automated
PARADISe](https://doi.org/10.1016/j.trac.2021.116451) ·
[PARADISe](https://doi.org/10.1016/j.chroma.2017.04.052)

### Commercial GC–MS software

The vendor guides reviewed here do not specify a preset objective for
deciding whether a better fit to the original ion counts justifies
another compound, a more complex profile or additional fragment ions.
Users can set peak width, height, area and signal-to-noise thresholds in
AnalyzerPro. In MassHunter, the correlation window affects how many
neighbouring peaks are resolved. These choices can change the peak list.
The nine commercial workflows reviewed have no published result on these
16 chromatograms against which to compare rank recovery, false calls or
area accuracy. [Agilent MassHunter,
p. 27](https://www.agilent.com/cs/library/usermanuals/public/G3335-90243_Unknowns_Analysis_Familiarization-en.pdf#page=27)
· [SpectralWorks
AnalyzerPro](https://spectralworks.com/2016/07/08/using-analyzerpro-in-the-metabolomics-workflow/)
· [Commercial software
comparison](https://tomwenseleers.github.io/GCMSprime/articles/benchmarks.html#commercial-gcms-deconvolution-software)

### What logconNMF adds to constrained factorisation

01 · GROUPED DISCOVERY

#### Grouped peak selection

Candidate peak positions are selected jointly across detector channels,
pooling evidence across mass channels rather than thresholding ions
separately.

02 · SPECTRAL SPARSITY

#### Optimal spectral sparsity

Within retained components, sparsity-promoting penalised regression
favours parsimonious ion support; final selection moves are checked on
every original channel.

03 · MODEL SIZE

#### Automatic rank selection

Score additions, deletions and fusions by penalised likelihood to obtain
the most parsimonious rank.

04 · PEAK GEOMETRY

#### Hard log-concave profiles

Every retained profile is nonnegative, contiguous and log-concave during
fitting—a stronger constraint than post-hoc unimodality.

05 · INSTRUMENT RESPONSE

#### PSF starts, individual final shapes

[`estimatePSF()`](https://tomwenseleers.github.io/logconNMF/reference/estimatePSF.md)
estimates a constant or time-varying PSF for initialisation. The
constant blind-PSF model is a constrained lag-separable convolutive NMF;
each final compound occurrence nevertheless receives its own width and
tail.

06 · OBSERVATION MODEL

#### Background and noise fitted jointly

A smooth nonnegative background remains in the model. Flexible
likelihood families cover count-like, overdispersed and continuous
measurements.

07 · MULTIPLE SAMPLES

#### Shared spectra without trilinearity

Samples retain their original grids, shapes, locations and areas.
Monotone area-preserving time warps account for drift without
resampling, and compounds may be absent.

08 · WHOLE-DATA SCALE

#### High-rank full chromatograms

Sparse screening and local likelihood updates support full chromatograms
and large batches directly, with hundreds or thousands of components or
sample–component occurrences.

L0glm selects candidate peaks jointly across ions by fitting a grouped
L₀ regression on a time-varying PSF dictionary as a sequence of convex
adaptive-ridge subproblems. With peaks aligned across samples, logconNMF
updates the active set of compounds and retains deletions,
residual-supported additions and fusions of neighbouring features when
they lower the GIC on the original ions. The time-varying PSF is locally
rather than globally convolutional, and the final factorisation does not
constrain profiles to shifted copies of a common kernel. The same
formulation applies to other ordered multichannel signals with
nonnegative, single-peaked components.

### Rank-selection objective

For ordinary identity-link count data, the original-ion objective is

J = \sum_s D\_{\rm Pois}(Y_s,\mu_s)/\phi_s + \lambda\_{\rm
eff}\left\[\sum_k(\\p_k\\\_0-1)+\sum\_{s,k}d(h\_{sk})\right\].

Each shared unit-sum spectrum contributes one fewer degree of freedom
than its number of positive ions. Each sample-specific log profile
contributes the dimension of its fitted piecewise-linear shape. Absent
profiles contribute zero. The same criterion checks changes in peak
shape, ion support and component count for one or several samples. The
fixed background basis stays unpenalized. Coordinate updates and local
support exchanges can reach a local minimum. The [mathematical
description](https://tomwenseleers.github.io/logconNMF/articles/algorithm.html#conditional-count-objective)
gives the acceptance rules and the criterion used for other noise
families.

## Installation

### Windows x64 with R 4.5 or 4.6

**No Rtools required.** In a fresh R session, paste this block into the
console. R selects the matching Windows binaries and installs the
dependencies from CRAN.

``` r

install.packages(
  c("L0glm", "logconNMF"),
  repos = c("https://tomwenseleers.github.io/L0glm",
            "https://tomwenseleers.github.io/logconNMF",
            "https://cloud.r-project.org"),
  type = "win.binary"
)
library(logconNMF)
```

In later sessions, just run
[`library(logconNMF)`](https://tomwenseleers.github.io/logconNMF/).

If you already have the dependencies, you can also download logconNMF
0.1.0.9018 for manual installation. Choose the ZIP that matches your R
version.

[R 4.5.x
ZIP](https://raw.githubusercontent.com/tomwenseleers/logconNMF/master/docs/bin/windows/contrib/4.5/logconNMF_0.1.0.9018.zip)
· [R 4.6.x
ZIP](https://raw.githubusercontent.com/tomwenseleers/logconNMF/master/docs/bin/windows/contrib/4.6/logconNMF_0.1.0.9018.zip)

### Building from source

Use this option on macOS or Linux with the R build tools installed, or
to compile the development version on Windows. Windows source builds
require [Rtools](https://cran.r-project.org/bin/windows/Rtools/)
(Rtools45 for R 4.5 and 4.6).

``` r

install.packages("remotes")
remotes::install_github(c(
  "tomwenseleers/L0glm/L0glm",
  "tomwenseleers/logconNMF/logconNMF"
))
```

The R package includes the conditional Poisson and quasi-Poisson solver.
It fits the original ion counts with compiled C++ kernels and uses
OpenMP when available. Solver selection is automatic for the requested
noise model and memory settings.

## Log-concave NMF for single samples

This deliberately small cuticular-hydrocarbon window contains six
co-eluting components and is used to make the recovered factors easy to
inspect. It is not a scale limit: logconNMF runs efficiently on full
sample matrices with approximately 10,000–15,000 time scans or more. The
initial dictionary `X` places a narrow Gaussian point spread function
(PSF) at each possible peak location. An efficient
[L0glm](https://tomwenseleers.github.io/L0glm/) fit then selects the
best subset that can explain the multichannel signal, thereby penalising
most coefficients to zero. Equally, logconNMF provides
[`estimatePSFFromStd()`](https://tomwenseleers.github.io/logconNMF/reference/estimatePSFFromStd.md)
and
[`estimatePSF()`](https://tomwenseleers.github.io/logconNMF/reference/estimatePSF.md)
to estimate the PSF and construct the most parsimonious corresponding
dictionary from either externally run standards, such as an alkane
ladder, or the sample chromatogram itself.

``` r

library(logconNMF)
data(gcmsData1)
Y <- gcmsData1
g <- convKernel("gaussian", 65L, list(sigma = 9))
psf <- estimatePSF(Y, time = as.numeric(rownames(Y)), standard = NULL,
  nwindows = 1L, precluster = 1L,
  control = list(kernel_est = g, maxiter = 0L))
X <- psf$X
fit <- logconNMF(Y, X = X, time = as.numeric(rownames(Y)), background = matrix(1, nrow(Y), 1L),
  family = quasipoisson("identity"), precluster = 7L,
  control = list(initial_relaxed = FALSE, fusion_passes = 0L))

fit$rank                         # estimated number of components
profiles <- fit$H                 # scans x components
loadings <- coef(fit)             # components x original channels
spectra <- coef(fit, normalize = "l1")
GIC(fit)
```

Using
[`estimatePSF()`](https://tomwenseleers.github.io/logconNMF/reference/estimatePSF.md)
here applies the same boundary-aware, column-normalised PSF construction
as the high-level GCMSprime workflow. Consequently, these settings
reproduce the identical fitted profiles, spectra and background in both
packages; repeated fits are deterministic.

The columns of `profiles` sum to one, so each row sum in `loadings`
gives the component’s total fitted signal across scans and channels.
Grouping similar channels can speed up the initial search. The reported
spectra use every original channel. We selected this six-component
example after a sensitivity grid over Gaussian PSF widths and precluster
counts: among solutions with six factors and chemically plausible
retention times, it gave the best balance of low GIC, accurate apex
times, compact profiles and strong enrichment of the compounds’
diagnostic ions.

![Background-corrected ion traces in grey, six fitted log-concave
profiles and a 2 by 3 panel of recovered spectra for six co-eluting
components](reference/figures/gcms-data1-decomposition.png)

Background-corrected ion traces in grey, six fitted log-concave profiles
and a 2 by 3 panel of recovered spectra for six co-eluting components

The upper square-root display makes weak ion traces visible; the six
spectra below are shown as base-peak relative intensities.

### Beer volatiles: compound-specific log-concave peak shapes

A beer-headspace window provides a more demanding real-data example.
Narrow, partially overlapping volatiles occur alongside a broad,
strongly asymmetric acid peak. Instead of forcing one common PSF on
every compound, the final factors act as compound-specific log-concave
effective peak-shape functions: they can be narrow, broad or strongly
asymmetric while remaining nonnegative and single-peaked. The associated
spectra are estimated jointly from all 518 mass channels.

[![Beer-headspace chromatogram with fitted compound-specific log-concave
profiles](reference/figures/gcms-data2-traces.png)](https://tomwenseleers.github.io/GCMSprime/articles/gcms-deconvolution.html#beer-volatiles-and-a-broad-acid-peak)

Observed ion traces are shown in grey; coloured curves show the fitted
compound contributions. Component 17 captures the broad asymmetric acid
signal without imposing its shape on the narrower neighbouring peaks.

## Simultaneous log-concave NMF for multiple samples

For related matrices, logconNMF performs **simultaneous NMF** in the
terminology of [Badea
(2008)](https://psb.stanford.edu/psb-online/proceedings/psb08/badea.pdf),
[Cichocki et al. (2009)](https://doi.org/10.1002/9780470747278) and [Lee
et al. (2012)](https://doi.org/10.1371/journal.pone.0048238):

\mathbf{Y}\_s \approx
\mathbf{H}\_s\mathrm{diag}(\mathbf{a}\_s)\mathbf{S}
+\mathbf{B}\_s\mathbf{A}\_s.

Here \mathbf{H}\_s contains unit-area log-concave profiles,
\mathbf{a}\_s gives the component areas, \mathbf{S} contains the shared
unit-sum component spectra, and \mathbf{B}\_s\mathbf{A}\_s is the smooth
nonnegative background. Monotone area-preserving time warps model
retention drift and are taken into account as alignment and Jacobian
offsets without resampling samples on a common grid; components may be
absent from any subset of samples. This shares chemical information
without imposing PARAFAC trilinearity or the PARAFAC2
constant-cross-product constraint.

Grouped PSF regressions divide the core budget between independent
samples and native threads. The scheduler estimates how many regressions
fit in available memory, including Windows commit headroom. The coupled
fit stores the original counts and fitted means on disk. OpenMP workers
update sample-specific profiles in local scan windows and update shared
spectra in blocks of ion channels. Candidate rank changes are evaluated
on the original ions. Gaussian, negative-binomial and Gamma models also
read original-ion blocks from disk, using their own likelihoods.

### Automatic rank recovery on full chromatograms

We simulated **16 full chromatograms** of **10,000 scans × 550 ion
channels** (m/z 30–579), about 50 minutes per injection. Each of the
**1,000 compounds** occurred in eight randomly chosen samples, giving
**8,000 peaks** in total. Of these compounds, 990 had exponentially
modified Gaussian (EMG) peaks and ten had shark-fin acid peaks. Both
broadened with increasing concentration. The simulation included
overdispersed counts, a smooth background, up to 2.93 seconds of
retention drift and about 2% variation in scan spacing.

**GCMSprime recovered all 1,000 compounds at the correct shared rank and
called all 8,000 peaks with zero false positives**, including all 80
acid peaks. Each fitted identity matched the same compound in all eight
injections in which it occurred. On a 64 GB Windows laptop with eight
physical cores and 16 logical processors, the fit took **26.79 seconds
per sample** for the 88 million ion measurements and peaked at **7.17
GiB** of sampled process-tree working memory.

GCMSprime and GNPS/MSHub estimate rank by counting fitted spectral
factors. GNPS/MSHub estimated 1,414, or 41.4% above the true rank. For
MS-DIAL, mzmine and the windowed alsace workflow, the rank column counts
aligned peak groups before library matching. A dash in the rank column
denotes an unreported estimate.

Among the published tests of conventional NMF on noisy simulated data
that we reviewed, the largest rank recovered exactly was **150**, which
Squires et al. selected by minimum description length on a 1,000 × 2,000
matrix. [Squires et al., Figs.
1–2](https://doi.org/10.1162/NECO_a_00980)

Classical chromatographic MCR-ALS, PARAFAC and PARAFAC2 workflows
usually fit candidate ranks chosen by the analyst and use diagnostics to
assess them. In GC–MS it is common to fit short retention windows with
roughly one to ten components each. [Bro &
Kiers](https://doi.org/10.1002/cem.801) · [Johnsen et
al.](https://doi.org/10.1016/j.chroma.2017.04.052) · [van Stokkum et
al.](https://doi.org/10.1016/j.chemolab.2008.10.004)

PARADISe’s default upper rank is eight per retention window and can be
increased. Our recovered rank of 1,000 across the full batch is 125
times that local default. [PARADISe protocol,
§12.1](https://doi.org/10.17504/protocols.io.261ge5r3wg47/v1)

| Workflow | Seconds/sample | Estimated rank (true 1,000) | True compounds recovered / 1,000 | TP (sensitivity) | FP | FN | Acid TP / 80 | Median absolute area error, % \[P25, P75\] |
|----|---:|---:|---:|---:|---:|---:|---:|---:|
| GCMSprime | 26.79 | **1,000 (exact)** | 1,000 | 8,000 (100%) | 0 | 0 | 80 / 80 | 0.095 \[0.041, 0.197\] |
| MS-DIAL | 13.39 | 1,199 (aligned groups) | 1,000 (989 aligned) | 7,728 (96.6%) | 2,168 | 272 | 77 / 80 | 11.87 \[4.39, 23.22\] |
| mzmine GC-EI (Wavelet) | 4.24 | 1,626 (aligned groups) | 1,000 | 7,570 (94.6%) | 832 | 430 | 66 / 80 | 3.59 \[1.46, 9.56\] |
| eRah | 25.94 | — | 1,000 | 7,172 (89.7%) | 5,615 | 828 | 70 / 80 | 12.03 \[5.62, 25.70\] |
| AMDIS | 28.99 | — | 1,000 | 7,878 (98.5%) | 9,122 | 122 | 80 / 80 | 20.74 \[14.34, 33.82\] |
| xcms + CAMERA (per sample) | 4.22 | — | 998 | 7,261 (90.8%) | 890 | 739 | 31 / 80 | 29.70 \[23.15, 38.41\] |
| xcms + CAMERA (multisample) | 9.78 | 4,167 (1,904 with calls) | 698 | 4,682 (58.5%) | 11,401 | 3,318 | 18 / 80 | 50.87 \[40.10, 61.17\] |
| MSHub | 15.05 | 1,414 | 928 | 7,179 (89.7%) | 12,184 | 821 | 50 / 80 | 15.42 \[5.96, 35.47\] |
| alsace (unimodal windowed MCR-ALS) | 182.63 | 1,506 (aligned groups) | 973 | 7,732 (96.7%) | 4,361 | 268 | 74 / 80 | 16.81 \[12.81, 21.72\] |

We obtained the same rank and the same 8,000 peak assignments under
Windows R 4.5.0 and 4.6.2. The table uses the R 4.5.0 run. The repeat
under R 4.6.2 took **27.32 seconds per sample**. [Compare both
runs](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/inst/benchmarks/results/gcmsprime-r-versions.csv).

Ron Wehrens and colleagues’ **alsace** fits multiset multivariate curve
resolution by alternating least squares (MCR-ALS). We fitted a shared
nonnegative spectrum for each local component and a separate unimodal
elution profile in each injection using `ALS::als(uniC = TRUE)`. We
joined reciprocal spectral matches across neighbouring windows, allowing
retention time to drift between injections. When two windows assigned an
injection conflicting peak apices, we kept the higher fitted total-ion
peak. [Benchmark
recipe](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/inst/benchmarks/alsace-windows.R)

A compound counts as recovered if it matched in at least one injection.
Area errors are absolute percentage errors among correctly matched
peaks. Brackets give their 25th and 75th percentiles.

#### Cross-sample compound grouping

We linked each reported group to every true compound with a correct
reciprocal match in at least one injection (spectral cosine ≥0.70 within
±30 RI). A **one-to-one** pair means that all verified members of the
group matched one compound and that compound appeared in no other group.
The next column requires all eight true occurrences as well. A **split**
counts one compound found in two or more groups. A **mixed group**
contains verified peaks from two or more compounds. Unmatched peaks
provide no evidence about group identity.

| Workflow | Reported groups | True compounds in groups | One-to-one | One-to-one, all 8 peaks | Split compounds | Mixed groups | Groups with no correct match |
|:---|---:|---:|---:|---:|---:|---:|---:|
| GCMSprime | 1,000 | 1,000 | 1,000 | 1,000 | 0 | 0 | 0 |
| MS-DIAL | 1,199 | 989 | 453 | 335 | 151 | 288 | 390 |
| mzmine GC-EI (Wavelet) | 1,626 | 1,000 | 961 | 715 | 32 | 6 | 597 |
| GNPS/MSHub | 1,414 | 928 | 788 | 659 | 140 | 0 | 342 |
| xcms + CAMERA (multisample) | 4,167 | 698 | 564 | 393 | 59 | 56 | 3,453 |
| alsace (unimodal windowed MCR-ALS) | 1,506 | 973 | 907 | 895 | 56 | 5 | 467 |

The windowed alsace fit placed 907 true compounds in one-to-one groups,
split 56 compounds across groups and produced five groups with verified
matches to different compounds. MS-DIAL detected all 1,000 true
compounds in individual injections, with 989 represented among the
aligned groups. The per-sample CAMERA run returned 8,151 pseudospectra
without cross-sample IDs. In multisample mode, CAMERA formed 4,167
native pseudospectra. Of those, 1,904 had at least four detected ions in
one or more samples, and 714 had a correct compound match. The plots use
the per-sample CAMERA result, which had the higher occurrence F1 (0.899
versus 0.389). [Group
summary](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/inst/benchmarks/results/group-recovery.csv)
· [Individual groups and verified
compounds](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/inst/benchmarks/results/group-membership.csv)

[![Time per sample, sensitivity and precision across eight GC–MS
programs](https://tomwenseleers.github.io/GCMSprime/reference/figures/simulated-16-performance.png)](https://tomwenseleers.github.io/GCMSprime/articles/benchmarks.html)

Compare peak areas, spectra and elution profiles for all eight programs

[![Estimated versus true peak
areas](https://tomwenseleers.github.io/GCMSprime/reference/figures/simulated-16-area-predictions.png)](https://tomwenseleers.github.io/GCMSprime/reference/figures/simulated-16-area-predictions.png)

[![Reciprocal spectral
similarity](https://tomwenseleers.github.io/GCMSprime/reference/figures/simulated-16-spectral-violin.png)](https://tomwenseleers.github.io/GCMSprime/reference/figures/simulated-16-spectral-violin.png)

[![Ion-support
F1](https://tomwenseleers.github.io/GCMSprime/reference/figures/simulated-16-spectral-support.png)](https://tomwenseleers.github.io/GCMSprime/reference/figures/simulated-16-spectral-support.png)

[![EMG elution
profiles](https://tomwenseleers.github.io/GCMSprime/reference/figures/simulated-16-regular-profiles.png)](https://tomwenseleers.github.io/GCMSprime/reference/figures/simulated-16-regular-profiles.png)

[![Shark-fin acid elution
profiles](https://tomwenseleers.github.io/GCMSprime/reference/figures/simulated-16-acid-profiles.png)](https://tomwenseleers.github.io/GCMSprime/reference/figures/simulated-16-acid-profiles.png)

For alsace the solid curves show the unimodal concentration profile for
the retained peak in each injection, scaled to total-ion counts. Its
reported peak area uses the fitted height and full width at half
maximum.

Among GCMSprime’s 8,000 matched occurrences, the median absolute peak
area error was **0.095% \[0.041%, 0.197%\]** and ordinary adjusted R² on
the log₁₀ scale was **0.999983**.

[![Estimated and true areas in the simultaneous
fit](reference/figures/simultaneous-benchmark-area-accuracy.png)](https://tomwenseleers.github.io/logconNMF/reference/figures/simultaneous-benchmark-area-accuracy.png)

[![Accuracy of recovered shared
spectra](reference/figures/simultaneous-benchmark-spectral-accuracy.png)](https://tomwenseleers.github.io/logconNMF/reference/figures/simultaneous-benchmark-spectral-accuracy.png)

[![Recovery of ions within each
spectrum](reference/figures/simultaneous-benchmark-spectral-sparsity.png)](https://tomwenseleers.github.io/logconNMF/reference/figures/simultaneous-benchmark-spectral-sparsity.png)

To compare whole elution profiles, we chose the EMG compound and the
acid with the largest total simulated area in their respective classes
before examining any fit. Solid curves show fitted profiles and dashed
curves the simulated profiles, in total-ion intensity per scan. Colours
run from low to high simulated area. Each compound occurred in eight
samples and had zero true intensity in the other eight. The mean profile
cosine includes all eight positive occurrences, with a missed peak
scoring zero.

[![EMG and shark-fin acid profiles in all 16
samples](reference/figures/simultaneous-benchmark-elution-profiles.png)](https://tomwenseleers.github.io/logconNMF/reference/figures/simultaneous-benchmark-elution-profiles.png)

[Benchmark methods, scoring, timings and reproduction
code](https://tomwenseleers.github.io/GCMSprime/articles/benchmarks.html).

### Convergence behaviour

In a separate run on the same 16 chromatograms, the blind fit showed
smooth, monotonic descent in the original-ion GIC over eight sweeps. Its
final GIC differed by only **0.19%** from that of a second fit started
at the true elution profiles and compound identities and run for the
same eight sweeps. Both fits estimated spectra, areas, elution profiles
and background from the observed counts.

[![Original-ion GIC over eight sweeps of the blind fit on 16 full
chromatograms](reference/figures/full-benchmark-gic-gap.png)](https://tomwenseleers.github.io/logconNMF/reference/figures/full-benchmark-gic-gap.png)

[Block-level GIC
trace](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/inst/benchmarks/results/gic-trace.csv)
· [Final GIC
values](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/inst/benchmarks/results/gic-gap.csv).

### Single-sample and multiset MCR window benchmarks

The same shark-fin acid illustrates what fitting related samples
together can resolve. Given the interior rank, Tauler’s MCR-ALS 2.0
toolbox recovered all eight compounds in sample 002, but assigned 211%
of the true area to its acid peak. The joint fit recovered all 120
interior occurrences across 16 samples with a median absolute area error
of 1.99% \[1.09%, 3.82%\]. The calibrated GCMSprime fit selected 19
factors including neighbouring tails, recovered all 120 interior
occurrences with zero unassigned calls, and gave a median absolute area
error of 0.160% \[0.078%, 0.408%\]. The R interface also benchmarks
nonnegative CANDECOMP/PARAFAC (CP), two names for the same
decomposition, and flexible PARAFAC2. [Window results, figure and R
examples](https://tomwenseleers.github.io/logconNMF/articles/benchmarks.html#mcr-window)

### 100-sample scalability benchmark

A separate 100-sample fit processed **550 million ion measurements** at
the same average density of 500 peaks per chromatogram. It estimated
**rank 5,003** for **5,000 generating compounds** and recovered **50,000
of 50,000 occurrences** with only one false positive. It took **80.15
seconds per sample** and peaked at **8.095 GiB**. [Simulation, code and
measured
results](https://github.com/tomwenseleers/GCMSprime/tree/master/benchmarks/rank5000)

## Choose a workflow

| Data and objective | Method |
|:---|:---|
| Estimate a common response shape from a standard or overlapping signals | [Estimate PSFs](https://tomwenseleers.github.io/logconNMF/articles/estimate-psf.md) with [`estimatePSF()`](https://tomwenseleers.github.io/logconNMF/reference/estimatePSF.md). The returned sparse design can use a constant or time-varying PSF. |
| Resolve components with individual shapes in one matrix | [Sparse log-concave NMF](https://tomwenseleers.github.io/logconNMF/articles/log-concave-nmf.md) with [`logconNMF()`](https://tomwenseleers.github.io/logconNMF/reference/logconNMF.md). The tutorial covers rank selection, backgrounds and flexible noise families. |
| Share spectra across related samples | [Simultaneous log-concave NMF](https://tomwenseleers.github.io/logconNMF/articles/simultaneous-nmf.md) with [`logconNMF()`](https://tomwenseleers.github.io/logconNMF/reference/logconNMF.md). Each sample retains its own scan grid, peak shapes and areas. Components may be absent from individual samples. |
| Deconvolve neural calcium transients and spatial footprints | [Two-photon calcium imaging](https://tomwenseleers.github.io/logconNMF/articles/calcium-imaging.md) recovers overlapping fast and slow bi-exponential transients, spatial footprints and photobleaching baselines. |
| Separate co-eluting UV-Vis peaks with gradient drift | [HPLC-DAD UV-Vis spectroscopy](https://tomwenseleers.github.io/logconNMF/articles/hplc-dad.md) resolves tailed EMG peaks, continuous multi-band absorbance spectra and solvent-gradient baselines under Gaussian noise. |

For a known and common PSF,
[L0glm](https://tomwenseleers.github.io/L0glm/articles/deconvolution.html)
fits the sparse convolution model directly.
[GCMSprime](https://tomwenseleers.github.io/GCMSprime/) uses logconNMF
for chromatogram files, retention-index calibration and library search.
For general unconstrained or sparse low-rank exponential-family
factorisations, see
[bestrankGMF](https://tomwenseleers.github.io/bestrankGMF/),
[bestrankGTF](https://tomwenseleers.github.io/bestrankGTF/) and
[bestrankGRDA](https://tomwenseleers.github.io/bestrankGRDA/). The
[algorithm and
theory](https://tomwenseleers.github.io/logconNMF/articles/algorithm.md)
give the objectives, shape constraints and mathematical pseudocode.

## Selected literature

- Amigo JM, Skov T, Coello J, Maspoch S, Bro R (2008). [Solving GC–MS
  problems with PARAFAC2.](https://doi.org/10.1016/j.trac.2008.05.011)
- Ang AMS, Gillis N, Vandaele A, De Sterck H (2021). [Nonnegative
  Unimodal Matrix
  Factorization.](https://doi.org/10.1109/ICASSP39728.2021.9414631)
- Badea L (2008). [Extracting gene expression profiles common to colon
  and pancreatic adenocarcinoma using simultaneous nonnegative matrix
  factorization.](https://psb.stanford.edu/psb-online/proceedings/psb08/badea.pdf)
- Boutsidis C, Gallopoulos E (2008). [SVD based initialization: a head
  start for nonnegative matrix
  factorization.](https://doi.org/10.1016/j.patcog.2007.09.010)
- Bro R, Andersson CA, Kiers HAL (1999). [PARAFAC2—Part II. Modeling
  chromatographic data with retention time
  shifts.](https://doi.org/10.1002/%28SICI%291099-128X%28199905/08%2913%3A3/4%3C295%3A%3AAID-CEM547%3E3.0.CO%3B2-Y)
- Bro R, Kiers HAL (2003). [A new efficient method for determining the
  number of components in PARAFAC
  models.](https://doi.org/10.1002/cem.801)
- Bro R, Sidiropoulos ND (1998). [Least squares algorithms under
  unimodality and non-negativity
  constraints.](https://doi.org/10.1002/%28SICI%291099-128X%28199807/08%2912%3A4%3C223%3A%3AAID-CEM511%3E3.0.CO%3B2-2)
- Camp CH Jr (2019). [pyMCR: A Python Library for Multivariate Curve
  Resolution Analysis with Alternating Regression
  (MCR-AR).](https://doi.org/10.6028/jres.124.018)
- Cichocki A, Zdunek R, Phan AH, Amari S-I (2009). [*Nonnegative Matrix
  and Tensor Factorizations: Applications to Exploratory Multi-way Data
  Analysis and Blind Source
  Separation*.](https://doi.org/10.1002/9780470747278)
- Cohen JE, Bro R (2018). [Nonnegative PARAFAC2: a flexible coupling
  approach.](https://doi.org/10.1007/978-3-319-93764-9_9)
- de Juan A, Jaumot J, Tauler R (2014). [Multivariate Curve Resolution
  (MCR). Solving the mixture analysis
  problem.](https://doi.org/10.1039/C4AY00571F)
- de Juan A, Tauler R (2021). [Multivariate Curve Resolution: 50 years
  addressing the mixture analysis problem—A
  review.](https://doi.org/10.1016/j.aca.2020.10.051)
- de Rooi JJ, Eilers PHC (2011). [Deconvolution of pulse trains with the
  L0 penalty.](https://doi.org/10.1016/j.aca.2011.05.030)
- Eilers PHC (2005). [Unimodal
  smoothing.](https://doi.org/10.1002/cem.935)
- Gao H-T, Li T-H, Chen K, Li W-G, Bi X (2005). [Overlapping spectra
  resolution using non-negative matrix
  factorization.](https://doi.org/10.1016/j.talanta.2004.09.017)
- Ipsen A (2015). [Derivation from first principles of the statistical
  distribution of the mass peak intensities of MS
  data.](https://doi.org/10.1021/ac503554u)
- Johnsen LG, Amigo JM, Skov T, Bro R (2014). [Automated resolution of
  overlapping peaks in chromatographic
  data.](https://doi.org/10.1002/cem.2575)
- Johnsen LG, Skou PB, Khakimov B, Bro R (2017). [Gas
  chromatography–mass spectrometry data processing made
  easy.](https://doi.org/10.1016/j.chroma.2017.04.052)
- Lavoie FB, Braidy N, Gosselin R (2016). [Including noise
  characteristics in MCR to improve mapping and component extraction
  from spectral images.](https://doi.org/10.1016/j.chemolab.2016.02.006)
- Lee CM, Mudaliar MAV, Haggart DR, Wolf CR, Miele G, Vass JK, Higham DJ
  (2012). [Simultaneous non-negative matrix factorization for multiple
  large scale gene expression datasets in
  toxicology.](https://doi.org/10.1371/journal.pone.0048238)
- Roald M, Schenker C, Calhoun VD, Adalı T, Bro R, Cohen JE, Acar E
  (2022). [An AO-ADMM approach to constraining PARAFAC2 on all
  modes.](https://doi.org/10.1137/21M1450033)
- Schneide P-A, Bro R, Gallagher NB (2023). [Shift-invariant
  tri-linearity—A new model for resolving untargeted gas chromatography
  coupled mass spectrometry data.](https://doi.org/10.1002/cem.3501)
- Sorochan Armstrong MD, Hinrich JL, de la Mata AP, Harynuk JJ (2023).
  [PARAFAC2×N: coupled decomposition of multi-modal data with drift in N
  modes.](https://doi.org/10.1016/j.aca.2023.340909)
- Squires S, Prügel-Bennett A, Niranjan M (2017). [Rank selection in
  nonnegative matrix factorization using minimum description
  length.](https://doi.org/10.1162/NECO_a_00980)
- Tomasi G, Bro R (2006). [A comparison of algorithms for fitting the
  PARAFAC model.](https://doi.org/10.1016/j.csda.2004.11.013)
- van Stokkum IHM, Mullen KM, Mihaleva VV (2009). [Global analysis of
  multiple gas chromatography–mass spectrometry (GC/MS) data sets: A
  method for resolution of co-eluting components with comparison to
  MCR-ALS.](https://doi.org/10.1016/j.chemolab.2008.10.004)

## Citation

An article describing the methods implemented in logconNMF is in
preparation. If you use the package before the article is formally
published, we would appreciate a citation to the package:

Wenseleers T, Vanderaa C (2026). *logconNMF: Log-Concave Nonnegative
Matrix Factorization with Automatic Rank Selection*. R package version
0.1.0.9018, <https://tomwenseleers.github.io/logconNMF/>.

The [Authors and Citation
page](https://tomwenseleers.github.io/logconNMF/authors.html#citation)
also provides the citation in BibTeX format. Please also cite the
methodological sources linked in the help pages where relevant.

## Acknowledgements

OpenAI Codex, using GPT-6 Astra and GPT-6.1 Sol, was used to optimize
and refactor code and help draft the documentation. The key ideas and
methodological decisions are the authors’ own, and the authors take full
responsibility for the work presented here.
