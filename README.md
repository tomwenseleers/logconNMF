# logconNMF · Log-concave NMF with automatic rank selection

<a href="https://tomwenseleers.github.io/logconNMF/">
<picture>
  <source media="(prefers-color-scheme: dark)" srcset="logconNMF/man/figures/logo-dark.svg">
  <source media="(prefers-color-scheme: light)" srcset="logconNMF/man/figures/logo-light.svg">
  <img src="logconNMF/man/figures/logo.png" align="right" width="140" height="163" alt="logconNMF hex logo with log-concave profiles and corresponding spectra">
</picture>
</a>

Separate overlapping peaks or transients by **nonnegative matrix factorisation (NMF)**.
With 550 ion channels, logconNMF recovered the exact number of compounds in
both simulated GC–MS batches, **1,000 in 16 samples** and **5,000 in 100 samples**.
It found **all 8,000 and 50,000 peaks**, respectively, with zero false positives.

[Try it in R](#fit-two-matrices-in-r) · [Installation](#installation) · [Benchmarks](https://tomwenseleers.github.io/logconNMF/articles/benchmarks.html) · [Algorithm and theory](https://tomwenseleers.github.io/logconNMF/articles/algorithm.html)

| Simulated GC–MS data | [16 samples](https://tomwenseleers.github.io/logconNMF/articles/benchmarks.html#benchmark-scales) | [100 samples](https://tomwenseleers.github.io/logconNMF/articles/benchmarks.html#rank5000) |
|:--|--:|--:|
| Measurements | 88 million | 550 million |
| Estimated / true rank | **1,000 / 1,000 (exact)** | **5,000 / 5,000 (exact)** |
| Peaks recovered | 8,000 / 8,000 | 50,000 / 50,000 |
| False positives | **0** | **0** |
| Median absolute peak area error | **0.095%** | **0.061%** |
| Seconds per sample | 10.64 | 25.26 |
| Peak private memory | 7.05 GiB | 7.65 GiB |
| Peak working set, including mapped pages | 6.70 GiB | 13.83 GiB |

[GC–MS](https://tomwenseleers.github.io/logconNMF/articles/log-concave-nmf.html) · [Two-photon calcium imaging](https://tomwenseleers.github.io/logconNMF/articles/calcium-imaging.html) · [HPLC–DAD](https://tomwenseleers.github.io/logconNMF/articles/hplc-dad.html) · [Fit a batch](https://tomwenseleers.github.io/logconNMF/articles/simultaneous-nmf.html)

We ran both simulations through [GCMSprime](https://tomwenseleers.github.io/GCMSprime/)
on a 64 GB laptop. Each sample contained 10,000 scans × 550 channels.
In the 16-sample fit, each factor matched one compound across all eight of
its occurrences. In the 100-sample fit, **5,000 of 5,000 compounds**
each matched one factor in precisely the ten samples in which they occurred.
[How we scored recovery](https://tomwenseleers.github.io/logconNMF/articles/benchmarks.html#cross-sample-compound-grouping)

## How can 550 channels resolve 5,000 components?

Stack the matrices vertically and their ordinary matrix rank is at most 550.
Yet each channel can contain hundreds of peaks. In logconNMF, **rank counts
the components selected under the shape constraints**. Each component has
one channel signature and can produce at most one log-concave peak per
sample. The timing of the peaks can distinguish sources with similar signatures.

<details>
<summary>Model rank, matrix rank and nonnegative rank</summary>

For any nonnegative matrix $Y$ with 550 columns, $Y=Y I_{550}$ gives a
nonnegative factorisation with 550 terms. The minimum number of terms in
ordinary NMF is therefore at most 550. With log-concavity imposed, a column
of $Y$ containing several separated peaks cannot serve as a single profile.
The benchmark compares the number of components selected by the penalised
fit with the number used to generate the data.

</details>

<details>
<summary>Peak profiles and area recovery in the 16-sample benchmark</summary>

In the [16-sample benchmark](https://tomwenseleers.github.io/logconNMF/articles/benchmarks.html#benchmark-scales), the
median cosine similarity between fitted and true profiles was **0.999994**.
The adjusted R² for log₁₀ peak area exceeded **0.9999**. The two examples
below show the fitted and true profiles at different concentrations.

[![Recovered and simulated profiles for a tailed peak and a shark-fin acid peak across 16 samples.](logconNMF/man/figures/simultaneous-benchmark-elution-profiles.png)](logconNMF/man/figures/simultaneous-benchmark-elution-profiles.png)

[![Estimated and true integrated areas for 8,000 matched peaks.](logconNMF/man/figures/simultaneous-benchmark-area-accuracy.png)](logconNMF/man/figures/simultaneous-benchmark-area-accuracy.png)

[Eight-program comparison](https://tomwenseleers.github.io/logconNMF/articles/benchmarks.html#benchmark-scales) ·
[100-sample scalability](https://tomwenseleers.github.io/logconNMF/articles/benchmarks.html#rank5000) ·
[Reproducibility across R versions](https://tomwenseleers.github.io/logconNMF/articles/benchmarks.html#r-versions)

</details>

## What the two factors represent

In this form of nonnegative matrix factorisation, each component pairs a
**profile** along an ordered axis with **loadings** across channels. The
profile describes when a signal occurs. The loadings tell us which ions,
image regions or wavelengths carry it.

[![Fitted time profiles paired with mass spectra, spatial footprints and UV–visible spectra. Teal and orange identify the two most overlapping profiles in each example.](logconNMF/pkgdown/assets/profiles-and-loadings.png)](logconNMF/pkgdown/assets/profiles-and-loadings.png)

*In each row, the two profiles with the highest cosine similarity and their
loadings share the same colours. Grey curves show the remaining profiles.
Each curve and footprint is scaled to its own maximum.*

- In **[GC–MS deconvolution](https://tomwenseleers.github.io/logconNMF/articles/log-concave-nmf.html)**, a quasi-Poisson
  fit separated six overlapping hydrocarbons in the measured `gcmsData1`
  window. The mirror plot compares two of their 670-channel mass spectra.
- In **[two-photon calcium imaging](https://tomwenseleers.github.io/logconNMF/articles/calcium-imaging.html)**, a Poisson
  fit recovered all eight simulated transients from five neurons. Every fitted
  waveform and spatial footprint had a cosine similarity above 0.99 to the
  truth. Here the rank counts events because one neuron can fire repeatedly.
- In **[HPLC–DAD](https://tomwenseleers.github.io/logconNMF/articles/hplc-dad.html)**, a Gaussian fit to diode-array
  absorbances recovered all six simulated analytes and their UV–visible
  spectra across 91 wavelengths. Median absolute area error was 1.72%.

## Simultaneous NMF and multiset MCR

For sample $s$, with rows in time order and the same channels in every sample,
the model at unit exposure and zero offset is

```math
\mathbb{E}[Y_s] = B_s A_s + Q_s P
= B_s A_s + \sum_{k=1}^{K} q_{sk} p_k^{\mathsf T}.
```

The rows of $P$ are shared nonnegative loadings scaled to sum to one.
Each column $q_{sk}$ of $Q_s$ gives a nonnegative profile on the sample’s
own time grid. It may shift, broaden, change amplitude or vanish entirely.
$B_s A_s$ is an optional smooth background. Chemometricians call this
model **multiset multivariate curve resolution** (MCR).

Each nonzero profile is positive on a single interval. Within it, the slope of
its logarithm can only decrease or stay constant. This allows different
rise and decay rates, including sharp asymmetric peaks. A signal with
several separate bursts needs several components. The [noise model](https://tomwenseleers.github.io/logconNMF/articles/algorithm.html#noise-models)
can be Gaussian, Poisson, quasi-Poisson, negative binomial (NB2 or NB1),
Gamma (standard/censored or common-scale), or inverse Gaussian.

### How the fit selects the rank

1. **Fit up to three samples together.** On comparable count matrices,
   logconNMF fits consecutive triplets in overlapping windows. Two samples
   form one doublet. Each component shares its loadings across samples
   but can shift, broaden or disappear.
   [autoCluster](https://tomwenseleers.github.io/autoCluster/) reduces the starting problem
   to at most 32 channel groups by default.
2. **Match spectra across the batch.** Estimate time shifts, refit on the
   original channels and group overlapping candidates. A new component
   is needed when neighbouring spectra cannot explain the signal together.
3. **Refine the whole batch.** Alternate between shared spectra and
   sample-specific log-concave profiles. The [local rank search](https://tomwenseleers.github.io/logconNMF/articles/algorithm.html#optional-support-search-after-factor-refinement)
   tests additions, deletions and mergers against the same penalised
   deviance on the original data.

For incompatible scan grids, the count solver starts from
individual grouped regressions with [autoSelect](https://tomwenseleers.github.io/autoSelect/).
A single matrix can be fitted on its own.

<details>
<summary>The count objective and convergence over 13 sweeps</summary>

For the conditional Poisson and quasi-Poisson fits, the selection objective
up to a constant is

```math
J = \sum_s D_{\mathrm{Pois}}(Y_s,\mu_s)/\phi_s
+ \lambda_{\mathrm{eff}}
\left[\sum_k(\lVert p_k\rVert_0-1)+\sum_{s,k}d(q_{sk})\right].
```

The first term measures lack of fit, allowing for overdispersion.
Each shared loading vector costs one parameter fewer than its number of
positive entries. A present profile costs the dimension of its fitted
piecewise-linear log profile, including amplitude. An absent profile costs
nothing. This favours sparse channel loadings and sparse occurrence across
samples. [Count objective](https://tomwenseleers.github.io/logconNMF/articles/algorithm.html#conditional-count-objective) ·
[Other noise models and penalties](https://tomwenseleers.github.io/logconNMF/articles/algorithm.html#common-rank-objective)

In a separate 16-sample run, the GIC decreased monotonically over 13 sweeps.
The final score differed by **0.73%** from that of a fit started from the true
profiles and identities and refined for 13 sweeps.
This measures agreement between two starts of a nonconvex optimisation.

[![GIC during 13 alternating sweeps of the blind fit on 16 chromatograms.](logconNMF/man/figures/full-benchmark-gic-gap.png)](logconNMF/man/figures/full-benchmark-gic-gap.png)

[Convergence results](https://tomwenseleers.github.io/logconNMF/articles/benchmarks.html#convergence-behaviour) · [Block-level GIC trace](https://github.com/tomwenseleers/logconNMF/blob/master/logconNMF/pkgdown/assets/benchmark-gic-trace.csv)

</details>

## Fit two matrices in R

[Install logconNMF](#installation), then simulate two recordings on the
same two channels. The first two of three components overlap and shift
between recordings. The fit receives only the data and the observation times.

```r
library(logconNMF)
set.seed(12)
X <- convMatrix(convKernel("gaussian", 21L, list(sigma = 3)), 80L)
counts <- rbind(c(800, 100), c(120, 600), c(500, 500))
sample_matrix <- function(at) {
  mu <- as.matrix(X[, at] %*% counts)
  list(y = matrix(rpois(length(mu), mu), nrow(mu)), time = 1:80)
}
samples <- list(A = sample_matrix(c(20, 27, 55)),
                B = sample_matrix(c(21, 29, 56)))
fit <- logconNMF(samples, family = poisson("identity"), ncores = 2L)
fit$initial_selection
fit$rank
coef(fit, normalize = "l1")
fit$areas
```

The doublet fit selects **three components**. The normalised coefficients are the
shared loadings, and `fit$areas` gives the contribution of each component
to each sample. [Fit one matrix](https://tomwenseleers.github.io/logconNMF/articles/log-concave-nmf.html) ·
[Fit a batch](https://tomwenseleers.github.io/logconNMF/articles/simultaneous-nmf.html) ·
[Test an additional component](https://tomwenseleers.github.io/logconNMF/reference/refitCandidate.html)

## Where earlier approaches fall short

[Simultaneous NMF](https://doi.org/10.1371/journal.pone.0048238) and
[multiset MCR](https://doi.org/10.1039/C4AY00571F) already allow shared
loadings and sample-specific profiles. logconNMF combines that flexibility
with automatic rank selection, sparse loadings and hard log-concavity.

| Approach | What limits the fit |
|:--|:--|
| [Fixed-rank NMF and MCR-ALS](https://doi.org/10.6028/jres.124.018) | The analyst usually supplies the rank. Screening by singular values can miss weak components. Nonnegativity alone allows one profile to contain unrelated peaks. |
| [Unimodal NMF](https://doi.org/10.1109/ICASSP39728.2021.9414631) | A profile can fall, flatten and fall steeply again. Log-concavity also restricts how the slope changes on either side of the mode. |
| [Least-squares MCR](https://doi.org/10.1039/C4AY00571F) | Ordinary least squares gives equal weight to equal absolute errors. Intense channels can dominate with count noise. [Poisson extensions](https://doi.org/10.1016/j.chemolab.2016.02.006) address intensity dependence, but a Poisson model alone fixes dispersion at one. |
| [CANDECOMP / PARAFAC (CP)](https://doi.org/10.1137/07070111X) | These are two names for the same tensor decomposition. Each component has a common profile up to amplitude. [Shifted variants](https://doi.org/10.1002/cem.3501) allow translations but still restrict changes in width and tailing. |
| [Classical PARAFAC2](https://arxiv.org/abs/2110.01278) | The evolving factors must have the same cross-products across samples after separating amplitudes. Changing overlap can violate this condition. [Flexible coupling](https://doi.org/10.1007/978-3-319-93764-9_9) softens the constraint but still requires a chosen rank and coupling strength. |
| [PARADISe](https://doi.org/10.1016/j.chroma.2017.04.052) | Fitting PARAFAC2 in retention windows gives local component counts. Overlapping windows can count the same compound twice unless their results are reconciled. |

Other NMF methods also select rank. [Automatic relevance determination](https://doi.org/10.1109/TPAMI.2012.240)
prunes an initially oversized model. [Squires et al.](https://doi.org/10.1162/NECO_a_00980)
selected rank 150 by minimum description length on a simulated 1,000 × 2,000
matrix. Neither formulation uses the one-peak-per-sample constraint to count
components across a batch.

In a [150-scan window across 16 samples](https://tomwenseleers.github.io/logconNMF/articles/benchmarks.html#mcr-window),
the calibrated fit selected 18 factors, including neighbouring tails.
It recovered 120 of 120 interior peaks at **0.158% median absolute area error**.
Given the 15-component interior rank, MCR-ALS 2.0 recovered 120 of
120 at **1.99%** error.

<details>
<summary>Starting values, tensor fits and commercial GC–MS software</summary>

With 19 starting components and a background supplied by GCMSprime,
MCR-ALS 2.0 recovered 120 of 120 interior peaks, CP recovered 115 and flexible
PARAFAC2 recovered 120. The corresponding median absolute area errors were 1.21%, 8.62% and 17.05%. These tests isolate refinement from the initial
selection of components.

[Initialisation and solver comparisons](https://tomwenseleers.github.io/logconNMF/articles/benchmarks.html#solver-controls-using-gcmsprime-initialisation) ·
[Reproducible R benchmarks](https://github.com/tomwenseleers/logconNMF/tree/master/NMFbenchmarks)

Commercial GC–MS packages also expose settings such as peak widths, detection
thresholds and correlation windows that can change the number of calls.
The [commercial comparison](https://tomwenseleers.github.io/GCMSprime/articles/software-comparison.html#commercial-gcms-deconvolution-software)
covers documented capabilities. The eight-program benchmark uses software
tested on the same simulated chromatograms.

</details>

## Installation

**Windows x64 with R 4.5 or 4.6**

Run this in a fresh R session to install the compiled package and its dependencies without Rtools.

```r
install.packages(
  c("autoSelect", "autoCluster", "logconNMF"),
  repos = c("https://tomwenseleers.github.io/autoSelect",
            "https://tomwenseleers.github.io/autoCluster",
            "https://tomwenseleers.github.io/logconNMF",
            "https://cloud.r-project.org"),
  type = "win.binary"
)
library(logconNMF)
```

**logconNMF 0.2.4** · [R 4.5 ZIP](https://tomwenseleers.github.io/logconNMF/bin/windows/contrib/4.5/logconNMF_0.2.4.zip) · [R 4.6 ZIP](https://tomwenseleers.github.io/logconNMF/bin/windows/contrib/4.6/logconNMF_0.2.4.zip) · [Source](https://tomwenseleers.github.io/logconNMF/src/contrib/logconNMF_0.2.4.tar.gz)

<span id="building-from-source"></span>

**Build from source**

Install the development versions from GitHub with a C++17 compiler. Windows source builds require [Rtools](https://cran.r-project.org/bin/windows/Rtools/).

```r
install.packages("remotes")
remotes::install_github(c(
  "tomwenseleers/autoSelect/autoSelect",
  "tomwenseleers/autoCluster/autoCluster",
  "tomwenseleers/logconNMF/logconNMF"
))
library(logconNMF)
```

For general sparse best-subset selection and fixed-PSF deconvolution, see
[autoSelect](https://tomwenseleers.github.io/autoSelect/). For exponential-family
clustering and channel aggregation, see
[autoCluster](https://tomwenseleers.github.io/autoCluster/). For data without
single-peaked profiles, see [autoGMF](https://tomwenseleers.github.io/autoGMF/)
for matrix factorisation, [autoGTF](https://tomwenseleers.github.io/autoGTF/)
for tensors and [autoGRRR](https://tomwenseleers.github.io/autoGRRR/)
for reduced-rank regression.

## Selected literature

<details>
<summary>Show references on factorisation, rank selection and chemometrics</summary>

- Amigo JM, Skov T, Coello J, Maspoch S, Bro R (2008).
  [Solving GC–MS problems with PARAFAC2.](https://doi.org/10.1016/j.trac.2008.05.011)
- Ang AMS, Gillis N, Vandaele A, De Sterck H (2021).
  [Nonnegative Unimodal Matrix Factorization.](https://doi.org/10.1109/ICASSP39728.2021.9414631)
- Badea L (2008).
  [Extracting gene expression profiles common to colon and pancreatic adenocarcinoma using simultaneous nonnegative matrix factorization.](https://psb.stanford.edu/psb-online/proceedings/psb08/badea.pdf)
- Boutsidis C, Gallopoulos E (2008).
  [SVD based initialization: a head start for nonnegative matrix factorization.](https://doi.org/10.1016/j.patcog.2007.09.010)
- Bro R, Andersson CA, Kiers HAL (1999).
  [PARAFAC2—Part II. Modeling chromatographic data with retention time shifts.](https://doi.org/10.1002/%28SICI%291099-128X%28199905/08%2913%3A3/4%3C295%3A%3AAID-CEM547%3E3.0.CO%3B2-Y)
- Bro R, Kiers HAL (2003).
  [A new efficient method for determining the number of components in PARAFAC models.](https://doi.org/10.1002/cem.801)
- Bro R, Sidiropoulos ND (1998).
  [Least squares algorithms under unimodality and non-negativity constraints.](https://doi.org/10.1002/%28SICI%291099-128X%28199807/08%2912%3A4%3C223%3A%3AAID-CEM511%3E3.0.CO%3B2-2)
- Camp CH Jr (2019).
  [pyMCR: A Python Library for Multivariate Curve Resolution Analysis with Alternating Regression (MCR-AR).](https://doi.org/10.6028/jres.124.018)
- Cichocki A, Zdunek R, Phan AH, Amari S-I (2009).
  [*Nonnegative Matrix and Tensor Factorizations: Applications to Exploratory Multi-way Data Analysis and Blind Source Separation*.](https://doi.org/10.1002/9780470747278)
- Cohen JE, Bro R (2018).
  [Nonnegative PARAFAC2: a flexible coupling approach.](https://doi.org/10.1007/978-3-319-93764-9_9)
- de Juan A, Jaumot J, Tauler R (2014).
  [Multivariate Curve Resolution (MCR). Solving the mixture analysis problem.](https://doi.org/10.1039/C4AY00571F)
- de Juan A, Tauler R (2021).
  [Multivariate Curve Resolution: 50 years addressing the mixture analysis problem—A review.](https://doi.org/10.1016/j.aca.2020.10.051)
- de Rooi JJ, Eilers PHC (2011).
  [Deconvolution of pulse trains with the L0 penalty.](https://doi.org/10.1016/j.aca.2011.05.030)
- Eilers PHC (2005).
  [Unimodal smoothing.](https://doi.org/10.1002/cem.935)
- Gao H-T, Li T-H, Chen K, Li W-G, Bi X (2005).
  [Overlapping spectra resolution using non-negative matrix factorization.](https://doi.org/10.1016/j.talanta.2004.09.017)
- Ipsen A (2015).
  [Derivation from first principles of the statistical distribution of the mass peak intensities of MS data.](https://doi.org/10.1021/ac503554u)
- Johnsen LG, Amigo JM, Skov T, Bro R (2014).
  [Automated resolution of overlapping peaks in chromatographic data.](https://doi.org/10.1002/cem.2575)
- Johnsen LG, Skou PB, Khakimov B, Bro R (2017).
  [Gas chromatography–mass spectrometry data processing made easy.](https://doi.org/10.1016/j.chroma.2017.04.052)
- Kolda TG, Bader BW (2009).
  [Tensor Decompositions and Applications.](https://doi.org/10.1137/07070111X)
- Lavoie FB, Braidy N, Gosselin R (2016).
  [Including noise characteristics in MCR to improve mapping and component extraction from spectral images.](https://doi.org/10.1016/j.chemolab.2016.02.006)
- Lee CM, Mudaliar MAV, Haggart DR, Wolf CR, Miele G, Vass JK, Higham DJ (2012).
  [Simultaneous non-negative matrix factorization for multiple large scale gene expression datasets in toxicology.](https://doi.org/10.1371/journal.pone.0048238)
- Roald M, Schenker C, Calhoun VD, Adalı T, Bro R, Cohen JE, Acar E (2022).
  [An AO-ADMM approach to constraining PARAFAC2 on all modes.](https://doi.org/10.1137/21M1450033)
- Schneide P-A, Bro R, Gallagher NB (2023).
  [Shift-invariant tri-linearity—A new model for resolving untargeted gas chromatography coupled mass spectrometry data.](https://doi.org/10.1002/cem.3501)
- Sorochan Armstrong MD, Hinrich JL, de la Mata AP, Harynuk JJ (2023).
  [PARAFAC2×N: coupled decomposition of multi-modal data with drift in N modes.](https://doi.org/10.1016/j.aca.2023.340909)
- Squires S, Prügel-Bennett A, Niranjan M (2017).
  [Rank selection in nonnegative matrix factorization using minimum description length.](https://doi.org/10.1162/NECO_a_00980)
- Tan VYF, Févotte C (2013).
  [Automatic relevance determination in nonnegative matrix factorization with the β-divergence.](https://doi.org/10.1109/TPAMI.2012.240)
- Tomasi G, Bro R (2006).
  [A comparison of algorithms for fitting the PARAFAC model.](https://doi.org/10.1016/j.csda.2004.11.013)
- van Stokkum IHM, Mullen KM, Mihaleva VV (2009).
  [Global analysis of multiple gas chromatography–mass spectrometry (GC/MS) data sets: A method for resolution of co-eluting components with comparison to MCR-ALS.](https://doi.org/10.1016/j.chemolab.2008.10.004)

</details>

## Citation

Use `citation("logconNMF")` in R or [download the BibTeX citation](https://tomwenseleers.github.io/logconNMF/authors.html#citation).
An article describing the method is in preparation.

## Acknowledgements

Antigravity (Google Gemini 4 Neon) and OpenAI Codex (GPT-6.3 Astra) were used
to optimize and refactor code and help draft the documentation. The key ideas
and methodological decisions are the authors' own, and the authors take full
responsibility for the work presented here.
