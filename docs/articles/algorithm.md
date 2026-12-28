# Algorithms and theory for PSFs and sparse log-concave factorization

An ordered multichannel signal can be a mixture of overlapping
components. Each component has one profile over the ordered coordinate
and one vector of channel loadings. In GC–MS those factors describe how
the compound elutes and which ions it produces.

The algorithms below start with sparse deconvolution using a common
local response shape. Blind fitting or calibration can estimate that
response if needed. The log-concave factorization then allows each
retained component to have its own shape, and the simultaneous model can
share loadings across samples. Each stage uses the observation
likelihood and a criterion for model size.

This article documents the exact statistical objectives, coordinate
conventions, initialization stages, shape-constrained updates and
rank-selection acceptance rules implemented in `logconNMF`. It
accompanies the [PSF
estimation](https://tomwenseleers.github.io/logconNMF/articles/estimate-psf.md),
[single-sample](https://tomwenseleers.github.io/logconNMF/articles/log-concave-nmf.md)
and
[multi-sample](https://tomwenseleers.github.io/logconNMF/articles/simultaneous-nmf.md)
tutorials as well as the
[Benchmarks](https://tomwenseleers.github.io/logconNMF/articles/benchmarks.md)
and non-chromatographic
[calcium-imaging](https://tomwenseleers.github.io/logconNMF/articles/calcium-imaging.md)
and
[HPLC-DAD](https://tomwenseleers.github.io/logconNMF/articles/hplc-dad.md)
applications.

### Solver overview

[`logconNMF()`](https://tomwenseleers.github.io/logconNMF/reference/logconNMF.md)
selects a solver from the noise family, weights, exposure and offset.
Both solvers score the fitted factors on the original channels.

| Aspect | Conditional count solver (default for counts) | General identity-link solver |
|:---|:---|:---|
| **Applicable models** | Identity-link `poisson` and `quasipoisson` with unit weights/exposure and zero offset | All 8 families (`gaussian`, `poisson`, `quasipoisson`, `nb`, `nb1`, `gammaCensored`, `gammaScale`, `inverse.gaussian`), arbitrary weights, exposures and offsets |
| **Effective selection dimension d\_{\rm sel}** | \sum\_{k=1}^K(\\p_k\\\_0-1)+\sum\_{s,k}d(h\_{s\cdot k}) (free positive spectral ions plus log-concave face dimensions; plus d\_\nu in reported IC) | mK + d\_\nu (single sample) or (m-1)G + L + d\_\nu (simultaneous) |
| **GIC penalty scale \lambda\_{\rm eff}** | \kappa\log(p)\log\log(n) (single sample: PSF width p, scan count n; joint: p=n=\sum_s n_s) | Same \kappa\log(p)\log\log(n) scale |
| **Storage & parallelism** | Tiled disk-backed observations/means + OpenMP across samples and ion stripes | In-memory (single) or disk-backed 32-channel block reads (simultaneous) + OpenMP |
| **Profile update kernel** | Per-scan conditional Poisson root + information-weighted concave-cone projection | Chain-rule log-height quadratic with exact O(q) tridiagonal \mathrm{LDL}^\top active-set solver |

### Numerical reproducibility

Two valid difference orders determine the two lag-one moment equations.
[`temporalDispersion()`](https://tomwenseleers.github.io/logconNMF/reference/temporalDispersion.md)
solves them directly and checks the nonnegative boundary solutions.
Small changes in dispersion can otherwise alter the support selected by
the initial sparse regression. The single-sample start and conditional
refinement use R’s internal accumulation for matrix products and restore
the caller’s setting on exit.

During alignment, the cosine distance between unit spectra is half the
squared Euclidean distance between them. Computing it in this form keeps
distances nonnegative for nearly identical spectra. If all the signal
lies in a single ion group in either sample, every positive grouped
spectrum points in the same direction. The alignment then uses the
original ions if both samples retain them.

## Sparse spectra and log-concave profiles for count data

For a count matrix with time in rows and ions in columns, write the
expected signal in sample s as \mu\_{sij} = \epsilon + (B_s A_s)\_{ij} +
\sum\_{k=1}^K h\_{sik}p\_{kj}, \qquad p\_{kj}\ge0,\quad \sum_j p\_{kj}=1
. An absent compound has h\_{s\cdot k}=0. Otherwise its positive support
is a contiguous interval. For successive positive observations the
slopes (\log h\_{s,i+1,k}-\log h\_{sik})/(t\_{s,i+1}-t\_{si}) are
nonincreasing. This permits asymmetric peaks, including an abrupt change
of slope at the apex. Each h\_{sik} is the compound’s expected total ion
count in that scan. Two samples can have different peak shapes, widths,
areas and acquisition times.

With \operatorname{Var}(Y\_{sij})=\phi_s\mu\_{sij}, the conditional
updates minimize J =
2\sum\_{sij}\frac{y\_{sij}\log(y\_{sij}/\mu\_{sij})-y\_{sij}+\mu\_{sij}}{\phi_s} +
\lambda\_{\rm eff} \left\[\sum\_{k=1}^{K}(\lVert
p_k\rVert_0-1)+\sum\_{sk}d(h\_{s\cdot k})\right\]. Use 0\log 0=0. A
spectrum with u positive ions contributes u-1 free proportions. A
positive log profile on two or more scans contributes two endpoint
ordinates plus one dimension per interior strict decrease in log slope.
A single-scan support contributes one dimension and an absent profile
contributes zero. This is the dimension of the fitted face of the
log-concavity cone, conditional on support and knots. Searching over
their locations adds selection uncertainty. The working GIC uses
\lambda\_{\rm eff}=\kappa\log(p)\log\log(n). For a single-sample fit, p
is the PSF dictionary width and n is the scan count; for a joint fit,
p=n=\sum_s n_s. The temporal information factor \kappa equals one for
independent residuals. Backgrounds are estimated on a fixed basis and
remain unpenalized. The fitted noise parameters add a constant charge to
the reported information criterion for that dataset.

### Finding candidates in doublets and triplets

The count solver starts with a simultaneous NMF on small blocks of
samples, also called multiset MCR in chemometrics. With two samples we
fit the pair directly. With three or more we fit consecutive triplets.
Only the spectrum is shared. Each occurrence has its own area, mode and
log-concave profile. A component can occur in just one recording. If a
larger batch ends with an incomplete triplet, we add preceding samples
for context and retain proposals only for the remaining samples. Each
observation enters the final likelihood once.

For a block T, let Y_s^\* be the matrix of channel sums divided by
dispersion \phi_s, and B_s^\* its provisional background on the same
scale. We fit the background to quiet scans, successively excluding
positive excesses whose scaled Poisson deviance exceeds \log n_s. If
this leaves too few independent rows we downweight large positive
residuals instead. The window model is

M_s^\* = B_s^\*+\sum_k h\_{sk}p_k^\mathsf{T}, \qquad p_k\ge 0,\quad
\mathbf{1}^\mathsf{T}p_k=1 .

An h\_{sk} can be zero or log-concave on one interval. Within the window
the solver seeks to decrease

\sum\_{s\in T}D\_{\rm P}(Y_s^\*,M_s^\*)+ \lambda_T\sum\_{k\\ {\rm
active}} \left(\\p_k\\\_0-1+\sum\_{s\in T}d(h\_{sk})\right),

where D\_{\rm P} is Poisson deviance and d counts the fitted profile
degrees of freedom, with d(0)=0. For n scans per sample and b=\|T\|, the
starting penalty is `presetLambda("support", p = b*n, n = b*n)`. A
doublet uses 2n observations and a triplet uses 3n. The final fit uses
the requested criterion and the full batch size.

Within each 128-scan interval, include 28 scans of context on either
side. Smooth the positive Pearson residuals with weights (1,2,1)/4,
using a variance floor of one in dispersion-adjusted counts. Local
maxima of at least six nominate starting positions. Test them in
decreasing order, at least three scans apart within a round. A proposal
can move within 14 scans of its starting position. Two rounds of
proposals each include three alternating sweeps. Retain the component in
the interval containing the largest fitted apex in dispersion-adjusted
counts. Restore the original count scale before fitting on all channels.

Doublets and triplets require compatible count matrices, equal grid
lengths of at least nine scans, spacing within 10% of the first grid’s
median step and corresponding times within 14 steps of that grid. These
are initialisation checks. Final profiles use the original measured
times. Supplied designs, fits, weights, offsets or explicit solver
choices retain the individual start. Use
`control = list(triplets = FALSE)` to request it.

### Individual grouped PSF starts

For count batches with incompatible grids,
[`autoSelect::gselect()`](https://tomwenseleers.github.io/autoSelect/reference/gselect.html)
selects rows of a nonnegative identity-link regression on shifted copies
of the point spread function (PSF). Each row represents a candidate peak
in one sample. The regression uses up to q=32 channel sums by default.
With base price \lambda_s for the sample, the cost of adding a row is
(\sqrt{q/2}+\sqrt{\lambda_s})^2 for q\>1 and \lambda_s for one channel.
The background columns are compulsory.

If the PSF is narrower than a broad signal, a series of small fitted
peaks can take the place of the background. To check for this, fit the
background basis to the row totals and iteratively exclude positive
excesses with dispersion-scaled Poisson deviance above \log n_s. In the
remaining scans, compare the observed totals with the background from
the first grouped fit. If their median one-sided deviance also exceeds
\log n_s, repeat selection with a provisional channel-specific
background fitted on these quiet scans. Then refit all active
coefficients together. This changes the starting dictionary and can
increase its preliminary score. Subsequent rank decisions use the
original-channel objective.

### Single matrices and general likelihoods

For a single matrix or a general likelihood fit, the banded solver uses
a variance-matched Poisson working regression with compulsory background
terms. It updates the channel coefficients by adaptive ridge regression.
For an orthogonal coordinate with loss h(b-z)^2 and z\>0, adding a
b^2/b\_{\rm old}^2 gives the nonzero fixed-point equation b^2-zb+a/h=0.
The threshold hz^2=4a motivates setting a=\lambda/4 for this start.
Correlated predictors and unequal channel weights make this an
approximation. [Frommlet and Nuel
(2016)](https://doi.org/10.1371/journal.pone.0148620)

For the conditional NMF updates, dropping, fusing or adding factors
changes the objective by \Delta D+\lambda\_{\rm eff}\Delta d on the
original ions. Here d is the dimension given above. These comparisons
use the **full** dimension charge at every step. The preset uses the
prespecified search space throughout a fit. Replacing p by the number of
surviving factors would give a different criterion and change the price
paid for previously selected dimensions.

### Local support search after factor refinement

For two fitted count models evaluated on the same observations, let
D_0,D_1 be the original-channel quasi-deviances and d_0,d_1 their
dimensions. Deleting an occurrence improves GIC exactly when the
increase in deviance D_1-D_0 is smaller than \lambda\_{\rm
eff}(d_0-d_1). Deleting the last occurrence also saves the dimension of
its shared spectrum. The same comparison applies after refitting
overlapping compounds with their neighbours and the background included
in the mean.

A doublet or triplet fit includes a local search after the alternating
updates when both `penalty_search` and `refinement_sweeps` are omitted.
Use `control = list(penalty_search = FALSE)` to skip it, or
`penalty_search = TRUE` to include it for a different count start. In
each sample the screen compares a deletion with transferring the same
intensity to one overlapping spectrum or a convex combination of two.
For the two-spectrum proposal the mixing weight minimizes squared
distance to the candidate’s unit-sum spectrum. The screen uses four
times the fitted penalty to identify candidates. The solver then fits
hard log-concave recipient profiles on the affected scans and accepts a
move only if the original-ion GIC at the fitted penalty falls.

Let \delta_s denote the change in sample s’s deviance and profile
penalty after removing one occurrence and refitting its neighbours.
Removing the occurrences with \delta_s\<0 improves the criterion
individually. When every occurrence of a factor is eligible, removing
the entire factor also saves \lambda d_S, where d_S is the number of
positive spectral coefficients minus one for unit-sum normalization. The
complete deletion wins over removing just the individually beneficial
occurrences when \sum_s \max(\delta_s,0) \< \lambda d_S.

If an entire shared factor still qualifies for removal in the screen,
the solver refits its connected set of overlapping profiles. A shared
identity links its occurrences in different samples. Contributions from
compounds outside this set enter the offset. A bounded sequence of
higher-penalty proposals and ordinary-penalty refits stops when
consecutive rounds retain the same sample-by-compound support. The
fitted rank is the number of shared spectra with at least one surviving
occurrence.

A single compound can also have two fitted spectra in different samples.
For pairs with spectral cosine above 0.9 and overlapping aligned
half-height intervals, try each spectrum as the common identity.
Nonnegative regression initializes the transfer of intensity to that
spectrum and its neighbours. Two local alternating updates refit the
profiles and spectra on the original channels. The comparison includes
all profile tails, overlapping compounds and the background. The solver
keeps a shared identity only if the complete original-penalty GIC
improves.

With alignment enabled, the batch search first updates the drift maps
using shared peak apices. It fits the shift as a function of time with
log area as a covariate to allow for peak broadening, then maps each
sample to the reference. Shifts remain within `alignment_window`. The
observations stay on their original grids.

For a component seen in only one sample, the solver tries to explain its
signal using one or two nearby spectra seen in other samples. In the
same refit it frees the profiles of recurring components whose tails
overlap the candidate. If the single-sample spectrum has m_k positive
entries, removing it saves m_k-1 spectral parameters. The solver accepts
the replacement only when \Delta D + \lambda\\\Delta d\_{\rm profiles}
\< \lambda (m_k-1). Here D is the original-channel quasi-deviance, and
the change in profile dimension includes every profile affected by the
refit. A compound with distinctive ions can therefore remain in a single
sample. The search also tests whether a spectrum estimated in one run
improves the shared spectrum after refitting across the batch.

For one occurrence with fitted signal v\_{ij}=h_i p_j, let r\_{ij}
include all other fitted contributions and the background. At fixed
height, keeping scan i saves
g_i=\frac{2}{\phi_s}\sum_j\bigl\[Y\_{ij}\log(1+v\_{ij}/r\_{ij})-v\_{ij}\bigr\]
units of quasi-deviance. The best nonempty subinterval of its current
support maximises \sum\_{i=a}^b g_i. Subtracting the smallest preceding
prefix sum from each cumulative sum finds it in linear time. The solver
refits the log-concave profile on this interval and charges for any
change in shape dimension. It includes both discarded tails in the
comparison. Different samples can be processed in parallel.

For similar overlapping pairs the search can pool spectra across
disjoint sets of samples or reassign individual occurrences. A change to
a pair has to beat both the fitted model and a local refit with the
original assignment. If an assignment changes, the solver checks again
whether the weakest overlapping occurrence still contributes enough to
keep it. `fit$refinement$batch_moves` records accepted proposals by
type.

`control=list(refinement_sweeps=100L, penalty_search=TRUE)` requests
additional alternating sweeps followed by one proposal at four times the
original price. The stronger price can remove a split peak long enough
for its neighbour to absorb its signal. The count solver refits at the
original price and tests re-entry of sample occurrences. Every candidate
competes with the incumbent at that same original price. On long
refinements the default selective schedule checks all factors on the
first, every tenth and the final sweep. `fit$refinement` reports how
many factors were visited across the sweeps.

A factor missing from the initial dictionary can require a different PSF
initialization. Supply `control$alternative_X` to fit an additional
blind dictionary and compare the solutions using the observations. For
simultaneous conditional count fits, `alternative_X=TRUE` estimates a
PSF from total intensity pooled on a common time grid and transfers it
to each sample. For the local count search, factors whose half-height
intervals overlap in any sample form connected groups. The search tries
exchanging each group as a unit, scores all affected original scans and
ions including the tails, and retains improvements at the original
price. The final comparison includes both complete fits. The
general-family solver compares the complete fits using its likelihood
and degrees of freedom. These searches establish the best criterion
among the candidates examined. A fitted rank can still depend on which
dictionaries contain distinguishable spectra.

### Four-stage conditional count workflow

1.  **Find candidate profiles.** Fit local simultaneous models to pairs
    or triplets when possible. For individual starts use the grouped PSF
    regression or the single-sample log-concave fit. Estimate the
    original-channel coefficients by nonnegative least squares on
    overlapping profiles.
2.  **Align and group candidate spectra.** Reciprocal matches provide
    anchors for monotone time maps. Read candidate spectra from disk in
    order of decreasing purity. We start with background-adjusted
    spectra near each apex. With two samples, both apices may be mixed.
    We therefore make a second pass in the same order with spectra
    fitted over entire profiles. This supplies additional candidates
    without counting any observation twice. For a unit-length spectrum u
    form a matrix A of up to eight similar accepted spectra whose
    aligned intervals overlap. Add a direction if there are no
    neighbours or \min\_{w\ge0}\\u-Aw\\\_2^2\ge 1-0.98^2. A mixture of
    existing spectra can therefore explain a peak without increasing the
    rank. Re-estimate the corresponding profiles in each sample. A
    single sample uses the identity time map.
3.  **Alternate two conditional updates.** Visit components in
    decreasing total abundance. To update one profile, put all other
    components and background in the offset. Compute per-scan
    conditional count estimates, project their logarithms onto the
    concavity cone with information weights, optimize the amplitude, and
    compare with keeping or removing the old profile using original-ion
    J. A curve reaching a window boundary can expand. For fixed
    profiles, refit a common spectrum from all occurrences. Compare each
    ion with zero using the same penalty and transfer the spectrum’s
    normalization into the profiles. Update the background.
4.  **Check ambiguous overlaps.** Test proposed local support exchanges
    and joint refits against the same original-channel objective. The
    default allows 12 initial sweeps and up to two exchange rounds, with
    at most ten refit sweeps after an accepted exchange. Relative
    objective improvement below 10^{-3} ends a round. These bounded
    searches return a local solution. Supplied ground truth need not
    minimize a penalized criterion on one realization of noisy data.

For overlapping peaks, a spectrum observed in relatively few samples can
be proposed as a nonnegative combination of recurring spectra from the
same aligned retention interval. Each proposed template must also occur
in a sample where the putative mixture is absent. The solver refits the
contributing log-concave profiles and shared spectra on the original ion
counts. It tests both redistribution and retention of a residual
spectrum. Within a sample, profiles whose half-height intervals overlap
and whose spectra are nearly linearly dependent are also refitted
jointly. The fit compares keeping the locally redundant profiles with
dropping them. The fitted background and other compounds contribute to
the offset in each comparison. An exchange is accepted only when it
lowers the same deviance-plus-dimension penalty as the factor updates.
Library identities and known peak areas enter only at validation.

With the spectra fixed, profiles in different samples have separate
likelihood contributions. With profiles fixed, the spectral likelihood
and ion inclusion penalty separate by ion. Workers therefore update
different samples or ion columns while preserving the component order
within each. The spectral sweep transfers the unit-sum normalization
into each profile after all ions have finished. Accepting a merge
changes the offsets of its neighbours, so merge decisions remain
sequential.

For simulated data a truth-based comparison has a precise
interpretation. Write \mu^\star=E(Y) and fix dispersion and weights. The
expected difference in Poisson deviances between any fixed \mu and
\mu^\star is 2\sum\[\mu^\star\log(\mu^\star/\mu)+\mu-\mu^\star\]/\phi,
which is nonnegative. On a single noisy dataset this inequality need not
hold. Adding a dimension penalty can also favor a simpler approximation
in expectation. A true-profile initialization consequently provides a
reference value for this dataset. In a grouped Poisson regression,
starting the fitted mean at HS+BA gives the correct first Fisher
weights. The support penalty and the sample score can still move the
coefficients away from their generating values.

Use `objective.trace=TRUE` to record original-channel deviance, the two
dimension counts, rank, occurrences and J after each block. The values
in `conditional_objective` use the saturated model as the deviance
reference. The
[`GIC()`](https://tomwenseleers.github.io/logconNMF/reference/model_criteria.md)
extractor includes the data-dependent likelihood constant and estimated
noise dimensions. Comparisons on the same observations and noise
specification give the same objective differences.

### Convergence behaviour

The blind fit recovered **all 1,000 compounds and all 8,000 peaks**,
with median profile cosine **0.999994** and median absolute area error
**0.095%**. In a separate run, GIC decreased monotonically over 13
sweeps. The final value differed by **0.73%** from that of a fit started
from the true profiles and identities and refined for 13 sweeps. See the
[full chromatogram
benchmark](https://tomwenseleers.github.io/logconNMF/articles/benchmarks.html#convergence-behaviour).

When simulation profiles and shared identities are available,
`truth.profiles` starts a second fit from those profiles. Both starts
estimate spectra, amplitudes, shapes and background from the observed
counts. The signed percentage gap compares their endpoints at the same
original GIC. The unknown global minimum may be lower. In the diagnostic
plot returned by `plot(fit$gic_gap)`, the red dotted line marks the
truth-initialised endpoint.

``` r

library(logconNMF)
sim <- simulateGCMSSamples(samples = 2L, n = 240L, k = 8L, seed = 3L)
samples <- lapply(sim$samples, function(s)
  list(y = s$Y, time = s$time, sample_id = s$sample_id))
fit <- logconNMF(samples, family = quasipoisson("identity"), truth.profiles = sim)
true_rank <- sum(rowSums(sim$present) > 0)
data.frame(true_rank, estimated_rank=fit$rank, rank_exact=fit$rank == true_rank)
gicGap(fit)
plot(fit$gic_gap)
```

If the complete profile matrices H_s (including areas) and backgrounds
are fixed, estimating the shared spectrum matrix P is one conditional
regression problem. With fixed support, the Poisson Hessian for ion j is
\sum_s
H_s^\mathsf{T}\operatorname{diag}(y\_{sij}/(\phi_s\mu\_{sij}^2))H_s,
which is positive semidefinite. A numerical solver can take several
sweeps to solve that single block. Supplying only unit-area shapes also
leaves a separate amplitude to estimate for each sample and compound.

Tracing and the optional reference fit add computation. The published
full-chromatogram comparison times a single blind fit. [Benchmark
results](https://tomwenseleers.github.io/GCMSprime/articles/benchmarks.html).

Solver selection is automatic. Identity-link Poisson and quasi-Poisson
data with unit weights and exposure and zero observation offset use the
conditional count solver. It stores observations and initial
dictionaries by sample, aligns the candidates and compares spectra in
local time intervals. Profile updates use active support intervals.
Spectral updates pool observations across samples for each channel.
[Storage options](#working-storage) control how the solver obtains the
fitted means. Other noise families, non-unit weights or exposures,
nonzero offsets, and joint fits requesting
`control = list(cache = FALSE)` use the general solver. Its profile
update uses a local weighted least-squares approximation in log height
and checks each proposed step against the original likelihood.

## Rank selection in the general identity-link solver

For a fitted mean M_s in each sample, the general solver searches for
nonnegative channel loadings and nonnegative, log-concave profiles that
approximately minimize

\begin{aligned} \mathcal J &=
-2\sum_s\ell\_{\nu_s}(M_s;Y_s)+\kappa\lambda d\_{\mathrm{sel}},\\
d\_{\mathrm{sel}} &= d\_\nu + \begin{cases} mK, & \text{one sample},\\
(m-1)G+L, & \text{simultaneous samples}. \end{cases} \end{aligned}

Here m is the original channel count, K is the single-sample rank, G
counts shared spectra and L counts detected sample–component
occurrences. A normalized shared spectrum has m-1 free coordinates. Its
amplitude in each sample contributes one further coordinate, so G=L=K
gives (m-1)K+K=mK. This is a selection penalty on components and
occurrences. Profile shapes and smooth backgrounds have no separate
charge. The fit can use clustered channels for initialization. The
likelihood in the final comparison uses all original channels.

The weighted likelihood and quasi-Poisson score are defined below. The
optional working temporal adjustment multiplies the penalty by \kappa,
which equals one under independence. The default penalty
\lambda=\log(p)\log\log(n) uses the dictionary width and scan count for
one sample. For simultaneous fits, both preset inputs equal the total
scan count, p=n=\sum_s n_s. A numeric `lambda` uses the same units in
both modes. The reported criteria and simultaneous objective count
estimated noise parameters through d\_\nu. The single-sample `objective`
omits this additive constant for a fixed noise specification.

## Observation model and notation

Let Y=(y\_{ij})\in\mathbb R^{n\times m} contain ordered observations,
with scans or time points in rows and response channels in columns. Let
M=(\mu\_{ij}) be the nonnegative mean signal and \nu the shared noise
parameters. We use the weighted log likelihood

\ell\_\nu(M;Y)=\sum\_{i=1}^{n}\sum\_{j=1}^{m}
w\_{ij}\ell\_\nu(y\_{ij};\mu\_{ij}),\qquad w\_{ij}\geq0.

For quasipoisson, \ell\_\nu denotes the scaled Poisson quasi-likelihood
kernel defined in the [noise-model section](#noise-models). We apply
observation weights once. Each of the eight identity-link families has
its own mean-variance relation and likelihood derivatives. We evaluate
the final fit on the original observation scale.

Throughout, n is the number of original observations, m the original
channel count and p the number of candidate PSF columns. B is a
nonnegative low-dimensional background basis, A\geq0 its coefficients,
and O known additive signal. The notation matches the [GCMSprime
mathematical
basis](https://tomwenseleers.github.io/GCMSprime/articles/algorithm.html),
which develops the chromatographic interpretation of these models.

## Convolution and PSF estimation

### Deconvolution based on a known peak shape

Let C\in\mathbb R\_+^{p\times m} be a spike-amplitude matrix and g a
known point spread function (PSF), or peak shape function. The
fixed-kernel mean model is

M=X(g)C+BA+O,\qquad C,A\geq0.

For a constant kernel, X(g)\_{ir}=g\_{i-r}, with the specified centering
and boundary convention. A nonzero row calls a candidate peak using
information from every response channel. The grouped L_0 selection
target is

\begin{aligned} s(C)&=\\C\\\_{2,0}
=\sum\_{r=1}^{p}\mathbf1\\\\C\_{r\cdot}\\\_2\>0\\,\\ \mathcal G(C,A;g)
&=-2\ell\_\nu\\X(g)C+BA+O;Y\\+\lambda_g s(C). \end{aligned}

Here \lambda_g is the total row-selection charge. This is the target for
**best subset of groups selection (BSGS)**, where a group consists of
all channel coefficients at one candidate position. Independent
selection instead uses \sum\_{rj}\mathbf1\\C\_{rj}\ne0\\. Background
terms are compulsory and unpenalized in the coefficient updates.

[`autoSelect::gselect()`](https://tomwenseleers.github.io/autoSelect/)
supplies the grouped regression for individual count starts in a batch
and for
[`sparseDeco()`](https://tomwenseleers.github.io/logconNMF/reference/sparseDeco.md)
and
[`blindDeco()`](https://tomwenseleers.github.io/logconNMF/reference/blindDeco.md).
Harmonised penalty presets support unified `ic = "prediction"` (minimax
predictive risk \lambda = 2 + \log p) and `ic = "support"`
(FWER-calibrated \chi^2_1 quantile q\_{\chi^2_1}(1-\alpha/p) at nominal
\alpha = 0.05), alongside classic GIC \lambda\_{\rm IC}=\log p\\\log\log
n, AIC (2), BIC (\log n), EBIC, and MBIC. The high-dimensional GIC scale
follows [Fan & Tang (2013)](https://doi.org/10.1111/rssb.12001). The
grouped candidate fit supplies an initial support. The final
[rank-selection criterion](#rank-selection) has an explicit
original-channel compound charge.

The sparse pulse-train formulation was inspired by [de Rooi & Eilers
(2011)](https://doi.org/10.1016/j.aca.2011.05.030). Our extensions add
the information-criterion regularization preset, grouped selection
approximating BSGS, and Poisson or overdispersed Poisson observation
models. With estimated quasipoisson dispersion, the corresponding target
is quasi-GIC, using the same row-support penalty and a scaled
quasi-likelihood.

### Relation to convolutive NMF

[Cichocki et al.](https://doi.org/10.1002/9780470747278) write
convolutive NMF (CNMF) as

Y=\sum\_{\ell=0}^{L-1}A\_\ell Z^{(\ell)}+E,

where Z^{(\ell)} shifts a nonnegative source matrix along its ordered
coordinate and A\_\ell\geq0 is a lag-specific basis matrix. The
constant-PSF model above has the exact transposed representation

\\X(g)C\\^{\mathsf T} =\sum\_\ell (g\_\ell I_m)(C^{\mathsf T})^{(\ell)}.

It is therefore a constrained CNMF with A\_\ell=g\_\ell I_m: all
channels share one scalar kernel and there is no lag-dependent channel
mixing. If the spike-amplitude matrix is further factorized as C=ZP,
where P contains component spectra, then

\\X(g)ZP\\^{\mathsf T} =\sum\_\ell \underbrace{(g\_\ell P^{\mathsf
T})}\_{A\_\ell} (Z^{\mathsf T})^{(\ell)}.

Thus blind constant-PSF estimation is a highly constrained,
lag-separable convolutive-NMF problem as well as a sparse multichannel
blind-deconvolution problem. This classification does not extend
indiscriminately to every stage: calibration from isolated standards
estimates a kernel without an NMF; smoothly time-varying PSFs are
shift-variant and only locally convolutional; and the final
factorization estimates independent component- and sample-specific
log-concave profiles rather than shifted copies of one kernel. Here
**CNMF** is reserved for *convolutive NMF*.

### Calibration with isolated peaks

For a local isolated standard peak, write

\mu\_{ij}=b\_{ij}+o\_{ij}+h_i s_j, \qquad h_i\>0,\quad s_j\geq0,\quad
D^2\log h\leq0.

A low-quantile spline estimates background. Signal-to-noise, separation
and profile geometry identify informative peak windows. A native
constrained log-profile update fits each window on the original
observation scale. Normalize its profile, align by centroid, and
resample onto the sample’s median scan interval. A high quantile of
fitted profile support widths supplies the common support when
`control$L` is omitted. `control$L` fixes an odd length.

**Algorithm P1 — standard PSF calibration**

1.  Resolve the shared noise parameters, weights and additive offsets.
    Optionally aggregate channels; carry the corresponding sum-model
    parameters.
2.  Estimate a lower-quantile background and detect informative isolated
    peaks.
3.  For each retained local window, initialize s_j from positive
    integrated signal and h from its positive total trace projected to
    log concavity.
4.  Update \eta=\log h under D^2\eta\leq0, using the likelihood score
    and positive working curvature. Backtrack against the original
    likelihood.
5.  Set h\leftarrow h/\sum_i h_i, align its centroid, and place it on
    the common lag grid. Infer support from fitted peak mass or use the
    supplied length.
6.  Interpolate the calibrated log kernels at the requested PSF anchor
    positions, normalize and construct the nonnegative sparse
    convolution design.

### Alternating blind estimation

For a fixed channel spike train c_j, convolution is linear in the
kernel:

X(g)c_j=T(c_j)g,

where T(c_j) contains shifted copies of the spike train. This gives a
second nonnegative GLM. Blind estimation
([`blindDeco()`](https://tomwenseleers.github.io/logconNMF/reference/blindDeco.md))
therefore alternates **two conditional fits**:
[`sparseDeco()`](https://tomwenseleers.github.io/logconNMF/reference/sparseDeco.md)
(via
[`autoSelect::gselect()`](https://tomwenseleers.github.io/autoSelect/reference/gselect.html))
estimates spike trains and background given the current kernel, and
[`estimateKernel()`](https://tomwenseleers.github.io/logconNMF/reference/estimateKernel.md)
estimates the kernel given those spike trains via native damped
nonnegative IRLS. They form an alternating block-coordinate procedure
for the joint sparse-likelihood target

\mathcal G(C,A,g) =-2\ell\_\nu\\X(g)C+BA+O;Y\\+\lambda_g s(C),

under nonnegativity and a normalized, log-concave kernel. Complete
spike/background reconstructions are compared using the requested IC,
including median-pedestal trimming and damped geometric over-relaxation
candidates to accelerate escape from overly broad starting PSFs.

The PSF fit’s ridge center is the current kernel. The implementation
normalizes each informative channel’s spike train for conditioning and
rescales the prior center consistently. Positive starts retain kernel
tails. Its default kernel update keeps alternating lag positions as
compulsory terms; the remaining positions use adaptive selection. A
log-concave smoother and centroid alignment produce the kernel proposal,
which is normalized to unit sum.

Completed proposals are compared after re-estimating their spike trains
and backgrounds. A full-tail proposal and a pedestal-removed proposal
can both be considered. The returned checkpoint is the synchronized
spike/background fit with the lowest requested criterion among these
completed candidates.

Both fits use the same observation model and resolved noise parameters.
For fixed-dispersion quasipoisson counts, weighting the Poisson log
likelihood by 1/\phi gives the same mean-dependent quasi-likelihood.
This allows the native Poisson backend to retain the calibrated noise
scale. The other families use their corresponding likelihoods. The
kernel updates and completed checkpoint comparisons approximate the
joint selection problem.

**Algorithm P2 — blind constant-PSF estimation**

1.  Set g^{(0)} to the supplied/calibrated kernel, or a normalized
    Gaussian on the requested lag grid. Resolve shared noise parameters
    once in
    [`estimatePSF()`](https://tomwenseleers.github.io/logconNMF/reference/estimatePSF.md).
2.  For t=0,\ldots,T-1:
    1.  Construct X(g^{(t)}). Fit \[X(g^{(t)}),B\] to Y, with compulsory
        background and the chosen sparse/grouped GLM preset.
    2.  Store this spike/background fit and its criterion.
    3.  For every informative channel, construct T(c_j) and fit its
        kernel using background plus known signal as offset, the current
        kernel as ridge center, and the same observation weights/noise
        model.
    4.  Smooth, recenter and normalize the channel kernels; combine
        informative channel estimates. Construct the optional
        concentrated alternative.
    5.  Refit spike/background models for the competing proposals and
        select the better completed candidate.
    6.  Stop if \\g^{(t+1)}-g^{(t)}\\\_1/\\g^{(t)}\\\_1\<\epsilon.
3.  Synchronize the last kernel with a spike/background refit. Return
    the best scored checkpoint, its sparse design and its selection
    trace.

`control$maxiter` bounds this loop and `control$tol` is \epsilon.
`method="auto"` runs P1 followed by P2; `"standard"` runs P1 and
`"blind"` runs P2. A supplied kernel with `maxiter=0L` constructs its
design directly.

### Smoothly time-varying kernels

With `nwindows>1L`, run local estimation in overlapping windows centered
at \tau_1\<\cdots\<\tau_R. Use a common lag grid and interpolate
adjacent log kernels:

\eta_t=(1-a)\log g_r+a\log g\_{r+1},\quad a=u^2(3-2u),\quad
u=\frac{t-\tau_r}{\tau\_{r+1}-\tau_r}, \qquad
g_t=\frac{\exp\eta_t}{\sum\_\ell\exp\eta\_{t\ell}}.

A convex combination of concave log profiles is concave; normalization
changes only its intercept. The smoothstep weights give zero
interpolation slope at anchor joins. Each design column uses its
position’s kernel, is projected to contiguous log-concave support, and
is normalized after boundary truncation. The measured observations stay
on their scan grid; kernels are indexed in scans.

**Algorithm P3 — windowed PSF estimation**

1.  Choose evenly spaced sample anchor positions and overlapping local
    windows.
2.  Run P1/P2 for each anchor, retaining a common lag grid and its
    diagnostics.
3.  Interpolate log kernels using the weights above, with endpoint
    continuation.
4.  Place each local kernel at its candidate impulse position, truncate
    at the observation boundary, enforce log concavity and normalize the
    column.
5.  Return sparse X, anchor kernels, times, widths and convergence
    diagnostics.

These PSFs describe a common response at each position. The
factorization below subsequently estimates component-specific shapes.

## Single-sample model and rank criterion

For scans i, channels j and compounds r,

\mu\_{ij}=\sum\_{r=1}^K H\_{ir}S\_{rj}+(BA)\_{ij}+O\_{ij},\qquad
H,S,A\geq0.

The columns of H have unit sum, contiguous support and \Delta^2\log
H\_{\cdot r}\leq0. Spectra S therefore have the interpretation of
discrete integrated channel intensities. The objective is

J(H,S,A,K)=-2\ell\_\nu(HS+BA+O;Y)+\lambda_RK, \qquad
\lambda_R=m\kappa\lambda\_{\rm IC}.

Here m is the original channel count, \nu contains pooled noise
parameters and \kappa=1 for independent observations. The GIC preset
uses \lambda\_{\rm IC}=\log p\\\log\log n, resolved from the original
PSF design and observation count. For numeric `lambda` equal to c in
[`logconNMF()`](https://tomwenseleers.github.io/logconNMF/reference/logconNMF.md),
the compound charge is \lambda_R=m\kappa c. The single-sample solver
[`splogconNMF()`](https://tomwenseleers.github.io/logconNMF/reference/splogconNMF.md)
accepts the total compound charge before temporal adjustment.

Dividing by the original channel count gives the equivalent criterion

J/m=-2\ell\_\nu/m+\kappa\lambda\_{\rm IC}K.

Thus each compound contributes one rank-selection unit on the
average-channel likelihood scale. Background coefficients and profile
complexity receive no additional penalty under this compound-count
convention. Channel aggregation retains the original m in \lambda_R;
changing the number of outcome groups does not redefine the compound
penalty.

### Reported information criteria

Let d\_\nu count estimated shared noise parameters. The reported IC
methods use the selection complexity d\_{\rm sel}=mK+d\_\nu:

\operatorname{IC}=-2\ell\_\nu +\kappa\lambda\_{\rm IC}(mK+d\_\nu).

For a fit using the matching IC preset, this equals
J+\kappa\lambda\_{\rm IC}d\_\nu. The extra term is constant when
comparing ranks with the same noise specification. Known noise
parameters add no selection count. The reported count implements the
compound-selection convention; it leaves profile ordinates and smooth
background coefficients unpenalized.
[`logLik()`](https://rdrr.io/r/stats/logLik.html),
[`AIC()`](https://rdrr.io/r/stats/AIC.html),
[`BIC()`](https://rdrr.io/r/stats/AIC.html),
[`GIC()`](https://tomwenseleers.github.io/logconNMF/reference/model_criteria.md),
[`EBIC()`](https://tomwenseleers.github.io/logconNMF/reference/model_criteria.md)
and
[`MBIC()`](https://tomwenseleers.github.io/logconNMF/reference/model_criteria.md)
use the fitted likelihood and this count. Quasipoisson returns the
corresponding quasi-information criteria through the same method names.

### Log-concave component-specific profiles

On a regular grid, the shape constraint is H\_{ir}^2\geq
H\_{i-1,r}H\_{i+1,r} at interior positive ordinates. On an irregular
grid, successive slopes of \log H\_{\cdot r} in actual time must be
nonincreasing. Each component has contiguous support. This accommodates
Gaussian, exponentially modified Gaussian (EMG), bi-exponential
fluorescence transients, and asymmetric triangular or shark-fin-shaped
chromatographic profiles. Gaussian and exponential kernels are
log-concave, and convolution preserves log-concavity by Prékopa’s
theorem ([Saumard & Wellner, 2014](https://doi.org/10.1214/14-SS107));
likewise a bi-exponential transient h(u)=e^{-u/\tau_d}-e^{-u/\tau_r}
(u\>0,\\\tau_d\>\tau_r\>0) satisfies (\log h)''(u)=-\Delta^2 e^{-\Delta
u}/(1-e^{-\Delta u})^2\<0 for \Delta=\tau_r^{-1}-\tau_d^{-1}\>0 (see the
[two-photon calcium
imaging](https://tomwenseleers.github.io/logconNMF/articles/calcium-imaging.md)
and
[HPLC-DAD](https://tomwenseleers.github.io/logconNMF/articles/hplc-dad.md)
applications).

Log-concavity implies unimodality and supplies additional control over
the rising and falling slopes. It provides stronger shape information
than the unimodality constraints commonly used in MCR-ALS ([de Juan,
Jaumot & Tauler, 2014](https://doi.org/10.1039/C4AY00571F)). Estimating
each profile separately allows compound- and concentration-dependent
broadening and tailing around the common PSF-based initialization.

## Generalized matrix factorization

The broad statistical setting is **generalized matrix factorization
(GMF)**: an exponential-family mean is linked to a low-rank product,
optionally with observed covariate effects and offsets. See [Kidziński
et al. (2022)](https://www.jmlr.org/papers/v23/20-1104.html) and
[Castiglione et
al. (2026)](https://doi.org/10.1093/biostatistics/kxag010). For example,
the latter mean-model structure is

g(\mu)=X\_{\rm row}B\_{\rm row}^{\top} +B\_{\rm col}X\_{\rm
col}^{\top}+UV^{\top}+O.

Our model uses the identity link, U=H, V^{\top}=S, and X\_{\rm row}=B,
B\_{\rm row}^{\top}=A for the smooth background; the column-covariate
term is omitted. It adds nonnegativity, unit-area log-concave profiles
and a penalized-likelihood rank criterion, yielding a sparse log-concave
nonnegative GMF with automatic rank selection. For general
unconstrained, sparse, or nonnegative exponential-family matrix, tensor
and reduced-rank factorizations without log-concave profile constraints,
see the companion packages
[autoGMF](https://tomwenseleers.github.io/autoGMF/),
[autoGTF](https://tomwenseleers.github.io/autoGTF/) and
[autoGRRR](https://tomwenseleers.github.io/autoGRRR/).

## Deviance matrix factorization and Bregman NMF

[`logconNMF()`](https://tomwenseleers.github.io/logconNMF/reference/logconNMF.md)
fits a **rank-penalized, nonnegative deviance matrix factorization with
log-concave profiles**. It belongs to the deviance-based framework of
[Wang & Carvalho (2023)](https://doi.org/10.1214/23-EJS2174), using an
identity link for the additive mean \mu=HS+BA+O. The loss also connects
directly to [NMF with Bregman
divergences](https://doi.org/10.3390/s23167229).

For a regular exponential-dispersion model with fixed noise parameters,

\ell(y;\vartheta,\phi)=\frac{y\vartheta-b(\vartheta)}{\phi}+c(y,\phi),
\qquad \mu=b'(\vartheta),

let \Psi=b^\* be the convex conjugate of b. Its Bregman divergence is

D\_\Psi(y,\mu)=\Psi(y)-\Psi(\mu)-\Psi'(\mu)(y-\mu).

Since \Psi'(\mu)=\vartheta(\mu) and
\Psi(\mu)=\mu\vartheta(\mu)-b\\\vartheta(\mu)\\, substitution gives

\begin{aligned} D\_\Psi(y,\mu)
&=y\vartheta(y)-b\\\vartheta(y)\\-y\vartheta(\mu)+b\\\vartheta(\mu)\\,\\
2\\\ell(y;y,\phi)-\ell(y;\mu,\phi)\\ &=\frac{2}{\phi}D\_\Psi(y,\mu).
\end{aligned}

Here the likelihood on the second line is written in mean coordinates.
Boundary observations use the corresponding limits. Thus, conditional on
the noise parameters, fitting is equivalent to minimizing

2\sum\_{ij}\frac{w\_{ij}}{\phi}D\_\Psi(y\_{ij},(HS+BA+O)\_{ij})
+\lambda_RK

under the nonnegativity, profile-normalization and log-concavity
constraints. The saturated likelihood contributes a constant in these
conditional model comparisons. The corresponding divergences include:

| Noise model | Generator \Psi(u) | Half unit deviance D\_\Psi(y,\mu) |
|:---|:---|:---|
| Gaussian | u^2/2 | (y-\mu)^2/2 |
| Poisson | u\log u-u | y\log(y/\mu)-y+\mu |
| Gamma, uncensored y\>0 | -\log u | y/\mu-\log(y/\mu)-1 |
| NB2, fixed shape \theta | u\log u-(u+\theta)\log(u+\theta) | y\log(y/\mu)-(y+\theta)\log\\(y+\theta)/(\mu+\theta)\\ |

For NB2, \phi=1 and the shape \theta enters the generator. Gaussian,
Poisson and Gamma therefore give squared-error, generalized KL and
Itakura–Saito NMF losses. Quasipoisson gives the KL kernel scaled by its
dispersion. Censored Gamma and the mean-dependent-shape extensions use
their full likelihood kernels described below; estimated noise
parameters are compared using the full likelihood as well.

## Smooth background and flexible noise models

The additive background BA uses a nonnegative, low-dimensional B-spline
basis, or a constant basis for a short window. Its coefficients are
compulsory and unpenalized. Conditional background updates retain the
fitted component signal in the offset and use the specified observation
likelihood. For chromatograms the basis should vary much more slowly
than an individual peak. A lower-quantile background fit initializes
isolated-peak calibration.

### Eight identity-link signal models

| Noise model | Variance | Negative log-likelihood score in the mean |
|:---|:---|:---|
| Gaussian | \phi | (\mu-y)/\phi |
| Poisson | \mu | 1-y/\mu |
| Quasipoisson | \phi\mu | (1-y/\mu)/\phi |
| NB2 | \mu+\mu^2/\theta | \theta(\mu-y)/\\\mu(\mu+\theta)\\ |
| Gamma | \phi\mu^2 | (\mu-y)/(\phi\mu^2) |
| NB1 | \phi\mu | \\\psi(a)-\psi(a+y)+\log\phi\\/(\phi-1), a=\mu/(\phi-1) |
| Common-scale Gamma | b_0\mu | \\\psi(\mu/b_0)+\log b_0-\log y\\/b_0 |
| Inverse Gaussian | \phi\mu^3 | (\mu-y)/(\phi\mu^3) |

The NB1, common-scale Gamma, and censored Gamma models use the exact
distributions documented in
[`signal_families`](https://tomwenseleers.github.io/logconNMF/reference/signal_families.md).
NB2 also accepts family constructors from
[`autoSelect::select_nb()`](https://tomwenseleers.github.io/autoSelect/reference/select_nb.html),
[`autoCluster::cluster_nb()`](https://tomwenseleers.github.io/autoCluster/reference/cluster_nb.html),
[`mgcv::nb()`](https://rdrr.io/pkg/mgcv/man/negbin.html), and
[`MASS::negative.binomial()`](https://rdrr.io/pkg/MASS/man/negative.binomial.html).
Their observed positive curvatures are differences of trigamma functions
for NB1 and \psi_1(\mu/b_0)/b_0^2 for common-scale Gamma. The latter is
convex in the mean; the NB1 curvature is nonnegative because trigamma
decreases on the positive real line. At \phi=1, NB1 uses its Poisson
limit. The Gamma scores in the table apply to positive, uncensored
observations; zero observations use the censoring likelihood below.
Gaussian variance is \sigma^2=\phi; common-scale Gamma uses b_0 for its
shared scale.

Poisson, NB1 and NB2 require integer counts. Quasipoisson accepts
nonnegative continuous intensities; Gaussian observations may also be
negative, while the modeled component signal remains nonnegative. Gamma
observations below the detection threshold are represented by zero.

[`logconNMF()`](https://tomwenseleers.github.io/logconNMF/reference/logconNMF.md)
defaults to `poisson("identity")` for count-data factorization.
[`estimatePSF()`](https://tomwenseleers.github.io/logconNMF/reference/estimatePSF.md)
defaults to `quasipoisson("identity")`. For GC/MS electron-multiplier
intensities, GCMSprime uses the latter as its workflow default and
reuses the estimated noise specification during PSF estimation and
factorization.

### Quasipoisson and estimated overdispersion

Poisson ion arrivals combined with random electron-multiplier gain
motivate an overdispersed counting model. For independent identically
distributed gains G_a, independent of N,

Y=\sum\_{a=1}^{N}G_a,\quad N\sim\operatorname{Poisson}(\Lambda),\qquad
\operatorname{E}(Y)=\Lambda\operatorname{E}(G),\quad
\operatorname{Var}(Y)=\Lambda\operatorname{E}(G^2).

The variance-to-mean ratio depends on gain and intensity units. A
quasipoisson working model retains this proportional variance structure;
electronics and digitization can add further variation. See [Ipsen
(2015)](https://doi.org/10.1021/ac503554u) for the physical measurement
model.

With a resolved common dispersion \widehat\phi, the implemented scaled
kernel is

\ell_Q(M;Y)=\frac{1}{\widehat\phi}\sum\_{ij}w\_{ij}
\\y\_{ij}\log\mu\_{ij}-\mu\_{ij}-\log\Gamma(y\_{ij}+1)\\.

The final term is constant for fixed observations and scale. It
therefore gives the same model comparisons as the mean-dependent
quasi-likelihood in GCMSprime. Equivalently, write

\begin{aligned} D_P(Y,M)&=2\sum\_{ij}w\_{ij}
\\y\_{ij}\log(y\_{ij}/\mu\_{ij})-y\_{ij}+\mu\_{ij}\\,\\
J_Q&=D_P(Y,M)/\widehat\phi+\lambda_RK+\text{constant}. \end{aligned}

Use 0\log(0/\mu)=0. Thus the same original-channel rank charge applies
to GIC and quasi-GIC; the estimated dispersion scales the fit term.
[`logLik()`](https://rdrr.io/r/stats/logLik.html) marks the quasipoisson
kernel with `quasi=TRUE`, and the regular IC method names return
quasi-information criteria.

### Pooled noise calibration

Noise parameters are shared across channels. With `dispersion=NULL`, the
marginal variance or scale is estimated from fourth- and eighth-order
temporal differences in quieter regions of a smoothed pilot signal.
Supplying a positive dispersion fixes it. NB2 similarly supports a fixed
positive `theta`, automatic pooled initialization with `theta=NULL`, or
a negative starting value that enables subsequent likelihood-improving
shape updates. Poisson and NB2 have GLM scale dispersion one; NB2
overdispersion is represented by \theta.

Candidate rank or grouping moves are compared using the same resolved
noise parameters, observation weights, offsets and numerical penalty. An
enabled NB2 shape update is a separate likelihood-improving step; the
next candidate comparison uses that updated common shape. This keeps
each acceptance test on a common noise scale. The [temporal-variation
section](#temporal-variation) details the marginal variance and optional
correlation adjustment.

### Censored Gamma intensities

Recorded zeros may represent intensities below a detection limit d,
whose contribution is \log P(Y\<d;\mu). Positive observations contribute
their ordinary density. For standard Gamma, set a=1/\phi, z=d/(\phi\mu);
its negative log-CDF derivative is

g(\mu)=\frac{z^a e^{-z}}{\Gamma(a)P(a,z)\mu}.

For common-scale Gamma, z=d/b_0 stays fixed and a=\mu/b_0 changes. The
convergent incomplete-Gamma series

P(a,z)=\frac{e^{-z}z^a}{\Gamma(a+1)}
\left\\1+\sum\_{k\geq1}\frac{z^k}{(a+1)\cdots(a+k)}\right\\

provides its shape derivative when z is small. The general branch uses
the Gamma CDF and a numerical shape derivative. Both branches are
checked against the actual censored likelihood. The default detection
limit is 0.5 intensity units and can be changed through
`control$censor`.

## Local quadratic updates

For a coefficient b\geq0, keep the rest of the signal in an offset r_i
and write \mu_i=r_i+x_i b. With negative log-likelihood score g_i and
positive working curvature I_i, propose

b^+=\max\left\\0,b-\frac{\sum_i w_i x_i g_i} {\sum_i w_i x_i^2
I_i}\right\\.

Actual-loss backtracking and a zero-boundary check complete each scalar
solve. The Poisson branch uses a faster bracketed likelihood solve. Its
score \sum_iw_ix_i(1-y_i/\mu_i) is monotone, and its nonnegative root is
bounded above by \sum_iw_iy_i/\sum_iw_ix_i. Channels are independent
conditional on the profiles, allowing deterministic OpenMP parallelism.

Local profile updates use the original observation likelihood. For
\eta_i=\log h_i, \mu\_{ij}=r\_{ij}+h_i s_j, the chain-rule score and
working information are

g\_{\eta,i}=h_i\sum_jw\_{ij}s_jg\_{\mu,ij},\qquad
I\_{\eta,i}=h_i^2\sum_jw\_{ij}s_j^2I\_{\mu,ij}.

The working target is \eta_i-g\_{\eta,i}/I\_{\eta,i}, with tiny
stabilization where the information vanishes. This quadratic
approximation updates the **log profile parameters**; the observed
intensities remain on their original scale and acceptance uses their
actual likelihood.

A smooth concave log profile can be written as

\eta(t)=a+bt-\frac12\sum_j c_j \\(t-u_j)\_+^2-(t-v_j)\_+^2\\,\qquad
c_j\geq0,

where the intervals \[u_j,v_j) partition the local time window. Its
second derivative is -\sum_jc_j\mathbf1\_{\[u_j,v_j)}(t)\leq0, giving
hard log-concavity. The intercept and slope are unrestricted, and a
small nonnegative quadratic solve estimates the curvature coefficients.
For more detailed local adjustments, piecewise-linear log-profile
increments preserve the existing fine-scale curvature; a
concave-envelope projection removes numerical constraint residuals.
Backtracking between feasible log profiles preserves concavity and
accepts only likelihood improvements.

The scaled active-set quadratic solver uses Cholesky factorizations for
positive-definite active subproblems. Extended-precision residuals
provide iterative corrections through the same factor. Conditioning and
residual checks trigger a rank-revealing QR fallback when needed. The
quadratic objective and shape constraints define the numerical
subproblem.

For a piecewise-linear log profile on q knots, each row of the
interpolation matrix has at most two nonzero entries, so its weighted
Gram matrix G = C^\mathsf{T} W C is symmetric tridiagonal. The native
C++17 profile solver (`logconcave_profile.cpp`) solves each active-set
system directly via an exact O(q) tridiagonal \mathrm{LDL}^\top
factorization with sparse slope-constraint products, avoiding both dense
arithmetic and general sparse symbolic factorization. Successive scoring
steps initialize the inequality solver at its preceding feasible
solution and use a common KKT tolerance.

For a fixed component spectrum, a zero loading makes that channel’s
contribution constant in the profile update. Native workspaces pack the
positive-loading channels into contiguous row-major arrays and evaluate
inline zero-skipping Poisson/quasi-Poisson change and derivative kernels
(with thread-safe C++17 digamma/trigamma evaluations for NB1/NB2 and
hoisted background step vectors B\Delta a during line search). Spectral
updates and complete model comparisons still use every original channel.

Small joint conditional Poisson spectral and background refits use
observed-curvature Newton steps. Successive steps continue the
constrained active set, reuse fixed gradient scales and exploit sparse
weighted products for localized profiles. Conditional likelihood
backtracking verifies each step, with boundary checks and a KKT
tolerance controlling convergence.

The spectra act as covariates in each local profile update: Y\_{\mathcal
W}^{T}=S\_{\mathcal B}^{T}H\_{\mathcal W,\mathcal B}^{T} +R\_{\mathcal
W}^{T}. The current profiles and spectra provide the starts. Fine
refinement uses the constrained log-profile quadratic directly, with no
extra shrinkage toward zero or toward the initial PSF. Profile
normalization transfers its scale into the corresponding spectrum. Every
local block covers the full support of every component whose spectrum is
updated.

Fusion starts with spectral compatibility and profile overlap.
Broad-anchor and contained-tail proposals are refined only within the
affected windows; other compounds remain in an offset. The full
original-channel criterion decides whether each proposed rank change is
retained. A final conservative pass can reunite broad profiles with
complementary ion sets when their profile cosine is at least 0.95.
Neighbouring modes are guarded during its local refit.
`control=list(profile_cycles=0L)` disables the main shape-refinement
stage; `control=list(profile_fusion=FALSE)` disables the final
conservative pass.

A contained fragment can have a different profile from its broad parent
while carrying almost the same spectrum. The final contained-fragment
search therefore uses spectral cosine at least 0.97, at least 99% of the
fragment’s profile mass within the parent’s 1%-height interval, and a
fragment area no larger than 15% of the parent’s area. The parent FWHM
must exceed four times the representative PSF FWHM. A parent-profile
start and a log-concave combined-profile start are both tried. Each
candidate and an unmerged control receive six local joint-refinement
cycles, with four profile scoring steps per cycle. The complete
original-channel criterion chooses between them. This prevents
refinement gains alone from being attributed to a reduction in rank.

### Complete the fit on the original ion channels

The final pass checks conditional deletions, fusions of overlapping
profiles, and PSF candidates suggested by the original-channel
residuals. Nearly proportional profiles can be considered even when
neither is a broad peak. Candidate construction uses matrix products and
performs no refitting. Accepted proposals use native local likelihood
fits with all other compounds and the fitted background held in the
offset.

For J=-2\ell\_\nu+\lambda_RK, let \Delta
D=-2\\\ell\_\nu(M';Y)-\ell\_\nu(M;Y)\\. A deletion has change \Delta
J=\Delta D-\lambda_R, a fusion of r factors has \Delta J=\Delta
D-\lambda_R(r-1), and an addition has \Delta J=\Delta D+\lambda_R. The
complete original-channel criterion must improve. Noise parameters,
offsets, weights and the numerical compound penalty stay fixed. Cached
deletion scores need updating only for profiles whose temporal supports
overlap the deleted factor.

The pass uses bounded scan windows to screen missed peaks, then refines
the accepted profiles locally under hard log concavity. The same
procedure is available for every supported noise family; working-score
screening proposes candidates and each family’s likelihood decides
acceptance. The returned `fit$cleanup` records the moves and full
objective change. `control=list(original_cleanup=FALSE)` skips this
pass.

## Fusion, aggregation and rank selection

For an individual matrix the estimated PSF supplies candidate shapes.
Grouped sparse deconvolution, fusion of spectrally similar overlapping
components under log-concavity, and local likelihood refinement jointly
select a parsimonious factorization rank. This yields a data-driven
estimate of the underlying number of components. Its distinctive feature
is the integration of these operations with an explicit noise-aware
compound-count objective.

1.  Obtain a variance-matched grouped deconvolution start, retaining the
    spline background as compulsory unpenalized terms.
2.  Compare normalized spectra by Jensen–Shannon information loss.
    Propose fusions when their elution profiles overlap and their
    combined profile can be made log-concave. Clustering itself performs
    no regression fits.
3.  Refine each proposal locally, holding all outside contributions
    fixed. Overlapping spectra and the candidate profile can adjust
    together.
4.  Accept a rank change when
    -2\\\ell\_\nu(M';Y)-\ell\_\nu(M;Y)\\+\lambda_R(K'-K)\leq0.
5.  Update broad profiles, smooth background coefficients and spectra,
    followed by final boundary checks and rank pruning.

Algebraic fusion uses a least concave majorant of the log profile,
followed by normalization. Local likelihood updates impose hard
concavity constraints in their quadratic solves. Every complete accepted
stage decreases the actual criterion, within numerical tolerance.
`history` and `ledger_error` make this property directly checkable.

With `precluster=32L`, the initial workflow uses at most 32 aggregated
outcome groups. Size factors `colSums(pmax(Y,0))` account for different
total ion intensities. \lambda_R retains the original channel count, and
final refinement and rank checks return to every original channel.
Poisson sums remain Poisson; common-dispersion quasipoisson sums retain
their mean-variance relationship. Independent Gaussian variances add.
Independent NB1 variables sharing \pi=1/\phi, with \phi\>1, are closed
under sums, because their probability-generating functions multiply as

\prod_j\left\\\frac{\pi}{1-(1-\pi)t}\right\\^{\mu_j/(\phi-1)}
=\left\\\frac{\pi}{1-(1-\pi)t}\right\\^{\sum_j\mu_j/(\phi-1)}.

The same property holds for common-scale Gamma latent signals, through
\prod_j(1+b_0t)^{-\mu_j/b_0}=(1+b_0t)^{-\sum_j\mu_j/b_0}. Standard NB2
and Gamma use moment matching in the reduced problem. For channel
intensity fractions r_j within a group G,

\theta_G=\theta/\sum\_{j\in G}r_j^2,\qquad \phi_G=\phi\sum\_{j\in
G}r_j^2,

respectively. These match the aggregate variance under the working
channel proportions. Censoring or different channel weights also give
working aggregate approximations; final scoring uses the original
responses and their specified model.

## Temporal variation

High-order differences suppress the slowly varying mean. With
a_k=(-1)^k{r\choose k} and stationary covariance c_h,

\frac{\operatorname{Var}(\Delta^r e)}{{2r\choose r}}
=c_0+2\sum\_{h=1}^r(-1)^h \frac{{2r\choose r+h}}{{2r\choose r}}c_h.

The identity follows by expanding the variance and using \sum_k a_k
a\_{k+h}=(-1)^h{2r\choose r+h}. With lag-one covariance this reduces to
c_0-2r c_1/(r+1). Fourth and eighth differences estimate the marginal
variance and lag-one covariance. The optional penalty multiplier
\kappa=1+2\widehat\rho_1 approximates the local information loss for
smooth directions, while the marginal scale stays in the component
likelihood. This is a scalar working covariance adjustment.
Composite-likelihood theory relates the broader correction to
\operatorname{tr}(JH^{-1}), where H is sensitivity and J is score
covariance (Varin, Reid & Firth, 2011).

## Single-sample algorithm

Let \mathcal L=-\ell\_\nu(M;Y). Resolve the pooled noise parameters \nu
and information multiplier \kappa before rank comparisons. The default
initializer uses a positive smoothed mean \widetilde\mu and
variance-matched Poisson working weights

w^{\rm pilot}\_{ij}=w\_{ij}\\
\frac{\widetilde\mu\_{ij}}{\operatorname{Var}(Y\_{ij}\mid\widetilde\mu\_{ij},\nu)}.

For the general identity-link solver this pilot uses grouped nonnegative
banded adaptive-ridge IRLS (or
[`autoSelect::gselect()`](https://tomwenseleers.github.io/autoSelect/reference/gselect.html)
when `initial_solver = list(solver = "autoSelect")` is requested) on the
PSF design with compulsory background, using the unadjusted
\lambda\_{\rm IC}. The starting search and original-channel polish use
J_0=-2\ell\_\nu+m\lambda\_{\rm IC}K. This permissive initialization
preserves candidates while the profiles are refined. Final rank
comparisons use J=-2\ell\_\nu+m\kappa\lambda\_{\rm IC}K. When \kappa=1,
the two criteria coincide. A supplied `start` with profiles, spectra and
optional background coefficients bypasses screening. The working Poisson
fit initializes the factorization; complete rank decisions use J with
the specified observation model.

**Algorithm N1 — sparse log-concave NMF with rank selection**

1.  Normalize candidate PSF columns. Resolve the noise scale, optional
    lag-one information adjustment, weights, offsets and background
    basis.
2.  If preclustering is requested:
    1.  Form size-adjusted outcome groups and sum their
        observations/offsets.
    2.  Construct the corresponding exact or moment-matched aggregate
        noise model.
    3.  Initialize and fuse components in that reduced space, retaining
        the original channel count in m\lambda\_{\rm IC}.
    4.  Lift loadings/background with group intensity fractions; return
        to every original channel for likelihood refinement.
3.  Otherwise obtain the variance-matched grouped deconvolution start
    directly. Normalize each profile and transfer its scale into its
    loadings.
4.  Run the bounded local refinement stages:
    1.  Hold other components and background fixed in a local offset.
        Update each spectrum by nonnegative scalar likelihood solves,
        including zero-boundary checks; update each concave log profile
        with the quadratic subroutine below.
    2.  Update nonnegative background coefficients conditionally on the
        component signal. Preserve the specified family likelihood.
    3.  Generate spectral/overlap-compatible fusion candidates
        algebraically, starting with stronger components. Refine only
        the affected scan windows.
    4.  Accept whole initialization candidates only if their complete
        J_0 decreases within numerical tolerance. Check conditional
        deletions and zero spectra.
    5.  If NB2 shape updating is enabled, propose bounded steps in
        \log\theta and backtrack until the original likelihood improves.
5.  On all original channels, run fine constrained profile/spectrum
    updates, conditional deletions, compatible fusions and
    residual-supported additions. Polish the accepted profiles again and
    revisit retained narrow-fragment candidates under J_0.
6.  Restore the requested information multiplier and evaluate the
    resulting initialization under J. Test contained fragments of broad
    components against equally refined unmerged local controls. Accept
    only complete original-channel improvements under this fixed final
    criterion.
7.  For nearly coincident modes, screen left-, right- and two-sided
    width restarts. Compatible Poisson/quasi-Poisson fits use the
    existing aggregated channels for this proposal screen; other cases
    use the original channels. Expand promising spectra using their
    current within-group proportions. Refine each candidate and an
    unperturbed control on all original channels, retaining a restart
    only when its complete J improves on both the current fit and the
    refined control. Reuse a control score for an identical local block
    only while the current fit is unchanged; invalidate it after a move.
8.  Return temporally ordered H,S, background, family/noise parameters,
    likelihood, rank criterion, stage acceptance ledger and timings.

`profile_cycles`, `fusion_passes` and the other stage controls bound the
work; local solvers also stop when their score/step change is
sufficiently small. The final restart pass is enabled by default when
`profile_cycles>0` and can be disabled with
`control=list(profile_restarts=FALSE)`.

For a profile h with mode a, define
T\_{l,r}(i)=a+\frac{i-a}{l\\\mathbf1\\i\<a\\+r\\\mathbf1\\i\geq a\\},
\qquad h_i'=\frac{\exp\\\eta(T\_{l,r}(i))\\}
{\sum_t\exp\\\eta(T\_{l,r}(t))\\},\quad\eta=\log h. The three starts use
(l,r)=(2,1),(1,2),(2,2), with piecewise-linear interpolation of \eta.
Concave slopes remain nonincreasing on each side, and their change from
nonnegative to nonpositive at the mode preserves log concavity across
the join. Candidate pairs have mode separation at most one quarter of
both FWHMs. Let P\in\\0,1\\^{m\times g} be the existing channel-group
assignment. For Poisson/quasi-Poisson with scalar dispersion and
likelihood weight and a zero offset, preliminary screening uses Y_a=YP,
S_a=SP and M_a=MP. Under the working independence model, summed counts
preserve the Poisson mean and the quasi-Poisson relationship
\operatorname{Var}(Y_a)=\phi M_a. No new clustering is needed.

For a promising candidate, expand each grouped spectral coefficient
using the entry model’s within-group ion proportions. Refine this
candidate and a separate unperturbed control on the **original
observations**. The final polish allows eight block cycles after
aggregated screening, or sixteen for the full-channel route, with local
convergence stopping earlier when appropriate. The control receives one
additional cycle. Noise, weights, offsets, background and component
count remain fixed, and acceptance requires

\ell\_\nu(Y;M\_{candidate})\>
\max\\\ell\_\nu(Y;M\_{entry}),\ell\_\nu(Y;M\_{control})\\.

Thus \Delta J=-2\Delta\ell\_\nu\<0 for an accepted restart. Aggregation
accelerates proposals; it does not replace the original-data objective
and need not choose the same local optimum as full-channel screening.
Other families, channel-specific scales, nonscalar observation weights
or nonzero offsets retain full-channel screening.

The cache stores only scalar control scores, not fitted mean matrices,
and is cleared after every accepted move. The `profile_starts` audit
records input component indices, starts, screening and original-data
changes, channel count, polish budget, cache hits/misses and time. Stage
timers measure elapsed work without forcing garbage collection between
nested fits; automatic R garbage collection remains active.

The initialization ledger records its unadjusted criterion. When the
final information multiplier differs from one, the final ledger begins
at the completed initialization and uses the fixed adjusted criterion
throughout. The noise scale remains on its marginal variance scale. The
reduced-space search supplies an initializer; final rank checks use
every original channel.

**Subroutine Q — local likelihood and shape update**

1.  Subtract the focus component from the current mean to obtain the
    fixed offset.
2.  Compute mean-scale likelihood scores and positive working
    information.
3.  For a loading b, propose a nonnegative scalar scoring step or use
    the bracketed Poisson root. For a profile, set \eta=\log h, apply
    the chain-rule scores and solve a weighted quadratic under
    nonincreasing slopes.
4.  Halve the step until the original likelihood improves and
    constraints hold. A convex combination of feasible log profiles
    remains concave.
5.  Normalize the profile, transfer its scale to loadings, and update
    only the affected mean block. Outside-window observations are
    unchanged.

For a rank change \Delta K, acceptance is based on

\Delta J=2(\mathcal L\_{\rm new}-\mathcal L\_{\rm old})+\lambda_R\Delta
K.

Because outside-window means are unchanged, their likelihood
contributions cancel exactly. Local computation therefore gives the
complete objective difference without rescoring unaffected observations.

## Simultaneous model on original scan grids

After suppressing backgrounds, exposures and offsets, the multisample
mean can be written M_s=Q_sP, where P is shared exactly and Q_s is
sample-specific. This is simultaneous NMF in the terminology of [Badea
(2008)](https://psb.stanford.edu/psb-online/proceedings/psb08/badea.pdf),
[Cichocki et al.](https://doi.org/10.1002/9780470747278) and [Lee et
al. (2012)](https://doi.org/10.1371/journal.pone.0048238).

For sample s, let u=w_s(t) be its monotone alignment map. Native bin
edges t\_{si-1/2},t\_{si+1/2} define

\Delta u\_{si}=w_s(t\_{si+1/2})-w_s(t\_{si-1/2}),\qquad
J\_{si}=\frac{\Delta u\_{si}}{\Delta t\_{si}}.

With known exposure e\_{si}\>0, the mean model is

\mu\_{sij}=e\_{si}\left\\J\_{si}\sum_g a\_{sg}h\_{sg}(u\_{si})p\_{gj}
+(B_sA_s)\_{ij}\right\\+o\_{sij}.

Spectra satisfy p\_{gj}\geq0 and \sum_j p\_{gj}=1. In the general
likelihood solver the aligned profiles obey

h\_{sg}\geq0,\quad \sum_i\Delta u\_{si}h\_{sg}(u\_{si})=1,\quad
\frac{\log h\_{sg,i+1}-\log h\_{sg,i}}{u\_{s,i+1}-u\_{si}} \text{ is
nonincreasing}.

In the [conditional count solver](#conditional-count-objective), the
log-concavity constraint applies to the native profile
J\_{si}h\_{sg}(u\_{si}) as a function of t\_{si}. The bin-width
adjustment preserves the integral. A nonlinear warp need not preserve
log-concavity on both time scales. The observations stay on their
original grids in both solvers.

For the general identity-link solver the rank-selection objective is

\mathcal J=-2\sum_s\ell\_{\nu_s}(M_s;Y_s) +\kappa\lambda\_{\rm
IC}\\(m-1)G+L+d\_\nu\\.

Here G is the number of common spectra and L the number of detected
sample-compound occurrences. A unit-sum spectrum contributes m-1 free
spectral coordinates and each occurrence contributes an amplitude.
d\_\nu=\sum_s d\_{\nu_s} counts estimated sample-specific noise
parameters, each shared across that sample’s channels. Profile and
baseline complexity are unpenalized shape-constrained nuisance terms in
this rank criterion. The weighted likelihood of each sample follows the
observation-model definition above, so observation weights are included
once.

For temporal-correlation adjustment, \kappa is the largest resolved
sample information factor. Quasipoisson uses each sample’s frozen,
scaled Poisson kernel. The same
[`logLik()`](https://rdrr.io/r/stats/logLik.html),
[`AIC()`](https://rdrr.io/r/stats/AIC.html),
[`BIC()`](https://rdrr.io/r/stats/AIC.html),
[`GIC()`](https://tomwenseleers.github.io/logconNMF/reference/model_criteria.md),
[`EBIC()`](https://tomwenseleers.github.io/logconNMF/reference/model_criteria.md)
and
[`MBIC()`](https://tomwenseleers.github.io/logconNMF/reference/model_criteria.md)
interfaces apply.

For one sample, G=L=K, so

(m-1)G+L+d\_\nu=mK+d\_\nu.

At a common preset value and information factor, the simultaneous score
therefore reduces to the single-sample reported IC. Both select compound
count without an extra penalty on profile complexity or background
dimension.

### Penalty scale for single and simultaneous fits

| Interface | IC-name `lambda` | Numeric `lambda=c` |
|:---|:---|:---|
| [`logconNMF()`](https://tomwenseleers.github.io/logconNMF/reference/logconNMF.md) on one matrix | m\kappa\lambda\_{\rm IC} per compound | m\kappa c per compound |
| [`logconNMF()`](https://tomwenseleers.github.io/logconNMF/reference/logconNMF.md) on a sample list | \kappa\lambda\_{\rm IC} per selection degree of freedom | \kappa c per selection degree of freedom |

The simultaneous selection count is (m-1)G+L+d\_\nu. A compound observed
in one sample contributes m-1 spectral coordinates and one amplitude, so
its charge matches that of a single-sample component. The single-sample
solver
[`splogconNMF()`](https://tomwenseleers.github.io/logconNMF/reference/splogconNMF.md)
accepts a numeric total compound charge c; enter c/m in
[`logconNMF()`](https://tomwenseleers.github.io/logconNMF/reference/logconNMF.md)
to reproduce that charge. Estimated noise parameters add a constant
selection count when their specification is fixed. Single-sample presets
use their original n,p; simultaneous presets use n\_\*=p\_\*=\sum_s n_s.

## Alignment and local updates

1.  Start from doublets or triplets for compatible counts and individual
    fits otherwise. The default uses up to 32 channel groups and returns
    to every original channel.
2.  Match high-confidence spectra to a reference sample. Use the
    1%-height peak start plus half the narrow-peak width as the timing
    anchor.
3.  Fit a robust low-dimensional drift spline, with log area ratio as a
    nuisance term for concentration-related anchor motion. Retain its
    drift component and enforce positive slope.
4.  For count data, [project spectra on the local
    dictionary](#conditional-count-objective). For the general
    likelihood solver, group spectra by timing and profile overlap in
    area order, with at most one occurrence per sample per group.
5.  Update local concave log profiles, pool spectral scores over
    samples, and update each smooth background. Backtrack against the
    original likelihood.
6.  Retain a grouped fit when its complete penalized objective improves.
    Return temporally ordered consensus spectra and sample-specific
    areas.

For a common spectral coefficient p\_{gj}, with design value
x\_{sgi}=e\_{si}J\_{si}a\_{sg}h\_{sg}(u\_{si}), the pooled
negative-log-likelihood score and positive working information are

U\_{gj}=\sum\_{si:g\in s}w\_{sij}x\_{sgi}g\_{\mu,sij},\qquad
I\_{gj}=\sum\_{si:g\in s}w\_{sij}x\_{sgi}^{2}I\_{\mu,sij}.

A nonnegative scoring step is followed by full-likelihood backtracking.
Renormalizing a spectrum transfers its scale into the occurrence
amplitudes and preserves the fitted signal. Profile updates use the
corresponding chain-rule score in log coordinates and linear slope
constraints on the fitting grid.

The native spectral kernel evaluates each cell’s likelihood derivatives
once and pools them over the sparse profiles in one pass parallelized
across channels. Cached peak geometry avoids rescanning every profile
after each algebraic merge. Shared row-wise weights and offsets retain
one vector throughout the simultaneous fit, with channel-specific
matrices used when required.

The eight [signal
families](https://tomwenseleers.github.io/logconNMF/reference/splogconNMF.md)
are Gaussian, Poisson, quasi-Poisson, NB2, NB1, censored Gamma,
common-scale Gamma and inverse Gaussian. Dispersion parameters are
resolved from the original channels and frozen for group comparisons.
NB2 additionally supports likelihood-improving shape updates when
initialized with a negative `theta`.

## Simultaneous algorithm for the general likelihood solver

For simultaneous models use n\_\*=p\_\*=\sum_s n_s in the IC preset, and
the largest sample information multiplier as \kappa. Noise parameters
are shared across channels within each sample. The joint rank count is
(m-1)G+L+d\_\nu, reducing to mK+d\_\nu when one sample has G=L=K. Common
unit-sum spectra contribute m-1 coordinates each; each observed
sample-compound occurrence contributes one amplitude.

If \sum_i\Delta u\_{si}h\_{sg}(u\_{si})=1, then

\sum_i\Delta t\_{si}J\_{si}h\_{sg}(u\_{si}) =\sum_i\Delta
u\_{si}h\_{sg}(u\_{si})=1.

Thus an occurrence amplitude represents integrated intensity in the
chosen time unit, before its known exposure is applied.
[`sampleNMF()`](https://tomwenseleers.github.io/logconNMF/reference/logconNMF.md)
also returns unit-sum original-grid profiles and their compatible
discrete loadings.

**Algorithm N2 — simultaneous multisample log-concave NMF**

1.  Fit samples independently by N1, or read supplied fitted factors.
    Persist observations and factor checkpoints sample by sample.
2.  Match high-confidence spectra to a reference. Obtain
    onset-plus-half-width anchors and fit a robust monotone drift map,
    accounting for log area ratio as a nuisance predictor of anchor
    motion. Retain the drift component.
3.  Map each original bin’s edges to aligned time. Compute \Delta u,J,
    initialize log-concave profiles there, normalize by \Delta u, and
    put their scale into occurrence amplitudes. Initialize each
    occurrence with its own spectrum.
4.  Perform `initial_cycles` of local profile, pooled spectrum and
    background updates; retain this ungrouped-spectrum reference
    checkpoint.
5.  For up to `rounds` grouping rounds:
    1.  Restrict spectrum comparisons to nearby aligned time bins.
        Compare cosine or Hellinger distance, with at most one
        occurrence per sample per group.
    2.  Check area-ordered log-concave-ridge compatibility. Pool
        compatible spectra by occurrence area. Keep profiles fixed
        during this algebraic grouping.
    3.  Run up to `cycles` joint local-update cycles: constrained sample
        profiles; batched, pooled spectral scores; nonnegative sample
        backgrounds; optional NB2 shape updates. Backtrack each update
        on original-channel likelihood.
    4.  Stop grouping when a subsequent round makes no new joins.
6.  Compare the complete grouped/refined candidate against the reference
    checkpoint using the joint criterion. Retain the lower-criterion
    model.
7.  Compact consensus IDs in temporal order. Return shared spectra,
    sample factors, alignment, diagnostics and an area table with
    missing occurrences `NA`.

Clustering constructs a complete candidate before joint refinement. The
final comparison includes every original channel and all detected
occurrences.

### Area-ordered ridge compatibility

Put matched profiles on a small comparison grid for geometry only;
observed signals remain on their native grids. Order profiles by total
area and allow bounded local alignment. Their thresholded level sets
must overlap and support a common log-concave ridge across the area
ordering. This screens concentration- dependent broadening and tailing
before sharing a spectrum. The subsequent original-data likelihood
decides whether the combined proposal is retained.

### Streaming and parallel computation

Each pooled PSF window uses the same starting calibration and a local
subset of scans. The window fits can run independently.
[`estimatePSF()`](https://tomwenseleers.github.io/logconNMF/reference/estimatePSF.md)
uses one worker by default. To fit four windows at a time with eight
logical cores, set `ncores = 8L` and `control = list(workers = 4L)`. The
code assembles the estimates in retention-time order before
interpolating the kernel for each scan.

Profile updates can run concurrently over samples. Spectral updates
assign each channel to one thread, which visits the samples in a fixed
order. A proposed merger uses the same candidate spectrum in all
participating samples. Its acceptance depends on the total criterion
change across the original observations.

### Working storage

The count solver stores the observations by sample and keeps active
profile intervals, spectral coefficients and sparse background bases in
memory. For N=\sum_s n_s scans and m channels the observations, fitted
means and fitted background require 24Nm bytes in double precision. The
default `options(logconNMF.storage = "auto")` compares this figure with
60% of available memory before joint refinement.

- **Cache.** If the three arrays fit this allowance, write the fitted
  means and background to temporary files. On 64-bit Windows, memory
  mapping allows the operating system to keep frequently used pages in
  RAM. The solver reuses the saved observations through a read-only
  mapping.
- **Recompute.** Otherwise reconstruct B_s A_s and H_s P for the current
  block. The same profile, spectral and local rank updates operate on
  those predictions. A local refit includes the contributions from all
  unchanged neighbours as a fixed offset.

Inspect `fit$storage$mode` after fitting. To select a mode explicitly,
set `options(logconNMF.storage = "cache")` or `"recompute"`. A positive
`logconNMF.memory_MiB` can lower the detected budget. If the system
estimate is unavailable, the default budget is 4 GiB. Shared factors,
alignment maps, area tables, workers and exports also use memory.

With `options(logconNMF.map = FALSE)` or if mapping is unavailable, the
solver reads and writes explicit blocks. A spectral update with B bytes
of workspace handles up to \max(1,\lfloor B/(24N)\rfloor) channels at a
time. At least one sample fits in each profile block. See [the package
help](https://tomwenseleers.github.io/logconNMF/reference/logconNMF.md)
for the workspace options.

## Methodological foundations and implementation

Sparse pulse-train regression builds on de Rooi & Eilers. The individual
conditional start,
[`sparseDeco()`](https://tomwenseleers.github.io/logconNMF/reference/sparseDeco.md)
and
[`blindDeco()`](https://tomwenseleers.github.io/logconNMF/reference/blindDeco.md)
use
[`autoSelect::gselect()`](https://tomwenseleers.github.io/autoSelect/reference/gselect.html).
Eilers’ work motivates positive shape-constrained profiles. Generalised
and deviance matrix factorization provide the likelihood framework.
Bregman and size-adjusted Poisson clustering
([`autoCluster::gcluster()`](https://tomwenseleers.github.io/autoCluster/reference/gcluster.html))
supply spectral and channel geometries.

The likelihood-based hard shape solves, complete original-channel rank
moves, windowed kernel checkpoints and simultaneous
normalization/acceptance rules above describe the logconNMF algorithms.
The simultaneous criterion counts shared spectra and sample-specific
amplitudes explicitly. The general references establish the underlying
frameworks; the objectives and pseudocode here specify their adaptation
to these constrained signal models.

## Parallel disk-backed updates in the general identity-link solver

With common spectra P fixed, sample-specific factors are conditionally
independent. The simultaneous criterion is

J=-2\sum_s\ell_s(Y_s;\mu_s) +\lambda\\(m-1)G+L+d\_{\mathrm{noise}}\\,

where G is the number of shared compounds and L the number of detected
sample-compound occurrences. Profile and background updates leave this
rank charge fixed. They can therefore run concurrently over samples,
with each accepted update decreasing its own contribution to the full
criterion. Pooled spectral gradients and information are computed per
sample and summed in acquisition order. The shared spectral step is
accepted against the full original-channel likelihood.

A common channel map has a one-hot membership matrix
A\in\\0,1\\^{m\times q}, giving aggregated observations \bar Y_s=Y_sA
and spectra \bar P=PA. The map is learned once from summed time-bin
counts or supplied as a saved
[`channelGroups()`](https://tomwenseleers.github.io/logconNMF/reference/channelGroups.md)
object. Only this map-learning step uses a common time grid. The fitting
grids, bin exposures and sparse PSF matrices X_s remain sample specific.

Before matching, Poisson and common-scale quasipoisson observations with
shared scan weights use channel sums for profile proposals and all
original channels for acceptance. In the general solver, once spectra
are shared, all families use the native kernel of
[`fitLogConcaveProfile()`](https://tomwenseleers.github.io/logconNMF/reference/fitLogConcaveProfile.md)
on the original observations. For the focal component, the background
and overlapping neighbours form a fixed offset. A weighted projection of
the log rate onto the cone of nonincreasing slopes gives a scoring
direction on the aligned scan grid. A line search checks the resulting
mean against the family’s original-scale likelihood. The local window
extends two nominal narrow-peak FWHMs past each end of the initial
support and stays fixed across sweeps. Channels with zero focal loading
contribute a constant to this conditional objective and can be skipped.
Spectral, background and likelihood passes read at most 32 original
channels per block through a native binary-matrix reader. Thus
aggregation accelerates the initial proposal and matching steps while
the target criterion continues to use the original observations.

The general identity-link solver uses the following order.

1.  Learn or load the common channel map.
2.  Fit independent samples concurrently, each with its own sparse PSF.
3.  Estimate alignment and build the common spectral candidate graph.
4.  With spectra fixed, update profiles and backgrounds independently
    across samples; calculate pooled spectral contributions
    concurrently.
5.  Reduce contributions in sample order and update the shared spectra.
6.  Group compatible occurrences, refreshing only graph edges incident
    to a merged root. Distances and ordering of unaffected proposals are
    retained.
7.  Accept the complete candidate using the original-channel penalized
    objective and return full spectra, original-grid profiles and
    integrated areas.

`ncores` is a total logical-CPU budget; its automatic value for a sample
list is the detected logical core count. With W concurrent sample
workers, each receives \lfloor\texttt{ncores}/W\rfloor native threads.
BLAS runs with one thread during batch fitting and its caller setting is
restored afterwards. Only the assigned sample and compact factors are
sent to each worker; the complete observation cache is never serialized
to every worker.

During algebraic grouping, sparse profiles and aligned time vectors are
read once per sample into a transient geometry cache; this cache
contains no observations. Only merged roots need their occurrence groups
and area-weighted anchor centers updated. Rejected edges are skipped
when removed from the ordered queue, preserving the same greedy merge
order. Ridge integrals use the lower-area profile’s support and
bracketing zero grid points: all omitted trapezoidal contributions are
exactly zero. These changes reduce repeated file reads and work on
unrelated time points without changing spectral distances, compatibility
thresholds or original-channel acceptance criteria.

The general solver reads original-ion blocks from the sample store. It
reads aggregated observations as needed by default. Passing
`control=list(cache=TRUE)` to the general solver allows aggregation and
worker caches when repeated reads would otherwise dominate the fit.

For a count observation the working negative log-likelihood is
L(y,\mu)=\\\mu-y\log\mu+\log\Gamma(y+1)\\/\phi, with \phi=1 for Poisson
noise. Gradients and Fisher information use (1-y/\mu)/\phi and
1/(\phi\mu), without evaluating the data-only normalizer. Absolute
likelihoods include that constant and local likelihood differences use
the same stable difference kernel. A spectrum gradient pass also
supplies the baseline likelihood for its acceptance check. Scaled
spectra are reused within each local profile pass. These execution
details leave the original-channel objective and acceptance thresholds
intact.

Within coupled refinement, conditional Poisson backgrounds first check
the existing scaled KKT residual. Initialization and standalone
conditional refits retain their original Newton-update sequence. For
fixed peak means the background Hessian is
B^\mathsf{T}\operatorname{diag}(v_i y_i/\mu_i^2)B\succeq0, where v_i
includes observation weights and inverse dispersion. A stationary
nonnegative start therefore needs no further Newton solve. Nonstationary
starts retain the same constrained updates and convergence tolerance.
Noise-update passes are omitted when no sample has an iteratively
estimated NB2 shape.

Use `options(logconNMF.scratch = path)` to choose an existing directory
for temporary files. The solver removes these on exit. Keep the sample
store to reload fitted profiles and export results. A separate
`max.memory` setting in the banded solver estimates the Gram and factor
workspace for an individual PSF fit. If that estimate exceeds the
budget, the solver switches to matrix-free conjugate gradients.

The likelihood distributions follow the R
[Gamma](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/GammaDist.html)
and
[negative-binomial](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/NegBinomial.html)
parameterisations. The compound-count criterion, local log-concave
fusion and their integration with grouped PSF regression using
`autoSelect` were developed for this package.

## References

Badea, L. (2008). [Extracting gene expression profiles common to colon
and pancreatic adenocarcinoma using simultaneous nonnegative matrix
factorization.](https://psb.stanford.edu/psb-online/proceedings/psb08/badea.pdf)

Banerjee, A. et al. (2005). [Clustering with Bregman
divergences.](https://jmlr.org/papers/v6/banerjee05b.html)

Castiglione, C., Segers, A., Clement, L. & Risso, D. (2026). [Stochastic
gradient descent estimation of generalized matrix factorization models
with application to single-cell RNA sequencing
data.](https://doi.org/10.1093/biostatistics/kxag010)

Cichocki, A., Zdunek, R., Phan, A. H. & Amari, S.-I. (2009).
[*Nonnegative Matrix and Tensor Factorizations: Applications to
Exploratory Multi-way Data Analysis and Blind Source
Separation*.](https://doi.org/10.1002/9780470747278)

de Juan, A., Jaumot, J. & Tauler, R. (2014). [Multivariate curve
resolution (MCR). Solving the mixture analysis
problem.](https://doi.org/10.1039/C4AY00571F)

de Rooi, J. & Eilers, P. (2011). [Deconvolution of pulse trains with the
L0 penalty.](https://doi.org/10.1016/j.aca.2011.05.030)

Eilers, P. H. C. (2005). [Unimodal
smoothing.](https://doi.org/10.1002/cem.935)

Fan, Y. & Tang, C. Y. (2013). [Tuning parameter selection in high
dimensional penalized likelihood.](https://doi.org/10.1111/rssb.12001)

Ipsen, A. (2015). [Derivation from first principles of the statistical
distribution of the mass peak intensities of MS
data.](https://doi.org/10.1021/ac503554u)

Kidziński, Ł., Hui, F. K. C., Warton, D. I. & Hastie, T. J. (2022).
[Generalized matrix factorization: efficient algorithms for fitting
generalized linear latent variable models to large data
arrays.](https://www.jmlr.org/papers/v23/20-1104.html)

Lee, C. M. et al. (2012). [Simultaneous non-negative matrix
factorization for multiple large scale gene expression datasets in
toxicology.](https://doi.org/10.1371/journal.pone.0048238)

Lee, D. D. & Seung, H. S. (2000). [Algorithms for non-negative matrix
factorization.](https://proceedings.neurips.cc/paper_files/paper/2000/file/f9d1152547c0bde01830b7e8bd60024c-Paper.pdf)

Li, X. & Tyagi, A. (2023). [Block-active ADMM to minimize NMF with
Bregman divergences.](https://doi.org/10.3390/s23167229)

Saumard, A. & Wellner, J. A. (2014). [Log-concavity and strong
log-concavity: a review.](https://doi.org/10.1214/14-SS107)

Varin, C., Reid, N. & Firth, D. (2011). [An overview of composite
likelihood
methods.](https://www3.stat.sinica.edu.tw/statistica/oldpdf/A21n11.pdf)

Wang, L. & Carvalho, L. E. (2023). [Deviance matrix
factorization.](https://doi.org/10.1214/23-EJS2174)

Witten, D. M. (2011). [Classification and clustering of sequencing data
using a Poisson model.](https://doi.org/10.1214/11-AOAS493)
