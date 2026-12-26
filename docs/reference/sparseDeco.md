# Sparse deconvolution with a fixed PSF via L0-penalised GLMs

Estimates the *latent*, un-blurred single or multichannel spike train
\\a\\ from an observed signal \\y\\ under the convolution model \$\$y =
X(g)\\a + \varepsilon,\$\$ where \\X(g)\\ is a Toeplitz design matrix
holding shifted copies of a known point-spread function \\g\\ (PSF) and
errors follow an identity-link exponential-family noise model (Gaussian,
Poisson, quasi-Poisson, negative binomial, Gamma, or inverse Gaussian).
Best-subset or best-subset-of-groups selection is solved via
[`gselect`](https://tomwenseleers.github.io/autoSelect/reference/gselect.html).

## Usage

``` r
sparseDeco(
  y,
  family = poisson(identity),
  kernel = NULL,
  kernelfunc = function(x) convKernel("gaussian", L = length(x), params = list(sigma =
    6), perc = 0),
  L = if (!is.null(kernel)) length(kernel) else 51,
  X = NULL,
  baseline = NULL,
  nknots = max(4L, floor(nrow(as.matrix(y))/500)),
  IC = "gic",
  grouped = TRUE,
  control.solver = NULL,
  offset = NULL,
  ic = NULL,
  alpha = 0.05,
  ...
)
```

## Arguments

- y:

  Numeric vector or matrix; the observed (blurred) signal.

- family:

  Identity-link GLM [family](https://rdrr.io/r/stats/family.html) object
  (or \[signal_families\]).

- kernel:

  Fixed PSF vector in forward time order, or \`NULL\` with \`L\` and
  \`kernelfunc\`.

- kernelfunc:

  Generator returning a length-\`L\` PSF when \`kernel\` is \`NULL\`.

- L:

  Desired kernel length when \`kernel\` is \`NULL\`.

- X:

  Optional sparse or dense design matrix overriding \`convMatrix()\`.

- baseline:

  Optional baseline basis: \`NULL\`, \`"intercept"\`, or \`"bspline"\`.

- nknots:

  Number of B-spline basis functions when \`baseline = "bspline"\`.

- IC:

  Information criterion (\`"gic"\`, \`"prediction"\`, \`"support"\`,
  \`"aic"\`, \`"bic"\`, \`"ebic"\`, \`"mbic"\`) or numeric per-df
  penalty.

- grouped:

  Logical; perform grouped best-subset selection across channels when
  \`y\` is multichannel (default \`TRUE\`).

- control.solver:

  Optional legacy solver control list (accepted for backward
  compatibility; \`tol\` is forwarded to \[autoSelect::gselect()\]).

- offset:

  Optional known additive offset (scalar, vector, or \`n x m\` matrix).

- ic:

  Optional unified alias for \`IC\` (\`"prediction"\`, \`"support"\`,
  etc.).

- alpha:

  Nominal FWER level in \`(0, 1)\` when \`ic = "support"\` (default
  \`0.05\`).

- ...:

  Additional controls forwarded to \[autoSelect::gselect()\] (such as
  \`weights\`, \`dispersion\`, \`ncores\`, \`tol\`).

## Value

A list with \`coef_spikes\`, \`coef_baseline\`, \`fitted_values\`,
\`fitted_baseline\`, \`deviance\`, \`X_spikes\`, \`X_baseline\`,
\`offset\`, and \`fit\` (supporting \`logLik()\`, \`GIC()\`, \`EBIC()\`,
\`MBIC()\`, \`AIC()\`, \`BIC()\`, \`coef()\`, and \`nobs()\`).

## See also

\[estimateKernel()\], \[blindDeco()\], \[convMatrix()\],
\[convKernel()\]

## Examples

``` r
library(logconNMF)
## ------------------------------------------------------------------------
## 1  Simulate a blurred spike-train with a BIGAUSSIAN PSF & Poisson noise
## ------------------------------------------------------------------------
library(Matrix)
library(splines)
set.seed(123)
family <- poisson(identity)

## --- true point-spread function (PSF) -----------------------------
L       <- 51                       # kernel length
sigma1  <- 1.25                     # left-hand sigma
sigma2  <- 5                        # right-hand sigma
g_true  <- convKernel("bigaussian", L,
                      params = list(sigma1 = sigma1,
                                    sigma2 = sigma2),
                      perc   = 0)   # already centred

## --- latent sparse spike-train ------------------------------------
n        <- 500L                    # timepoints
npeaks   <- 50L                     # nonzero peaks
idx      <- sample(n, npeaks)
amps     <- sample(1000:100000, npeaks)
a_true   <- numeric(n);  a_true[idx] <- amps   # true spikes

## --- baseline -----------------------------------------------------
baseline <- "intercept" # or "bspline" or NULL 
if (!is.null(baseline)) {if (baseline=="intercept") {
  X_baseline <- Matrix::Matrix(1, n, 1, sparse = TRUE)
  a_baseline <- 5000
} else if (baseline=="bspline") {
  nknots <- max(4L, floor(n/500))
  X_baseline <- splines::bs(seq_len(n), df = nknots, degree = 3)
X_baseline <- Matrix::Matrix(X_baseline, sparse = TRUE)
  a_baseline <- runif(nknots, min = 2000, max = 6000)
}} else { X_baseline <- NULL }

## --- generate blurred, noisy observations -------------------------
X_sim  <- convMatrix(g_true, n)
if (!is.null(X_baseline)) { X_full <- cbind(X_baseline, X_sim)
a_full <- c(a_baseline, a_true)
y_baseline <- as.vector(X_baseline %*% a_baseline) # noiseless baseline  
} else { 
  X_full <- X_sim
  a_full <- a_true
  y_baseline <- rep(0, n) }

y_true <- as.vector(X_full %*% a_full)    # noiseless convolution
y      <- rpois(n, y_true)                # with Poisson noise


# quick sanity plot
plot(y, type = "l", ylim = c(0,max(y)), main = "Simulated blurred spike train with baseline in red")
lines(y_baseline, col="red")


## ------------------------------------------------------------------------
## 2  Deconvolution with the known PSF
## ------------------------------------------------------------------------

fit <- sparseDeco(y, kernel = g_true,
                         family = poisson(identity),
                         baseline = baseline, 
                         IC = "gic")
a_est_baseline <- as.vector(fit$coef_baseline) 
a_est <- as.vector(fit$coef_spikes)
sum(a_est!=0) 
#> [1] 50

## ---------- summary statistics ------------------------------------
n_true <- sum(a_true != 0)
n_est  <- sum(a_est  != 0)
tp     <- sum(a_true != 0 & a_est != 0)
precision <- tp / n_est
recall    <- tp / n_true
F1        <- 2 * precision * recall / (precision + recall)
R2p <- 100 *
  summary(lm(a_true ~ 0 + a_est))$r.squared
R2p
#> [1] 99.98907

## ---------- scatter-plot with true vs. estimated peak areas -------
main_expr <- bquote(
  atop("Poisson L0-glm deconvolution with known PSF",
       atop("true vs. estimated peak areas",
            italic(R)^2 == .(sprintf("%.2f", R2p)) * "%" ~ "|" ~
              "peaks:" ~ .(n_true) ~ "(true)," ~ .(n_est) ~ "(est.)" ~ "|" ~
              "F1 =" ~ .(sprintf("%.2f", 100 * F1)) * "%")))

plot(a_est, a_true,
     xlim = range(a_est, a_true),
     ylim = range(a_est, a_true),
     pch  = 16, col = "blue",
     xlab = "estimated value",
     ylab = "true value",
     main = main_expr)


# Fit several outcome channels jointly, with their own baseline coefficients.
Y <- cbind(y, rpois(n, 0.7 * y_true), rpois(n, 1.3 * y_true))
multi <- sparseDeco(Y, kernel = g_true, family = poisson(identity),
                          baseline = "bspline", nknots = 6L)
dim(multi$coef_spikes)
#> [1] 500   3
dim(multi$coef_baseline)
#> [1] 6 3
```
