# Estimate noise dispersion from temporal differences

Estimate a pooled marginal noise scale in ordered response channels,
allowing for an optional lag-one covariance approximation and a slowly
changing mean.

## Usage

``` r
temporalDispersion(
  y,
  family = stats::quasipoisson("identity"),
  order = c(2L, 4L, 8L),
  mu = NULL,
  weights = NULL,
  rows = NULL,
  minimum_mean = 20,
  method = c("robust", "moment"),
  correlation = c("independent", "lag1"),
  ncores = NULL
)
```

## Arguments

- y:

  Finite ordered observations-by-channels matrix.

- family:

  Scalar GLM family, or one family per channel, supplying the variance
  function without its dispersion multiplier.

- order:

  Positive difference orders below \`nrow(y)\`, default \`c(2, 4, 8)\`.

- mu:

  Optional independent or smooth pilot means.

- weights:

  Positive observation precisions, scalar, row vector or matrix.

- rows:

  Optional logical eligibility mask, in the same formats as weights.

- minimum_mean:

  Minimum local mean used for relative variance estimates.

- method:

  \`"robust"\` or \`"moment"\`.

- correlation:

  \`"independent"\` or \`"lag1"\`.

- ncores:

  OpenMP workers; \`NULL\` uses physical cores.

## Value

A list with per-order channel and pooled estimates, summaries
\`channel\` and \`pooled\`, estimation method and covariance model.

## See also

\[logconNMF()\]

## Examples

``` r
set.seed(4)
y <- matrix(rnorm(3000, sd = 3), 500, 6)
temporalDispersion(y, gaussian(), method = "moment")$pooled
#> Error in gaussian(): argument "n" is missing, with no default
```
