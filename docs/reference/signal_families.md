# Scalar noise models for nonnegative signals

Exact fixed-parameter NB1, common-scale Gamma and censored Gamma
families for \[logconNMF()\], \[splogconNMF()\], \[estimatePSF()\], and
\[sparseDeco()\].

## Usage

``` r
nb1(dispersion = 1, link = "log")

gammaScale(scale = 1, link = "log", censor = 0)

gammaCensored(dispersion = 1, link = "log", censor = 0.5)
```

## Arguments

- dispersion:

  Known variance-to-mean ratio for \`nb1()\` (at least one), or known
  Gamma dispersion for \`gammaCensored()\` (strictly positive).

- link:

  Link name. Defaults to \`"identity"\` (or \`"log"\`).

- scale:

  Known positive common Gamma scale.

- censor:

  Detection limit for Gamma observations. A recorded zero means the
  latent intensity is below this limit. Positive observations must be at
  least the limit. Use zero for uncensored, strictly positive Gamma
  data.

## Value

A \`family\` object containing its fixed noise parameter, likelihood
score, and native likelihood/deviance functions.

## Examples

``` r
f_nb1 <- nb1(dispersion = 2.5, link = "identity")
f_gam <- gammaCensored(dispersion = 0.2, link = "identity", censor = 0.5)
f_gs  <- gammaScale(scale = 2.0, link = "identity", censor = 0.5)
```
