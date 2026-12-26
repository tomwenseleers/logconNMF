# Information-criterion penalty presets

Computes the per-degree-of-freedom penalty on the scaled deviance scale
for unified \`auto\`-suite criteria (\`"prediction"\` for minimax
predictive risk and \`"support"\` for FWER-calibrated support recovery)
as well as classical criteria (\`"gic"\`, \`"aic"\`, \`"bic"\`,
\`"ebic"\`, \`"mbic"\`).

## Usage

``` r
presetLambda(
  IC = "gic",
  p,
  n,
  alpha = 0.05,
  gamma_ebic = max(0, 1 - log(max(2, n))/(2 * log(max(2, p))))
)
```

## Arguments

- IC:

  Criterion name: \`"gic"\`, \`"prediction"\`, \`"support"\`, \`"aic"\`,
  \`"bic"\`, \`"ebic"\`, or \`"mbic"\`.

- p:

  Number of candidate profile positions / predictors.

- n:

  Number of scans / observations.

- alpha:

  Nominal FWER level in \`(0, 1)\` for \`IC = "support"\` (default
  \`0.05\`).

- gamma_ebic:

  EBIC tuning parameter (defaults to \`max(0, 1 -
  log(n)/(2\*log(p)))\`).

## Value

Numeric scalar penalty per selection degree of freedom.

## Examples

``` r
vapply(c("aic", "bic", "prediction", "gic", "support", "ebic", "mbic"),
       presetLambda, numeric(1), p = 1764, n = 1764)
#>        aic        bic prediction        gic    support       ebic       mbic 
#>   2.000000   7.475339   9.475339  15.037463  17.525724  14.950678  19.653429 
```
