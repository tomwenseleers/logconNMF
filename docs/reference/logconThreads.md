# Query or set BLAS and OpenMP thread limits

Controls runtime thread limits for BLAS and OpenMP workers when
coordinating multi-sample parallel fits.

## Usage

``` r
logconThreads(blas = NULL, openmp = NULL)
```

## Arguments

- blas, openmp:

  Positive integer thread limit, or \`NULL\` / \`NA_integer\_\` to leave
  unchanged.

## Value

A named list with previous \`blas\` and \`openmp\` limits.
