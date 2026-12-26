# Plot a (Possibly Sparse) Matrix as a False-Colour Image

Plot a numeric matrix (dense or sparse) as a raster image with a colour
gradient, optional block-averaging down-scaling for large matrices, and
gamma contrast enhancement. If row or column names are fully numeric,
axis tick labels reflect those numeric coordinates.

## Usage

``` r
plotMat(
  M,
  maxresolution = 2000,
  gamma = 0.13,
  axes = TRUE,
  cols = (grDevices::colorRampPalette(c("black", "black", "blue", "green", "yellow",
    "orange", "red")))(1000),
  signed = FALSE,
  ...
)
```

## Arguments

- M:

  A numeric matrix or sparse matrix from the Matrix package.

- maxresolution:

  Integer maximum pixels per dimension after down-scaling, or \`NULL\`
  to disable down-scaling (default \`2000\`).

- gamma:

  Positive contrast exponent (\`v^gamma\`; default \`0.13\`).

- axes:

  Logical; draw axes using numeric dimnames when available (\`TRUE\`).

- cols:

  Character vector of colours.

- signed:

  Logical; preserve negative values via signed gamma (\`FALSE\`).

- ...:

  Additional arguments passed to \[graphics::image()\].

## Value

Invisibly returns the result of \[graphics::image()\].

## See also

\[graphics::image()\], \[grDevices::colorRampPalette()\]

## Examples

``` r
data(gcmsData1)
plotMat(gcmsData1, xlab = "Retention time (min)", ylab = "m/z")
```
