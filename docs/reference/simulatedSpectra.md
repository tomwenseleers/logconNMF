# Reference Mass Spectral Library for GC/MS Simulation Benchmarks

A library of normalized electron-impact mass spectra with associated
retention time (\`attr(simulatedSpectra, "RT")\`) and retention index
(\`attr(simulatedSpectra, "RI")\`) attributes, used by
\[simulateGCMS()\] and \[simulateGCMSSamples()\] to construct realistic
multichannel GC/MS benchmarks.

## Usage

``` r
data(simulatedSpectra)
```

## Format

A numeric matrix whose rows correspond to reference compounds and whose
columns correspond to integer \`m/z\` mass channels.
