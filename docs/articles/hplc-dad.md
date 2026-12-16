# HPLC-DAD UV-Vis spectroscopy: tailed peaks and continuous spectra

Liquid chromatography with diode-array UV-Vis detection (**HPLC-DAD**)
is a classic chemometrics problem—routinely tackled with MCR-ALS—that
differs from GC–MS in two important respects:

1.  **Dense, continuous spectra.** Rather than sparse discrete integer
    m/z fragment ions, each analyte produces a broad, smooth, multi-band
    UV-Vis absorbance spectrum across hundreds of nanometres.
2.  **Additive Gaussian detector noise and a gradient baseline.**
    Photodiode absorbance noise is well approximated by a
    constant-variance Gaussian model (`family = gaussian("identity")`),
    while mobile-phase gradient elution introduces a smooth
    wavelength-dependent baseline drift strongest in the far-UV region
    (210–240 nm).

In chromatography, band broadening (Gaussian dispersion) convolved with
column or dead-volume exponential tailing produces an **Exponentially
Modified Gaussian (EMG)** peak profile. By **Prékopa’s theorem**, the
convolution of two log-concave densities is strictly log-concave, so
every EMG peak—from symmetric narrow bands to strongly tailing organic
acids—falls directly inside
[`logconNMF()`](https://tomwenseleers.github.io/logconNMF/reference/logconNMF.md)’s
hard log-concavity cone.

## Simulated HPLC-DAD separation

We simulate a 12-minute chromatographic run (T = 240 scans) recorded
across 91 wavelengths from 210 to 390 nm (2 nm spacing). Six aromatic
analytes elute as two tightly overlapping triplets, with compound 5
exhibiting severe exponential tailing (\tau = 0.55\text{ min}) that
overlaps compound 6. A smooth sigmoidal solvent-gradient baseline rises
most strongly at short UV wavelengths, and Gaussian absorbance noise
(\sigma = 0.004 AU) is added.

``` r

library(logconNMF)
L0glm::l0glmThreads(blas = 1L, openmp = 1L)

set.seed(123)
T_lc <- 240L
t_lc <- seq(0, 12, length.out = T_lc)  # retention time (min)
wl <- seq(210, 390, by = 2)            # 91 UV-Vis wavelengths (nm)
m_wl <- length(wl)

emg_profile <- function(t, mu, sigma, tau) {
  z <- (mu - t) / sigma + sigma / tau
  log_h <- log(1 / (2 * tau)) + sigma^2 / (2 * tau^2) +
    (mu - t) / tau + pnorm(-z, log.p = TRUE)
  h <- exp(log_h - max(log_h))
  h[h < 1e-4] <- 0
  h / sum(h)
}

uv_spectrum <- function(wl, peaks, widths, heights) {
  s <- numeric(length(wl))
  for (j in seq_along(peaks)) {
    s <- s + heights[j] * exp(-0.5 * ((wl - peaks[j]) / widths[j])^2)
  }
  s / sum(s)
}

# Six co-eluting analytes: two overlapping triplets, compound 5 strongly tailed
lc_mu    <- c(2.0,  2.7,  3.4,  6.4,  7.2,  8.2)
lc_sigma <- c(0.18, 0.20, 0.22, 0.20, 0.25, 0.22)
lc_tau   <- c(0.12, 0.35, 0.15, 0.14, 0.55, 0.18)
lc_amp   <- c(80,   95,   70,   90,   130,  75)

H_true <- sapply(seq_along(lc_mu), function(k) {
  emg_profile(t_lc, lc_mu[k], lc_sigma[k], lc_tau[k])
})
S_true <- rbind(
  lc_amp[1] * uv_spectrum(wl, c(225, 275),      c(12, 16),     c(1.0, 0.55)),
  lc_amp[2] * uv_spectrum(wl, c(235, 315),      c(14, 18),     c(0.8, 0.90)),
  lc_amp[3] * uv_spectrum(wl, c(218, 255, 345), c(10, 14, 16), c(1.0, 0.60, 0.70)),
  lc_amp[4] * uv_spectrum(wl, c(228, 285),      c(12, 15),     c(0.9, 0.75)),
  lc_amp[5] * uv_spectrum(wl, c(242, 330),      c(16, 22),     c(0.7, 1.00)),
  lc_amp[6] * uv_spectrum(wl, c(220, 268, 360), c(11, 14, 14), c(1.0, 0.50, 0.80))
)

# Mobile-phase gradient baseline (strongest in the far-UV) + Gaussian noise
grad_t <- 0.01 + 0.04 / (1 + exp(-(t_lc - 6.0) / 1.8))
wl_bg  <- exp(-(wl - 210) / 35)
bg_true <- outer(grad_t, wl_bg)
mu_true <- H_true %*% S_true + bg_true
Y_lc <- mu_true + matrix(rnorm(length(mu_true), sd = 0.004), nrow = T_lc, ncol = m_wl)
```

## Automatic rank selection under Gaussian noise

Even when initialized with a **symmetric** Gaussian PSF (`sigma = 5`
scans) that does not match the strongly tailed EMG peaks,
[`logconNMF()`](https://tomwenseleers.github.io/logconNMF/reference/logconNMF.md)
with `family = gaussian("identity")` and two fusion passes automatically
merges split tails, determines the exact chemical rank, estimates the
gradient baseline, and recovers every compound’s individual tailed
profile and continuous UV-Vis spectrum.

``` r

g_init <- convKernel("gaussian", 45L, list(sigma = 5))
psf <- estimatePSF(pmax(Y_lc, 0), family = gaussian("identity"), time = t_lc,
  standard = NULL, nwindows = 1L, precluster = 1L, ncores = 2L,
  control = list(kernel_est = g_init, maxiter = 0L))
B <- splines::bs(t_lc, df = 5L, intercept = TRUE)

elapsed <- system.time(
  fit <- logconNMF(Y_lc, X = psf$X, time = t_lc, background = B,
    family = gaussian("identity"), precluster = FALSE,
    correlation = "auto", ncores = 2L,
    control = list(fusion_passes = 2L))
)[["elapsed"]]

cos_sim <- function(A, B) {
  A <- sweep(A, 2, sqrt(pmax(colSums(A^2), 1e-30)), "/")
  B <- sweep(B, 2, sqrt(pmax(colSums(B^2), 1e-30)), "/")
  crossprod(A, B)
}
H_hat <- as.matrix(fit$H)
S_hat <- as.matrix(coef(fit))
H_cos <- diag(cos_sim(H_true, H_hat))
S_cos <- diag(cos_sim(t(S_true), t(S_hat)))
area_err <- 100 * abs(rowSums(S_hat) - lc_amp) / lc_amp

summary_tbl <- data.frame(
  Analyte = paste("Compound", seq_len(ncol(H_true))),
  `True tau (min)` = lc_tau,
  `True apex (min)` = round(t_lc[apply(H_true, 2, which.max)], 2),
  `Fitted apex (min)` = round(t_lc[fit$apex_scan], 2),
  `Profile cosine` = round(H_cos, 4),
  `UV-Vis cosine` = round(S_cos, 4),
  `Area error (%)` = round(area_err, 2),
  check.names = FALSE
)
knitr::kable(summary_tbl, align = "lrrrrrr")
```

|  | Analyte | True tau (min) | True apex (min) | Fitted apex (min) | Profile cosine | UV-Vis cosine | Area error (%) |
|:---|:---|---:|---:|---:|---:|---:|---:|
| compound1 | Compound 1 | 0.12 | 2.11 | 2.11 | 1.0000 | 0.9999 | 1.57 |
| compound2 | Compound 2 | 0.35 | 2.91 | 2.91 | 0.9997 | 0.9997 | 0.40 |
| compound3 | Compound 3 | 0.15 | 3.51 | 3.51 | 0.9999 | 0.9995 | 0.96 |
| compound4 | Compound 4 | 0.14 | 6.53 | 6.53 | 1.0000 | 0.9999 | 0.13 |
| compound5 | Compound 5 | 0.55 | 7.48 | 7.48 | 0.9999 | 0.9998 | 2.32 |
| compound6 | Compound 6 | 0.18 | 8.33 | 8.33 | 1.0000 | 0.9998 | 0.96 |

In **1.54 seconds**,
[`logconNMF()`](https://tomwenseleers.github.io/logconNMF/reference/logconNMF.md)
recovers the exact chemical rank (**6 / 6**), exact apex retention times
for all six co-eluting analytes, minimum elution-profile cosine
**0.9997**, minimum UV-Vis spectral cosine **0.9995**, and median
relative peak-area error **0.96%**.

## Resolved elution profiles and UV-Vis absorbance spectra

``` r

cols <- c("#087e83", "#2d6cdf", "#6a4c93", "#e07a1f", "#d04a78", "#2a9d8f")
par(mfrow = c(2, 1), mar = c(3.8, 4.4, 2.4, 1), mgp = c(2.4, 0.65, 0), family = "sans")

plot(t_lc, rowSums(Y_lc), type = "l", col = "grey65", lwd = 1.2,
     xlab = "Retention time (min)", ylab = "Total absorbance (AU)",
     main = "HPLC-DAD total absorbance and gradient-elution baseline")
lines(t_lc, rowSums(fitted(fit)), col = "#0a1930", lwd = 1.4)
lines(t_lc, rowSums(as.matrix(fit$background) %*% as.matrix(fit$alpha)), col = "#c0392b", lwd = 1.6, lty = 2)
lines(t_lc, rowSums(bg_true), col = "grey30", lwd = 1.1, lty = 3)
legend("topright", bty = "n", cex = 0.85,
       legend = c("Observed total", "Fitted total", "Fitted gradient baseline", "True baseline"),
       col = c("grey65", "#0a1930", "#c0392b", "grey30"),
       lty = c(1, 1, 2, 3), lwd = c(1.2, 1.4, 1.6, 1.1))

true_elut <- sweep(H_true, 2, lc_amp, "*")
hat_elut  <- sweep(H_hat,  2, rowSums(S_hat), "*")
plot(t_lc, rep(0, T_lc), type = "n", ylim = c(0, max(true_elut, hat_elut) * 1.12),
     xlab = "Retention time (min)", ylab = "Component absorbance",
     main = "Resolved elution profiles (solid = fitted, dashed = true EMG)")
for (k in seq_len(ncol(H_hat))) {
  lines(t_lc, hat_elut[, k], col = cols[k], lwd = 2.0)
  lines(t_lc, true_elut[, k], col = "black", lwd = 1.1, lty = 2)
}
legend("topright", bty = "n", cex = 0.82, ncol = 3,
       legend = paste("Compound", 1:6), col = cols, lwd = 2)
```

![Top: total UV-Vis absorbance across 210-390 nm, fitted
solvent-gradient baseline and total fitted signal. Bottom: resolved
individual tailed elution profiles (solid) versus ground truth (dashed),
including the strongly tailing Compound
5.](hplc-dad_files/figure-html/plot-hplc-profiles-1.png)

Top: total UV-Vis absorbance across 210-390 nm, fitted solvent-gradient
baseline and total fitted signal. Bottom: resolved individual tailed
elution profiles (solid) versus ground truth (dashed), including the
strongly tailing Compound 5.

``` r

par(mfrow = c(2, 3), mar = c(3.6, 3.8, 2.4, 0.8), mgp = c(2.2, 0.6, 0), family = "sans")
S_true_norm <- S_true / apply(S_true, 1, max)
S_hat_norm  <- S_hat  / apply(S_hat,  1, max)
for (k in 1:6) {
  plot(wl, S_hat_norm[k, ], type = "l", col = cols[k], lwd = 2.1, ylim = c(0, 1.08),
       xlab = "Wavelength (nm)", ylab = "Relative absorbance",
       main = sprintf("Compound %d (cos = %.4f)", k, S_cos[k]))
  lines(wl, S_true_norm[k, ], col = "black", lwd = 1.1, lty = 2)
}
```

![Recovered (solid) versus true (dashed) continuous UV-Vis absorbance
spectra across 210-390 nm for all six co-eluting
compounds.](hplc-dad_files/figure-html/plot-hplc-spectra-1.png)

Recovered (solid) versus true (dashed) continuous UV-Vis absorbance
spectra across 210-390 nm for all six co-eluting compounds.

Together with the [two-photon calcium
imaging](https://tomwenseleers.github.io/logconNMF/articles/calcium-imaging.md)
and [GC–MS
deconvolution](https://tomwenseleers.github.io/logconNMF/articles/log-concave-nmf.md)
examples, this illustrates how a single penalized log-concave
factorization recovers exact rank, individual asymmetric profiles,
smooth backgrounds and full-channel loadings across discrete count
spectra, fluorescence imaging, and continuous UV-Vis absorbance data.
