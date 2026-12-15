# Two-photon calcium imaging: neural transients and spatial footprints

Although `logconNMF` was originally motivated by hyphenated
chromatography, its factorization applies to any ordered multichannel
signal built from nonnegative, single-peaked temporal events plus a
smooth baseline. Two-photon fluorescence calcium imaging of neural
populations is a natural neuroscience example: each firing event
produces an asymmetric temporal calcium transient across a sparse
nonnegative spatial footprint of pixels or regions of interest (ROIs),
sitting on top of a slowly decaying photobleaching baseline.

## Why calcium transients are strictly log-concave

Standard biophysical models describe an action-potential-evoked
fluorescence transient by a **bi-exponential** impulse response with
rise time constant \tau_r \> 0 and decay time constant \tau_d \> \tau_r:

h(t) = e^{-(t - t_0)/\tau_d} - e^{-(t - t_0)/\tau_r}, \qquad t \> t_0.

Setting u = t - t_0 \> 0 and \Delta = \tau_r^{-1} - \tau_d^{-1} \> 0, we
can write \log h(u) = -u/\tau_d + \log(1 - e^{-\Delta u}).
Differentiating twice yields

\frac{\mathrm{d}^2}{\mathrm{d}u^2}\log h(u) = -\frac{\Delta^2 e^{-\Delta
u}}{\bigl(1 - e^{-\Delta u}\bigr)^2} \< 0 \qquad \forall\\ u \> 0.

Every bi-exponential calcium transient is therefore **strictly
log-concave**, regardless of its rise or decay constants. The same holds
for alpha/gamma impulse responses u^{\alpha-1} e^{-u/\tau} whenever
\alpha \ge 1. Unlike fixed-kernel deconvolution,
[`logconNMF()`](https://tomwenseleers.github.io/logconNMF/reference/logconNMF.md)
fits each retained event’s log-concave waveform individually, so
fast-spiking interneurons and slowly decaying pyramidal transients can
coexist in the same recording without sharing a single parametric decay
constant.

## Simulated cortical recording

We simulate a 30-second, 10 Hz two-photon recording (T = 300 frames)
over a 6 \times 6 grid of 36 spatial ROIs containing five partially
overlapping neurons. Eight firing events occur—including four tightly
overlapping pairs—with heterogeneous rise/decay kinetics (\tau_d \in
\[1.0, 2.8\]\text{ s}), resting on a spatially varying exponential
photobleaching baseline with Poisson PMT photon-count shot noise.

``` r

library(logconNMF)
L0glm::l0glmThreads(blas = 1L, openmp = 1L)

set.seed(42)
T_frames <- 300L
t_ca <- seq(0, 29.9, length.out = T_frames)  # 10 Hz recording
n_roi <- 36L
grid_xy <- expand.grid(x = 1:6, y = 1:6)

# Five localized nonnegative spatial footprints on a 6x6 cortical patch
centers <- cbind(x = c(1.6, 4.9, 3.2, 1.8, 4.8),
                 y = c(1.7, 1.8, 3.4, 5.0, 5.0))
W_neurons <- sapply(seq_len(nrow(centers)), function(k) {
  d2 <- (grid_xy$x - centers[k, 1])^2 + (grid_xy$y - centers[k, 2])^2
  w <- exp(-d2 / (2 * 0.7^2))
  w[w < 0.05] <- 0
  w / sum(w)
})

biexp <- function(t, t0, tau_r, tau_d) {
  u <- pmax(0, t - t0)
  h <- ifelse(t > t0, exp(-u / tau_d) - exp(-u / tau_r), 0)
  h[h < 1e-4 * max(h)] <- 0
  h / sum(h)
}

# Eight firing events mixing fast (tau_d ~ 1.0-1.3 s) and slow (tau_d ~ 2.5-2.8 s) kinetics
ev_neuron <- c(1L, 2L, 3L, 1L, 4L, 5L, 2L, 3L)
ev_t0     <- c(2.0, 3.0, 7.5, 8.8, 13.5, 14.8, 20.0, 21.5)
ev_taur   <- c(0.25, 0.40, 0.22, 0.25, 0.45, 0.22, 0.40, 0.22)
ev_taud   <- c(1.2,  2.6,  1.0,  1.3,  2.8,  1.1,  2.5,  1.0)
ev_amp    <- c(300,  360,  280,  320,  380,  290,  340,  310)

H_true <- sapply(seq_along(ev_t0), function(k) biexp(t_ca, ev_t0[k], ev_taur[k], ev_taud[k]))
S_true <- t(sapply(seq_along(ev_t0), function(k) ev_amp[k] * W_neurons[, ev_neuron[k]]))

# Smooth exponential photobleaching baseline (different per ROI) + Poisson photon counts
bleach <- exp(-t_ca / 40)
bg_true <- outer(bleach, runif(n_roi, 0.3, 0.6))
mu_true <- (H_true %*% S_true + bg_true) * 20
Y_ca <- matrix(rpois(length(mu_true), lambda = mu_true), nrow = T_frames, ncol = n_roi)
```

## Automatic rank recovery and deconvolution

We initialize with one generic calcium-indicator impulse response
(\tau_r = 0.3\text{ s}, \tau_d = 1.5\text{ s}) and a four-df nonnegative
B-spline basis for the photobleaching baseline.
[`logconNMF()`](https://tomwenseleers.github.io/logconNMF/reference/logconNMF.md)
selects the event count automatically by penalized Poisson likelihood
and adapts every transient’s log-concave shape individually.

``` r

u_k <- seq(0, 5.0, by = 0.1)
k_init <- exp(-u_k / 1.5) - exp(-u_k / 0.3)
k_init <- k_init / sum(k_init)

psf <- estimatePSF(Y_ca, family = poisson("identity"), time = t_ca,
  standard = NULL, nwindows = 1L, precluster = 1L, ncores = 2L,
  control = list(kernel_est = k_init, maxiter = 0L))
B <- splines::bs(t_ca, df = 4L, intercept = TRUE)

elapsed <- system.time(
  fit <- logconNMF(Y_ca, X = psf$X, time = t_ca, background = B,
    family = poisson("identity"), precluster = FALSE,
    correlation = "none", ncores = 2L)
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

summary_tbl <- data.frame(
  Event = seq_len(ncol(H_true)),
  Neuron = ev_neuron,
  `True tau_d (s)` = ev_taud,
  `True apex (s)` = round(t_ca[apply(H_true, 2, which.max)], 2),
  `Fitted apex (s)` = round(t_ca[fit$apex_scan], 2),
  `Waveform cosine` = round(H_cos, 4),
  `Footprint cosine` = round(S_cos, 4),
  check.names = FALSE
)
knitr::kable(summary_tbl, align = "rrrrrrr")
```

| Event | Neuron | True tau_d (s) | True apex (s) | Fitted apex (s) | Waveform cosine | Footprint cosine |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 1 | 1.2 | 2.5 | 2.5 | 0.9989 | 0.9992 |
| 2 | 2 | 2.6 | 3.9 | 3.9 | 0.9983 | 0.9979 |
| 3 | 3 | 1.0 | 7.9 | 7.9 | 0.9993 | 0.9991 |
| 4 | 1 | 1.3 | 9.3 | 9.2 | 0.9989 | 0.9997 |
| 5 | 4 | 2.8 | 14.5 | 14.3 | 0.9955 | 0.9972 |
| 6 | 5 | 1.1 | 15.2 | 15.3 | 0.9990 | 0.9998 |
| 7 | 2 | 2.5 | 20.9 | 20.6 | 0.9966 | 0.9963 |
| 8 | 3 | 1.0 | 21.9 | 22.0 | 0.9989 | 0.9991 |

In **0.95 seconds**,
[`logconNMF()`](https://tomwenseleers.github.io/logconNMF/reference/logconNMF.md)
recovers the exact event count (**rank 8 / 8**), minimum temporal
waveform cosine **0.9955** across both fast and slow decay kinetics, and
minimum spatial footprint cosine **0.9963**.

## Recovered waveforms and spatial footprints

``` r

cols <- c("#087e83", "#d04a78", "#2d6cdf", "#e07a1f", "#6a4c93")
ev_cols <- cols[ev_neuron]
par(mfrow = c(2, 1), mar = c(3.8, 4.4, 2.4, 1), mgp = c(2.4, 0.65, 0), family = "sans")

# Panel 1: Total fluorescence & photobleaching baseline
tot_obs <- rowSums(Y_ca)
tot_bg  <- rowSums(as.matrix(fit$background) %*% as.matrix(fit$alpha))
plot(t_ca, tot_obs, type = "l", col = "grey65", lwd = 1.1,
     xlab = "Time (s)", ylab = "Total photon count",
     main = "Population fluorescence, photobleaching baseline and resolved events")
lines(t_ca, rowSums(fitted(fit)), col = "#0a1930", lwd = 1.3)
lines(t_ca, tot_bg, col = "#c0392b", lwd = 1.6, lty = 2)
lines(t_ca, rowSums(bg_true * 20), col = "grey30", lwd = 1.1, lty = 3)
legend("topright", bty = "n", cex = 0.85,
       legend = c("Observed total", "Fitted total", "Fitted baseline", "True baseline"),
       col = c("grey65", "#0a1930", "#c0392b", "grey30"),
       lty = c(1, 1, 2, 3), lwd = c(1.1, 1.3, 1.6, 1.1))

# Panel 2: Resolved vs true individual temporal waveforms (scaled to total photon rate)
true_curves <- sweep(H_true, 2, rowSums(S_true) * 20, "*")
hat_curves  <- sweep(H_hat,  2, rowSums(S_hat), "*")
plot(t_ca, rep(0, T_frames), type = "n", ylim = c(0, max(true_curves, hat_curves) * 1.12),
     xlab = "Time (s)", ylab = "Event photon flux",
     main = "Individual fast and slow bi-exponential transients (solid = fitted, dashed = true)")
for (k in seq_len(ncol(H_hat))) {
  lines(t_ca, hat_curves[, k], col = ev_cols[k], lwd = 2.0)
  lines(t_ca, true_curves[, k], col = "black", lwd = 1.1, lty = 2)
}
legend("topright", bty = "n", cex = 0.82, horiz = TRUE,
       legend = paste("Neuron", 1:5), col = cols, lwd = 2)
```

![Top: total population fluorescence, fitted photobleaching baseline and
resolved overlapping transients. Bottom: fitted individual log-concave
waveforms (solid) overlaid on true bi-exponential transients (dashed),
capturing both fast- and slow-decaying
kinetics.](calcium-imaging_files/figure-html/plot-calcium-traces-1.png)

Top: total population fluorescence, fitted photobleaching baseline and
resolved overlapping transients. Bottom: fitted individual log-concave
waveforms (solid) overlaid on true bi-exponential transients (dashed),
capturing both fast- and slow-decaying kinetics.

``` r

par(mfrow = c(2, 5), mar = c(1.2, 1.2, 2.2, 0.8), family = "sans")
pal <- colorRampPalette(c("#f7fafc", "#6ec1c4", "#087e83", "#081629"))(64)
S_norm <- S_hat / rowSums(S_hat)
for (neuron in 1:5) {
  mat_true <- matrix(W_neurons[, neuron], 6, 6)
  image(1:6, 1:6, mat_true, col = pal, axes = FALSE,
        main = sprintf("True neuron %d", neuron))
  box(col = "grey80")
}
for (neuron in 1:5) {
  ev_idx <- which(ev_neuron == neuron)
  w_est <- colMeans(S_norm[ev_idx, , drop = FALSE])
  mat_est <- matrix(w_est, 6, 6)
  image(1:6, 1:6, mat_est, col = pal, axes = FALSE,
        main = sprintf("Recovered (%d ev)", length(ev_idx)))
  box(col = "grey80")
}
```

![True (top row) and logconNMF-recovered (bottom row) 6x6 spatial
footprints for the five neurons, averaged over each neuron's recovered
events.](calcium-imaging_files/figure-html/plot-calcium-footprints-1.png)

True (top row) and logconNMF-recovered (bottom row) 6x6 spatial
footprints for the five neurons, averaged over each neuron’s recovered
events.

Even though several pairs of neurons fire within one second of each
other and the slow pyramidal events decay nearly three times slower than
the fast interneuron events,
[`logconNMF()`](https://tomwenseleers.github.io/logconNMF/reference/logconNMF.md)
separates every overlapping transient cleanly without assuming a shared
parametric decay time.
