# Generate publication-quality vector PDF figures for the logconNMF IEEE TSP manuscript.
# Run from logconNMF-paper/:  Rscript generate_figures.R

suppressPackageStartupMessages({
  library(logconNMF)
  library(Matrix)
  library(splines)
})

dir.create("figures", showWarnings = FALSE, recursive = TRUE)
logconNMF::logconThreads(blas = 1L, openmp = 8L)

# Unified Okabe-Ito / IEEE publication palette
pal_main <- c("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9")
pal_dark <- "#0B1F3A"
pal_grid <- "#E6E9EF"
pal_gray <- "#8A94A6"

cos_sim <- function(A, B) {
  A <- sweep(A, 2, sqrt(pmax(colSums(A^2), 1e-30)), "/")
  B <- sweep(B, 2, sqrt(pmax(colSums(B^2), 1e-30)), "/")
  crossprod(A, B)
}

# ==============================================================================
# FIGURE 1: Real GC-MS Deconvolution (gcmsData1 + gcmsData2)
# ==============================================================================
cat("=== [1/4] Fitting gcmsData1 & gcmsData2 ===\n")
data(gcmsData1)
Y1 <- gcmsData1
t1 <- as.numeric(rownames(Y1))
mz1 <- as.numeric(colnames(Y1))
g1 <- convKernel("gaussian", 65L, list(sigma = 9))
psf1 <- estimatePSF(Y1, time = t1, standard = NULL, nwindows = 1L,
                    precluster = 1L, ncores = 8L,
                    control = list(kernel_est = g1, maxiter = 0L))
B1 <- matrix(1, nrow(Y1), 1L)
t_gc1 <- system.time(
  fit1 <- logconNMF(Y1, X = psf1$X, time = t1, background = B1,
                    family = quasipoisson("identity"), precluster = 7L,
                    correlation = "auto", ncores = 8L,
                    control = list(initial_relaxed = FALSE, fusion_passes = 0L))
)[["elapsed"]]
cat(sprintf("gcmsData1: rank=%d, GIC=%.1f, elapsed=%.2f s\n",
            fit1$rank, as.numeric(GIC(fit1)), t_gc1))

data(gcmsData2)
Y2 <- gcmsData2
t2 <- as.numeric(rownames(Y2))
g2 <- convKernel("gaussian", 65L, list(sigma = 6))
psf2 <- estimatePSF(Y2, family = quasipoisson("identity"), time = t2,
                    standard = NULL, nwindows = 1L, precluster = 1L, ncores = 8L,
                    control = list(kernel_est = g2, maxiter = 0L))
B2 <- splines::bs(t2, df = 6L, intercept = TRUE)
t_gc2 <- system.time(
  fit2 <- logconNMF(Y2, X = psf2$X, time = t2, background = B2,
                    family = quasipoisson("identity"), precluster = 32L,
                    correlation = "auto", ncores = 8L,
                    control = list(initial_relaxed = TRUE, fusion_passes = 0L))
)[["elapsed"]]
cat(sprintf("gcmsData2: rank=%d, GIC=%.1f, elapsed=%.2f s\n",
            fit2$rank, as.numeric(GIC(fit2)), t_gc2))

# Prepare basepeak-scaled curves for clean visualization
H1 <- as.matrix(fit1$H)
S1 <- as.matrix(coef(fit1))
bg1 <- as.matrix(fit1$background) %*% as.matrix(fit1$alpha)
Y1_corr <- pmax(Y1 - bg1, 0)
bp1 <- apply(S1, 1, max)
C1 <- sweep(H1, 2, bp1, "*")

H2 <- as.matrix(fit2$H)
S2 <- as.matrix(coef(fit2))
bg2 <- as.matrix(fit2$background) %*% as.matrix(fit2$alpha)
Y2_corr <- pmax(Y2 - bg2, 0)
bp2 <- apply(S2, 1, max)
C2 <- sweep(H2, 2, bp2, "*")

# Identify the broad overloaded shark-fin acid peak in gcmsData2 (widest 1%-height support)
widths2 <- apply(H2, 2, function(h) {
  pos <- which(h > 0.01 * max(h))
  if (length(pos) < 2L) return(0)
  t2[max(pos)] - t2[min(pos)]
})
acid_idx <- which.max(widths2)
# Record the exact components displayed, and define the width used in the text.
inside <- which(H2[, acid_idx] > 0.01 * max(H2[, acid_idx]))
apices <- apply(H2, 2, which.max)
shown <- data.frame(
  dataset = c("gcmsData1", "gcmsData2"),
  fitted_rank = c(nrow(S1), nrow(S2)),
  displayed_component = c(4L, acid_idx),
  nonzero_ions = c(sum(S1[4L, ] > 0), sum(S2[acid_idx, ] > 0)),
  apex_min = c(t1[which.max(H1[, 4L])], t2[apices[acid_idx]]),
  width_at_one_percent_min = c(NA_real_, widths2[acid_idx]),
  other_apices_in_interval = c(NA_integer_, sum(apices %in% inside) - 1L)
)
write.csv(shown, "data/gcms-components.csv", row.names = FALSE)
cat(sprintf("gcmsData2 broadest component: #%d (width = %.2f min, apex = %.2f min)\n",
            acid_idx, widths2[acid_idx], t2[which.max(H2[, acid_idx])]))

staged <- read.csv("../benchmarks/results/gcms_windows.csv")
stopifnot(all(staged$compounds == shown$fitted_rank),
          max(abs(staged$GIC - c(GIC(fit1), GIC(fit2)))/staged$GIC) < 1e-6)
cairo_pdf("figures/fig_gcms_real.pdf", width = 7.16, height = 4.35, pointsize = 8.5)
layout(matrix(c(1, 2, 1, 3, 4, 4), nrow = 3, byrow = TRUE),
       widths = c(1.38, 1.0), heights = c(0.95, 0.95, 1.48))

# Panel (a): gcmsData1 resolved profiles (sqrt display)
par(mar = c(3.1, 4.3, 1.8, 0.7), mgp = c(2.0, 0.55, 0), tcl = -0.25, las = 1)
ymax1 <- max(sqrt(Y1_corr), sqrt(C1)) * 1.15
plot(t1, sqrt(Y1_corr[, 1]), type = "n", ylim = c(0, ymax1),
     xlab = "Retention time (min)", ylab = "", axes = FALSE,
     main = sprintf("(a) Cuticular hydrocarbons (119 scans, 670 ions, rank %d)", fit1$rank),
     cex.main = 0.96, font.main = 2)
axis(1)
yt1 <- c(0, 2e5, 4e5, 6e5, 8e5, 1e6)
axis(2, at = sqrt(yt1), labels = c("0", "0.2M", "0.4M", "0.6M", "0.8M", "1.0M"))
mtext("Base-peak intensity (sqrt scale)", side = 2, line = 3.1, las = 0, cex = 0.85)
abline(h = sqrt(yt1), col = pal_grid, lwd = 0.6)
box(col = "#333333", lwd = 0.7)
# Draw top 80 most intense ion traces in pale grey for clean visual density
top_ions1 <- order(apply(Y1_corr, 2, max), decreasing = TRUE)[seq_len(min(90, ncol(Y1_corr)))]
for (j in top_ions1) {
  lines(t1, sqrt(Y1_corr[, j]), col = adjustcolor("#7B8494", alpha.f = 0.20), lwd = 0.45)
}
x_nudge1 <- c(0, 0, 0, 0.009, 0, 0)
y_nudge1 <- c(0.055, 0.055, 0.055, -0.075, 0.055, 0.055)
for (k in seq_len(ncol(C1))) {
  lines(t1, sqrt(C1[, k]), col = pal_main[k], lwd = 1.7)
  idx_pk <- which.max(C1[, k])
  text(t1[idx_pk] + x_nudge1[k], sqrt(C1[idx_pk, k]) + y_nudge1[k] * ymax1,
       labels = as.character(k), col = pal_main[k], font = 2, cex = 0.88)
}

# Panel (b) & (c): Two contrasting overlapping spectra from gcmsData1 (Components 2 and 4)
plot_ms <- function(k, panel_lbl) {
  par(mar = c(2.6, 3.2, 1.5, 0.5), mgp = c(1.7, 0.45, 0), tcl = -0.22, las = 1)
  sp <- 100 * S1[k, ] / max(S1[k, ])
  keep <- sp > 0.3
  plot(mz1[keep], sp[keep], type = "h", col = pal_main[k], lwd = 1.05,
       xlim = c(40, 660), ylim = c(0, 114),
       xlab = "m/z", ylab = "Rel. int. (%)",
       main = sprintf("%s Comp. %d (apex %.3f min, %d ions)",
                      panel_lbl, k, t1[which.max(H1[, k])], sum(S1[k, ] > 0)),
       cex.main = 0.86, font.main = 2, cex.lab = 0.85, cex.axis = 0.82)
  abline(h = c(0, 50, 100), col = pal_grid, lwd = 0.5)
  lines(mz1[keep], sp[keep], type = "h", col = pal_main[k], lwd = 1.05)
  box(col = "#333333", lwd = 0.6)
}
plot_ms(2L, "(b)")
plot_ms(4L, "(c)")

# Panel (d): gcmsData2 beer volatiles + broad shark-fin acid
par(mar = c(3.2, 4.3, 1.9, 0.7), mgp = c(2.0, 0.55, 0), tcl = -0.25, las = 1)
ymax2 <- max(sqrt(C2), sqrt(Y2_corr)) * 1.18
plot(t2, rep(0, length(t2)), type = "n", ylim = c(0, ymax2), xlim = c(19.0, 25.0),
     xlab = "Retention time (min)", ylab = "", axes = FALSE,
     main = sprintf("(d) Beer-headspace volatiles (gcmsData2: 1,764 × 518, rank %d, broad overloaded shark-fin acid #%d)",
                    fit2$rank, acid_idx),
     cex.main = 0.96, font.main = 2)
axis(1, at = seq(19, 25, by = 1))
yt2 <- c(0, 2.5e7, 1e8, 2.2e8, 3.5e8)
yt2_lbl <- c("0", "25M", "100M", "220M", "350M")
keep_yt2 <- sqrt(yt2) <= ymax2 * 1.02
axis(2, at = sqrt(yt2[keep_yt2]), labels = yt2_lbl[keep_yt2])
mtext("Base-peak intensity (sqrt scale)", side = 2, line = 3.1, las = 0, cex = 0.85)
abline(h = sqrt(yt2[keep_yt2]), col = pal_grid, lwd = 0.6)
box(col = "#333333", lwd = 0.7)

# Draw top 60 most intense ions in very pale grey
top_ions2 <- order(apply(Y2_corr, 2, max), decreasing = TRUE)[seq_len(min(60, ncol(Y2_corr)))]
for (j in top_ions2) {
  lines(t2, sqrt(Y2_corr[, j]), col = adjustcolor("#7B8494", alpha.f = 0.18), lwd = 0.4)
}

cols2 <- rep(c("#0072B2", "#009E73", "#D55E00", "#56B4E9", "#E69F00", "#6A4C93"),
             length.out = ncol(C2))
for (k in seq_len(ncol(C2))) {
  if (k == acid_idx) next
  lines(t2, sqrt(C2[, k]), col = cols2[k], lwd = 1.0)
}
# Highlight the broad shark-fin carboxylic acid on top in bold magenta
lines(t2, sqrt(C2[, acid_idx]), col = "#B81D7A", lwd = 2.0)

# Annotate prominent components cleanly without overlaps
peak_h2 <- apply(C2, 2, max)
peak_t2 <- t2[apply(C2, 2, which.max)]
ord_top <- order(peak_h2, decreasing = TRUE)
# Label the broad peak and the most prominent narrow peaks.
label_idx <- unique(c(acid_idx, ord_top[1:4]))
label_idx <- label_idx[!(label_idx %in% c(11L, 27L))]
for (k in label_idx) {
  col_lbl <- if (k == acid_idx) "#B81D7A" else cols2[k]
  y_off <- if (k == acid_idx) 0.08 * ymax2 else 0.065 * ymax2
  lbl <- if (k == acid_idx) sprintf("#%d (shark-fin acid, %.1f min wide)", k, widths2[k]) else paste0("#", k)
  adj_x <- if (k == acid_idx) 0.80 else 0.5
  text(peak_t2[k], sqrt(peak_h2[k]) + y_off, labels = lbl,
       col = col_lbl, font = 2, cex = 0.78, adj = c(adj_x, 0.5))
}
dev.off()
cat("Saved figures/fig_gcms_real.pdf\n")

# ==============================================================================
# FIGURE 2: Two-Photon Calcium Imaging (Bi-exponential Poisson Transients)
# ==============================================================================
cat("\n=== [2/4] Fitting Two-Photon Calcium Imaging ===\n")
logconNMF::logconThreads(blas = 1L, openmp = 1L)
set.seed(42)
T_frames <- 300L
t_ca <- seq(0, 29.9, length.out = T_frames)
n_roi <- 36L
grid_xy <- expand.grid(x = 1:6, y = 1:6)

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

ev_neuron <- c(1L, 2L, 3L, 1L, 4L, 5L, 2L, 3L)
ev_t0     <- c(2.0, 3.0, 7.5, 8.8, 13.5, 14.8, 20.0, 21.5)
ev_taur   <- c(0.25, 0.40, 0.22, 0.25, 0.45, 0.22, 0.40, 0.22)
ev_taud   <- c(1.2,  2.6,  1.0,  1.3,  2.8,  1.1,  2.5,  1.0)
ev_amp    <- c(300,  360,  280,  320,  380,  290,  340,  310)

H_ca_true <- sapply(seq_along(ev_t0), function(k) biexp(t_ca, ev_t0[k], ev_taur[k], ev_taud[k]))
S_ca_true <- t(sapply(seq_along(ev_t0), function(k) ev_amp[k] * W_neurons[, ev_neuron[k]]))

bleach <- exp(-t_ca / 40)
bg_ca_true <- outer(bleach, runif(n_roi, 0.3, 0.6))
mu_ca_true <- (H_ca_true %*% S_ca_true + bg_ca_true) * 20
Y_ca <- matrix(rpois(length(mu_ca_true), lambda = mu_ca_true), nrow = T_frames, ncol = n_roi)

u_k <- seq(0, 5.0, by = 0.1)
k_init <- exp(-u_k / 1.5) - exp(-u_k / 0.3)
k_init <- k_init / sum(k_init)
psf_ca <- estimatePSF(Y_ca, family = poisson("identity"), time = t_ca,
  standard = NULL, nwindows = 1L, precluster = 1L, ncores = 2L,
  control = list(kernel_est = k_init, maxiter = 0L))
B_ca <- splines::bs(t_ca, df = 4L, intercept = TRUE)

t_ca_fit <- system.time(
  fit_ca <- logconNMF(Y_ca, X = psf_ca$X, time = t_ca, background = B_ca,
    family = poisson("identity"), precluster = FALSE,
    correlation = "none", ncores = 2L)
)[["elapsed"]]

H_ca_hat <- as.matrix(fit_ca$H)
S_ca_hat <- as.matrix(coef(fit_ca))
stopifnot(fit_ca$rank == length(ev_t0), !is.unsorted(fit_ca$apex_scan))
H_ca_cos <- diag(cos_sim(H_ca_true, H_ca_hat))
S_ca_cos <- diag(cos_sim(t(S_ca_true), t(S_ca_hat)))
area_ca_err <- 100 * abs(rowSums(S_ca_hat) - rowSums(S_ca_true) * 20) / (rowSums(S_ca_true) * 20)
cat(sprintf("Calcium: rank=%d/8, elapsed=%.2f s, min H cos=%.4f (med=%.4f), min S cos=%.4f (med=%.4f), med area err=%.2f%%\n",
            fit_ca$rank, t_ca_fit, min(H_ca_cos), median(H_ca_cos),
            min(S_ca_cos), median(S_ca_cos), median(area_ca_err)))

cairo_pdf("figures/fig_calcium.pdf", width = 7.16, height = 4.10, pointsize = 8.5)
layout(rbind(c(1, 1, 1, 2, 2, 2),
             c(3, 4, 5, 6, 7, 13),
             c(8, 9, 10, 11, 12, 13)),
       widths = c(1, 1, 1, 1, 1, 0.38), heights = c(1.68, 0.86, 0.86))

# Panel (a): Total population fluorescence + photobleaching baseline
par(mar = c(3.0, 3.6, 1.9, 0.6), mgp = c(1.9, 0.5, 0), tcl = -0.22, las = 1)
tot_obs <- rowSums(Y_ca)
tot_fit <- rowSums(fitted(fit_ca))
tot_bg  <- rowSums(as.matrix(fit_ca$background) %*% as.matrix(fit_ca$alpha))
plot(t_ca, tot_obs, type = "l", col = "#9AA5B4", lwd = 0.9,
     ylim = c(0, max(tot_obs) * 1.18),
     xlab = "Time (s)", ylab = "Total photon count",
     main = "(a) Population fluorescence & photobleaching",
     cex.main = 0.94, font.main = 2)
abline(h = pretty(c(0, max(tot_obs))), col = pal_grid, lwd = 0.5)
lines(t_ca, tot_obs, col = "#9AA5B4", lwd = 0.9)
lines(t_ca, tot_fit, col = pal_dark, lwd = 1.25)
lines(t_ca, tot_bg, col = "#D55E00", lwd = 1.5, lty = 2)
lines(t_ca, rowSums(bg_ca_true * 20), col = "#222222", lwd = 1.0, lty = 3)
legend("topright", bty = "n", cex = 0.76, ncol = 2,
       legend = c("Observed", "Fitted mean", "Fitted bleach", "True bleach"),
       col = c("#9AA5B4", pal_dark, "#D55E00", "#222222"),
       lty = c(1, 1, 2, 3), lwd = c(0.9, 1.25, 1.5, 1.0))

# Panel (b): Individual fast & slow bi-exponential transients
par(mar = c(3.0, 3.6, 1.9, 0.6), mgp = c(1.9, 0.5, 0), tcl = -0.22, las = 1)
true_curves <- sweep(H_ca_true, 2, rowSums(S_ca_true) * 20, "*")
hat_curves  <- sweep(H_ca_hat,  2, rowSums(S_ca_hat), "*")
ymax_ca <- max(true_curves, hat_curves) * 1.22
plot(t_ca, rep(0, T_frames), type = "n", ylim = c(0, ymax_ca),
     xlab = "Time (s)", ylab = "Event photon flux",
     main = sprintf("(b) Resolved transients (rank 8/8, min cos = %.4f)", min(H_ca_cos)),
     cex.main = 0.94, font.main = 2)
abline(h = pretty(c(0, ymax_ca)), col = pal_grid, lwd = 0.5)
for (k in seq_len(ncol(H_ca_hat))) {
  lines(t_ca, hat_curves[, k], col = pal_main[ev_neuron[k]], lwd = 1.65)
  lines(t_ca, true_curves[, k], col = "#111111", lwd = 0.85, lty = 2)
}
legend("topright", bty = "n", cex = 0.74, ncol = 3,
       legend = c(paste("N", 1:5, sep = ""), "Truth"),
       col = c(pal_main[1:5], "#111111"),
       lty = c(rep(1, 5), 2), lwd = c(rep(1.6, 5), 0.9))

# Panel (c): 2 x 5 spatial footprints + colorbar
pal_fp <- colorRampPalette(c("#F8FAFC", "#8FD3D6", "#0072B2", "#08182E"))(64)
S_ca_norm <- S_ca_hat / rowSums(S_ca_hat)
zmax_fp <- max(W_neurons, S_ca_norm)
for (neuron in 1:5) {
  par(mar = c(0.3, 0.4, 1.4, 0.4), pty = "s")
  image(1:6, 1:6, matrix(W_neurons[, neuron], 6, 6),
        col = pal_fp, zlim = c(0, zmax_fp), axes = FALSE, xlab = "", ylab = "",
        main = sprintf("%sTrue N%d", if (neuron == 1) "(c) " else "", neuron),
        cex.main = 0.84, font.main = 2)
  box(col = "#444444", lwd = 0.6)
}
for (neuron in 1:5) {
  par(mar = c(0.4, 0.4, 1.3, 0.4), pty = "s")
  ev_idx <- which(ev_neuron == neuron)
  w_est <- colMeans(S_ca_norm[ev_idx, , drop = FALSE])
  fp_cos <- sum(w_est * W_neurons[, neuron]) /
    (sqrt(sum(w_est^2)) * sqrt(sum(W_neurons[, neuron]^2)))
  image(1:6, 1:6, matrix(w_est, 6, 6),
        col = pal_fp, zlim = c(0, zmax_fp), axes = FALSE, xlab = "", ylab = "",
        main = sprintf("Est. N%d (%.4f)", neuron, fp_cos),
        cex.main = 0.80, font.main = 1)
  box(col = "#444444", lwd = 0.6)
}
# Colorbar
par(mar = c(0.8, 0.2, 1.5, 2.1), pty = "m", las = 1, tcl = -0.2, mgp = c(1.2, 0.35, 0))
zseq <- seq(0, zmax_fp, length.out = 64)
image(1, zseq, matrix(zseq, nrow = 1), col = pal_fp, axes = FALSE, xlab = "", ylab = "")
axis(4, at = round(seq(0, zmax_fp, length.out = 4), 2), cex.axis = 0.72)
box(col = "#444444", lwd = 0.6)
mtext("Weight", side = 3, line = 0.3, cex = 0.72)
dev.off()
cat("Saved figures/fig_calcium.pdf\n")

# ==============================================================================
# FIGURE 3: HPLC-DAD UV-Vis Spectroscopy (Gaussian Noise + EMG Peaks)
# ==============================================================================
cat("\n=== [3/4] Fitting HPLC-DAD UV-Vis Spectroscopy ===\n")
set.seed(123)
T_lc <- 240L
t_lc <- seq(0, 12, length.out = T_lc)
wl <- seq(210, 390, by = 2)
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

lc_mu    <- c(2.0,  2.7,  3.4,  6.4,  7.2,  8.2)
lc_sigma <- c(0.18, 0.20, 0.22, 0.20, 0.25, 0.22)
lc_tau   <- c(0.12, 0.35, 0.15, 0.14, 0.55, 0.18)
lc_amp   <- c(80,   95,   70,   90,   130,  75)

H_lc_true <- sapply(seq_along(lc_mu), function(k) emg_profile(t_lc, lc_mu[k], lc_sigma[k], lc_tau[k]))
S_lc_true <- rbind(
  lc_amp[1] * uv_spectrum(wl, c(225, 275),      c(12, 16),     c(1.0, 0.55)),
  lc_amp[2] * uv_spectrum(wl, c(235, 315),      c(14, 18),     c(0.8, 0.90)),
  lc_amp[3] * uv_spectrum(wl, c(218, 255, 345), c(10, 14, 16), c(1.0, 0.60, 0.70)),
  lc_amp[4] * uv_spectrum(wl, c(228, 285),      c(12, 15),     c(0.9, 0.75)),
  lc_amp[5] * uv_spectrum(wl, c(242, 330),      c(16, 22),     c(0.7, 1.00)),
  lc_amp[6] * uv_spectrum(wl, c(220, 268, 360), c(11, 14, 14), c(1.0, 0.50, 0.80))
)
grad_t <- 0.01 + 0.04 / (1 + exp(-(t_lc - 6.0) / 1.8))
wl_bg  <- exp(-(wl - 210) / 35)
bg_lc_true <- outer(grad_t, wl_bg)
mu_lc_true <- H_lc_true %*% S_lc_true + bg_lc_true
Y_lc <- mu_lc_true + matrix(rnorm(length(mu_lc_true), sd = 0.004), nrow = T_lc, ncol = m_wl)

g_init <- convKernel("gaussian", 45L, list(sigma = 5))
psf_lc <- estimatePSF(pmax(Y_lc, 0), family = gaussian("identity"), time = t_lc,
  standard = NULL, nwindows = 1L, precluster = 1L, ncores = 2L,
  control = list(kernel_est = g_init, maxiter = 0L))
B_lc <- splines::bs(t_lc, df = 5L, intercept = TRUE)

t_lc_fit <- system.time(
  fit_lc <- logconNMF(Y_lc, X = psf_lc$X, time = t_lc, background = B_lc,
    family = gaussian("identity"), precluster = FALSE,
    correlation = "auto", ncores = 2L,
    control = list(fusion_passes = 2L))
)[["elapsed"]]

H_lc_hat <- as.matrix(fit_lc$H)
S_lc_hat <- as.matrix(coef(fit_lc))
stopifnot(fit_lc$rank == length(lc_mu), !is.unsorted(fit_lc$apex_scan))
H_lc_cos <- diag(cos_sim(H_lc_true, H_lc_hat))
S_lc_cos <- diag(cos_sim(t(S_lc_true), t(S_lc_hat)))
area_lc_err <- 100 * abs(rowSums(S_lc_hat) - lc_amp) / lc_amp
cat(sprintf("HPLC-DAD: rank=%d/6, elapsed=%.2f s, min H cos=%.4f, min S cos=%.4f, med area err=%.2f%% (max=%.2f%%)\n",
            fit_lc$rank, t_lc_fit, min(H_lc_cos), min(S_lc_cos),
            median(area_lc_err), max(area_lc_err)))

cairo_pdf("figures/fig_hplc_dad.pdf", width = 7.16, height = 4.05, pointsize = 8.5)
layout(rbind(c(1, 1, 1, 2, 2, 2),
             c(3, 4, 5, 6, 7, 8)),
       heights = c(1.60, 1.10))

# Panel (a): Total UV-Vis absorbance + gradient baseline
par(mar = c(3.0, 3.6, 1.9, 0.6), mgp = c(1.9, 0.5, 0), tcl = -0.22, las = 1)
tot_lc_obs <- rowSums(Y_lc)
tot_lc_fit <- rowSums(fitted(fit_lc))
tot_lc_bg  <- rowSums(as.matrix(fit_lc$background) %*% as.matrix(fit_lc$alpha))
plot(t_lc, tot_lc_obs, type = "l", col = "#9AA5B4", lwd = 1.0,
     ylim = c(0, max(tot_lc_obs) * 1.22),
     xlab = "Retention time (min)", ylab = "Total absorbance (AU)",
     main = "(a) Total UV-Vis absorbance & gradient baseline",
     cex.main = 0.94, font.main = 2)
abline(h = pretty(c(0, max(tot_lc_obs))), col = pal_grid, lwd = 0.5)
lines(t_lc, tot_lc_obs, col = "#9AA5B4", lwd = 1.0)
lines(t_lc, tot_lc_fit, col = pal_dark, lwd = 1.3)
lines(t_lc, tot_lc_bg, col = "#D55E00", lwd = 1.5, lty = 2)
lines(t_lc, rowSums(bg_lc_true), col = "#222222", lwd = 1.0, lty = 3)
legend("topright", bty = "n", cex = 0.75, ncol = 2,
       legend = c("Observed", "Fitted mean", "Fitted gradient", "True gradient"),
       col = c("#9AA5B4", pal_dark, "#D55E00", "#222222"),
       lty = c(1, 1, 2, 3), lwd = c(1.0, 1.3, 1.5, 1.0))

# Panel (b): Individual tailed EMG elution profiles
par(mar = c(3.0, 3.6, 1.9, 0.6), mgp = c(1.9, 0.5, 0), tcl = -0.22, las = 1)
true_elut <- sweep(H_lc_true, 2, lc_amp, "*")
hat_elut  <- sweep(H_lc_hat,  2, rowSums(S_lc_hat), "*")
ymax_lc <- max(true_elut, hat_elut) * 1.24
plot(t_lc, rep(0, T_lc), type = "n", ylim = c(0, ymax_lc),
     xlab = "Retention time (min)", ylab = "Component absorbance (AU)",
     main = sprintf("(b) Resolved tailed EMG peaks (rank 6/6, min cos = %.4f)", min(H_lc_cos)),
     cex.main = 0.94, font.main = 2)
abline(h = pretty(c(0, ymax_lc)), col = pal_grid, lwd = 0.5)
for (k in 1:6) {
  lines(t_lc, hat_elut[, k], col = pal_main[k], lwd = 1.65)
  lines(t_lc, true_elut[, k], col = "#111111", lwd = 0.85, lty = 2)
}
legend("topright", bty = "n", cex = 0.74, ncol = 4,
       legend = c(paste0("C", 1:6), "Truth"),
       col = c(pal_main, "#111111"),
       lty = c(rep(1, 6), 2), lwd = c(rep(1.6, 6), 0.9))

# Panel (c): 1 x 6 continuous UV-Vis absorbance spectra
S_lc_true_n <- S_lc_true / apply(S_lc_true, 1, max)
S_lc_hat_n  <- S_lc_hat  / apply(S_lc_hat,  1, max)
for (k in 1:6) {
  par(mar = c(2.9, if (k == 1) 3.1 else 1.1, 1.8, 0.35),
      mgp = c(1.8, 0.45, 0), tcl = -0.2, las = 1)
  plot(wl, S_lc_hat_n[k, ], type = "l", col = pal_main[k], lwd = 1.6,
       ylim = c(0, 1.12), xlim = c(210, 390),
       xlab = if (k == 3) "Wavelength (nm)" else "",
       ylab = if (k == 1) "Rel. abs." else "",
       yaxt = if (k == 1) "s" else "n",
       xaxt = "n",
       main = sprintf("%sC%d (%.4f)", if (k == 1) "(c) " else "", k, S_lc_cos[k]),
       cex.main = 0.80, font.main = 2, cex.axis = 0.78)
  axis(1, at = c(220, 300, 380), cex.axis = 0.76)
  if (k > 1) axis(2, at = c(0, 0.5, 1.0), labels = FALSE)
  abline(h = c(0, 0.5, 1.0), col = pal_grid, lwd = 0.45)
  lines(wl, S_lc_hat_n[k, ], col = pal_main[k], lwd = 1.6)
  lines(wl, S_lc_true_n[k, ], col = "#111111", lwd = 0.8, lty = 2)
  box(col = "#333333", lwd = 0.6)
}
dev.off()
cat("Saved figures/fig_hplc_dad.pdf\n")

# ==============================================================================
# FIGURE 4: 16-Sample GIC Convergence + Multiset MCR/Tensor Window Benchmark
# ==============================================================================
cat("\n=== [4/4] Plotting GIC Convergence & Multiset Window Benchmark ===\n")
tr <- read.csv("data/gic-trace.csv", stringsAsFactors = FALSE)
gap <- read.csv("data/gic-gap.csv", stringsAsFactors = FALSE)
tr_std <- tr[tr$start == "standard", ]
n <- nrow(tr_std)
stopifnot(n >= 2L, !is.unsorted(tr_std$sweep), isTRUE(all.equal(tr_std$GIC[n],gap$fitted_gic)))
controls <- read.csv("../NMFbenchmarks/inst/benchmarks/window-results.csv")
native <- read.csv("../NMFbenchmarks/inst/benchmarks/joint-gcmsprime.csv")
ref <- subset(controls, samples == 16L)
ix <- match(c("warm:MCR-ALS", "warm:ALS", "given:MCR-ALS", "correlation:MCR-ALS",
              "given:ALS", "correlation:ALS", "warm:CP", "warm:PARAFAC2"),
            paste(ref$arm, ref$method, sep = ":"))
stopifnot(!anyNA(ix), nrow(native) == 1L)
med <- c(native$median_tp_area_error_pct, ref$median_tp_area_error_pct[ix])
lo <- c(native$q25_tp_area_error_pct, ref$q25_tp_area_error_pct[ix])
hi <- c(native$q75_tp_area_error_pct, ref$q75_tp_area_error_pct[ix])
stopifnot(all(0 < lo & lo <= med & med <= hi))

cairo_pdf("figures/fig_multisample_bench.pdf", width = 7.16, height = 3.03, pointsize = 8.5)
layout(matrix(c(1, 2), nrow = 1), widths = c(1, 1.05))

# All checkpoints are retained in the order recorded by the fitter.
par(mar = c(3.2, 3.7, 2.0, 0.55), mgp = c(2.1, 0.55, 0), tcl = -0.25, las = 1)
y <- tr_std$GIC/1e6
s <- tr_std$sweep
plot(s, y, type = "n", xlab = "Coupled refinement sweep",
     ylab = "Original-ion GIC (millions)",
     main = "(a) Full 16-sample fit", cex.main = 1, font.main = 2)
grid(col = pal_grid, lwd = 0.55)
lines(s, y, col = "#0072B2", lwd = 1.85)
points(s, y, pch = 16, cex = .56, col = "#0072B2")
points(s[c(1,n)], y[c(1,n)], pch = 21, bg = c("white","#0072B2"),
       col = pal_dark, lwd = 1.15, cex = .96)
legend("topright", bty = "n", cex = .81, text.col = pal_dark,
       legend = c(sprintf("Initial rank  %s", format(tr_std$rank[1], big.mark = ",")),
                  sprintf("Final rank  %s", format(tr_std$rank[n], big.mark = ",")),
                  sprintf("Peak calls  %s", format(tr_std$calls[n], big.mark = ",")),
                  sprintf("Final GIC  %.3f million", y[n])))
box(col = "#333333", lwd = 0.65)

par(mar = c(3.2, 8.0, 2.0, 0.8), mgp = c(2.0, 0.5, 0), tcl = -0.22, las = 1)
methods_lbl <- c("logconNMF (auto)", "MCR-ALS (ctrl)", "R ALS (ctrl)",
                 "MCR-ALS (K=15)", "MCR-ALS (PA)", "R ALS (K=15)", "R ALS (PA)",
                 "CP (ctrl)", "PARAFAC2 (ctrl)")
colours <- c("#0072B2", "#267962", "#AA6800", "#267962", "#267962",
             "#AA6800", "#AA6800", "#995783", "#BE421A")
y <- rev(seq_along(methods_lbl))
plot(NA, xlim = c(min(lo)*.8, max(hi)*1.3), ylim = c(.4, length(y)+.6),
     log = "x", yaxt = "n", xaxt = "n",
     xlab = "Absolute area error (%, log scale)", ylab = "",
     main = "(b) 150-scan window", cex.main = 1, font.main = 2)
xt <- c(.02,.05,.1,.2,.5,1,2,5,10,20,50,100)
axis(1, at = xt, labels = as.character(xt), cex.axis = .86)
axis(2, at = y, labels = methods_lbl, tick = FALSE, cex.axis = .80)
abline(v = xt, col = pal_grid, lwd = .6)
segments(lo,y,hi,y,col=colours,lwd=2.1)
points(med,y,pch=21,bg=colours,col="white",cex=1.15,lwd=.8)
box(col = "#333333", lwd = .65)
dev.off()
cat("Saved figures/fig_multisample_bench.pdf\n")

# Print exact summary tables for manuscript cross-checking
cat("\n=== VERIFIED METRIC SUMMARY FOR MANUSCRIPT ===\n")
cat("Calcium imaging per-event table:\n")
print(data.frame(
  Event = 1:8, Neuron = ev_neuron, tau_d = ev_taud,
  true_apex = round(t_ca[apply(H_ca_true, 2, which.max)], 2),
  fit_apex  = round(t_ca[fit_ca$apex_scan], 2),
  H_cos = round(H_ca_cos, 4), S_cos = round(S_ca_cos, 4),
  area_err = round(area_ca_err, 2)
))
cat("\nHPLC-DAD per-compound table:\n")
print(data.frame(
  Comp = 1:6, tau = lc_tau,
  true_apex = round(t_lc[apply(H_lc_true, 2, which.max)], 2),
  fit_apex  = round(t_lc[fit_lc$apex_scan], 2),
  H_cos = round(H_lc_cos, 4), S_cos = round(S_lc_cos, 4),
  area_err = round(area_lc_err, 2)
))

measure <- function(label, fit, truth, h, v, err, sec) {
  data.frame(example=label, true_rank=truth, fitted_rank=fit$rank,
             seconds=sec, min_profile_cosine=min(h), median_profile_cosine=median(h),
             min_spectral_cosine=min(v), median_spectral_cosine=median(v),
             median_area_error_pct=median(err), max_area_error_pct=max(err))
}
metrics <- rbind(measure("Calcium imaging",fit_ca,8,H_ca_cos,S_ca_cos,area_ca_err,t_ca_fit),
                 measure("HPLC-DAD",fit_lc,6,H_lc_cos,S_lc_cos,area_lc_err,t_lc_fit))
write.csv(metrics, "data/application-results.csv", row.names=FALSE)
print(metrics)
