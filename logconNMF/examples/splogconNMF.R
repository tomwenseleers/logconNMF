library(logconNMF)
set.seed(12)
n <- 300L
psf <- convKernel("gaussian", 21L, list(sigma = 2))
X <- convMatrix(psf, n)
H <- cbind(X[, c(45, 95, 160, 235)],
           pmax(0, 1 - abs(seq_len(n) - 185) / 22))
H <- H %*% Matrix::Diagonal(x = 1 / Matrix::colSums(H))
S <- matrix(rexp(5 * 8, rate = 1 / 3000), 5, 8)
B <- splines::bs(seq_len(n), df = 4, intercept = TRUE)
mu <- as.matrix(H %*% S) + B %*% matrix(20, 4, 8)
Y <- matrix(rpois(length(mu), mu), n, 8)
fit <- splogconNMF(X, Y, background = B, family = poisson("identity"),
  precluster = 4L, correlation = "none", ncores = 2L)
fit
c(compounds = fit$rank, GIC = GIC(fit), seconds = fit$seconds[["total"]])
# Broad profiles with nearly identical shapes can share complementary ion sets.
# A conservative fusion pass runs on all original channels after preclustering.
fit$contained_fusion
matplot(fit$H, type = "l", lty = 1, xlab = "Scan", ylab = "Elution profile")

# For overdispersed intensities, estimate one common noise scale from temporal
# differences. Selection and fusion use four groups; the result has all channels.
Yq <- 5 * matrix(rpois(length(mu), mu / 5), n, 8)
fitq <- splogconNMF(X, Yq, background = B, family = quasipoisson("identity"),
  precluster = 4L, correlation = "none", ncores = 2L)
GIC(fitq)

# Other identity-link choices include gaussian(), mgcv::nb(), Gamma(),
# nb1(dispersion=5, link="identity"), and
# gammaScale(scale=5, link="identity", censor=0.5).

\dontrun{
# Six co-eluting compounds, retaining all 670 mass channels.
data(gcmsData1)
Y <- gcmsData1
psf1 <- estimatePSF(Y, family = quasipoisson("identity"),
  standard = NULL, nwindows = 1L, precluster = 1L, ncores = 8L,
  control = list(kernel_est = convKernel("gaussian", 65L,
    list(sigma = 9)), maxiter = 0L))
X <- psf1$X
f1 <- splogconNMF(X, Y, background = matrix(1, nrow(Y), 1L),
  family = quasipoisson("identity"), precluster = 7L,
  correlation = "auto", ncores = 8L,
  control = list(initial_relaxed = FALSE, fusion_passes = 0L))
stopifnot(f1$rank == 6L)
c(compounds = f1$rank, GIC = GIC(f1), seconds = f1$seconds[["total"]])
matplot(as.numeric(rownames(Y)), as.matrix(f1$H), type = "l", lty = 1,
  xlab = "Retention time (min)", ylab = "Unit-area elution profile")

# Beer volatiles with a broad acid peak and a low-df spline background.
data(gcmsData2)
Y <- gcmsData2
time <- as.numeric(rownames(Y))
psf2 <- estimatePSF(Y, family = quasipoisson("identity"),
  standard = NULL, nwindows = 1L, precluster = 1L, ncores = 8L,
  control = list(kernel_est = convKernel("gaussian", 65L,
    list(sigma = 6)), maxiter = 0L))
X <- psf2$X
B <- splines::bs(time, df = 6L, intercept = TRUE)
f2 <- splogconNMF(X, Y, background = B,
  family = quasipoisson("identity"), precluster = 32L,
  correlation = "auto", ncores = 8L,
  control = list(initial_relaxed = TRUE, fusion_passes = 0L))
c(compounds = f2$rank, GIC = GIC(f2), seconds = f2$seconds[["total"]])
plotMat(fitted(f2), xlab = "Retention time (min)", ylab = "Mass (m/z)",
  main = "Fitted GC/MS chromatogram")
# gcmsDeco() adds CDF input, MSP/Excel export, and traces/heatmaps/profile plots.
}
