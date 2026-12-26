# Run Rscript logconNMF/pkgdown/build_applications.R from the repository root.
# Requires logconNMF, knitr and ragg.
# Use the same datasets, seeds and model fits as the three application tutorials.
chunk <- function(article, start, after = NULL) {
  path <- file.path("logconNMF/vignettes/articles", paste0(article, ".Rmd"))
  x <- readLines(path, encoding = "UTF-8", warn = FALSE)
  if (!is.null(after)) x <- x[seq.int(grep(after, x, fixed = TRUE)[1], length(x))]
  a <- which(x == start)[1]
  b <- which(seq_along(x) > a & x == "```")[1]
  stopifnot(is.finite(a), is.finite(b))
  parse(text = x[(a + 1L):(b - 1L)])
}
ms_data <- new.env()
ca <- new.env()
lc <- new.env()
invisible(eval(chunk("log-concave-nmf", "```r", "## Example 1"), ms_data))
invisible(eval(chunk("calcium-imaging", "```{r simulate-calcium}"), ca))
invisible(eval(chunk("calcium-imaging", "```{r fit-calcium}"), ca))
invisible(eval(chunk("hplc-dad", "```{r simulate-hplc}"), lc))
invisible(eval(chunk("hplc-dad", "```{r fit-hplc}"), lc))
stopifnot(ms_data$fit$rank == 6L, ca$fit$rank == 8L, lc$fit$rank == 6L,
          min(ca$H_cos, ca$S_cos, lc$H_cos, lc$S_cos) > 0.99)
print(rbind(calcium = c(profile = min(ca$H_cos), loading = min(ca$S_cos)),
            hplc = c(profile = min(lc$H_cos), loading = min(lc$S_cos))))

# Highlight the two fitted profiles with the greatest cosine similarity in each fit.
# Scaling is for display only. Each profile and loading has maximum one.
pair <- function(env) {
  h <- as.matrix(env$fit$H)
  p <- as.matrix(coef(env$fit))
  sim <- crossprod(sweep(h, 2, sqrt(colSums(h^2)), "/"))
  sim[lower.tri(sim, diag = TRUE)] <- -Inf
  idx <- as.integer(arrayInd(which.max(sim), dim(sim)))
  list(H = sweep(h, 2, apply(h, 2, max), "/"),
       P = p[idx, , drop = FALSE] / apply(p[idx, , drop = FALSE], 1, max),
       idx = idx)
}
ink <- "#0D253F"
lab <- "#425970"
grid <- "#DFE7ED"
colour <- c("#007D81", "#CA4D25")
axes <- function(main, xlim, xt, xlab, mirror = FALSE) {
  low <- if (mirror) -1.05 else -0.02
  plot.new()
  plot.window(xlim, c(low, 1.05), xaxs = "i", yaxs = "i")
  yt <- if (mirror) -1:1 else c(0, 0.5, 1)
  abline(h = yt, v = xt, col = grid, lwd = 1.3)
  abline(h = 0, col = "#A6B8C6", lwd = 1.6)
  axis(1, at = xt, tck = 0, col = NA, col.axis = lab)
  axis(2, at = yt, labels = abs(yt), tck = 0, col = NA, col.axis = lab)
  mtext(main, 3, 0.68, adj = 0, font = 2, cex = 1.06, col = ink)
  mtext(xlab, 1, 2.0, cex = 0.87, col = lab)
}
profiles <- function(z, main, x, at, xlab) {
  axes(main, range(c(x, at)), at, xlab)
  for (j in setdiff(seq_len(ncol(z$H)), z$idx))
    lines(x, z$H[, j], col = "#A6B8C6", lwd = 2.6)
  for (i in 1:2) {
    y <- z$H[, z$idx[i]]
    polygon(c(x, rev(x)), c(y, numeric(length(x))), border = NA,
            col = adjustcolor(colour[i], alpha.f = 0.09))
    span <- range(which(y > 0))
    use <- seq.int(max(1, span[1] - 1), min(length(y), span[2] + 1))
    lines(x[use], y[use], col = colour[i], lwd = 4)
    points(x[which.max(y)], 1, pch = 16, col = colour[i], cex = 0.87)
  }
}
plot_applications <- function(file) {
  ms <- pair(ms_data)
  events <- pair(ca)
  uv <- pair(lc)
  ragg::agg_png(file, width = 1860, height = 1520, res = 170, pointsize = 13)
  on.exit(dev.off())
  layout(matrix(1:6, 3, byrow = TRUE), widths = c(1.13, 1))
  par(mar = c(3.2, 2.6, 2.4, 0.9), mgp = c(1.7, 0.32, 0), las = 1,
      cex = 1, cex.axis = 0.83, family = "sans", lend = "round")
  profiles(ms, "GC–MS  ·  Elution profiles", ms_data$t_scan, seq(26.8, 27.2, .1),
           "Retention time (min)")
  mz <- as.numeric(colnames(ms_data$Y))
  axes("Mass spectra (mirror plot)", range(mz), seq(100, 600, 100), "Mass-to-charge ratio (m/z)", TRUE)
  for (i in 1:2) {
    used <- ms$P[i, ] > 0
    segments(mz[used], 0, mz[used], c(1,-1)[i] * ms$P[i, used],
             col = colour[i], lwd = 2.4)
  }
  profiles(events, "Two-photon calcium transients", ca$t_ca, seq(0, 30, 5), "Time (s)")
  plot.new()
  plot.window(c(0, 14), c(0, 6), asp = 1, xaxs = "i", yaxs = "i")
  mtext("Spatial footprints", 3, 0.68, adj = 0, font = 2, cex = 1.06, col = ink)
  for (i in 1:2) {
    x <- ca$grid_xy$x - 1 + (i - 1) * 8
    y <- ca$grid_xy$y - 1
    pal <- colorRampPalette(c("#EDF2F6", colour[i]))(101)
    rect(x, y, x + 1, y + 1, border = "white", lwd = 1.6,
         col = pal[1 + round(events$P[i, ] * 100)])
    text(mean(x) + 0.5, -0.85, sprintf("Event %d", events$idx[i]), col = colour[i],
         font = 2, cex = 0.86, xpd = NA)
  }
  mtext("6 × 6 regions of interest", 1, 2.0, cex = 0.87, col = lab)
  profiles(uv, "HPLC–DAD  ·  Elution profiles", lc$t_lc, seq(0, 12, 2), "Retention time (min)")
  axes("UV–visible spectra", range(lc$wl), seq(210, 390, 45), "Wavelength (nm)")
  for (i in 1:2) lines(lc$wl, uv$P[i, ], col = colour[i], lwd = 4)
}
plot_applications("logconNMF/pkgdown/assets/profiles-and-loadings.png")
