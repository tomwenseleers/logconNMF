# Rebuild the figure directly from the first four code examples in the tutorial.
# Run from the repository root with the installed package on the library path.
p <- "logconNMF/vignettes/articles"
x <- readLines(file.path(p, "estimate-psf.Rmd"), encoding = "UTF-8", warn = FALSE)
for (i in head(which(x == "```r"), 4L)) {
  j <- which(seq_along(x) > i & x == "```")[1L]
  invisible(eval(parse(text = x[(i + 1L):(j - 1L)])))
}
stopifnot(nrow(varying$psf_kernels) == 3L, length(g) == length(blind$g_hat))
normal <- function(x) as.numeric(x / sum(x))
lineset <- cbind(normal(g), normal(initial), normal(blind$g_hat), normal(calibrated$g_hat))
regions <- cbind(normal(g), t(varying$psf_kernels))
stopifnot(all(is.finite(lineset)), max(abs(colSums(regions) - 1)) < 1e-8)
print(rbind(colSums(lineset), sqrt(colSums((lineset-lineset[,1])^2))))
ragg::agg_png(file.path(p, "figures/psf-estimation.png"), width = 1680, height = 840, res = 170)
par(mfrow = c(1,2), mar = c(3.9, 3.9, 3.1, 0.7), mgp = c(2.4, .65, 0),
    las = 1, col.main = "#102d46", col.axis = "#425c70", col.lab = "#102d46", cex = .94)
draw <- function(h, heading, labels) {
  colours <- c("#182c3f", "#9d6381", "#02729f", "#078363")
  lty <- c(2, 1, 1, 1)
  t <- seq_len(nrow(h))-ceiling(nrow(h)/2)
  plot(t, h[,1], type = "n", xlab = "Offset (scans)", ylab = "",
       ylim = c(0,1.08*max(lineset,regions)), bty = "n", xaxs = "i", yaxs = "i")
  mtext("Fraction of signal", side = 2, line = 2.45, las = 0)
  title(heading, adj = 0, cex.main = 1.13)
  abline(h = axTicks(2),col = "#e3ebf2",lwd = .8)
  for (i in c(2:4,1))
    lines(t,h[,i],col = colours[i],lty = lty[i],lwd = 2.1)
  legend("topleft", labels, col = colours, lwd = 2.1, lty = lty, bty = "n", cex = .80,
         x.intersp = .55, seg.len = 1.35)
}
draw(lineset, "One common kernel", c("True", "Initial", "Blind", "Standard"))
draw(regions, "Three overlapping windows", c("True",paste("Window",1:3)))
invisible(dev.off())
