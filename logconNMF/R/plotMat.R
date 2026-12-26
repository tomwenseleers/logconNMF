#' Plot a (Possibly Sparse) Matrix as a False-Colour Image
#'
#' @description
#' Plot a numeric matrix (dense or sparse) as a raster image with a colour
#' gradient, optional block-averaging down-scaling for large matrices, and
#' gamma contrast enhancement. If row or column names are fully numeric, axis
#' tick labels reflect those numeric coordinates.
#'
#' @param M A numeric matrix or sparse matrix from the \pkg{Matrix} package.
#' @param maxresolution Integer maximum pixels per dimension after down-scaling,
#'   or `NULL` to disable down-scaling (default `2000`).
#' @param gamma Positive contrast exponent (`v^gamma`; default `0.13`).
#' @param axes Logical; draw axes using numeric dimnames when available (`TRUE`).
#' @param cols Character vector of colours.
#' @param signed Logical; preserve negative values via signed gamma (`FALSE`).
#' @param ... Additional arguments passed to [graphics::image()].
#'
#' @return Invisibly returns the result of [graphics::image()].
#' @seealso [graphics::image()], [grDevices::colorRampPalette()]
#' @examples
#' data(gcmsData1)
#' plotMat(gcmsData1, xlab = "Retention time (min)", ylab = "m/z")
#' @importFrom grDevices colorRampPalette
#' @export
plotMat <- function(M,
                    maxresolution = 2000,
                    gamma = 0.13,
                    axes = TRUE,
                    cols = grDevices::colorRampPalette(
                      c("black", "black", "blue", "green", "yellow", "orange", "red"))(1000),
                    signed = FALSE,
                    ...) {
  axis_values_from_names <- function(nms, n_out) {
    if (is.null(nms)) return(seq_len(n_out))
    v <- suppressWarnings(as.numeric(nms))
    if (length(v) == length(nms) && all(!is.na(v))) {
      seq(min(v), max(v), length.out = n_out)
    } else {
      seq_len(n_out)
    }
  }
  M2 <- if (!is.null(maxresolution)) downscale(M, maxresolution) else M
  M2 <- as.matrix(M2)
  M2[is.na(M2)] <- 0
  if (!signed) M2[M2 < 0] <- 0

  xvals <- axis_values_from_names(rownames(M), nrow(M2))
  yvals <- axis_values_from_names(colnames(M), ncol(M2))

  out <- graphics::image(
    x = seq_len(nrow(M2)),
    y = seq_len(ncol(M2)),
    z = if (signed) sign(M2) * abs(M2)^gamma else M2^gamma,
    col = cols,
    useRaster = TRUE,
    axes = FALSE,
    ...
  )

  if (isTRUE(axes)) {
    xticks_val <- pretty(xvals, n = 6)
    yticks_val <- pretty(yvals, n = 6)
    xticks_val <- xticks_val[xticks_val >= min(xvals) & xticks_val <= max(xvals)]
    yticks_val <- yticks_val[yticks_val >= min(yvals) & yticks_val <= max(yvals)]
    xticks_at <- if (length(xvals) == 1L) rep(1, length(xticks_val)) else
      stats::approx(x = xvals, y = seq_along(xvals), xout = xticks_val, rule = 2)$y
    yticks_at <- if (length(yvals) == 1L) rep(1, length(yticks_val)) else
      stats::approx(x = yvals, y = seq_along(yvals), xout = yticks_val, rule = 2)$y
    graphics::axis(side = 1, at = xticks_at, labels = xticks_val)
    graphics::axis(side = 2, at = yticks_at, labels = yticks_val, las = 1)
    graphics::box()
  }
  invisible(out)
}

downscale <- function(M, maxresolution = 2000) {
  rstride <- ceiling(nrow(M) / min(nrow(M), maxresolution))
  cstride <- ceiling(ncol(M) / min(ncol(M), maxresolution))
  M <- as.matrix(M)
  row_grp <- (seq_len(nrow(M)) - 1L) %/% rstride + 1L
  rsizes  <- tabulate(row_grp)
  M_rowmean <- rowsum(M, row_grp, reorder = FALSE) / rsizes
  col_grp <- (seq_len(ncol(M_rowmean)) - 1L) %/% cstride + 1L
  csizes  <- tabulate(col_grp)
  M_colmean <- rowsum(t(M_rowmean), col_grp, reorder = FALSE)
  t(M_colmean / csizes)
}
