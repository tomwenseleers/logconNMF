cc_width <- function(x) {
  if (!nrow(x$grid))
    return(0)
  median(x$warp[x$grid[, 2L]] - x$warp[x$grid[, 1L]])
}
cc_unit <- function(p) p/pmax(sqrt(rowSums(p * p)), 1e-80)
cc_area_shape <- function(t, h) {
  if (!any(h > 0))
    return(h)
  z <- cc_log_shape(t, h)
  z * (sum(h)/max(sum(z), 1e-80))
}
cc_means <- function(x,p) {
  if (!is.null(x$implicit)) return(invisible(NULL))
  signal <- as.matrix(as_sparse(x$h) %*% p)
  x$mu <- pmax(as.matrix(x$bg)+signal,1e-8)
}
cc_weighted_nnls <- function(design,y,phi,start=NULL) {
  w <- 1/sqrt(phi*pmax(rowSums(y),1))
  X <- Matrix::Diagonal(x=w) %*% design
  scale <- sqrt(Matrix::colSums(X^2))
  scale[scale==0] <- 1
  if (is.null(start)) start <- matrix(0,ncol(X),ncol(y))
  if (!ncol(X)) return(start)
  X <- X %*% Matrix::Diagonal(x=1/scale)
  cc_gram_nnls(as(Matrix::crossprod(X),"generalMatrix"),as.matrix(Matrix::crossprod(X,y*w)),
               start*scale)/scale
}
cc_lift <- function (x, p, group, price, threads)
{
    count <- rowSums(p)
    x$h <- Matrix::drop0(x$init %*% Matrix::Diagonal(x = count))
    p <- p/pmax(count, 1e-100)
    design <- cbind(as_sparse(x$h), as(x$z, "dgCMatrix"))
    ion <- colSums(x$y)
    denom <- numeric(max(group))
    sums <- rowsum(ion, group, reorder = FALSE)
    denom[as.integer(rownames(sums))] <- sums[, 1]
    frac <- ion/pmax(denom[group], 1e-100)
    initial <- sweep(rbind(p, x$alpha)[, group, drop = FALSE], 2L, frac, "*")
    coef <- cc_weighted_nnls(design, x$y, x$phi, initial)
    K <- nrow(p)
    idx <- seq_len(K)
    p <- coef[idx, , drop = FALSE]
    size <- rowSums(p)
    p <- p/pmax(size, 1e-100)
    x$h <- profiles_from(Matrix::drop0(x$h %*% Matrix::Diagonal(x = size)))
    x$alpha <- coef[K + seq_len(ncol(x$z)), , drop = FALSE]
    x$bg <- pmax(x$z %*% x$alpha + 1e-08, 1e-08)
    cc_means(x, p)
    for (i in 1:2) lift_sweep(x, p, order(cc_column_mass(x$h), decreasing = TRUE), price, threads)
    area <- cc_column_mass(x$h)
    live <- which(area > 0)
    x$initial_p <- p[live, , drop = FALSE] * area[live]
    x$grid <- x$grid[live, , drop = FALSE]
    x$init <- as_sparse(select_h(x$h, live)) %*% Matrix::Diagonal(x = 1/area[live])
    x$h <- x$mu <- NULL
}
cc_sample <- function(part,group,price,threads,directory=tempdir(),multiple=TRUE,state=NULL) {
  input <- cc_prepare_lift(materialize_part(part),group,price,threads)
  x <- new.env(parent=emptyenv())
  x$threads <- threads
  x$directory <- directory
  for(key in c("alpha","t","warp","grid","phi","width","z"))x[[key]] <- input[[key]]
  x$init<-save_init_shape(input$init, directory)
  x$norms <- rowSums(input$initial_p)
  p <- input$initial_p/pmax(x$norms,1e-80)
  if (multiple) {
    raw <- p
    purity <- numeric(nrow(p))
    for(i in seq_len(nrow(p))){
      g <- x$grid[i,];core <- max(1,round((g[2]-g[1])/6))
      ix <- seq.int(max(1,g[3]-core),min(length(x$t),g[3]+core))
      y <- input$y[ix,,drop=FALSE];o<-input$bg[ix,,drop=FALSE];r<-pmax(y-o,0);h<-rowSums(r)
      v <- cc_local_spectrum(y/x$phi,o/x$phi,h/x$phi,p[i,],price)
      if(sum(v)>0)raw[i,]<-v/sum(v)
      purity[i] <- sum(r*r)/max(1,sum((r-tcrossprod(h,raw[i,]))^2)+x$phi*sum(y))
    }
    x$purity <- purity
    x$doublet <- identical(part$initial_method, "doublet")
    x$raw <- if (nrow(raw)) new_disk(raw, tile=1L, directory=directory) else raw
  }
  x$initial_p <- if(nrow(p))new_disk(p,tile=1L,directory=directory) else p
  x$y <- observed_disk(part$observed, input$y, directory, stream = !is.null(state))
  cc_bind_predictions(x, input$bg, state)
  x
}
cc_dictionary <- function(data, price, threads) {
  if (length(data)==1L) return(cc_single_dictionary(data[[1L]], price))
  intervals <- lapply(data, function(x) {
    g <- x$grid
    cbind(lo = x$warp[g[,1]], hi = x$warp[g[,2]], purity = x$purity)
  })
  a <- do.call(rbind, intervals)
  m <- ncol(data[[1L]]$y)
  if (!nrow(a)) {
    for (x in data) {
      if (is.character(x$init)) unlink(x$init)
      x$h <- profiles(length(x$t), 0L)
    }
    return(list(p = matrix(0, 0, m), bands = matrix(0, 0, 2)))
  }
  count <- vapply(intervals, nrow, 1L)
  width <- max(median(a[,2L]-a[,1L]), .Machine$double.eps^.25)
  # Read each spectrum directly from its file in purity order. Only accepted
  # directions enter the in-memory dictionary. Ties follow sample/peak order.
  pointers <- function(name) lapply(data, function(x) {
    if (inherits(x[[name]], "ooc_matrix")) x[[name]]$ptr
  })
  raw <- pointers("raw")
  ord <- order(-a[,3L])
  if (length(data) == 2L && all(vapply(data, function(x) isTRUE(x$doublet), TRUE))) {
    # Both apices can be mixed. Also offer the spectra fitted over whole
    # profiles, in the same purity order. The cone test removes duplicates.
    raw <- c(raw, pointers("initial_p"))
    ord <- c(ord, ord + nrow(a))
    a <- rbind(a, a)
    count <- rep(count, 2L)
  }
  pool <- pool_candidates(raw, m, a[,1L], a[,2L], ord,
                          rep(seq_along(count), count), sequence(count), width)
  n <- nrow(pool$p)
  for (x in data) x$raw <- x$purity <- NULL
  rm(raw)
  for (s in seq_along(data)) {
    x <- data[[s]]
    if (!count[s]) {
      if (is.character(x$init)) unlink(x$init)
      x$h <- profiles(length(x$t), n)
    } else {
      b <- pool_weights(pool$pool, t(as.matrix(x$initial_p)), x$norms,
                        intervals[[s]][,1L], intervals[[s]][,2L], threads)
      use <- which(b$keys>0L, arr.ind=TRUE)
      weights <- Matrix::sparseMatrix(i = use[,2L], j = b$keys[use],
        x = b$values[use], dims = c(count[s], n))
      h <- as(read_init_shape(x$init) %*% weights, "dgCMatrix")
      v <- pool_elution(as.matrix(x$y), as.matrix(x$bg), pool$p, x$warp, x$t,
                        h@p, h@i, h@x, cc_width(x), x$phi, threads)
      x$h <- profiles_from(Matrix::sparseMatrix(i = v$i, j = v$j, x = v$x,
                                               dims = c(length(x$t), n)))
    }
    x$initial_p <- x$norms <- NULL
  }
  list(p = pool$p, bands = pool$bands)
}
cc_feasible <- function(t, h) {
  pos <- which(h > 0)
  if (length(pos) < 2L)
    return(TRUE)
  if (any(diff(pos) != 1L))
    return(FALSE)
  if (length(pos) < 3L)
    return(TRUE)
  z <- log(h[pos])
  t <- t[pos]
  j <- seq.int(2L, length(z) - 1L)
  all(z[j - 1L] + (z[j + 1L] - z[j - 1L]) * (t[j] - t[j - 1L])/(t[j + 1L] - t[j - 1L]) - z[j] <= 1e-09)
}
