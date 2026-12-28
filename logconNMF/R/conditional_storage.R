# File-backed working arrays for the original-ion conditional objective.
# Samples reuse observed files and cache or reconstruct predictions. Profiles retain
# contiguous support spans, while the spectrum matrix is shared across samples.
# Sweep implementations below pass writable local buffers to the native kernels.
cc_single_dictionary <- function(x,price) {
  init <- read_init_shape(x$init)
  p <- as.matrix(x$initial_p)
  count <- x$norms
  K <- nrow(p)
  m <- ncol(p)
  lo <- x$warp[x$grid[,1L]]
  hi <- x$warp[x$grid[,2L]]
  bands <- unname(cbind(lo,hi))
  x$h <- profiles_from(init %*% Matrix::Diagonal(x=count))
  x$initial_p <- x$norms <- NULL
  if (!K) return(list(p=p,bands=bands))
  heights <- numeric(K)
  for (j in seq_len(K)) {
    v <- x$h[,j]
    heights[j] <- max(v)
    if (!cc_feasible(x$t,v)) x$h[,j] <- cc_area_shape(x$t,v)
  }
  if (m==1L) return(list(p=p,bands=bands))
  unit <- cc_unit(p)
  todo <- rep(TRUE, K)
  gr <- list()
  for (j in order(-heights)) if (todo[j]) {
    ok <- todo & drop(unit %*% unit[j, ]) >= 0.97
    left_edge <- lo[j]
    right_edge <- hi[j]
    repeat {
      ids <- which(ok & hi >= left_edge & lo <= right_edge)
      left <- min(lo[ids])
      right <- max(hi[ids])
      if (left == left_edge && right == right_edge)
        break
      left_edge <- left
      right_edge <- right
    }
    todo[ids] <- FALSE
    gr[[length(gr) + 1L]] <- ids
  }
  if (length(gr) < K) {
    new <- matrix(0, length(gr), m)
    H <- profiles(length(x$t),length(gr))
    b <- matrix(0, length(gr), 2L)
    for (i in seq_along(gr)) {
      g <- gr[[i]]
      w <- sqrt(heights[g])
      new[i, ] <- colSums(p[g, , drop = FALSE] * w)/sum(w)
      H[, i] <- cc_area_shape(x$t, as.numeric(init[,g,drop=FALSE] %*% count[g]))
      b[i, ] <- c(min(lo[g]), max(hi[g]))
    }
    cost <- function(h, q) {
      sparse <- as_sparse(h)
      loss <- 0
      for (first in seq.int(1L,m,by=32L)) {
        ions <- seq.int(first,min(first+31L,m))
        bg <- if (is.null(x$implicit)) disk_stripe(x$bg$ptr,first,length(ions)) else
          x$bg[, ions, drop = FALSE]
        mu <- bg + as.matrix(sparse %*% q[,ions,drop=FALSE])
        loss <- loss + cc_deviance(disk_stripe(x$y$ptr,first,length(ions)),mu,x$phi)
      }
      loss + price * (sum(cc_faces(x$t,h)) + sum(q>0) - nrow(q))
    }
    if (cost(H, new) < cost(x$h, p)) {
      x$h <- H
      return(list(p = new, bands = b))
    }
  }
  return(list(p = p, bands = bands))
}

cc_prepare_lift <- function(part, group, price, threads) {
  x <- new.env(parent = emptyenv())
  x$init <- as(part$H, "dgCMatrix")
  x$initial_p <- as.matrix(part$S)
  x$y <- if (is.character(part$observed))
    sinmf_read_matrix_file(part$observed, nrow(x$init), length(group)) else as.matrix(part$observed)
  x$z <- unclass(as.matrix(part$background))
  if (!is.double(x$y)) storage.mode(x$y) <- "double"
  if (!is.double(x$z)) storage.mode(x$z) <- "double"
  x$alpha <- as.matrix(part$alpha) + 0
  x$t <- as.double(part$time)
  x$warp <- as.double(part$aligned)
  x$grid <- if (is.null(part$windows)) conditional_windows(x$init) else part$windows
  x$phi <- part$spec$dispersion
  n <- length(x$t)
  if (!identical(dim(x$y), c(n, length(group))) || length(x$warp) != n ||
      any(!is.finite(x$t)) || any(!is.finite(x$warp)) || any(diff(x$t) <= 0) ||
      any(diff(x$warp) <= 0) || nrow(x$init) != n || nrow(x$z) != n ||
      ncol(x$z) != nrow(x$alpha) || nrow(x$initial_p) != ncol(x$init) ||
      ncol(x$initial_p) != ncol(x$alpha) || !is.finite(x$phi) || x$phi <= 0)
    stop("Invalid count dictionary or registration.")
  x$width <- max(cc_width(x), if (length(x$t) > 1) 3 * median(diff(x$warp)) else 0)
  if (isTRUE(part$grouped_dictionary) || ncol(x$initial_p) != ncol(x$y))
    cc_lift(x, x$initial_p, group, price, threads) else x$bg <- pmax(x$z %*% x$alpha + 1e-08, 1e-08)
  # Once the lift is complete, store local spline bases once in compressed
  # column format. Dense user designs retain their ordinary matrix layout.
  if (length(x$z) >= 4096L && 2 * sum(x$z != 0) < length(x$z))
    x$z <- as(x$z, "dgCMatrix")
  x
}

cc_prepare_reference <- function(part, ref, group, price, threads) {
  h <- cc_feasible_reference(ref$H,part$time)
  y <- if (is.character(part$observed))
    sinmf_read_matrix_file(part$observed,nrow(h),length(group)) else as.matrix(part$observed)
  B <- methods::as(unclass(as.matrix(part$background)), "dgCMatrix")
  coef <- cc_weighted_nnls(cbind(h,B),y,part$spec$dispersion)
  part$H <- h
  part$S <- coef[seq_len(ncol(h)),,drop=FALSE]
  part$alpha <- coef[ncol(h)+seq_len(ncol(B)),,drop=FALSE]
  part$observed <- y
  part$windows <- conditional_windows(h)
  part$grouped_dictionary <- FALSE
  x <- cc_prepare_lift(part,group,price,threads)
  x$id <- ref$id
  x$norms <- rowSums(x$initial_p)
  x
}

cc_matrix_overlap_groups <- function(h) {
  live <- which(colSums(h) > 0)
  if (length(live) < 2L)
    return(list())
  limits <- vapply(live, function(j) range(which(h[, j] >= 0.5 * max(h[, j]))), integer(2))
  o <- order(limits[1, ], limits[2, ], live)
  limits <- limits[, o, drop = FALSE]
  groups <- cumsum(c(TRUE, limits[1, -1] > utils::head(cummax(limits[2, ]), -1)))
  Filter(function(x) length(x) > 1L, split(live[o], groups))
}

cc_matrix_profile_ranges <- function(h) {
  a <- as(h, "dgCMatrix")
  live <- which(diff(a@p) > 0L)
  bounds <- cbind(rep(Inf, ncol(h)), rep(-Inf, ncol(h)))
  bounds[live, 1L] <- a@i[1L + a@p[live]] + 1L
  bounds[live, 2L] <- a@i[a@p[live + 1L]] + 1L
  bounds
}

subscript <- function(i,n) {
  if (!length(i)) return(integer())
  if (anyNA(i)) stop("Missing disk-array index")
  if (is.logical(i) || any(i < 0)) i <- seq_len(n)[i]
  if (anyNA(i) || any(!is.finite(i)) || any(i != floor(i)) || any(i>n))
    stop("Invalid disk-array index")
  as.integer(i[i != 0L])
}

observed_disk <- function(path, y, directory, stream = FALSE) {
  ptr <- if (is.character(path)) disk_observed(path, nrow(y), ncol(y), directory, stream)
  if (is.null(ptr)) return(new_disk(y, directory = directory))
  structure(list(ptr = ptr, dim = dim(y), path = path), class = "ooc_matrix")
}

new_disk <- function(a, tile=96L, directory=tempdir()) {
  path <- tempfile("array-", tmpdir=directory, fileext=".bin")
  structure(list(ptr=disk_make(path, as.matrix(a), tile), dim=dim(a), path=path), class="ooc_matrix")
}

profiles <- function(n,k,ptr=span_new(n,k)) structure(list(ptr=ptr,dim=as.integer(c(n,k))),class="ooc_profiles")

profiles_from <- function(a) {
  if(inherits(a,"ooc_profiles"))return(a)
  a <- as(a,"dgCMatrix")
  h <- profiles(nrow(a),ncol(a))
  span_from_csc(h$ptr,a@i,a@p,a@x)
  h
}

select_h <- function(h,ids) profiles(nrow(h),length(ids),span_select(h$ptr,ids))

as_sparse <- function(h) {
  if (!inherits(h,"ooc_profiles")) return(as(h,"dgCMatrix"))
  a <- span_csc(h$ptr)
  methods::new("dgCMatrix",i=a$i,p=a$p,x=a$x,Dim=h$dim)
}

# Force the file handle in a separate call frame. An accessor created in
# bind_matrix's frame could retain the original dense input after writing it.
disk_binding <- function(handle) {
  force(handle)
  function(value) {
    if (!missing(value)) {
      if (inherits(value, "ooc_matrix")) {
        handle <<- value
      } else {
        disk_store_stripe(handle$ptr, 1L, as.matrix(value))
      }
    }
    handle
  }
}

bind_matrix <- function(x,key,a) {
  if (!inherits(a,"ooc_matrix")) {
    directory <- if (is.null(x$directory)) tempdir() else x$directory
    a <- new_disk(a,directory=directory)
  }
  makeActiveBinding(key,disk_binding(a),x)
}

cc_faces <- function(time,h,validate=FALSE) if(inherits(h,"ooc_profiles"))
  span_stats(h$ptr,time,1L,validate) else cc_matrix_faces(time,as.matrix(h),validate)

sample_threads <- function(data) {
  if(!length(data) || is.null(data[[1L]]$threads))return(1L)
  max(1L,min(length(data),data[[1L]]$threads))
}

cc_local_window <- function(sample,spectra,components,ions,si,floor_background){
  bounds <- span_bounds(sample$h$ptr,components)
  if(!length(bounds))return(NULL)
  rows <- seq.int(bounds[1L],bounds[2L])
  h <- sample$h[rows,components,drop=FALSE]
  old <- sample$mu[rows,ions,drop=FALSE]
  off <- pmax(old-h %*% spectra[components,ions,drop=FALSE],
              if(floor_background)sample$bg[rows,ions,drop=FALSE] else 1e-8)
  list(si=si,r=rows,t=sample$t[rows],y=sample$y[rows,ions,drop=FALSE],off=off,old=old,h=h,phi=sample$phi)
}

cc_support_sweep <- function(data,spectra,order,price)disk_support(data,spectra,order,price,sample_threads(data))

native_sample <- function(x,first,width,profile=FALSE,reuse=NULL) {
  a <- if(is.null(reuse))new.env(parent=emptyenv()) else reuse
  a$ptr <- x$h$ptr;a$t <- x$t;a$warp <- x$warp;a$width <- x$width;a$phi <- x$phi
  if(profile) a$bg <- matrix(0,0,0)
  a$alpha <- x$alpha[,seq.int(first,length.out=width),drop=FALSE]
  a$z <- x$z
  a
}

cc_profile_sweep <- function(data,spectra,order,bands,price,birth,threads,missing_only=FALSE){
  if(!length(order))return(0)
  if(!birth)data<-data[span_participating(data,order)]
  if(!length(data))return(0)
  rebuild <- !is.null(data[[1L]]$implicit)
  direct <- if (rebuild) rep(FALSE, length(data)) else profile_tile_plan(data,order,bands,birth)
  delta<-if(any(direct))tile_profile_sweep(data[direct],spectra,order,bands,price,birth,
                                           min(threads,sum(direct)),missing_only) else 0
  data<-data[!direct]
  if(!length(data))return(delta)
  # Dense passes use sequential I/O within a bounded sample block.
  bytes <- max(vapply(data,function(x)16*prod(as.double(dim(x$y))),0))
  step <- max(1L,min(threads,floor(cc_budget(data[[1L]],"profile_MiB",1536L)*1024^2/bytes)))
  pool<-vector("list",step)
  for(first in seq.int(1L,length(data),by=step)){
    ix <- seq.int(first,min(length(data),first+step-1L))
    for(j in seq_along(ix))pool[[j]]<-native_sample(data[[ix[j]]],1L,ncol(spectra),TRUE,pool[[j]])
    slab<-pool[seq_along(ix)]
    cc_read_sweep(data[ix], slab, 1L, ncol(spectra), TRUE, threads)
    delta <- delta+span_profile_sweep(slab,spectra,order,bands,price,birth,min(threads,length(ix)),missing_only)
    if (!rebuild) disk_sweep_io(data[ix], slab, 1L, ncol(spectra), TRUE, TRUE, threads)
    rm(slab)
  }
  delta
}

restricted_spectra<-function(data,spectra,order,price,track,threads){
  if(!length(order))return(0)
  selected<-lapply(data,function(x)span_selected_rows(x$h$ptr,order))
  active<-which(vapply(selected,function(a)length(a$rows)>0,TRUE))
  if(!length(active))return(0)
  selected<-selected[active];data<-data[active]
  n<-sum(vapply(selected,function(a)length(a$rows),0L))
  budget<-cc_budget(data[[1L]],"stripe_MiB",768L)*1024^2
  m<-ncol(spectra);step<-max(1L,min(m,floor(budget/(16*n))))
  delta<-0
  for(first in seq.int(1L,m,by=step)){
    columns<-seq.int(first,min(m,first+step-1L))
    slab<-Map(function(x,shape){
      s<-new.env(parent=emptyenv())
      s$ptr<-shape$ptr;s$phi<-x$phi;s$width<-x$width;s$t<-s$warp<-numeric()
      s$bg<-s$z<-s$alpha<-matrix(0,0L,0L)
      s$y<-disk_selected_stripe(x$y$ptr,shape$rows,first,length(columns))
      s$mu <- if (is.null(x$implicit))
        disk_selected_stripe(x$mu$ptr,shape$rows,first,length(columns)) else
        x$mu[shape$rows,columns,drop=FALSE]
      s
    },data,selected)
    p<-spectra[order,columns,drop=FALSE]
    delta<-delta+span_spectral_stripe(slab,p,seq_along(order),price,track,threads,FALSE)
    cc_write_block(spectra,order,columns,p)
    if (is.null(data[[1L]]$implicit)) for(i in seq_along(data))disk_store_selected(data[[i]]$mu$ptr,selected[[i]]$rows,first,slab[[i]]$mu)
    rm(slab)
  }
  delta
}

cc_spectrum_sweep <- function(data,spectra,order,price,track,threads,background=TRUE){
  m <- ncol(spectra)
  # One writer per ion. A mapped view can be used in place, avoiding
  # three full reads and two full writes per alternating sweep.
  if(length(order) && length(data) &&
     all(vapply(data, function(x) isTRUE(attr(x$y$ptr,"mapped")) &&
       isTRUE(attr(x$mu$ptr,"mapped")) && isTRUE(attr(x$bg$ptr,"mapped")), TRUE))) {
    slab<-lapply(data, function(x) {
       a<-native_sample(x,1L,m)
       a$y<-x$y$ptr; a$mu<-x$mu$ptr; a$bg<-x$bg$ptr
       a
    })
    delta<-span_spectral_stripe(slab,spectra,order,price,track,threads,background)
    if(background)for(j in seq_along(data))data[[j]]$alpha<-slab[[j]]$alpha
    span_normalize(data,spectra,order)
    return(delta)
  }
  n <- sum(vapply(data,function(x)length(x$t),0L))
  budget <- cc_budget(data[[1L]],"stripe_MiB",768L)*1024^2
  step <- max(1L,min(m,floor(budget/(24*n))))
  delta <- if(!background)restricted_spectra(data,spectra,order,price,track,threads) else 0
  slab<-vector("list",length(data))
  if(background)for(first in seq.int(1L,m,by=step)){
    cols <- seq.int(first,min(m,first+step-1L))
    for(j in seq_along(data))slab[[j]]<-native_sample(data[[j]],first,length(cols),reuse=slab[[j]])
    cc_read_sweep(data, slab, first, length(cols), FALSE, threads)
    p <- spectra[,cols,drop=FALSE]
    delta <- delta+span_spectral_stripe(slab,p,order,price,track,threads,background)
    cc_write_block(spectra,seq_len(nrow(p)),cols,p)
    if (is.null(data[[1L]]$implicit)) disk_sweep_io(data, slab, first, length(cols), FALSE, TRUE, threads)
    for(j in seq_along(data)){
      x <- data[[j]]
      x$alpha[,cols] <- slab[[j]]$alpha
    }
  }
  span_normalize(data,spectra,order)
  delta
}

append_split_shape<-function(h){
  span_append_column(h$ptr)
  h$dim[2L]<-h$dim[2L]+1L
  h
}

lift_sweep<-function(x,p,ids,price,threads){
  x$ptr<-x$h$ptr
  span_spectral_stripe(list(x),p,ids,price,FALSE,threads,TRUE)
  span_normalize(list(x),p,ids)
}

restart_mean<-function(x,h,p,rows,ions,from,to){
  signal<-function(ids)as.matrix(h[rows,ids,drop=FALSE]%*%p[ids,ions,drop=FALSE])
  pmax(x$mu[rows,ions,drop=FALSE]-signal(from)+signal(to),1e-8)
}

materialize_part <- function(part) {
  if(is.null(part$start_file))return(part)
  a<-readRDS(part$start_file)
  fields<-c("observed","time","aligned","windows")
  a[fields]<-part[fields]
  a
}

stream_registered <- function(meta,dirs,key,groups,axis,method,align,window) {
  parts<-lapply(seq_along(meta),function(i){
    x<-meta[[i]]
    a<-readRDS(x[[key]])
    landmarks<-sinmf_landmarks(a$H,x$time)
    b<-landmarks$windows
    width<-pmax(stats::median(diff(x$time)),x$time[b[,2L]]-x$time[b[,1L]])
    list(start_file=x[[key]],observed=file.path(dirs[i],"observed.bin"),
         initial_method=x$initial_method,
         time=x$time,spec=a$spec,windows=b,n=nrow(a$S),
         anchors=sinmf_profile_anchors(a$H,a$S,x$time,width,landmarks))
  })
  alignment <- sinmf_store_alignment(parts,meta,groups,axis,method,align,window)
  for(i in seq_along(parts))parts[[i]]$aligned<-alignment$maps[[i]]$evaluate(meta[[i]]$time)
  list(parts=parts,alignment=alignment)
}

save_init_shape <- function(h,directory){
  path<-tempfile("shape-",tmpdir=directory,fileext=".rds")
  saveRDS(h,path,compress=FALSE)
  path
}

read_init_shape <- function(h){
  if(!is.character(h))return(h)
  a<-readRDS(h)
  unlink(h)
  a
}

cc_column_mass <- function(h) if(inherits(h,"ooc_profiles")) span_stats(h$ptr,numeric(),0L) else Matrix::colSums(h)

#' @export
dim.ooc_matrix <- function(x) x$dim

#' @export
dim.ooc_profiles <- function(x) x$dim
#' @export
`[.ooc_matrix` <- function(x,i,j,...,drop=TRUE) {
  rows <- if(missing(i)) seq_len(x$dim[1]) else subscript(i,x$dim[1])
  cols <- if(missing(j)) seq_len(x$dim[2]) else subscript(j,x$dim[2])
  a <- if (is.null(x$model)) disk_slice(x$ptr,rows,cols) else
    cc_model_slice(x$model, rows, cols, x$background)
  if(drop) base::drop(a) else a
}
#' @export
`[.ooc_profiles` <- function(x,i,j,...,drop=TRUE) {
  rows <- if(missing(i)) seq_len(x$dim[1]) else subscript(i,x$dim[1])
  cols <- if(missing(j)) seq_len(x$dim[2]) else subscript(j,x$dim[2])
  a <- span_slice(x$ptr,rows,cols)
  if(drop) base::drop(a) else a
}
#' @export
`[<-.ooc_profiles` <- function(x,i,j,value) {
  rows <- if(missing(i)) seq_len(x$dim[1]) else subscript(i,x$dim[1])
  cols <- if(missing(j)) seq_len(x$dim[2]) else subscript(j,x$dim[2])
  if(missing(i) && inherits(value,"ooc_profiles")){
    stopifnot(ncol(value)==length(cols),nrow(value)==nrow(x))
    span_assign_columns(x$ptr,cols,value$ptr)
  } else if(missing(i) && length(value)==1L && value==0) {
    span_rescale(x$ptr,numeric(ncol(x)),cols)
  } else span_write(x$ptr,rows,cols,matrix(value,length(rows),length(cols)))
  x
}
#' @rawNamespace S3method(as.matrix,ooc_profiles)
as.matrix.ooc_profiles <- function(x,...) x[,,drop=FALSE]
#' @rawNamespace S3method(as.matrix,ooc_matrix)
as.matrix.ooc_matrix <- function(x,...) {
  if (is.null(x$model)) disk_stripe(x$ptr,1L,x$dim[2]) else x[,,drop=FALSE]
}


cc_screen_transfers <- function(data,spectra,first,second,fraction,threads) disk_screen(data,spectra,first,second,fraction,threads)

# Both likelihood paths choose the same richest reference and registered clock.
# Only two spectrum tables are needed at once to fit all independent warps.
sinmf_store_alignment <- function(parts,meta,groups,axis,method,align,window) {
  if (!align) return(list(maps=lapply(meta,function(x) list(evaluate=identity,method="identity")),
                           reference=1L,method="none"))
  spectrum <- function(i) {
    fit <- readRDS(parts[[i]]$start_file)
    p <- fit$S
    if (is.null(groups) || isTRUE(fit$grouped_dictionary) || ncol(p)!=length(axis))
      return(list(S=p))
    pooled <- aggregateChannels(p,groups,axis)
    list(S=pooled, original=p, informative=sum(colSums(pooled)>0)>1L)
  }
  geometry <- lapply(parts,`[[`,"anchors")
  ref <- which.max(vapply(parts,`[[`,0L,"n"))
  reference <- spectrum(ref)
  maps <- anchors <- vector("list",length(parts))
  maps[[ref]] <- list(evaluate=identity,method="reference")
  for (i in setdiff(seq_along(parts),ref)) {
    pair <- c(ref,i)
    query <- spectrum(i)
    spectra <- list(reference,query)
    # A single occupied group erases all spectral angles. Use the original
    # ions for this pair when both samples still have them.
    if (!is.null(reference$original) && !is.null(query$original) &&
        !(reference$informative && query$informative))
      spectra <- lapply(spectra,function(x) list(S=x$original))
    answer <- sinmf_estimate_alignment(spectra,meta[pair],method,
                        alignment_window=window,geometry=geometry[pair])
    maps[[i]] <- answer$maps[[2L]]
    anchors[i] <- answer$anchors[2L]
  }
  list(maps=maps,anchors=anchors,geometry=geometry,reference=ref,method=method)
}
