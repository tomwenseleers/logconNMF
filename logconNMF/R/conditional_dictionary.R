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
cc_sample <- function(part,group,price,threads,directory=tempdir(),multiple=TRUE) {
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
    x$raw <- if(nrow(raw))new_disk(raw,tile=1L,directory=directory) else raw
  }
  x$initial_p <- if(nrow(p))new_disk(p,tile=1L,directory=directory) else p
  x$y <- new_disk(input$y,directory=directory)
  bind_matrix(x,"bg",input$bg)
  bind_matrix(x,"mu",input$bg)
  x
}
cc_dictionary <- function(data,price,threads) {
  if (length(data)==1L) return(cc_single_dictionary(data[[1L]],price))
  a <- do.call(rbind,lapply(seq_along(data),function(i){
    x<-data[[i]];g<-x$grid
    data.frame(si=rep.int(i,nrow(g)),id=seq_len(nrow(g)),lo=x$warp[g[,1]],hi=x$warp[g[,2]],purity=x$purity)
  }))
  m<-ncol(data[[1]]$y)
  if(!nrow(a)){
    for(x in data){if(is.character(x$init))unlink(x$init);x$h<-profiles(length(x$t),0L)}
    return(list(p=matrix(0,0,m),bands=matrix(0,0,2)))
  }
  cap<-min(1024L,nrow(a))
  b<-matrix(0,cap,2L);q<-matrix(0,cap,m);u<-matrix(0,cap,m)
  n<-0L
  # The bin index accelerates the interval predicate. Final membership is
  # still tested against the exact continuous endpoints, in dictionary order.
  width<-max(median(a$hi-a$lo),.Machine$double.eps^.25)
  origin<-min(a$lo)
  bins<-new.env(hash=TRUE,parent=emptyenv())
  keys<-function(l,r) as.character(seq.int(floor((l-origin)/width),floor((r-origin)/width)))
  put<-function(i,l,r,previous=character()){
    for(key in setdiff(keys(l,r),previous))bins[[key]]<-c(bins[[key]],i)
  }
  candidates<-function(l,r){
    ks<-keys(l,r);ids<-sort(unique(as.integer(unlist(lapply(ks,function(k)bins[[k]]),use.names=FALSE))))
    ids[b[ids,1]<=r & b[ids,2]>=l]
  }
  for(i in order(-a$purity)){
    v<-data[[a$si[i]]]$raw[a$id[i],];unit<-v/max(sqrt(sum(v*v)),1e-80)
    ids<-candidates(a$lo[i],a$hi[i])
    if(length(ids)){
      ids<-head(ids[order(-drop(u[ids,,drop=FALSE]%*%unit))],8L)
      design<-t(u[ids,,drop=FALSE]);w<-cc_cone(design,unit)
      if(sum((unit-design%*%w)^2)<1-.98^2){
        j<-ids[which.max(w)]
        if(sum(u[j,]*unit)>.98){
          prev<-keys(b[j,1],b[j,2])
          b[j,]<-c(min(b[j,1],a$lo[i]),max(b[j,2],a$hi[i]))
          put(j,b[j,1],b[j,2],prev)
        }
        next
      }
    }
    n<-n+1L
    if(n>nrow(b)){
      extra<-nrow(b);b<-rbind(b,matrix(0,extra,2L))
      q<-rbind(q,matrix(0,extra,m));u<-rbind(u,matrix(0,extra,m))
    }
    cc_write_block(q,n,seq_len(m),matrix(v,1L))
    cc_write_block(u,n,seq_len(m),matrix(unit,1L))
    b[n,]<-c(a$lo[i],a$hi[i]);put(n,b[n,1],b[n,2])
  }
  ids<-seq_len(n);q<-q[ids,,drop=FALSE];u<-u[ids,,drop=FALSE];b<-b[ids,,drop=FALSE]
  for(x in data)x$raw<-x$purity<-NULL
  for(si in seq_along(data)){
    x<-data[[si]];t<-x$t;N<-length(t);width_s<-cc_width(x)
    at<-which(a$si==si);p<-as.matrix(x$initial_p)
    js<-ws<-vector("list",length(at))
    for(i in at){
      j<-a$id[i];c<-candidates(a$lo[i],a$hi[i]);if(!length(c))next
      c<-head(c[order(-drop(u[c,,drop=FALSE]%*%p[j,]))],8L)
      w<-cc_cone(t(u[c,,drop=FALSE]),p[j,]/max(sqrt(sum(p[j,]^2)),1e-60))*rowSums(u[c,,drop=FALSE])
      if(sum(w)>0){js[[j]]<-c[w>0];ws[[j]]<-x$norms[j]*w[w>0]/sum(w)}
    }
    co<-Matrix::sparseMatrix(i=rep(seq_along(js),lengths(js)),j=as.integer(unlist(js)),x=as.numeric(unlist(ws)),dims=c(length(at),n))
    start<-as(read_init_shape(x$init)%*%co,"dgCMatrix")
    bounds<-matrix(NA_real_,n,2L)
    for(k in which(diff(start@p)>0L)){
      ix<-seq.int(start@p[k]+1L,start@p[k+1L]);v<-start@x[ix];r<-start@i[ix[v>=.01*max(v)]]+1L
      bounds[k,]<-c(x$warp[r[1L]]-width_s,x$warp[tail(r,1L)]+width_s)
    }
    h<-profiles(N,n)
    for(left in seq.int(1L,N,by=128L)){
      rows<-seq.int(left,min(N,left+127L));w<-x$warp[rows]
      use<-which(bounds[,1L]<=max(w)&bounds[,2L]>min(w))
      if(!length(use))next
      mask<-outer(w,bounds[use,1L],">=")&outer(w,bounds[use,2L],"<")
      v<-as.matrix(start[rows,use,drop=FALSE]);v[!mask]<-0
      v<-cc_scan_unmix(x$y[rows,,drop=FALSE],x$bg[rows,,drop=FALSE],q[use,,drop=FALSE],v,mask,x$phi)
      span_write(h$ptr,rows,use,v)
    }
    ranges<-span_ranges(h$ptr)
    for(k in which(is.finite(ranges[,1]))){
      r<-seq.int(ranges[k,1L],ranges[k,2L])
      span_write(h$ptr,r,k,matrix(cc_area_shape(t[r],h[r,k]),ncol=1L))
    }
    x$h<-h
    x$initial_p<-x$norms<-NULL
  }
  list(p=q,bands=b)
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
