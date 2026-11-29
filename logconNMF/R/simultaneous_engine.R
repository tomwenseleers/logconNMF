sinmf_mean <- function(f,state) {
  ids<-state$map[f$gid]
  S<-state$P[ids,,drop=FALSE]*(f$area*state$scale[ids])
  as.matrix(f$H%*%S)*f$exposure + f$background%*%f$alpha*f$raw_exposure + f$offset
}
sinmf_loglik <- function(f,Y,mu) {
  slcn_loglik(Y,mu,f$kind,f$phi,f$theta,as.numeric(f$weights),as.integer(f$ncores),f$censor)
}
sinmf_score <- function(state,samples=seq_along(state$paths),penalty=TRUE) {
  values<-sinmf_apply(state$runtime,sinmf_tasks(state,samples,"score"),sinmf_sample_operation)
  ll<-0;for(value in values)ll<-ll+value
  -2*ll + if(penalty)state$lambda*((ncol(state$P)-1L)*length(unique(state$map))+state$L+state$nuisance_df) else 0
}
sinmf_checkpoint <- function(state,s,f,tag) {
  state$serial<-state$serial+1L
  state$paths[s]<-sinmf_checkpoint_sample(f,state$store$manifest$directory[s],paste0(tag,"_",state$serial))
  state
}
sinmf_profile_pass <- function(state,samples=seq_along(state$paths),roots=NULL,steps=4L,q=32L) {
  operation <- if(anyDuplicated(state$map)) "shared_profile" else "profile"
  sinmf_parallel_pass(state,samples,operation,roots,steps=steps,q=q)
}

sinmf_spectrum_pass <- function(state,samples=seq_along(state$paths),roots=NULL) {
  if(is.null(roots))roots<-sort(unique(state$map))
  if(!length(roots))return(state)
  m<-ncol(state$P);gradient<-information<-matrix(0,length(roots),m)
  tasks<-sinmf_tasks(state,samples,"gradient",roots)
  contributions<-sinmf_apply(state$runtime,tasks,sinmf_sample_operation)
  for(i in seq_along(samples)) {
    z<-contributions[[i]];if(is.null(z)||!length(tasks[[i]]$selected))next
    f<-readRDS(state$paths[samples[i]]);ids<-state$map[f$gid]
    j<-match(ids[tasks[[i]]$selected],roots)
    gradient[j,]<-gradient[j,,drop=FALSE]+z$gradient
    information[j,]<-information[j,,drop=FALSE]+z$information
  }
  ll<-0;for(z in contributions)ll<-ll+z$loglik
  old<- -2*ll
  floor<-pmax(apply(information,1,max)*1e-10,1e-20)
  direction<- -gradient/pmax(information,floor)
  for(half in 0:20) {
    nextstate<-state;u<-pmax(state$P[roots,,drop=FALSE]+direction/2^half,0);scale<-rowSums(u)
    if(any(scale<=0))next
    nextstate$P[roots,]<-u/scale;nextstate$scale[roots]<-state$scale[roots]*scale
    score<-sinmf_score(nextstate,samples,penalty=FALSE)
    if(is.finite(score)&&score<=old+1e-7)return(nextstate)
  }
  state
}
sinmf_background_pass <- function(state,samples=seq_along(state$paths)) {
  sinmf_parallel_pass(state,samples,"background")
}
sinmf_optimize <- function(state,cycles=4L,samples=seq_along(state$paths),roots=NULL,record=TRUE,
                             q=32L,joint_profiles=FALSE,selective=FALSE) {
  previous<-sinmf_score(state,samples)
  selective <- selective && cycles >= 3L && is.null(roots) && !joint_profiles
  ids <- sort(unique(state$map))
  for(cycle in seq_len(cycles)) {
    start<-proc.time()[["elapsed"]]
    audit <- selective && (cycle == 1L || cycle %% 10L == 0L || cycle == cycles)
    if (audit) {
      roots <- NULL
      if (cycle < cycles) before <- state
    }
    full <- is.null(roots) || length(roots) == length(ids)
    if (full || length(roots) || joint_profiles) {
      state<-sinmf_profile_pass(state,samples,if(joint_profiles)NULL else roots,q=q)
      for(i in 1:3)state<-sinmf_spectrum_pass(state,samples,roots)
    }
    if (full) {
      state<-sinmf_background_pass(state,samples)
      state<-sinmf_noise_pass(state,samples)
    }
    score<-if(full || length(roots) || joint_profiles)sinmf_score(state,samples) else previous
    if(score>previous+1e-4)stop("Joint objective increased.")
    if(record)state$history<-rbind(state$history,data.frame(stage="simultaneous_cycle",cycle,
      objective=score,delta=score-previous,seconds=proc.time()[["elapsed"]]-start))
    if (audit && cycle < cycles) roots <- ids[sinmf_factor_changes(before,state,ids) >= 1e-4]
    previous<-score
  }
  state
}

sinmf_occurrences <- function(state) {
  out<-list()
  for(s in seq_along(state$paths)) {
    f<-readRDS(state$paths[s]);ids<-state$map[f$gid]
    geom<-sinmf_profile_anchors(f$H,state$P[ids,,drop=FALSE]*(f$area*state$scale[ids]),
      f$aligned_time,f$small_width)
    out[[s]]<-data.frame(sample=rep.int(s,length(ids)),local=seq_along(ids),gid=f$gid,root=ids,geom)
  }
  do.call(rbind,out)
}
sinmf_proposals <- function(state,method="cosine",rt_tolerance=state$control$rt_tolerance,occ=NULL,spectra=NULL) {
  if(is.null(occ))occ<-sinmf_occurrences(state)
  if(is.null(spectra))spectra<-if(is.null(state$channel_groups))state$P else aggregateChannels(state$P,state$channel_groups,state$mass)
  groups<-split(seq_len(nrow(occ)),occ$root);ids<-as.integer(names(groups))
  center<-vapply(groups,function(i)stats::weighted.mean(occ$anchor[i],sqrt(occ$area[i])),0)
  proposals<-list()
  # RT bins bound comparisons; no all-occurrence pairwise similarity matrix.
  sorted<-order(center)
  for(aa in seq_along(sorted)) {
    a<-sorted[aa];later<-sorted[which(seq_along(sorted)>aa & center[sorted]<=center[a]+rt_tolerance)]
    for(b in later) {
      if(length(intersect(occ$sample[groups[[a]]],occ$sample[groups[[b]]])))next
      distance<-as.numeric(sinmf_spectral_distance(spectra[ids[a],,drop=FALSE],spectra[ids[b],,drop=FALSE],method))
      if(distance > if(method=="cosine") .035 else .18)next
      proposals[[length(proposals)+1L]]<-data.frame(a=ids[a],b=ids[b],distance=distance,rt_gap=abs(center[a]-center[b]))
    }
  }
  if(!length(proposals))return(data.frame())
  out<-do.call(rbind,proposals);out[order(out$distance,out$rt_gap,out$a,out$b),]
}

# Algebraic clustering performs no GLM or NMF refits. One joint fit follows.
sinmf_batch_spectral_groups <- function(state,method="cosine",ridge=TRUE) {
  begun<-proc.time()[["elapsed"]];before<-sinmf_score(state)
  # Put shared scaling into occurrence amplitudes before pooling spectra.
  geometry<-vector("list",length(state$paths))
  for(s in seq_along(state$paths)) {
    f<-readRDS(state$paths[s]);f$area<-f$area*state$scale[state$map[f$gid]]
    geometry[[s]]<-list(H=f$H,aligned_time=f$aligned_time)
    state<-sinmf_checkpoint(state,s,f,"batch_scale")
  }
  state$scale[]<-1;rejected<-new.env(hash=TRUE,parent=emptyenv());audit<-list()
  # Profiles and occurrence amplitudes stay fixed during algebraic grouping.
  occ<-sinmf_occurrences(state)
  matching<-if(is.null(state$channel_groups))state$P else aggregateChannels(state$P,state$channel_groups,state$mass)
  groups<-split(seq_len(nrow(occ)),occ$root)
  center<-vapply(groups,function(i)stats::weighted.mean(occ$anchor[i],sqrt(occ$area[i])),0)
  proposals<-sinmf_proposals(state,method,occ=occ,spectra=matching)
  repeat {
    if(!nrow(proposals))break
    p<-proposals[1L,];proposals<-proposals[-1L,,drop=FALSE]
    key<-paste(p$a,p$b,sep=";")
    if(exists(key,rejected,inherits=FALSE))next
    hit<-which(occ$root%in%c(p$a,p$b))
    profiles<-times<-list();areas<-numeric(length(hit))
    for(j in seq_along(hit)) {
      v<-occ[hit[j],];f<-geometry[[v$sample]];profiles[[j]]<-as.numeric(f$H[,v$local])
      times[[j]]<-f$aligned_time;areas[j]<-v$area
    }
    check<-if(ridge)sinmf_ridge_compatibility(profiles,times,areas,max_shift=state$control$rt_tolerance)else list(pass=TRUE,coverage=1)
    audit[[length(audit)+1L]]<-data.frame(a=p$a,b=p$b,distance=p$distance,
      coverage=min(check$coverage),accepted=check$pass)
    if(check$pass) {
      weight<-vapply(c(p$a,p$b),function(g)sum(occ$area[occ$root==g]),0)
      state$P[p$a,]<-as.numeric(crossprod(weight,state$P[c(p$a,p$b),,drop=FALSE]))/sum(weight)
      matching[p$a,]<-as.numeric(crossprod(weight,matching[c(p$a,p$b),,drop=FALSE]))/sum(weight)
      state$map[state$map==p$b]<-p$a
      occ$root[occ$root==p$b]<-p$a
      a<-as.character(p$a);b<-as.character(p$b)
      groups[[a]]<-sort(c(groups[[a]],groups[[b]]));groups[[b]]<-NULL
      center<-center[names(groups)];i<-groups[[a]]
      center[a]<-stats::weighted.mean(occ$anchor[i],sqrt(occ$area[i]))
      proposals<-sinmf_refresh_proposals(state,method,occ,matching,proposals,c(p$a,p$b),groups,center)
    } else assign(key,TRUE,rejected)
  }
  state$grouping_cache_bytes<-sum(vapply(geometry,utils::object.size,0))
  state$batch_grouping<-if(length(audit))do.call(rbind,audit)else data.frame()
  after<-sinmf_score(state)
  state$history<-rbind(state$history,data.frame(stage="algebraic_grouping",cycle=0L,
    objective=after,delta=after-before,seconds=proc.time()[["elapsed"]]-begun))
  state
}

# Unchanged roots retain their distances and time gaps. Refresh only edges
# incident to a merged root, preserving the complete greedy proposal order.
sinmf_refresh_proposals <- function(state,method,occ,spectra,proposals,changed,groups=NULL,center=NULL) {
  if(nrow(proposals))proposals<-proposals[!proposals$a%in%changed&!proposals$b%in%changed,,drop=FALSE]
  if(is.null(groups))groups<-split(seq_len(nrow(occ)),occ$root)
  ids<-as.integer(names(groups))
  if(is.null(center))center<-vapply(groups,function(i)stats::weighted.mean(occ$anchor[i],sqrt(occ$area[i])),0)
  extra<-list()
  for(root in intersect(changed,ids)) {
    a<-match(root,ids)
    neighbors<-which(seq_along(ids)!=a &
      pmax(center,center[a])<=pmin(center,center[a])+state$control$rt_tolerance)
    for(b in neighbors) {
      if(length(intersect(occ$sample[groups[[a]]],occ$sample[groups[[b]]])))next
      pair<-if(center[a]<center[b]||(center[a]==center[b]&&ids[a]<ids[b]))c(a,b)else c(b,a)
      distance<-as.numeric(sinmf_spectral_distance(spectra[ids[pair[1]],,drop=FALSE],spectra[ids[pair[2]],,drop=FALSE],method))
      if(distance>if(method=="cosine").035 else .18)next
      extra[[length(extra)+1L]]<-data.frame(a=ids[pair[1]],b=ids[pair[2]],distance=distance,
        rt_gap=abs(center[a]-center[b]))
    }
  }
  if(length(extra))proposals<-rbind(proposals,do.call(rbind,extra))
  if(nrow(proposals))proposals<-proposals[order(proposals$distance,proposals$rt_gap,proposals$a,proposals$b),,drop=FALSE]
  proposals
}

sinmf_compact <- function(state) {
  occ<-sinmf_occurrences(state);roots<-sort(unique(state$map))
  by_root <- split(seq_len(nrow(occ)), factor(occ$root, levels=roots))
  center <- vapply(by_root, function(i) stats::weighted.mean(occ$anchor[i], sqrt(occ$area[i])),
    numeric(1L), USE.NAMES=FALSE)
  roots<-roots[order(center)];state$root_lookup<-data.frame(compound=seq_along(roots),source_root=roots)
  state$P<-state$P[roots,,drop=FALSE];state$scale<-state$scale[roots]
  state$map<-match(state$map,roots)
  if(is.null(colnames(state$P))) {
    meta<-readRDS(file.path(state$store$manifest$directory[1L],"metadata.rds"));colnames(state$P)<-meta$mass
  }
  rownames(state$P)<-if(nrow(state$P))paste0("compound",seq_len(nrow(state$P)))else character()
  state$compounds<-sinmf_occurrences(state)
  state$compounds<-state$compounds[order(state$compounds$root,state$compounds$sample),]
  state$areas<-matrix(NA_real_,length(state$paths),nrow(state$P),
    dimnames=list(state$store$manifest$sample_id,rownames(state$P)))
  state$areas[cbind(state$compounds$sample,state$compounds$root)]<-state$compounds$area
  state$consensus_counts<-state$P*colSums(state$areas,na.rm=TRUE)
  class(state)<-"simultaneousNMF"
  state
}

sinmf_landmarks <- function(H, time) {
  if (inherits(H, "Matrix") && !inherits(H, "dgCMatrix")) H <- as(H, "dgCMatrix")
  slcn_profile_landmarks(H, time)
}
sinmf_profile_anchors <- function(H, S, time, small_width, landmarks=sinmf_landmarks(H, time)) {
  k <- ncol(H)
  data.frame(component=seq_len(k), area=rowSums(S), start=landmarks$start,
    apex=landmarks$apex, width=landmarks$width,
    anchor=landmarks$start + rep_len(small_width, k)/2)
}
sinmf_spectral_distance <- function(A,B,method=c("cosine","hellinger")) {
  method<-match.arg(method)
  if(method=="cosine") return(1-tcrossprod(A,B)/sqrt(rowSums(A^2)%o%rowSums(B^2)))
  A<-A/rowSums(A);B<-B/rowSums(B)
  sqrt(pmax(1-tcrossprod(sqrt(A),sqrt(B)),0))
}
sinmf_monotone_map <- function(x,y,weight,domain) {
  o<-order(x);x<-x[o];y<-y[o];weight<-weight[o]
  live<-!duplicated(x);x<-x[live];y<-y[live];weight<-weight[live]
  if(length(x)<4L) {
    shift<-if(length(x))median(y-x) else 0
    return(list(evaluate=function(t)t+shift,derivative=function(t)rep(1,length(t)),
      anchors=data.frame(x,y,weight),method="shift"))
  }
  robust<-rep(1,length(x));fit<-NULL
  for(it in 1:5) {
    fit<-stats::smooth.spline(x,y,w=pmax(1e-5,weight*robust),df=min(5L,length(x)-1L))
    residual<-y-predict(fit,x)$y;scale<-max(1e-5,mad(residual))
    u<-residual/(4.685*scale);robust<-ifelse(abs(u)<1,(1-u^2)^2,0)
  }
  grid<-sort(unique(c(domain,x,seq(min(domain),max(domain),length.out=100L))))
  values<-predict(fit,grid)$y
  # Project onto a strictly increasing map; monotone Hermite interpolation
  # then retains positivity between knots, without resampling any observations.
  minimum_slope<-.25
  values<-stats::isoreg(grid,values-minimum_slope*grid)$yf+minimum_slope*grid
  fun<-stats::splinefun(grid,values,method="monoH.FC")
  list(evaluate=fun,
    anchors=data.frame(x,y,weight,robust),method="robust_monotone_spline")
}
sinmf_estimate_alignment <- function(fits,metadata,method="cosine",small_width=NULL,alignment_window=.5,geometry=NULL) {
  geom<-if(!is.null(geometry))geometry else lapply(seq_along(fits),function(s) {
    width<-if(is.null(small_width))2*sqrt(2*log(100))*1.6*median(diff(metadata[[s]]$time)) else small_width[[s]]
    sinmf_profile_anchors(fits[[s]]$H,fits[[s]]$S,metadata[[s]]$time,width)
  })
  ref<-which.max(vapply(fits,function(f)nrow(f$S),0L));maps<-anchors<-vector("list",length(fits))
  for(s in seq_along(fits)) {
    if(s==ref) {maps[[s]]<-list(evaluate=identity,method="reference");next}
    if(!nrow(fits[[s]]$S)||!nrow(fits[[ref]]$S)) {
      maps[[s]]<-sinmf_monotone_map(numeric(),numeric(),numeric(),range(metadata[[s]]$edges));next
    }
    hellinger <- identical(method, "hellinger")
    hits <- slcn_anchor_matches(as.matrix(fits[[s]]$S), as.matrix(fits[[ref]]$S),
      geom[[s]]$anchor, geom[[ref]]$anchor, alignment_window, hellinger)
    keep <- hits$distance < if (hellinger) .16 else .025
    good <- hits$sample[keep]
    target <- hits$reference[keep]
    sample_names <- rownames(fits[[s]]$S)
    if (!is.null(sample_names)) names(good) <- sample_names[good]
    x <- geom[[s]]$anchor[good]
    y <- geom[[ref]]$anchor[target]
    w<-sqrt(pmin(geom[[s]]$area[good],geom[[ref]]$area[target]))
    if(length(w))w<-pmin(w/median(w),4)
    ratio<-log(geom[[s]]$area[good]/geom[[ref]]$area[target])
    maps[[s]]<-sinmf_area_adjusted_map(x,y,w,ratio,range(metadata[[s]]$edges))
    anchors[[s]]<-data.frame(sample=good,reference=target,x,y)
  }
  list(maps=maps,anchors=anchors,geometry=geom,reference=ref,method=method)
}
sinmf_project_irregular_lc <- function(h,t,min_relative=1e-12) {
  eta<-log(pmax(h,max(h)*min_relative));hull<-integer()
  for(i in seq_along(t)) {
    hull<-c(hull,i)
    while(length(hull)>2L) {
      z<-utils::tail(hull,3L)
      if((eta[z[2]]-eta[z[1]])/(t[z[2]]-t[z[1]]) >= (eta[z[3]]-eta[z[2]])/(t[z[3]]-t[z[2]]))break
      hull<-hull[-(length(hull)-1L)]
    }
  }
  exp(approx(t[hull],eta[hull],xout=t,rule=2)$y)
}

# Compatibility diagnostic for an area-ordered ridge. The smaller profile
# should mostly fit underneath the larger one after the sample-level warp.
# Separate concavity is enforced by the optimizer; joint 2D concavity is not assumed.
sinmf_ridge_compatibility <- function(profiles,times,areas,tolerance=.7,max_shift=.12) {
  if(length(profiles)<2L)return(list(pass=TRUE,coverage=1))
  o<-order(areas);coverage<-raw_coverage<-shift<-numeric(length(o)-1L)
  for(j in seq_along(coverage)) {
    a<-o[j];b<-o[j+1L]
    ta<-times[[a]];tb<-times[[b]];positive<-which(profiles[[a]]>0)
    if(length(positive)) {
      ia<-seq.int(max(1L,min(positive)-1L),min(length(ta),max(positive)+1L))
      ib<-seq.int(max(1L,findInterval(ta[ia[1L]],tb)),
        min(length(tb),findInterval(ta[ia[length(ia)]],tb)+1L))
      grid<-sort(unique(c(ta[ia],tb[ib])))
    } else grid<-sort(unique(c(ta,tb)))
    low<-approx(times[[a]],profiles[[a]]*areas[a],grid,yleft=0,yright=0,ties="ordered")$y
    high<-approx(times[[b]],profiles[[b]]*areas[b],grid,yleft=0,yright=0,ties="ordered")$y
    dt<-diff(grid);integral<-function(x)sum(dt*(utils::head(x,-1L)+utils::tail(x,-1L))/2)
    raw_coverage[j]<-integral(pmin(low,high))/max(1e-20,integral(low))
    # Concentration can move the ridge as well as widen it. A bounded
    # leading-edge translation is used only for this shape diagnostic.
    # Observations, fitted profiles and exposure grids are never moved here.
    start_a<-times[[a]][which(profiles[[a]]>max(profiles[[a]])*.01)[1L]]
    start_b<-times[[b]][which(profiles[[b]]>max(profiles[[b]])*.01)[1L]]
    shift[j]<-max(-max_shift,min(max_shift,start_a-start_b))
    aligned_high<-approx(times[[b]]+shift[j],profiles[[b]]*areas[b],grid,yleft=0,yright=0,ties="ordered")$y
    coverage[j]<-max(raw_coverage[j],integral(pmin(low,aligned_high))/max(1e-20,integral(low)))
  }
  list(pass=all(coverage>=tolerance),coverage=coverage,raw_coverage=raw_coverage,shift=shift)
}
# Robust low-df drift spline with an area-ratio nuisance term. The latter
# explains concentration-related anchor motion and is omitted from the warp.
sinmf_area_adjusted_map <- function(x,y,weight,log_ratio,domain) {
  n<-length(x)
  if(n<4L)return(sinmf_monotone_map(x,y,weight,domain))
  df<-min(5L,max(2L,floor(n/5L)))
  basis<-splines::ns(x,df=df-1L,Boundary.knots=domain)
  B<-cbind(1,basis);D<-cbind(B,log_ratio);target<-y-x
  robust<-rep(1,n);coefs<-numeric(ncol(D))
  for(it in 1:8) {
    W<-pmax(1e-6,weight*robust);G<-crossprod(D,D*W)
    diag(G)<-diag(G)+1e-8*max(diag(G))
    coefs<-as.numeric(solve(G,crossprod(D,W*target)))
    r<-target-as.numeric(D%*%coefs);scale<-max(1e-5,mad(r))
    robust<-pmin(1,1.345*scale/pmax(abs(r),1e-20))
  }
  grid<-sort(unique(c(domain,x,seq(min(domain),max(domain),length.out=100L))))
  values<-grid+as.numeric(cbind(1,predict(basis,grid))%*%coefs[seq_len(ncol(B))])
  values<-stats::isoreg(grid,values-.25*grid)$yf+.25*grid
  fun<-stats::splinefun(grid,values,method="monoH.FC")
  list(evaluate=fun,
    anchors=data.frame(x,y,weight,robust,log_ratio),area_coefficient=utils::tail(coefs,1L),
    method="robust_spline_with_area_nuisance",df=df)
}

sinmf_write_matrix_file <- function(Y,path) {
  con<-file(path,"wb");on.exit(close(con));writeBin(as.double(Y),con,size=8L,endian="little")
  invisible(path)
}
sinmf_read_matrix_file <- function(path,n,m,channels=NULL,rows=NULL) {
  if(is.null(channels)) channels<-seq_len(m)
  if(is.null(rows)) rows<-seq_len(n)
  if(any(channels<1|channels>m)||any(rows<1|rows>n))stop("Invalid matrix slice.")
  if(!length(channels)||!length(rows))return(matrix(0,length(rows),length(channels)))
  cached<-sinmf_cached_read(path,n,m,channels,rows)
  if(!is.null(cached))return(cached)
  slcn_read_block(path,as.integer(n),as.integer(channels),as.integer(rows))
}
sinmf_sample_data <- function(store,s,channels=NULL,rows=NULL,aggregate=FALSE) {
  d<-store$manifest$directory[s];meta<-readRDS(file.path(d,"metadata.rds"))
  if(aggregate&&!is.null(store$cache)) {
    out<-store$cache[[s]]
    if(!is.null(rows))out<-out[rows,,drop=FALSE]
    if(!is.null(channels))out<-out[,channels,drop=FALSE]
    return(out)
  }
  m<-if(aggregate)meta$aggregateChannels else meta$m
  sinmf_read_matrix_file(file.path(d,if(aggregate)"aggregate.bin" else "observed.bin"),meta$n,m,channels,rows)
}
sinmf_checkpoint_sample <- function(fit,directory,tag) {
  # Immutable checkpoint names avoid replacing a file while it is being read.
  path<-tempfile(pattern=paste0("fit_",tag,"_"),tmpdir=directory,fileext=".rds")
  saveRDS(fit,path,compress=FALSE)
  check<-readRDS(path);stopifnot(identical(dim(check$H),dim(fit$H)))
  normalizePath(path,winslash="/",mustWork=TRUE)
}
