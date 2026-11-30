library(NMFbenchmarks)
d <- nmfBenchmarkWindow(2L)
stopifnot(length(d$Y) == 1L, identical(dim(d$Y[[1L]]), c(150L, 550L)),
          length(d$truth$id) == 8L, identical(nmfBenchmark(nmfBenchmarkWindow()$Y,
               method="ALS",rank="native")$status,"rank_required"))
truth_fit <- list(status="ok",rank=8L,S=d$truth$S,H=d$truth$H)
s <- scoreNMFBenchmark(truth_fit,d)$summary
stopifnot(s$TP == 8L, s$FN == 0L, s$unassigned == 0L, abs(s$acid_area_pct-100) < 1e-8)
# A rejected competitor cannot change which eligible spectrum wins a tie in cardinality.
similarities <- matrix(c(.90, .701, .69, 0), nrow=2L, byrow=TRUE)
stopifnot(identical(NMFbenchmarks:::assign_matches(similarities, similarities >= .7),
                    c(1L, NA_integer_)))
seeds <- nmfBenchmarkStart(8L,2)
stopifnot(nrow(seeds$start$S)==8L, identical(dim(seeds$background[[1L]]),dim(d$Y[[1L]])))
x <- matrix(c(1,2,3,4,2,4,6,8),4L)
set.seed(385)
before <- .Random.seed
p <- nmfRankDiagnostics(x,"parallel",permutations=3L)
stopifnot(identical(before,.Random.seed),p$rank >= 0L,
          length(nmfRankDiagnostics(x,"efa",step=2)[[1L]]$forward)==3L)
empty <- nmfBenchmark(matrix(0,3,2),"ALS",permutations=2)
stopifnot(empty$rank==0L,identical(dim(empty$S),c(0L,2L)))
if(requireNamespace("ALS",quietly=TRUE)) {
  fit <- nmfBenchmark(d$Y,"ALS",rank=2L,maxiter=3L)
  stopifnot(fit$status=="ok",fit$rank_source=="supplied",
            all(abs(rowSums(fit$S)-1)<1e-8), identical(dim(fit$H[[1]]),c(150L,2L)))
}
