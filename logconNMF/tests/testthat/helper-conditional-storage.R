# Minimal synthetic local-search state, using the same arrays as a public fit.
disk_fixture <- function(x) {
  x$directory <- tempdir()
  x$threads <- 2L
  x$h <- profiles_from(x$h)
  x$y <- new_disk(x$y)
  if (is.null(x$t)) x$t <- as.double(seq_len(nrow(x$y)))
  if (is.null(x$bg)) x$bg <- matrix(0,nrow(x$y),ncol(x$y))
  for (field in c("bg","mu")) {
    value <- x[[field]]
    rm(list=field,envir=x)
    bind_matrix(x,field,value)
  }
  x
}
