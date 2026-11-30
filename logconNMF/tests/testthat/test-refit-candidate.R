test_that("a donor proposes a peak while the original-channel objective selects it", {
  t <- seq(-3,3,length.out=50)
  seed <- c(0.7,0.3,0)
  window <- function(shift, size) {
    offset <- matrix(rep(3 + 22*exp(-(t+0.6)^2),3), ncol=3)
    list(time=t,y=round(offset + tcrossprod(size*exp(-2*(t-shift)^2), seed)),
         offset=offset, dispersion=2)
  }
  z <- list(a=window(0,1000), b=window(0.3,500))
  fit <- refitCandidate(z, seed, 10)
  expect_true(fit$accepted)
  expect_lt(fit$delta_gic, 0)
  expect_true(all(diff(fit$trace)<0))
  expect_equal(sum(fit$spectrum),1)
  expect_equal(fit$spectrum[3],0)
  expect_equal(names(fit$profiles),names(z))
  truth <- sum(1000*exp(-2*t^2))
  expect_lt(abs(sum(fit$profiles$a)/truth-1),0.06)
  fixed <- refitCandidate(z[1], seed, 10, update_spectrum=FALSE)
  expect_equal(fixed$spectrum,seed)
  z$a$y <- z$a$offset
  null <- refitCandidate(z[1], seed, 10)
  expect_false(null$accepted)
  expect_true(all(null$profiles$a==0))
  expect_equal(null$delta_gic,0)
  expect_error(refitCandidate(z,seed,-1),"nonnegative price")
})
