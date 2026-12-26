test_that("tiled arrays and active profile spans preserve their matrix coordinates", {
  folder <- tempfile()
  dir.create(folder)
  on.exit({disk_close_scratch(folder); unlink(folder, recursive=TRUE)}, add=TRUE)
  m <- matrix(as.double(1:35),7,5)
  x <- new_disk(m,tile=3L,directory=folder)
  expect_equal(x[c(7,2,2),c(4,1),drop=FALSE],m[c(7,2,2),c(4,1)])
  disk_store_stripe(x$ptr,2L,2*m[,2:3])
  m[,2:3] <- 2*m[,2:3]
  expect_equal(as.matrix(x),m)
  expect_error(x[NA,1],"Missing")
  h <- profiles_from(matrix(c(0,1,2,0,0,0,0,0,0,0,3,1,0,0),7))
  saved <- as_sparse(h)
  h[,2] <- 0
  expect_equal(cc_column_mass(h),c(3,0))
  expect_equal(as.numeric(Matrix::colSums(saved)),c(3,4))
  disk_close_scratch(folder)
  expect_length(list.files(folder),0L)
})

test_that("sweep buffers preserve partial stripes across samples and thread counts", {
  folder <- tempfile()
  dir.create(folder)
  on.exit({disk_close_scratch(folder); unlink(folder, recursive=TRUE)}, add=TRUE)
  matrices <- lapply(6:8, function(n) matrix(as.double(seq_len(n*5L)), n, 5L))
  inputs <- lapply(matrices, function(a) {
    x <- new.env(parent=emptyenv())
    x$y <- new_disk(a, tile=3L, directory=folder)
    bind_matrix(x, "mu", a+10)
    bind_matrix(x, "bg", a+20)
    x
  })
  buffers <- lapply(matrices, function(a) new.env(parent=emptyenv()))
  for (profile in c(FALSE, TRUE)) {
    disk_sweep_io(inputs, buffers, 1L, 3L, profile, FALSE, 1L)
    disk_sweep_io(inputs, buffers, 4L, 2L, profile, FALSE, 3L)
    for (i in seq_along(inputs)) {
      d <- matrices[[i]][,4:5]
      expect_identical(buffers[[i]]$y, d)
      expect_identical(buffers[[i]]$mu, d+10)
      if (!profile) expect_identical(buffers[[i]]$bg, d+20)
      buffers[[i]]$mu <- d+11
      buffers[[i]]$bg <- d+21
    }
    disk_sweep_io(inputs, buffers, 4L, 2L, profile, TRUE, 3L)
    for (i in seq_along(inputs)) {
      d <- matrices[[i]]
      m <- d+10
      m[,4:5] <- m[,4:5]+1
      expect_identical(as.matrix(inputs[[i]]$y), d)
      expect_identical(as.matrix(inputs[[i]]$mu), m)
      expect_identical(as.matrix(inputs[[i]]$bg), if (profile) d+20 else m+10)
      inputs[[i]]$mu <- d+10
      inputs[[i]]$bg <- d+20
    }
  }
  expect_error(disk_sweep_io(inputs, buffers, 5L, 2L, FALSE, FALSE, 2L), "dimensions")
  expect_error(disk_sweep_io(inputs, buffers, 1L, 3L, FALSE, TRUE, 2L), "buffer")
})

test_that("a proposed common spectrum gives identical sample-wise profile updates", {
  set.seed(737)
  s <- c(.02, .2, .08, .5, .2)
  blocks <- lapply(1:7, function(i) {
    t <- cumsum(runif(i + 8L, .08, .12))
    h <- 200 * i * dnorm(t, median(t), .13)
    off <- outer(t,s,"+")*5
    mu <- tcrossprod(h,s)+off
    list(t=t, y=matrix(as.double(rpois(length(mu),mu)),nrow(mu)), off=off, phi=i+1)
  })
  v <- lapply(blocks, function(b) matrix(rowSums(b$y), ncol=1L))
  v[[3]][,1] <- 0
  expected <- Map(function(b,h)
    matrix(cc_local_profile(b$t,b$y,b$off,s,h,b$phi,10), ncol=1L), blocks,v)
  for (threads in c(1L, 3L, 12L)) {
    expect_identical(cc_fusion_profiles(blocks,v,s,10,threads), expected)
    expect_identical(cc_fusion_profiles(blocks[1],v[1],s,10,threads), expected[1])
  }
  expect_error(cc_fusion_profiles(blocks,v,s[-1],10,2L), "window")
})
