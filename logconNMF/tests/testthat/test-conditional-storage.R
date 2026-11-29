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
