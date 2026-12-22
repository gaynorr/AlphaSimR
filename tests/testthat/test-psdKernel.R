context("psdKernel")

test_that("PSDKERNEL a large singular K gives the fit of its factor", {
  # K has more levels than the 100 at which psdKernel tries a ridge before
  # an eigendecomposition. The fit on B, for K = B*B', never forms K, so it
  # is a reference that the handling of K cannot affect.
  set.seed(31)
  n = 150
  B = matrix(rnorm(n*40), n)
  B = sweep(B, 2, colMeans(B))/sqrt(40)
  y = matrix(3 + B%*%rnorm(40) + rnorm(n))
  X = matrix(1, n, 1)
  ref = solveRRBLUP(y, X, B)
  for(scale in c(1e-6, 1, 1e6)){
    ans = solveUVM(y, X, diag(n), tcrossprod(B)*scale)
    expect_equal(ans$Vu*scale, ref$Vu, tolerance=1e-5)
    expect_equal(ans$Ve, ref$Ve, tolerance=1e-5)
    expect_equal(c(ans$u), c(B%*%ref$u), tolerance=1e-5)
  }
})

test_that("PSDKERNEL a large K with a negative eigenvalue is refused", {
  set.seed(32)
  n = 150
  Q = qr.Q(qr(matrix(rnorm(n*n), n)))
  y = matrix(rnorm(n))
  X = matrix(1, n, 1)
  K = function(low) Q%*%(c(rep(1, n-1), low)*t(Q))
  expect_error(solveUVM(y, X, diag(n), K(-1e-3)), "positive semidefinite")
  # Between the ridge and the limit the eigenvalue is set to zero instead
  expect_equal(solveUVM(y, X, diag(n), K(-1e-10))$u,
               solveUVM(y, X, diag(n), K(0))$u, tolerance=1e-5)
})
