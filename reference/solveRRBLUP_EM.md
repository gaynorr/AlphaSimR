# Solve RR-BLUP with EM

Solves a univariate mixed model of form \\y=X\beta+Mu+e\\ using the
Expectation-Maximization algorithm.

## Usage

``` r
solveRRBLUP_EM(Y, X, M, Vu, Ve, tol, maxIter, useEM)
```

## Arguments

- Y:

  a matrix with n rows and 1 column

- X:

  a matrix with n rows and x columns

- M:

  a matrix with n rows and m columns

- Vu:

  initial guess for variance of marker effects

- Ve:

  initial guess for error variance

- tol:

  tolerance for declaring convergence

- maxIter:

  maximum iteration for attempting convergence

- useEM:

  should EM algorithm be used. If false, no estimation of variance
  components is performed. The initial values are treated as true.

## Details

The model is solved in one of two ways. Henderson's mixed model
equations work with a square matrix of the fixed effects plus the
markers. Written on the records instead, the model works with a square
matrix of the records. The two give the same answer, and the cost of
each is the cost of the other with the number of records and the number
of markers exchanged, so the smaller of those two numbers names the
cheaper method.

Estimating variance components requires the trace of the marker block of
the inverse coefficient matrix, which only Henderson's equations supply,
so `useEM = TRUE` always uses the marker side however many records there
are. With `useEM = FALSE` the choice is free and the cheaper method is
taken.
