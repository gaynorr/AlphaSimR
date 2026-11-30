# Restricted inbreeding truncation without sexes

Selects `N` candidates for a fixed penalty `kappa` by iterating
truncation selection on `m - kappa*(Z%*%u + rowSums(Z^2)/(2*N))` until
the penalties, which follow the allele frequencies of the selected set,
converge.

## Usage

``` r
.ocsTrunc(kappa, ker, m, N, maxit = 200L, tol = 1e-05)
```

## Arguments

- kappa:

  the penalty on shared alleles

- ker:

  a kernel from `.ocsKernel`

- m:

  a merit vector, where larger values are better

- N:

  the number of individuals to select

- maxit:

  maximum number of iterations

- tol:

  convergence tolerance on the penalties per locus

## Value

a list with the selected individuals and their expected fixation
