# Settings of the REML fit on every record

The settings that the conjugate gradient route of
[`RRBLUP_D`](https://gaynorr.github.io/AlphaSimR/reference/RRBLUP_D.md),
[`RRBLUP_GCA`](https://gaynorr.github.io/AlphaSimR/reference/RRBLUP_GCA.md)
and
[`RRBLUP_SCA`](https://gaynorr.github.io/AlphaSimR/reference/RRBLUP_SCA.md)
passes to C++ for the REML fit of one trait on every record. The models
always call it with its defaults.

The other values are for the tests, which reach them by replacing this
function for the length of a test. Exact traces form and invert a square
matrix of the records, so they are only for small populations, and give
a reference free of Monte Carlo error. The report of each iteration lets
a test count them, and the standard step is what the augmented one is
checked against.

## Usage

``` r
fastRemlControl(
  nMC = 5L,
  maxIter = 20L,
  exact = FALSE,
  verbose = FALSE,
  tol = 0.01,
  augmented = TRUE
)
```

## Arguments

- nMC:

  the number of Monte Carlo samples

- maxIter:

  the most REML iterations

- exact:

  whether the traces are worked out exactly instead

- verbose:

  whether each iteration is reported

- tol:

  the tolerance of the test of convergence

- augmented:

  whether the step is the augmented one rather than the standard one
