# Check supplied starting values

Stops unless every matrix in Vu, one per random term, is a positive
semidefinite covariance matrix and Ve a positive definite one, allowing
for rounding. A variance of zero is accepted, as REML often estimates
for a dominance or SCA term. Used for the values REML starts from;
values held fixed are checked by the solvers that use them.

## Usage

``` r
checkVarComp(Vu, Ve)
```

## Arguments

- Vu:

  a list of square matrices, one per random term

- Ve:

  a square matrix
