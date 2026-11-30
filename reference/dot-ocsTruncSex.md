# Restricted inbreeding truncation with sexes

Selects `nFemale` females and `nMale` males for a fixed penalty `kappa`.
Each sex supplies half of the gametes, so both are penalized against the
pooled allele frequencies, but they are ranked separately.

## Usage

``` r
.ocsTruncSex(
  kappa,
  ker,
  m,
  female,
  male,
  nFemale,
  nMale,
  maxit = 200L,
  tol = 1e-05
)
```

## Arguments

- kappa:

  the penalty on shared alleles

- ker:

  a kernel from `.ocsKernel`

- m:

  a merit vector, where larger values are better

- female:

  individuals that are female

- male:

  individuals that are male

- nFemale:

  the number of females to select

- nMale:

  the number of males to select

- maxit:

  maximum number of iterations

- tol:

  convergence tolerance on the penalties per locus

## Value

a list with the selected individuals and their expected fixation
