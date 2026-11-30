# Greedy restricted inbreeding selection with sexes

Selects `nFemale` females and `nMale` males for a fixed penalty `kappa`
one at a time, as in `.ocsGreedy`. Each selected female contributes
\\1/(2N_f)\\ and each male \\1/(2N_m)\\, and each pick is taken from
whichever sex has the smaller share of its selections made, ranking
within that sex.

## Usage

``` r
.ocsGreedySex(kappa, ker, m, female, male, nFemale, nMale)
```

## Arguments

- kappa:

  the penalty on relationship

- ker:

  a kernel from `.ocsKernelK`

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

## Value

a list with the selected individuals and their expected fixation
