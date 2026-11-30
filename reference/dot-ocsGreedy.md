# Greedy restricted inbreeding selection without sexes

Selects `N` candidates for a fixed penalty `kappa` one at a time, each
time taking the candidate with the highest
`m - kappa*(r/N + self/(2*N))`, where `r` is the sum of its \\z_i'z_j\\
with the candidates already taken. Used with a pedigree, where
candidates with the same parents cannot be told apart by `.ocsTrunc`.

## Usage

``` r
.ocsGreedy(kappa, ker, m, N)
```

## Arguments

- kappa:

  the penalty on relationship

- ker:

  a kernel from `.ocsKernelK`

- m:

  a merit vector, where larger values are better

- N:

  the number of individuals to select

## Value

a list with the selected individuals and their expected fixation
