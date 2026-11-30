# Check a haplotype selector

Checks the haplo argument of the pull\*Haplo functions. A single
haplotype is read through a raw pointer in C++, so a value outside 1 to
ploidy would read memory outside the genotypes.

## Usage

``` r
checkHaplo(haplo, ploidy)
```

## Arguments

- haplo:

  either "all" or a single haplotype number

- ploidy:

  ploidy level of the population

## Value

"all", or haplo as an integer
