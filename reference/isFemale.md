# Test if individuals of a population are female or male

Test if individuals of a population are female or male

## Usage

``` r
isFemale(x)

isMale(x)
```

## Arguments

- x:

  [`Pop-class`](https://gaynorr.github.io/AlphaSimR/reference/Pop-class.md)

## Value

logical

## Functions

- `isMale()`: Test if individuals of a population are female or male

## Examples

``` r
founderGenomes <- quickHaplo(nInd = 3, nChr = 1, segSites = 100)
SP <- SimParam$new(founderGenomes)
SP$setSexes(sexes = "yes_sys")
pop <- newPop(founderGenomes, simParam = SP)

isFemale(pop)
#> [1] FALSE  TRUE FALSE
isMale(pop)
#> [1]  TRUE FALSE  TRUE

pop[isFemale(pop)]
#> An object of class "Pop" 
#> Ploidy: 2 
#> Individuals: 1 
#> Chromosomes: 1 
#> Loci: 100 
#> Traits: 0 
pop[isFemale(pop)]@sex
#> [1] "F"
```
