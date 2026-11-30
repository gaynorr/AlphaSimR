# Create new Multi Population

Creates a new
[`MultiPop-class`](https://gaynorr.github.io/AlphaSimR/reference/MultiPop-class.md)
from one or more
[`Pop-class`](https://gaynorr.github.io/AlphaSimR/reference/Pop-class.md)
and/or
[`MultiPop-class`](https://gaynorr.github.io/AlphaSimR/reference/MultiPop-class.md)
objects.

## Usage

``` r
newMultiPop(...)
```

## Arguments

- ...:

  one or more
  [`Pop-class`](https://gaynorr.github.io/AlphaSimR/reference/Pop-class.md)
  and/or
  [`MultiPop-class`](https://gaynorr.github.io/AlphaSimR/reference/MultiPop-class.md)
  objects.

## Value

Returns an object of
[`MultiPop-class`](https://gaynorr.github.io/AlphaSimR/reference/MultiPop-class.md)

## Examples

``` r
#Create founder haplotypes
founderPop = quickHaplo(nInd=5, nChr=1, segSites=10)

#Set simulation parameters
SP = SimParam$new(founderPop)
SP$addTraitA(10)

#Create a population and multi-population
pop = newPop(founderPop, simParam=SP)
multiPop = newMultiPop(pop)
isMultiPop(multiPop)
#> [1] TRUE
multiPop
#> An object of class "MultiPop" with 1 item(s)
#>     Level 1:
#> `-- [[1]] An object of class "Pop" with 5 individual(s): 1, 2, ..., 5

#Create a multi-population with two populations
newMultiPop(pop[1:2], pop[3:4])
#> An object of class "MultiPop" with 2 item(s)
#>     Level 1:
#> |-- [[1]] An object of class "Pop" with 2 individual(s): 1, 2
#> `-- [[2]] An object of class "Pop" with 2 individual(s): 3, 4

#Create a multi-population with nested structure
newMultiPop(pop[1:2],
            newMultiPop(pop[3:4], pop[5]))
#> An object of class "MultiPop" with 2 item(s)
#>     Level 1:
#> |-- [[1]] An object of class "Pop" with 2 individual(s): 1, 2
#> `-- [[2]] An object of class "MultiPop" with 2 item(s)
#>       |   Level 2:
#>       |-- [[1]] An object of class "Pop" with 2 individual(s): 3, 4
#>       `-- [[2]] An object of class "Pop" with 1 individual(s): 5
```
