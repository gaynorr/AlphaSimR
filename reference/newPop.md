# Create new population

Creates an initial
[`Pop-class`](https://gaynorr.github.io/AlphaSimR/reference/Pop-class.md)
from an object of
[`MapPop-class`](https://gaynorr.github.io/AlphaSimR/reference/MapPop-class.md)
or
[`NamedMapPop-class`](https://gaynorr.github.io/AlphaSimR/reference/NamedMapPop-class.md).
The function is intended for use with output from functions such as
[`runMacs`](https://gaynorr.github.io/AlphaSimR/reference/runMacs.md),
[`newMapPop`](https://gaynorr.github.io/AlphaSimR/reference/newMapPop.md),
or
[`quickHaplo`](https://gaynorr.github.io/AlphaSimR/reference/quickHaplo.md).
It can also be used to create an empty
[`Pop-class`](https://gaynorr.github.io/AlphaSimR/reference/Pop-class.md)
object simply by specifying the desired `ploidy`.

## Usage

``` r
newPop(rawPop, ploidy = NULL, simParam = NULL, nThreads = NULL, ...)
```

## Arguments

- rawPop:

  an object of
  [`MapPop-class`](https://gaynorr.github.io/AlphaSimR/reference/MapPop-class.md)
  or
  [`NamedMapPop-class`](https://gaynorr.github.io/AlphaSimR/reference/NamedMapPop-class.md)

- ploidy:

  optional, integer. Ploidy of the new empty population. Used only if
  `rawPop` is missing.

- simParam:

  an object of class
  [`SimParam`](https://gaynorr.github.io/AlphaSimR/reference/SimParam.md).
  If `NULL`, the function uses the object named `SP` from the global
  environment.

- nThreads:

  number of threads to use if OpenMP is available. If `NULL`, the number
  is obtained from `simParam$nThreads`.

- ...:

  additional arguments used internally

## Value

Returns an object of
[`Pop-class`](https://gaynorr.github.io/AlphaSimR/reference/Pop-class.md)

## Details

Note that `newPop` takes genomes from the `rawPop` and uses them without
recombination! Hence, if you call `newPop(rawPop = founderGenomes)`
twice, you will get two sets of individuals with different id but the
same genomes. To get genetically different sets of individuals you can
subset the `rawPop` input, say first half for one set and the second
half for the other set.

When `rawPop` is missing, and `ploidy` is provided, an empty population
with the specified `ploidy` is returned by calling
[`newEmptyPop`](https://gaynorr.github.io/AlphaSimR/reference/newEmptyPop.md)
(useful for programmatic construction or tests). If `rawPop` is
provided, `ploidy` is ignored.

## Examples

``` r
#Create founder haplotypes
founderPop = quickHaplo(nInd=2, nChr=1, segSites=10)

#Set simulation parameters
SP = SimParam$new(founderPop)
SP$addTraitA(10)

#Create population
pop = newPop(founderPop, simParam=SP)
isPop(pop)
#> [1] TRUE

#Misc
pop@misc$tmp1 = rnorm(n=2)
pop@misc$tmp2 = rnorm(n=2)

#MiscPop
pop@miscPop$tmp1 = sum(pop@misc$tmp1)
pop@miscPop$tmp2 = sum(pop@misc$tmp2)

#Create empty population with ploidy 2
emptyPop = newPop(ploidy=2L, simParam=SP)
```
