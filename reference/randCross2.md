# Make random crosses

A wrapper for
[`makeCross2`](https://gaynorr.github.io/AlphaSimR/reference/makeCross2.md)
that randomly selects parental combinations for all possible
combinations between two populations.

## Usage

``` r
randCross2(
  females,
  males,
  nCrosses,
  nProgeny = 1,
  balance = TRUE,
  femaleParents = NULL,
  maleParents = NULL,
  ignoreSexes = FALSE,
  simParam = NULL,
  nThreads = NULL
)
```

## Arguments

- females:

  an object of
  [`Pop-class`](https://gaynorr.github.io/AlphaSimR/reference/Pop-class.md)
  for female parents.

- males:

  an object of
  [`Pop-class`](https://gaynorr.github.io/AlphaSimR/reference/Pop-class.md)
  for male parents.

- nCrosses:

  total number of crosses to make

- nProgeny:

  number of progeny per cross. May be a single value for all crosses or
  a vector with values equal to the number of crosses. If providing a
  vector, the values are randomly assigned to each cross.

- balance:

  this option will balance the number of progeny per parent

- femaleParents:

  an optional vector of indices for allowable female parents

- maleParents:

  an optional vector of indices for allowable male parents

- ignoreSexes:

  should sex be ignored

- simParam:

  an object of class
  [`SimParam`](https://gaynorr.github.io/AlphaSimR/reference/SimParam.md).
  If `NULL`, the function uses the object named `SP` from the global
  environment.

- nThreads:

  number of threads to use if OpenMP is available. If `NULL`, the number
  is obtained from `simParam$nThreads`.

## Value

Returns an object of
[`Pop-class`](https://gaynorr.github.io/AlphaSimR/reference/Pop-class.md)

## See also

Other mating functions:
[`hybridCross()`](https://gaynorr.github.io/AlphaSimR/reference/hybridCross.md),
[`makeCross()`](https://gaynorr.github.io/AlphaSimR/reference/makeCross.md),
[`makeCross2()`](https://gaynorr.github.io/AlphaSimR/reference/makeCross2.md),
[`makeDH()`](https://gaynorr.github.io/AlphaSimR/reference/makeDH.md),
[`pedigreeCross()`](https://gaynorr.github.io/AlphaSimR/reference/pedigreeCross.md),
[`randCross()`](https://gaynorr.github.io/AlphaSimR/reference/randCross.md),
[`selectCross()`](https://gaynorr.github.io/AlphaSimR/reference/selectCross.md),
[`selectOP()`](https://gaynorr.github.io/AlphaSimR/reference/selectOP.md),
[`self()`](https://gaynorr.github.io/AlphaSimR/reference/self.md),
[`setPhenoGCA()`](https://gaynorr.github.io/AlphaSimR/reference/setPhenoGCA.md),
[`setPhenoProgTest()`](https://gaynorr.github.io/AlphaSimR/reference/setPhenoProgTest.md)

## Examples

``` r
#Create founder haplotypes
founderPop = quickHaplo(nInd=10, nChr=1, segSites=10)

#Set simulation parameters
SP = SimParam$new(founderPop)

#Create population
pop = newPop(founderPop, simParam=SP)

#Make 10 crosses
pop2 = randCross2(pop, pop, 10, simParam=SP)
```
