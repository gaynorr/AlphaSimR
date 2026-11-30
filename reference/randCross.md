# Make random crosses

A wrapper for
[`makeCross`](https://gaynorr.github.io/AlphaSimR/reference/makeCross.md)
that randomly selects parental combinations for all possible
combinations.

## Usage

``` r
randCross(
  pop,
  nCrosses,
  nProgeny = 1,
  balance = TRUE,
  parents = NULL,
  ignoreSexes = FALSE,
  simParam = NULL,
  nThreads = NULL
)
```

## Arguments

- pop:

  an object of
  [`Pop-class`](https://gaynorr.github.io/AlphaSimR/reference/Pop-class.md)

- nCrosses:

  total number of crosses to make

- nProgeny:

  number of progeny per cross. May be a single value for all crosses or
  a vector with values equal to the number of crosses. If providing a
  vector, the values are randomly assigned to each cross.

- balance:

  if using sexes, this option will balance the number of progeny per
  parent

- parents:

  an optional vector of indices for allowable parents

- ignoreSexes:

  should sexes be ignored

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
[`randCross2()`](https://gaynorr.github.io/AlphaSimR/reference/randCross2.md),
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
pop2 = randCross(pop, 10, simParam=SP)
```
