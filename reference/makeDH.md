# Generates DH lines

Creates DH lines from each individual in a population. Only works with
diploid individuals. For polyploids, use
[`reduceGenome`](https://gaynorr.github.io/AlphaSimR/reference/reduceGenome.md)
and
[`doubleGenome`](https://gaynorr.github.io/AlphaSimR/reference/doubleGenome.md).

## Usage

``` r
makeDH(
  pop,
  nDH = 1,
  useFemale = TRUE,
  keepParents = TRUE,
  simParam = NULL,
  nThreads = NULL
)
```

## Arguments

- pop:

  an object of 'Pop' superclass

- nDH:

  total number of DH lines per individual. May be a single value for all
  individuals or a vector with values for each individual. A value of
  zero produces no DH lines for that individual, and if no individual
  produces any the function returns an empty population.

- useFemale:

  should female recombination rates be used.

- keepParents:

  should previous parents be used for mother and father.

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
[`pedigreeCross()`](https://gaynorr.github.io/AlphaSimR/reference/pedigreeCross.md),
[`randCross()`](https://gaynorr.github.io/AlphaSimR/reference/randCross.md),
[`randCross2()`](https://gaynorr.github.io/AlphaSimR/reference/randCross2.md),
[`selectCross()`](https://gaynorr.github.io/AlphaSimR/reference/selectCross.md),
[`selectOP()`](https://gaynorr.github.io/AlphaSimR/reference/selectOP.md),
[`self()`](https://gaynorr.github.io/AlphaSimR/reference/self.md),
[`setPhenoGCA()`](https://gaynorr.github.io/AlphaSimR/reference/setPhenoGCA.md),
[`setPhenoProgTest()`](https://gaynorr.github.io/AlphaSimR/reference/setPhenoProgTest.md)

## Examples

``` r
#Create founder haplotypes
founderPop = quickHaplo(nInd=2, nChr=1, segSites=10)

#Set simulation parameters
SP = SimParam$new(founderPop)

#Create population
pop = newPop(founderPop, simParam=SP)

#Create 1 DH for each individual
pop2 = makeDH(pop, simParam=SP)
```
