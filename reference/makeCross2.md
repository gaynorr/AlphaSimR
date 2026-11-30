# Make designed crosses

Makes crosses between two populations using a user supplied crossing
plan.

## Usage

``` r
makeCross2(
  females,
  males,
  crossPlan,
  nProgeny = 1,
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

- crossPlan:

  a matrix with two columns representing female and male parents. Either
  integers for the position in population or character strings for the
  IDs.

- nProgeny:

  number of progeny per cross. May be a single value for all crosses or
  a vector with values for each cross.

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
[`makeDH()`](https://gaynorr.github.io/AlphaSimR/reference/makeDH.md),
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
founderPop = quickHaplo(nInd=10, nChr=1, segSites=10)

#Set simulation parameters
SP = SimParam$new(founderPop)

#Create population
pop = newPop(founderPop, simParam=SP)

#Cross individual 1 with individual 10 and 2 with 4
crossPlan = matrix(c(1,10,
                     2,4),
                   nrow=2, ncol=2, byrow=TRUE)
pop2 = makeCross2(pop, pop, crossPlan, simParam=SP)
getPed(pop2)
#>   id mother father
#> 1 11      1     10
#> 2 12      2      4

#The same but variable nProgeny
pop3 = makeCross2(pop, pop, crossPlan, nProgeny=c(1,2),simParam=SP)
getPed(pop3)
#>   id mother father
#> 1 13      1     10
#> 2 14      2      4
#> 3 15      2      4
```
