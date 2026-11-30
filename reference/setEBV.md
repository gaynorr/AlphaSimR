# Set estimated breeding values (EBV)

Adds estimated values to a population's EBV slot using output from a
genomic selection model or from
[`pedBLUP`](https://gaynorr.github.io/AlphaSimR/reference/pedBLUP.md).
The estimated values can be either estimated breeding values, estimated
genetic values, or estimated general combining values.

## Usage

``` r
setEBV(
  pop,
  solution,
  value = "gv",
  targetPop = NULL,
  append = FALSE,
  simParam = NULL,
  nThreads = NULL,
  onlyValues = FALSE
)
```

## Arguments

- pop:

  an object of
  [`Pop-class`](https://gaynorr.github.io/AlphaSimR/reference/Pop-class.md)

- solution:

  an object of
  [`RRsol-class`](https://gaynorr.github.io/AlphaSimR/reference/RRsol-class.md)
  or
  [`PedSol-class`](https://gaynorr.github.io/AlphaSimR/reference/PedSol-class.md)

- value:

  the genomic value to be estimated. Can be either "gv", "bv", "female",
  or "male".

- targetPop:

  an optional target population that can be used when value is "bv",
  "female", or "male". When supplied, the allele frequency in the
  targetPop is used to set these values.

- append:

  should estimated values be appended to existing data in the EBV slot.
  If TRUE, a new column is added. If FALSE, existing data is replaced
  with the new estimates.

- simParam:

  an object of class
  [`SimParam`](https://gaynorr.github.io/AlphaSimR/reference/SimParam.md).
  If `NULL`, the function uses the object named `SP` from the global
  environment.

- nThreads:

  number of threads to use if OpenMP is available. If `NULL`, the number
  is obtained from `simParam$nThreads`.

- onlyValues:

  should only the estimated values be returned, see return. When TRUE,
  append is ignored and the population is not changed.

## Value

Returns an object of
[`Pop-class`](https://gaynorr.github.io/AlphaSimR/reference/Pop-class.md)
if onlyValues=FALSE, if onlyValues=TRUE a matrix is returned

## Details

For output from
[`pedBLUP`](https://gaynorr.github.io/AlphaSimR/reference/pedBLUP.md),
value "gv" gives the estimated breeding value plus the estimate for the
first level of the fixed effects, and value "bv" gives the estimated
breeding value centered on the training population, or on targetPop when
it is supplied. Values "female" and "male" are not available.
Individuals that were not in the fitted pedigree get the average of
their parents' estimates, which is their best linear unbiased
prediction. Such a fit is refused once
[`resetPed`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-resetPed.md)
has discarded any of its individuals, whose internal IDs can then belong
to others, and with a
[`SimParam`](https://gaynorr.github.io/AlphaSimR/reference/SimParam.md)
saved by an older version of AlphaSimR, which does not record resets.

## Examples

``` r
#Create founder haplotypes
founderPop = quickHaplo(nInd=10, nChr=1, segSites=20)

#Set simulation parameters
SP = SimParam$new(founderPop)
SP$addTraitA(10)
SP$setVarE(h2=0.5)
SP$addSnpChip(10)

#Create population
pop = newPop(founderPop, simParam=SP)

#Run GS model and set EBV
ans = RRBLUP(pop, simParam=SP)
pop = setEBV(pop, ans, simParam=SP)

#Evaluate accuracy
cor(gv(pop), ebv(pop))
#>        est_GV_Trait1
#> Trait1      0.400883

#Return the estimates without changing the population
est = setEBV(pop, ans, onlyValues=TRUE, simParam=SP)
```
