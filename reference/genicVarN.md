# Non-additive genic variance

Returns non-additive genic variance for all traits (includes dominance
and epistatic genic variance)

## Usage

``` r
genicVarN(pop, simParam = NULL, nThreads = NULL)
```

## Arguments

- pop:

  an object of
  [`Pop-class`](https://gaynorr.github.io/AlphaSimR/reference/Pop-class.md)

- simParam:

  an object of class
  [`SimParam`](https://gaynorr.github.io/AlphaSimR/reference/SimParam.md).
  If `NULL`, the function uses the object named `SP` from the global
  environment.

- nThreads:

  number of threads to use if OpenMP is available. If `NULL`, the number
  is obtained from `simParam$nThreads`.

## Value

A vector of length nTraits.

## Details

Genic variances refer to an idealized population with the same allele
frequencies as `pop`, but with Hardy-Weinberg genotype frequencies and
linkage equilibrium. They are theoretical expectations under this
reference distribution, rather than variances of values evaluated in the
observed population. See
[`genParam`](https://gaynorr.github.io/AlphaSimR/reference/genParam.md)
for the corresponding genetic variances and contributions from
departures from equilibrium.

See the [Quantitative Genetics
article](https://gaynorr.github.io/AlphaSimR/articles/QuanGen.html) for
background theory and its demonstration.

## Examples

``` r
#Create founder haplotypes
founderPop = quickHaplo(nInd=10, nChr=1, segSites=10)

#Set simulation parameters
SP = SimParam$new(founderPop)
SP$addTraitAD(10, meanDD=0.5)

#Create population
pop = newPop(founderPop, simParam=SP)
genicVarG(pop, simParam=SP)
#>  Trait1 
#> 0.88828 
genicVarA(pop, simParam=SP)
#>    Trait1 
#> 0.7920455 
genicVarN(pop, simParam=SP)
#>     Trait1 
#> 0.09623453 

SP = SimParam$new(founderPop)
SP$addTraitADE(10, meanDD=0.5, relAA=0.2)

#Create population
pop = newPop(founderPop, simParam=SP)
genicVarG(pop, simParam=SP)
#>   Trait1 
#> 1.100264 
genicVarA(pop, simParam=SP)
#>   Trait1 
#> 0.801936 
genicVarD(pop, simParam=SP)
#>    Trait1 
#> 0.1012452 
genicVarAA(pop, simParam=SP)
#>   Trait1 
#> 0.197083 
genicVarN(pop, simParam=SP)
#>    Trait1 
#> 0.2983282 
```
