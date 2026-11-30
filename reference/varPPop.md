# Phenotypic variance between populations

Returns phenotypic variance between populations in a
[`MultiPop-class`](https://gaynorr.github.io/AlphaSimR/reference/MultiPop-class.md)
object.

In contrast to
[`varP`](https://gaynorr.github.io/AlphaSimR/reference/varP.md), which
computes variance within each terminal population from individual
phenotype values, `varPPop` computes variance among population means.

## Usage

``` r
varPPop(x, level = 1L)
```

## Arguments

- x:

  A
  [`MultiPop-class`](https://gaynorr.github.io/AlphaSimR/reference/MultiPop-class.md)
  object.

- level:

  Integer scalar \\\ge 1\\ indicating the aggregation level for
  population means (see Details).

## Value

A variance-covariance matrix of phenotype values across traits,
representing variance between populations at the requested aggregation
`level`.

## Details

This function first computes mean phenotype values using
[`meanPPop`](https://gaynorr.github.io/AlphaSimR/reference/meanPPop.md)
at the requested `level`. The resulting matrix (rows = populations,
columns = traits) is then passed to
[`popVar`](https://gaynorr.github.io/AlphaSimR/reference/popVar.md) to
calculate a variance-covariance matrix of phenotype values across
traits, representing variance between populations at the requested
`level`.

If the requested `level` yields only one aggregated population, there is
no between-population variation to estimate. In this case, the function
returns a variance-covariance matrix of zeros and issues a warning.

## See also

[`varP`](https://gaynorr.github.io/AlphaSimR/reference/varP.md)

## Examples

``` r
founderPop = quickHaplo(nInd = 16, nChr = 1, segSites = 10)
SP = SimParam$new(founderPop)
SP$addTraitA(10)
SP$setVarE(h2 = 0.5)
pop = newPop(founderPop, simParam = SP)

mp = splitPop(
  pop,
  by = list(
    sample(rep(LETTERS[1:2], length.out = pop@nInd)),
    function(x) sample(letters[5:6], length(x), replace = TRUE)
  )
)

# Between-population variance at different aggregation levels
varPPop(mp, level = 2)
#>           Trait1
#> Trait1 0.5880993
varPPop(mp, level = 1)
#>           Trait1
#> Trait1 0.1411701

# Compare with within-population variance
varP(mp)
#> $A
#> $A$e
#>          Trait1
#> Trait1 2.533303
#> 
#> $A$f
#>          Trait1
#> Trait1 0.670444
#> 
#> 
#> $B
#> $B$e
#>          Trait1
#> Trait1 1.053356
#> 
#> $B$f
#>          Trait1
#> Trait1 3.358763
#> 
#> 
```
