# Phenotypic variance within a `Pop`

Returns phenotypic variance for all traits within a `Pop`.

In contrast to
[`varPPop`](https://gaynorr.github.io/AlphaSimR/reference/varPPop.md),
which computes variance between population means, `varP` computes
variance within populations from individual phenotype values.

## Usage

``` r
varP(pop)
```

## Arguments

- pop:

  A
  [`Pop-class`](https://gaynorr.github.io/AlphaSimR/reference/Pop-class.md),
  [`HybridPop-class`](https://gaynorr.github.io/AlphaSimR/reference/HybridPop-class.md),
  or
  [`MultiPop-class`](https://gaynorr.github.io/AlphaSimR/reference/MultiPop-class.md)
  object.

## Value

If `pop` is a
[`Pop-class`](https://gaynorr.github.io/AlphaSimR/reference/Pop-class.md)
or
[`HybridPop-class`](https://gaynorr.github.io/AlphaSimR/reference/HybridPop-class.md),
returns a variance-covariance matrix of phenotype values across traits.

If `pop` is a
[`MultiPop-class`](https://gaynorr.github.io/AlphaSimR/reference/MultiPop-class.md),
returns a nested list matching the `MultiPop` structure, with one
variance-covariance matrix per `Pop` object.

## Details

A variance-covariance matrix of phenotype values is computed for each
`Pop` across traits.

## See also

[`varPPop`](https://gaynorr.github.io/AlphaSimR/reference/varPPop.md)

## Examples

``` r
# Create founder haplotypes
founderPop = quickHaplo(nInd=10, nChr=1, segSites=10)

# Set simulation parameters
SP = SimParam$new(founderPop)
SP$addTraitA(10)
SP$setVarE(h2=0.5)

# Create population
pop = newPop(founderPop, simParam=SP)

# Return a variance-covariance matrix for the population
varP(pop)
#>          Trait1
#> Trait1 2.348183

# Randomly split population into two sub-populations
mp = splitPop(pop, sample(c('A','B'), size = 10, replace = TRUE))

# Return a list of variance-covariance matrices for the MultiPop
varP(mp)
#> $A
#>         Trait1
#> Trait1 2.79225
#> 
#> $B
#>          Trait1
#> Trait1 1.535279
#> 

# Compare with between-population variance
varPPop(mp, level = 1)
#>            Trait1
#> Trait1 0.06116786
```
