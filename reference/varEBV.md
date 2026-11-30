# Variance of estimated breeding values within a `Pop`

Returns variance of estimated breeding values for all traits within a
`Pop`.

## Usage

``` r
varEBV(pop)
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
returns a variance-covariance matrix of estimated breeding values across
traits in `ebv(pop)`.

If `pop` is a
[`MultiPop-class`](https://gaynorr.github.io/AlphaSimR/reference/MultiPop-class.md),
returns a nested list matching the `MultiPop` structure, with one
variance-covariance matrix per `Pop` object.

## Details

A variance-covariance matrix of estimated breeding values is computed
for each `Pop` across traits in `ebv(pop)`.

This function calculated the variance of values stored in the `ebv`
slot; supplied by the user or
[`setEBV`](https://gaynorr.github.io/AlphaSimR/reference/setEBV.md).
Depending on how it was populated, it can contain estimated breeding
values, estimated genetic values, or other estimated/predicted values.

## Examples

``` r
# Create founder haplotypes
founderPop = quickHaplo(nInd=10, nChr=1, segSites=10)

# Set simulation parameters
SP = SimParam$new(founderPop)
SP$addTraitA(10)
trtH2 = 0.5
SP$setVarE(h2=trtH2)

# Create population
pop = newPop(founderPop, simParam=SP)
pop@ebv = trtH2 * (pheno(pop) - meanP(pop))

# Return a variance-covariance matrix for the population
varEBV(pop)
#>           Trait1
#> Trait1 0.4027743

# Randomly split population into two sub-populations
mp = splitPop(pop, sample(c('A','B'), size = 10, replace = TRUE))

# Return a list of variance-covariance matrices for the MultiPop
varEBV(mp)
#> $A
#>           Trait1
#> Trait1 0.5949772
#> 
#> $B
#>            Trait1
#> Trait1 0.05459884
#> 
```
