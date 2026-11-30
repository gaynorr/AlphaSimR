# Total genetic variance within a `Pop`

Returns total genetic variance for all traits within a `Pop`.

In contrast to
[`varGPop`](https://gaynorr.github.io/AlphaSimR/reference/varGPop.md),
which computes variance between population means, `varG` computes
variance within populations from individual genetic values.

## Usage

``` r
varG(pop)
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
returns a variance-covariance matrix of genetic values across traits.

If `pop` is a
[`MultiPop-class`](https://gaynorr.github.io/AlphaSimR/reference/MultiPop-class.md),
returns a nested list matching the `MultiPop` structure, with one
variance-covariance matrix per `Pop` object.

## Details

A variance-covariance matrix of genetic values is computed for each
`Pop` across traits.

This is the variance of genetic values in `pop`. Variances and
covariances use the population divisor `nInd`, rather than the sample
divisor `nInd - 1` (see
[`popVar`](https://gaynorr.github.io/AlphaSimR/reference/popVar.md)).

See the [Quantitative Genetics
article](https://gaynorr.github.io/AlphaSimR/articles/QuanGen.html) for
background theory and its demonstration.

## See also

[`varGPop`](https://gaynorr.github.io/AlphaSimR/reference/varGPop.md)

## Examples

``` r
# Create founder haplotypes
founderPop = quickHaplo(nInd=10, nChr=1, segSites=10)

# Set simulation parameters
SP = SimParam$new(founderPop)
SP$addTraitA(10)

# Create population
pop = newPop(founderPop, simParam=SP)

# Return a variance-covariance matrix for the population
varG(pop)
#>        Trait1
#> Trait1      1

# Randomly split population into two sub-populations
mp = splitPop(pop, sample(c('A','B'), size = 10, replace = TRUE))

# Return a list of variance-covariance matrices for the MultiPop
varG(mp)
#> $A
#>          Trait1
#> Trait1 1.395887
#> 
#> $B
#>           Trait1
#> Trait1 0.7110397
#> 

# Compare with between-population variance
varGPop(mp, level = 1)
#>            Trait1
#> Trait1 0.01564734
```
