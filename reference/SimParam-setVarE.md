# Set default error variances

Defines default values for error variances used in
[`setPheno`](https://gaynorr.github.io/AlphaSimR/reference/setPheno.md).
These defaults will be used to automatically generate phenotypes when
new populations are created. See the details section of
[`setPheno`](https://gaynorr.github.io/AlphaSimR/reference/setPheno.md)
for more information about each argument and how they should be used.

## Usage

    SP$setVarE(
      h2 = NULL,
      H2 = NULL,
      varE = NULL,
      corE = NULL
    )

## Arguments

- `h2`:

  a vector of desired narrow-sense heritabilities

- `H2`:

  a vector of desired broad-sense heritabilities

- `varE`:

  a vector or matrix of error variances

- `corE`:

  an optional matrix of error correlations

## See also

[`SimParam`](https://gaynorr.github.io/AlphaSimR/reference/SimParam.md),
which lists every method

## Examples

``` r
#Create founder haplotypes
founderPop = quickHaplo(nInd=10, nChr=1, segSites=10)

#Set simulation parameters
SP = SimParam$new(founderPop)
SP$addTraitA(10)
SP$setVarE(h2=0.5)
```
