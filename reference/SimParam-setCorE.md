# Set default error correlations

Defines a correlation structure for default error variances. You must
call `setVarE` first to define the default error variances.

## Usage

    SP$setCorE(
      corE
    )

## Arguments

- `corE`:

  a correlation matrix for the error variances

## See also

[`SimParam`](https://gaynorr.github.io/AlphaSimR/reference/SimParam.md),
which lists every method

## Examples

``` r
#Create founder haplotypes
founderPop = quickHaplo(nInd=10, nChr=1, segSites=10)

#Set simulation parameters
SP = SimParam$new(founderPop)
SP$addTraitA(10, mean=c(0,0), var=c(1,1), corA=diag(2))
SP$setVarE(varE=c(1,1))
E = 0.5*diag(2)+0.5 #Positively correlated error
SP$setCorE(E)
#> Warning: This function has been deprecated. Use simParam$setVarE instead.
```
