# Add a SNP chip by marker name

Assigns SNPs to a SNP chip by supplying marker names. This function does
check against excluded SNPs and will not add the SNPs to the list of
excluded QTL for the purpose of avoiding overlap between SNPs and QTL.
Excluding these SNPs from being used as QTL can be accomplished using
the excludeQtl argument in SimParam's restrSegSites function.

## Usage

    SP$addSnpChipByName(
      markers,
      name = NULL
    )

## Arguments

- `markers`:

  a vector of names for the markers

- `name`:

  optional name for chip

## See also

[`SimParam`](https://gaynorr.github.io/AlphaSimR/reference/SimParam.md),
which lists every method

## Examples

``` r
#Create founder haplotypes
founderPop = quickHaplo(nInd=10, nChr=1, segSites=10)

#Set simulation parameters
SP = SimParam$new(founderPop)
SP$addSnpChipByName(c("1_1","1_3"))
```
