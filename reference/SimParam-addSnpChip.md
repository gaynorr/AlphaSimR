# Add a SNP chip

Randomly assigns eligible SNPs to a SNP chip

## Usage

    SP$addSnpChip(
      nSnpPerChr,
      minSnpFreq = NULL,
      refPop = NULL,
      name = NULL
    )

## Arguments

- `nSnpPerChr`:

  number of SNPs per chromosome. Can be a single value or nChr values.

- `minSnpFreq`:

  minimum allowable frequency for SNP loci. If NULL, no minimum
  frequency is used.

- `refPop`:

  reference population for calculating SNP frequency. If NULL, the
  founder population is used.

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
SP$addSnpChip(10)
```
