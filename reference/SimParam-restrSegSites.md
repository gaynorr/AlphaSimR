# Restrict which segregating sites can be SNPs or QTL

Sets restrictions on which segregating sites can serve as a SNP and/or
QTL. The default behavior of AlphaSimR is to randomly sample QTL or SNP
from all eligible sites and then mark the sampled sites ineligible to be
sampled as the other type (e.g. if a site is sampled as a QTL it will be
marked as ineligible to be sampled as a SNP). This behavior is designed
to produce the most challenging scenario for genomic selection when the
markers used for prediction are not causal.

Setting overlap=TRUE will prevent the addition of loci to the ineligible
list, but it won't remove sites already added to these lists. Thus,
timing of when restrSegSites is called matters. It should be called
before any addTrait or addSnpChip functions with the overlap=TRUE
argument to freely allow loci to overlap.

The minQtlPerChr and minSnpPerChr arguments can be used with
overlap=FALSE to preallocate sites as QTL and SNP respectively. This
option is useful when simulating multiple traits and/or SNP chips,
because it can be used to guarantee that enough eligible sites are
available when running addTrait and or addSnpChip functions.

## Usage

    SP$restrSegSites(
      minQtlPerChr = NULL,
      minSnpPerChr = NULL,
      excludeQtl = NULL,
      excludeSnp = NULL,
      overlap = FALSE,
      minSnpFreq = NULL
    )

## Arguments

- `minQtlPerChr`:

  the minimum number of segregating sites for QTLs. Can be a single
  value or a vector of values for each chromosome.

- `minSnpPerChr`:

  the minimum number of segregating sites for SNPs. Can be a single
  value or a vector of values for each chromosome.

- `excludeQtl`:

  an optional vector of segregating site names to exclude from
  consideration as a viable QTL.

- `excludeSnp`:

  an optional vector of segregating site names to exclude from
  consideration as a viable SNP.

- `overlap`:

  should SNP and QTL sites be allowed to overlap.

- `minSnpFreq`:

  minimum allowable frequency for SNP loci. No minimum SNP frequency is
  used if value is NULL.

## See also

[`SimParam`](https://gaynorr.github.io/AlphaSimR/reference/SimParam.md),
which lists every method

## Examples

``` r
#Create founder haplotypes
founderPop = quickHaplo(nInd=10, nChr=1, segSites=10)

#Set simulation parameters
SP = SimParam$new(founderPop)
SP$restrSegSites(minQtlPerChr=5, minSnpPerChr=5)
```
