# Set marker haplotypes

Manually sets the haplotypes in a population for all individuals at one
or more loci.

## Usage

``` r
setMarkerHaplo(pop, haplo, simParam = NULL, nThreads = NULL)
```

## Arguments

- pop:

  an object of
  [`RawPop-class`](https://gaynorr.github.io/AlphaSimR/reference/RawPop-class.md)
  or
  [`MapPop-class`](https://gaynorr.github.io/AlphaSimR/reference/MapPop-class.md)

- haplo:

  a matrix of haplotypes, see details

- simParam:

  an object of class
  [`SimParam`](https://gaynorr.github.io/AlphaSimR/reference/SimParam.md)
  for non-
  [`MapPop-class`](https://gaynorr.github.io/AlphaSimR/reference/MapPop-class.md)
  inputs. If `NULL`, the function uses the object named `SP` from the
  global environment. Ignored when `pop` is a
  [`MapPop-class`](https://gaynorr.github.io/AlphaSimR/reference/MapPop-class.md).

- nThreads:

  number of threads to use if OpenMP is available. If `NULL`, the number
  is obtained from
  [`getNumThreads()`](https://gaynorr.github.io/AlphaSimR/reference/getNumThreads.md)
  for
  [`MapPop-class`](https://gaynorr.github.io/AlphaSimR/reference/MapPop-class.md)
  objects and `simParam$nThreads` for
  [`RawPop-class`](https://gaynorr.github.io/AlphaSimR/reference/RawPop-class.md).

## Value

an object of the same class as the "pop" input

## Details

The format of the haplotype matrix should match the format of the output
from
[`pullMarkerHaplo`](https://gaynorr.github.io/AlphaSimR/reference/pullHaplo.md)
with the option haplo="all". Thus, it is recommended that this function
is first used to extract the haplotypes and that any desired changes be
made to the output of pullMarkerHaplo before passing the matrix to
setMarkerHaplo. Any changes made to QTL may potentially result in
changes to an individual's genetic value. These changes will be
reflected in the gv and/or gxe slot. All other slots will remain
unchanged, so the ebv and pheno slots will not reflect the new
genotypes.

## Examples

``` r
# Create founder haplotypes
founderPop = quickHaplo(nInd=10, nChr=1, segSites=15)

# Extract haplotypes for marker "1_1"
H = pullMarkerHaplo(founderPop, markers="1_1", nThreads=1L)
H[1,1]
#> [1] 1

# Set the first haplotype to 1
H[1,1] = 1L

# Set marker haplotypes
founderPop = setMarkerHaplo(founderPop, haplo=H, nThreads=1L)
pullMarkerHaplo(founderPop, markers="1_1", nThreads=1L)[1,1]
#> [1] 1
```
