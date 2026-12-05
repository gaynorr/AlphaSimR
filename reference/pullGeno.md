# Pull genotypes

Retrieves genotype data from:  
- all segregating sites (`pullSegSiteGeno`)  
- quantitative trait loci (QTL) for a trait (`pullQtlGeno`)  
- SNP chip markers (`pullSnpGeno`)  
- a user-defined set of markers by name (`pullMarkerGeno`)  

Supports
[`Pop-class`](https://gaynorr.github.io/AlphaSimR/reference/Pop-class.md)
and
[`MultiPop-class`](https://gaynorr.github.io/AlphaSimR/reference/MultiPop-class.md)
inputs. For `MultiPop` objects, output can optionally be simplified to a
chosen nesting level.

[`MapPop-class`](https://gaynorr.github.io/AlphaSimR/reference/MapPop-class.md)
objects are supported by `pullSegSiteGeno` and `pullMarkerGeno`.

## Usage

``` r
pullSegSiteGeno(
  pop,
  chr = NULL,
  asRaw = FALSE,
  simParam = NULL,
  nThreads = NULL,
  simplify = FALSE,
  level = 1L
)

pullQtlGeno(
  pop,
  trait = 1,
  chr = NULL,
  asRaw = FALSE,
  simParam = NULL,
  nThreads = NULL,
  simplify = FALSE,
  level = 1L
)

pullSnpGeno(
  pop,
  snpChip = 1,
  chr = NULL,
  asRaw = FALSE,
  simParam = NULL,
  nThreads = NULL,
  simplify = FALSE,
  level = 1L
)

pullMarkerGeno(
  pop,
  markers,
  asRaw = FALSE,
  simParam = NULL,
  nThreads = NULL,
  simplify = FALSE,
  level = 1L
)
```

## Arguments

- pop:

  An object of
  [`Pop-class`](https://gaynorr.github.io/AlphaSimR/reference/Pop-class.md)
  or
  [`MultiPop-class`](https://gaynorr.github.io/AlphaSimR/reference/MultiPop-class.md).
  [`MapPop-class`](https://gaynorr.github.io/AlphaSimR/reference/MapPop-class.md)
  objects are only supported by `pullSegSiteGeno` and `pullMarkerGeno`.

- chr:

  Integer vector of chromosomes to retrieve. If `NULL`, all chromosomes
  are retrieved.

- asRaw:

  Logical; if `TRUE`, returns genotypes in raw (byte) format.

- simParam:

  An object of class
  [`SimParam`](https://gaynorr.github.io/AlphaSimR/reference/SimParam.md)
  for non-
  [`MapPop-class`](https://gaynorr.github.io/AlphaSimR/reference/MapPop-class.md)
  inputs. If `NULL`, the object named `SP` in the global environment is
  used. Ignored when `pop` is a
  [`MapPop-class`](https://gaynorr.github.io/AlphaSimR/reference/MapPop-class.md).

- nThreads:

  Number of threads to use if OpenMP is available. If `NULL`, uses
  [`getNumThreads`](https://gaynorr.github.io/AlphaSimR/reference/getNumThreads.md)
  for
  [`MapPop-class`](https://gaynorr.github.io/AlphaSimR/reference/MapPop-class.md)
  objects and `simParam$nThreads` otherwise.

- simplify:

  Logical. Used only when `pop` is a
  [`MultiPop-class`](https://gaynorr.github.io/AlphaSimR/reference/MultiPop-class.md).
  If `TRUE`, flattens `pop` to `level` with
  [`flattenMultiPop`](https://gaynorr.github.io/AlphaSimR/reference/flattenMultiPop.md),
  combines terminal results with
  [`rbind`](https://rdrr.io/r/base/cbind.html), and attaches a
  `"source"` attribute indicating row origins.

- level:

  Integer scalar \\\ge 1\\. Used only when `pop` is a
  [`MultiPop-class`](https://gaynorr.github.io/AlphaSimR/reference/MultiPop-class.md)
  and `simplify=TRUE`. Number of `MultiPop` levels to preserve. Passed
  to
  [`flattenMultiPop`](https://gaynorr.github.io/AlphaSimR/reference/flattenMultiPop.md).
  Ignored when `simplify=FALSE`.

- trait:

  An integer or a trait name. Indicates which trait's QTL genotypes to
  retrieve.

- snpChip:

  SNP chip whose genotypes are retrieved. Either an integer index or a
  SNP chip name.

- markers:

  Character vector of marker names to retrieve.

## Value

For a non-`MultiPop` input, a genotype matrix of allele dosages,
(*\\0=\\ homozygous ancestral genotype, rows = individuals, columns =
loci*) with row names set to individual IDs when available.

For a
[`MultiPop-class`](https://gaynorr.github.io/AlphaSimR/reference/MultiPop-class.md)
input:  
- if `simplify=FALSE`, a nested list matching the `MultiPop` structure,
with one genotype matrix per terminal population.  
- if `simplify=TRUE`, a simplified object where terminal genotype
matrices are combined (within each retained branch) using
[`rbind`](https://rdrr.io/r/base/cbind.html). A `"source"` attribute
records row origins. When `level=1`, the result is a single genotype
matrix.

## Details

With `simplify=FALSE`, `MultiPop` structure is preserved and output
follows the same nesting as `pop`.

With `simplify=TRUE`, output is simplified to the requested `level`. If
`level` exceeds the nesting depth of `pop`, the original structure is
returned unchanged.

Simplified output includes a `"source"` attribute: a data frame with
columns `level1`, `level2`, etc., giving the source population name (or
index) for each row at each retained level.

## See also

[`pullHaplo`](https://gaynorr.github.io/AlphaSimR/reference/pullHaplo.md),
[`pullAf`](https://gaynorr.github.io/AlphaSimR/reference/pullAf.md)

## Examples

``` r
# Create founder haplotypes
founderPop = quickHaplo(nInd=10, nChr=1, segSites=15)

# Retrieve genotypes from all segregating loci in founder haplotypes
pullSegSiteGeno(founderPop)
#>    1_1 1_2 1_3 1_4 1_5 1_6 1_7 1_8 1_9 1_10 1_11 1_12 1_13 1_14 1_15
#> 1    1   1   0   1   1   1   1   2   2    1    2    1    1    1    1
#> 2    1   2   0   1   0   1   1   2   1    0    1    1    0    0    1
#> 3    0   1   0   2   1   1   2   0   0    1    0    2    1    2    1
#> 4    1   1   2   1   1   1   0   1   0    2    1    1    2    0    1
#> 5    1   1   0   2   0   1   0   1   1    0    0    0    2    1    1
#> 6    1   2   2   0   0   2   0   1   1    2    2    1    1    2    1
#> 7    2   1   0   2   1   2   1   0   0    2    1    0    0    1    1
#> 8    1   1   1   2   2   1   0   1   0    1    0    1    1    1    0
#> 9    2   1   2   0   1   0   1   0   1    1    1    1    2    1    1
#> 10   1   2   1   1   1   1   0   2   2    0    1    2    0    2    2

# Retrieve genotypes from a specific set of markers in founder haplotypes
pullMarkerGeno(founderPop, markers=c("1_1","1_2"))
#>    1_1 1_2
#> 1    1   1
#> 2    1   2
#> 3    0   1
#> 4    1   1
#> 5    1   1
#> 6    1   2
#> 7    2   1
#> 8    1   1
#> 9    2   1
#> 10   1   2

# Set simulation parameters
SP = SimParam$new(founderPop)

# Add an additive trait with 10 QTL
SP$addTraitA(10, name="Trait1")

# Add a SNP chip
SP$addSnpChip(nSnpPerChr=5, name="5SNPchip")

# Create population
pop = newPop(founderPop, simParam=SP)

# Retrieve genotypes from all segregating loci
pullSegSiteGeno(pop, simParam=SP)
#>    1_1 1_2 1_3 1_4 1_5 1_6 1_7 1_8 1_9 1_10 1_11 1_12 1_13 1_14 1_15
#> 1    1   1   0   1   1   1   1   2   2    1    2    1    1    1    1
#> 2    1   2   0   1   0   1   1   2   1    0    1    1    0    0    1
#> 3    0   1   0   2   1   1   2   0   0    1    0    2    1    2    1
#> 4    1   1   2   1   1   1   0   1   0    2    1    1    2    0    1
#> 5    1   1   0   2   0   1   0   1   1    0    0    0    2    1    1
#> 6    1   2   2   0   0   2   0   1   1    2    2    1    1    2    1
#> 7    2   1   0   2   1   2   1   0   0    2    1    0    0    1    1
#> 8    1   1   1   2   2   1   0   1   0    1    0    1    1    1    0
#> 9    2   1   2   0   1   0   1   0   1    1    1    1    2    1    1
#> 10   1   2   1   1   1   1   0   2   2    0    1    2    0    2    2

# Retrieve genotypes from QTL for a specific trait
pullQtlGeno(pop, trait="Trait1", simParam=SP)
#>    1_1 1_2 1_4 1_6 1_7 1_9 1_10 1_12 1_14 1_15
#> 1    1   1   1   1   1   2    1    1    1    1
#> 2    1   2   1   1   1   1    0    1    0    1
#> 3    0   1   2   1   2   0    1    2    2    1
#> 4    1   1   1   1   0   0    2    1    0    1
#> 5    1   1   2   1   0   1    0    0    1    1
#> 6    1   2   0   2   0   1    2    1    2    1
#> 7    2   1   2   2   1   0    2    0    1    1
#> 8    1   1   2   1   0   0    1    1    1    0
#> 9    2   1   0   0   1   1    1    1    1    1
#> 10   1   2   1   1   0   2    0    2    2    2

# Retrieve genotypes from a SNP chip
pullSnpGeno(pop, snpChip="5SNPchip", simParam=SP)
#>    1_3 1_5 1_8 1_11 1_13
#> 1    0   1   2    2    1
#> 2    0   0   2    1    0
#> 3    0   1   0    0    1
#> 4    2   1   1    1    2
#> 5    0   0   1    0    2
#> 6    2   0   1    2    1
#> 7    0   1   0    1    0
#> 8    1   2   1    0    1
#> 9    2   1   0    1    2
#> 10   1   1   2    1    0

# Retrieve genotypes from a specific set of markers
pullMarkerGeno(pop, markers=c("1_1","1_2"), simParam=SP)
#>    1_1 1_2
#> 1    1   1
#> 2    1   2
#> 3    0   1
#> 4    1   1
#> 5    1   1
#> 6    1   2
#> 7    2   1
#> 8    1   1
#> 9    2   1
#> 10   1   2

# Create a nested MultiPop
pop2 = randCross(pop, nCrosses=3, nProgeny=4, simParam=SP)
mp1 = splitPop(
  pop2,
  by = list(
    function(x) rep(LETTERS[1:2], length.out=length(x)),
    function(x) paste(x@mother, x@father, sep="_")
  )
)

# Retrieve QTL genotypes at different simplification levels
pullQtlGeno(mp1, simplify=FALSE, simParam=SP)
#> $A
#> $A$`1_4`
#>    1_1 1_2 1_4 1_6 1_7 1_9 1_10 1_12 1_14 1_15
#> 11   2   1   1   0   1   1    1    1    1    1
#> 13   1   2   0   1   0   1    1    1    0    2
#> 
#> $A$`5_10`
#>    1_1 1_2 1_4 1_6 1_7 1_9 1_10 1_12 1_14 1_15
#> 15   1   1   1   0   0   1    0    1    2    2
#> 17   0   2   1   1   0   1    0    1    1    1
#> 
#> $A$`6_8`
#>    1_1 1_2 1_4 1_6 1_7 1_9 1_10 1_12 1_14 1_15
#> 19   1   2   1   2   0   1    2    1    2    0
#> 21   1   1   1   2   0   1    1    0    1    0
#> 
#> 
#> $B
#> $B$`1_4`
#>    1_1 1_2 1_4 1_6 1_7 1_9 1_10 1_12 1_14 1_15
#> 12   0   1   1   1   1   1    1    0    0    2
#> 14   2   2   0   0   1   1    2    2    1    1
#> 
#> $B$`5_10`
#>    1_1 1_2 1_4 1_6 1_7 1_9 1_10 1_12 1_14 1_15
#> 16   2   1   2   0   0   2    0    1    1    1
#> 18   2   1   2   0   0   1    0    1    2    2
#> 
#> $B$`6_8`
#>    1_1 1_2 1_4 1_6 1_7 1_9 1_10 1_12 1_14 1_15
#> 20   1   1   1   2   0   1    1    0    1    0
#> 22   1   1   1   2   0   1    1    1    2    1
#> 
#> 
pullQtlGeno(mp1, simplify=TRUE, level=2, simParam=SP)
#> $A
#>    1_1 1_2 1_4 1_6 1_7 1_9 1_10 1_12 1_14 1_15
#> 11   2   1   1   0   1   1    1    1    1    1
#> 13   1   2   0   1   0   1    1    1    0    2
#> 15   1   1   1   0   0   1    0    1    2    2
#> 17   0   2   1   1   0   1    0    1    1    1
#> 19   1   2   1   2   0   1    2    1    2    0
#> 21   1   1   1   2   0   1    1    0    1    0
#> attr(,"source")
#>   level2
#> 1    1_4
#> 2    1_4
#> 3   5_10
#> 4   5_10
#> 5    6_8
#> 6    6_8
#> 
#> $B
#>    1_1 1_2 1_4 1_6 1_7 1_9 1_10 1_12 1_14 1_15
#> 12   0   1   1   1   1   1    1    0    0    2
#> 14   2   2   0   0   1   1    2    2    1    1
#> 16   2   1   2   0   0   2    0    1    1    1
#> 18   2   1   2   0   0   1    0    1    2    2
#> 20   1   1   1   2   0   1    1    0    1    0
#> 22   1   1   1   2   0   1    1    1    2    1
#> attr(,"source")
#>   level2
#> 1    1_4
#> 2    1_4
#> 3   5_10
#> 4   5_10
#> 5    6_8
#> 6    6_8
#> 
pullQtlGeno(mp1, simplify=TRUE, level=1, simParam=SP)
#>    1_1 1_2 1_4 1_6 1_7 1_9 1_10 1_12 1_14 1_15
#> 11   2   1   1   0   1   1    1    1    1    1
#> 13   1   2   0   1   0   1    1    1    0    2
#> 15   1   1   1   0   0   1    0    1    2    2
#> 17   0   2   1   1   0   1    0    1    1    1
#> 19   1   2   1   2   0   1    2    1    2    0
#> 21   1   1   1   2   0   1    1    0    1    0
#> 12   0   1   1   1   1   1    1    0    0    2
#> 14   2   2   0   0   1   1    2    2    1    1
#> 16   2   1   2   0   0   2    0    1    1    1
#> 18   2   1   2   0   0   1    0    1    2    2
#> 20   1   1   1   2   0   1    1    0    1    0
#> 22   1   1   1   2   0   1    1    1    2    1
#> attr(,"source")
#>    level1 level2
#> 1       A    1_4
#> 2       A    1_4
#> 3       A   5_10
#> 4       A   5_10
#> 5       A    6_8
#> 6       A    6_8
#> 7       B    1_4
#> 8       B    1_4
#> 9       B   5_10
#> 10      B   5_10
#> 11      B    6_8
#> 12      B    6_8
```
