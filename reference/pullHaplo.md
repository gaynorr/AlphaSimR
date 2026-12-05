# Pull haplotypes

Retrieve haplotype data from:  
- all segregating sites (`pullSegSiteHaplo`)  
- quantitative trait loci (QTL) for a trait (`pullQtlHaplo`)  
- SNP chip markers (`pullSnpHaplo`)  
- a user-defined set of markers by name (`pullMarkerHaplo`)  
- identity-by-descent (IBD) recombination tracking (`pullIbdHaplo`)

Supports
[`Pop-class`](https://gaynorr.github.io/AlphaSimR/reference/Pop-class.md)
and
[`MultiPop-class`](https://gaynorr.github.io/AlphaSimR/reference/MultiPop-class.md)
inputs. For `MultiPop` objects, output can optionally be simplified to a
chosen nesting level.

[`MapPop-class`](https://gaynorr.github.io/AlphaSimR/reference/MapPop-class.md)
objects are supported by `pullSegSiteHaplo` and `pullMarkerHaplo`.

## Usage

``` r
pullSegSiteHaplo(
  pop,
  haplo = "all",
  chr = NULL,
  asRaw = FALSE,
  simParam = NULL,
  nThreads = NULL,
  simplify = FALSE,
  level = 1L
)

pullQtlHaplo(
  pop,
  trait = 1,
  haplo = "all",
  chr = NULL,
  asRaw = FALSE,
  simParam = NULL,
  nThreads = NULL,
  simplify = FALSE,
  level = 1L
)

pullSnpHaplo(
  pop,
  snpChip = 1,
  haplo = "all",
  chr = NULL,
  asRaw = FALSE,
  simParam = NULL,
  nThreads = NULL,
  simplify = FALSE,
  level = 1L
)

pullMarkerHaplo(
  pop,
  markers,
  haplo = "all",
  asRaw = FALSE,
  simParam = NULL,
  nThreads = NULL,
  simplify = FALSE,
  level = 1L
)

pullIbdHaplo(
  pop,
  chr = NULL,
  snpChip = NULL,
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
  objects are only supported by `pullSegSiteHaplo` and
  `pullMarkerHaplo`.

- haplo:

  Either `"all"` for all haplotypes, or an integer selecting one
  haplotype set. In diploids, use `haplo=1` for female-derived
  haplotypes and `haplo=2` for male-derived haplotypes.

- chr:

  Integer vector of chromosomes to retrieve. If `NULL`, all chromosomes
  are retrieved.

- asRaw:

  Logical; if `TRUE`, returns haplotypes in raw (byte) format.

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

  An integer or a trait name. Indicates which trait's QTL haplotypes to
  retrieve.

- snpChip:

  SNP chip whose haplotypes are retrieved. Either an integer index or a
  SNP chip name.

- markers:

  Character vector of marker names to retrieve.

## Value

For a non-`MultiPop` input, a haplotype matrix (*\\0\\=ancestral allele
and \\1\\=mutant allele; rows = individuals, columns = loci*) with row
names set to individual IDs when available, using suffixes for each
haplotype set. In diploids, `"_1"` denotes the maternal haplotype and
`"_2"` denotes the paternal haplotype. `pullIbdHaplo` returns an integer
matrix, where each value represents a unique founder haplotype.

For a
[`MultiPop-class`](https://gaynorr.github.io/AlphaSimR/reference/MultiPop-class.md)
input:  
- if `simplify=FALSE`, a nested list matching the `MultiPop` structure,
with one haplotype matrix per terminal population.  
- if `simplify=TRUE`, a simplified object where terminal haplotype
matrices are combined (within each retained branch) using
[`rbind`](https://rdrr.io/r/base/cbind.html). A `"source"` attribute
records row origins. When `level=1`, the result is a single haplotype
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

`pullIbdHaplo` requires activating recombination tracking with
[`SimParam`](https://gaynorr.github.io/AlphaSimR/reference/SimParam.md)`$setTrackRec()`.

## See also

[`pullGeno`](https://gaynorr.github.io/AlphaSimR/reference/pullGeno.md),
[`pullAf`](https://gaynorr.github.io/AlphaSimR/reference/pullAf.md)

## Examples

``` r
# Create founder haplotypes
founderPop = quickHaplo(nInd=10, nChr=1, segSites=15)

# Retrieve haplotypes from all segregating loci in founder haplotypes
pullSegSiteHaplo(founderPop)
#>      1_1 1_2 1_3 1_4 1_5 1_6 1_7 1_8 1_9 1_10 1_11 1_12 1_13 1_14 1_15
#> 1_1    0   1   1   1   1   0   0   0   1    0    0    1    0    1    1
#> 1_2    0   0   1   0   1   1   1   1   0    0    0    1    1    0    0
#> 2_1    0   0   1   1   1   1   1   0   1    0    1    1    1    0    1
#> 2_2    1   1   1   0   1   0   0   1   1    0    0    1    0    1    1
#> 3_1    1   1   0   1   0   0   1   0   0    1    1    1    0    1    1
#> 3_2    0   1   1   0   1   0   0   0   1    0    0    0    0    0    0
#> 4_1    0   1   1   1   1   0   1   1   1    1    1    1    0    0    1
#> 4_2    0   1   1   1   1   1   1   1   1    1    1    1    0    0    1
#> 5_1    1   0   1   1   1   0   1   0   0    1    0    1    1    0    1
#> 5_2    1   0   1   0   1   1   1   0   0    1    0    0    1    0    0
#> 6_1    1   0   1   0   1   1   1   1   1    0    0    0    1    1    1
#> 6_2    1   0   0   1   0   1   1   1   0    1    1    1    1    1    1
#> 7_1    0   0   1   0   0   1   1   1   0    0    1    1    0    1    0
#> 7_2    1   1   1   0   1   1   1   1   1    1    1    0    0    0    1
#> 8_1    1   1   1   1   1   0   0   1   1    0    0    0    0    1    0
#> 8_2    0   1   1   0   0   0   0   0   1    1    0    0    1    0    0
#> 9_1    1   0   1   1   0   0   1   1   0    1    1    0    0    0    0
#> 9_2    0   0   0   0   0   0   1   0   0    1    1    1    1    1    1
#> 10_1   0   1   1   1   0   0   1   1   1    0    1    0    0    0    0
#> 10_2   1   0   0   0   0   0   0   0   1    1    0    1    1    0    0

# Retrieve haplotypes from a specific set of markers in founder haplotypes
pullMarkerHaplo(founderPop, markers=c("1_1","1_2"))
#>      1_1 1_2
#> 1_1    0   1
#> 1_2    0   0
#> 2_1    0   0
#> 2_2    1   1
#> 3_1    1   1
#> 3_2    0   1
#> 4_1    0   1
#> 4_2    0   1
#> 5_1    1   0
#> 5_2    1   0
#> 6_1    1   0
#> 6_2    1   0
#> 7_1    0   0
#> 7_2    1   1
#> 8_1    1   1
#> 8_2    0   1
#> 9_1    1   0
#> 9_2    0   0
#> 10_1   0   1
#> 10_2   1   0

# Set simulation parameters
SP = SimParam$new(founderPop)

# Enable recombination tracking for `pullIbdHaplo()`
SP$setTrackRec(TRUE)

# Add an additive trait with 10 QTL
SP$addTraitA(10, name="Trait1")

# Add a SNP chip
SP$addSnpChip(nSnpPerChr=5, name="5SNPchip")

# Create population
pop = newPop(founderPop, simParam=SP)

# Retrieve haplotypes from all segregating loci
pullSegSiteHaplo(pop, simParam=SP)
#>      1_1 1_2 1_3 1_4 1_5 1_6 1_7 1_8 1_9 1_10 1_11 1_12 1_13 1_14 1_15
#> 1_1    0   1   1   1   1   0   0   0   1    0    0    1    0    1    1
#> 1_2    0   0   1   0   1   1   1   1   0    0    0    1    1    0    0
#> 2_1    0   0   1   1   1   1   1   0   1    0    1    1    1    0    1
#> 2_2    1   1   1   0   1   0   0   1   1    0    0    1    0    1    1
#> 3_1    1   1   0   1   0   0   1   0   0    1    1    1    0    1    1
#> 3_2    0   1   1   0   1   0   0   0   1    0    0    0    0    0    0
#> 4_1    0   1   1   1   1   0   1   1   1    1    1    1    0    0    1
#> 4_2    0   1   1   1   1   1   1   1   1    1    1    1    0    0    1
#> 5_1    1   0   1   1   1   0   1   0   0    1    0    1    1    0    1
#> 5_2    1   0   1   0   1   1   1   0   0    1    0    0    1    0    0
#> 6_1    1   0   1   0   1   1   1   1   1    0    0    0    1    1    1
#> 6_2    1   0   0   1   0   1   1   1   0    1    1    1    1    1    1
#> 7_1    0   0   1   0   0   1   1   1   0    0    1    1    0    1    0
#> 7_2    1   1   1   0   1   1   1   1   1    1    1    0    0    0    1
#> 8_1    1   1   1   1   1   0   0   1   1    0    0    0    0    1    0
#> 8_2    0   1   1   0   0   0   0   0   1    1    0    0    1    0    0
#> 9_1    1   0   1   1   0   0   1   1   0    1    1    0    0    0    0
#> 9_2    0   0   0   0   0   0   1   0   0    1    1    1    1    1    1
#> 10_1   0   1   1   1   0   0   1   1   1    0    1    0    0    0    0
#> 10_2   1   0   0   0   0   0   0   0   1    1    0    1    1    0    0

# Retrieve haplotypes from QTL for a specific trait
pullQtlHaplo(pop, trait="Trait1", simParam=SP)
#>      1_1 1_2 1_3 1_4 1_5 1_6 1_7 1_8 1_13 1_14
#> 1_1    0   1   1   1   1   0   0   0    0    1
#> 1_2    0   0   1   0   1   1   1   1    1    0
#> 2_1    0   0   1   1   1   1   1   0    1    0
#> 2_2    1   1   1   0   1   0   0   1    0    1
#> 3_1    1   1   0   1   0   0   1   0    0    1
#> 3_2    0   1   1   0   1   0   0   0    0    0
#> 4_1    0   1   1   1   1   0   1   1    0    0
#> 4_2    0   1   1   1   1   1   1   1    0    0
#> 5_1    1   0   1   1   1   0   1   0    1    0
#> 5_2    1   0   1   0   1   1   1   0    1    0
#> 6_1    1   0   1   0   1   1   1   1    1    1
#> 6_2    1   0   0   1   0   1   1   1    1    1
#> 7_1    0   0   1   0   0   1   1   1    0    1
#> 7_2    1   1   1   0   1   1   1   1    0    0
#> 8_1    1   1   1   1   1   0   0   1    0    1
#> 8_2    0   1   1   0   0   0   0   0    1    0
#> 9_1    1   0   1   1   0   0   1   1    0    0
#> 9_2    0   0   0   0   0   0   1   0    1    1
#> 10_1   0   1   1   1   0   0   1   1    0    0
#> 10_2   1   0   0   0   0   0   0   0    1    0

# Retrieve haplotypes from a SNP chip
pullSnpHaplo(pop, snpChip="5SNPchip", simParam=SP)
#>      1_9 1_10 1_11 1_12 1_15
#> 1_1    1    0    0    1    1
#> 1_2    0    0    0    1    0
#> 2_1    1    0    1    1    1
#> 2_2    1    0    0    1    1
#> 3_1    0    1    1    1    1
#> 3_2    1    0    0    0    0
#> 4_1    1    1    1    1    1
#> 4_2    1    1    1    1    1
#> 5_1    0    1    0    1    1
#> 5_2    0    1    0    0    0
#> 6_1    1    0    0    0    1
#> 6_2    0    1    1    1    1
#> 7_1    0    0    1    1    0
#> 7_2    1    1    1    0    1
#> 8_1    1    0    0    0    0
#> 8_2    1    1    0    0    0
#> 9_1    0    1    1    0    0
#> 9_2    0    1    1    1    1
#> 10_1   1    0    1    0    0
#> 10_2   1    1    0    1    0

# Retrieve haplotypes from a specific set of markers
pullMarkerHaplo(pop, markers=c("1_1","1_2"), simParam=SP)
#>      1_1 1_2
#> 1_1    0   1
#> 1_2    0   0
#> 2_1    0   0
#> 2_2    1   1
#> 3_1    1   1
#> 3_2    0   1
#> 4_1    0   1
#> 4_2    0   1
#> 5_1    1   0
#> 5_2    1   0
#> 6_1    1   0
#> 6_2    1   0
#> 7_1    0   0
#> 7_2    1   1
#> 8_1    1   1
#> 8_2    0   1
#> 9_1    1   0
#> 9_2    0   0
#> 10_1   0   1
#> 10_2   1   0

# Retrieve IBD haplotype data for all segregating loci
pullIbdHaplo(pop, simParam=SP)
#>      1_1 1_2 1_3 1_4 1_5 1_6 1_7 1_8 1_9 1_10 1_11 1_12 1_13 1_14 1_15
#> 1_1    1   1   1   1   1   1   1   1   1    1    1    1    1    1    1
#> 1_2    2   2   2   2   2   2   2   2   2    2    2    2    2    2    2
#> 2_1    3   3   3   3   3   3   3   3   3    3    3    3    3    3    3
#> 2_2    4   4   4   4   4   4   4   4   4    4    4    4    4    4    4
#> 3_1    5   5   5   5   5   5   5   5   5    5    5    5    5    5    5
#> 3_2    6   6   6   6   6   6   6   6   6    6    6    6    6    6    6
#> 4_1    7   7   7   7   7   7   7   7   7    7    7    7    7    7    7
#> 4_2    8   8   8   8   8   8   8   8   8    8    8    8    8    8    8
#> 5_1    9   9   9   9   9   9   9   9   9    9    9    9    9    9    9
#> 5_2   10  10  10  10  10  10  10  10  10   10   10   10   10   10   10
#> 6_1   11  11  11  11  11  11  11  11  11   11   11   11   11   11   11
#> 6_2   12  12  12  12  12  12  12  12  12   12   12   12   12   12   12
#> 7_1   13  13  13  13  13  13  13  13  13   13   13   13   13   13   13
#> 7_2   14  14  14  14  14  14  14  14  14   14   14   14   14   14   14
#> 8_1   15  15  15  15  15  15  15  15  15   15   15   15   15   15   15
#> 8_2   16  16  16  16  16  16  16  16  16   16   16   16   16   16   16
#> 9_1   17  17  17  17  17  17  17  17  17   17   17   17   17   17   17
#> 9_2   18  18  18  18  18  18  18  18  18   18   18   18   18   18   18
#> 10_1  19  19  19  19  19  19  19  19  19   19   19   19   19   19   19
#> 10_2  20  20  20  20  20  20  20  20  20   20   20   20   20   20   20
pop2 = randCross(pop, nCrosses=3, nProgeny=4, simParam=SP)
pullIbdHaplo(pop2, simParam=SP)
#>      1_1 1_2 1_3 1_4 1_5 1_6 1_7 1_8 1_9 1_10 1_11 1_12 1_13 1_14 1_15
#> 11_1   6   6   6   6   6   6   6   6   6    6    6    6    6    6    6
#> 11_2  13  13  13  13  13  13  13  13  13   13   14   14   14   14   14
#> 12_1   5   5   5   5   5   5   5   5   5    5    5    5    5    5    5
#> 12_2  13  13  13  13  13  13  13  13  13   13   13   13   14   14   14
#> 13_1   5   5   5   5   5   5   5   5   5    5    5    5    5    5    5
#> 13_2  14  14  14  14  14  14  14  14  14   14   13   13   13   13   13
#> 14_1   6   6   6   6   6   6   6   6   6    6    6    6    6    6    6
#> 14_2  14  14  14  13  13  13  13  13  14   14   13   13   13   13   13
#> 15_1   7   7   7   7   7   7   8   8   8    7    7    7    7    7    7
#> 15_2  10  10  10  10  10  10  10  10  10   10   10   10   10   10   10
#> 16_1   7   7   7   7   7   7   7   7   8    8    8    8    8    8    8
#> 16_2   9   9   9   9  10  10  10  10  10   10   10   10   10   10   10
#> 17_1   7   7   7   7   8   8   8   8   8    8    8    8    8    8    8
#> 17_2   9   9  10  10  10  10  10  10  10   10   10   10   10   10   10
#> 18_1   7   7   7   7   7   7   7   8   8    8    8    8    8    8    8
#> 18_2  10  10  10  10  10  10  10  10  10   10   10    9    9    9    9
#> 19_1  10  10  10  10  10  10   9   9   9    9    9    9    9    9    9
#> 19_2  20  20  20  19  19  19  19  19  20   20   20   20   20   20   20
#> 20_1  10  10  10  10  10  10  10  10  10    9    9    9    9    9    9
#> 20_2  19  19  19  20  20  20  20  20  20   20   20   20   20   20   20
#> 21_1   9   9   9   9   9   9   9   9   9    9    9    9    9    9    9
#> 21_2  20  19  19  19  19  19  19  19  20   20   20   19   19   19   19
#> 22_1   9   9   9   9   9   9   9   9   9    9    9    9    9    9    9
#> 22_2  20  20  20  20  20  20  20  20  20   20   20   20   19   19   20

# Create a nested MultiPop
mp1 = splitPop(
  pop2,
  by = list(
    function(x) rep(LETTERS[1:2], length.out=length(x)),
    function(x) paste(x@mother, x@father, sep="_")
  )
)

# Retrieve QTL haplotypes at different simplification levels
pullQtlHaplo(mp1, simplify=FALSE, simParam=SP)
#> $A
#> $A$`3_7`
#>      1_1 1_2 1_3 1_4 1_5 1_6 1_7 1_8 1_13 1_14
#> 11_1   0   1   1   0   1   0   0   0    0    0
#> 11_2   0   0   1   0   0   1   1   1    0    0
#> 13_1   1   1   0   1   0   0   1   0    0    1
#> 13_2   1   1   1   0   1   1   1   1    0    1
#> 
#> $A$`4_5`
#>      1_1 1_2 1_3 1_4 1_5 1_6 1_7 1_8 1_13 1_14
#> 15_1   0   1   1   1   1   0   1   1    0    0
#> 15_2   1   0   1   0   1   1   1   0    1    0
#> 17_1   0   1   1   1   1   1   1   1    0    0
#> 17_2   1   0   1   0   1   1   1   0    1    0
#> 
#> $A$`5_10`
#>      1_1 1_2 1_3 1_4 1_5 1_6 1_7 1_8 1_13 1_14
#> 19_1   1   0   1   0   1   1   1   0    1    0
#> 19_2   1   0   0   1   0   0   1   1    1    0
#> 21_1   1   0   1   1   1   0   1   0    1    0
#> 21_2   1   1   1   1   0   0   1   1    0    0
#> 
#> 
#> $B
#> $B$`3_7`
#>      1_1 1_2 1_3 1_4 1_5 1_6 1_7 1_8 1_13 1_14
#> 12_1   1   1   0   1   0   0   1   0    0    1
#> 12_2   0   0   1   0   0   1   1   1    0    0
#> 14_1   0   1   1   0   1   0   0   0    0    0
#> 14_2   1   1   1   0   0   1   1   1    0    1
#> 
#> $B$`4_5`
#>      1_1 1_2 1_3 1_4 1_5 1_6 1_7 1_8 1_13 1_14
#> 16_1   0   1   1   1   1   0   1   1    0    0
#> 16_2   1   0   1   1   1   1   1   0    1    0
#> 18_1   0   1   1   1   1   0   1   1    0    0
#> 18_2   1   0   1   0   1   1   1   0    1    0
#> 
#> $B$`5_10`
#>      1_1 1_2 1_3 1_4 1_5 1_6 1_7 1_8 1_13 1_14
#> 20_1   1   0   1   0   1   1   1   0    1    0
#> 20_2   0   1   1   0   0   0   0   0    1    0
#> 22_1   1   0   1   1   1   0   1   0    1    0
#> 22_2   1   0   0   0   0   0   0   0    0    0
#> 
#> 
pullQtlHaplo(mp1, simplify=TRUE, level=2, simParam=SP)
#> $A
#>      1_1 1_2 1_3 1_4 1_5 1_6 1_7 1_8 1_13 1_14
#> 11_1   0   1   1   0   1   0   0   0    0    0
#> 11_2   0   0   1   0   0   1   1   1    0    0
#> 13_1   1   1   0   1   0   0   1   0    0    1
#> 13_2   1   1   1   0   1   1   1   1    0    1
#> 15_1   0   1   1   1   1   0   1   1    0    0
#> 15_2   1   0   1   0   1   1   1   0    1    0
#> 17_1   0   1   1   1   1   1   1   1    0    0
#> 17_2   1   0   1   0   1   1   1   0    1    0
#> 19_1   1   0   1   0   1   1   1   0    1    0
#> 19_2   1   0   0   1   0   0   1   1    1    0
#> 21_1   1   0   1   1   1   0   1   0    1    0
#> 21_2   1   1   1   1   0   0   1   1    0    0
#> attr(,"source")
#>    level2
#> 1     3_7
#> 2     3_7
#> 3     3_7
#> 4     3_7
#> 5     4_5
#> 6     4_5
#> 7     4_5
#> 8     4_5
#> 9    5_10
#> 10   5_10
#> 11   5_10
#> 12   5_10
#> 
#> $B
#>      1_1 1_2 1_3 1_4 1_5 1_6 1_7 1_8 1_13 1_14
#> 12_1   1   1   0   1   0   0   1   0    0    1
#> 12_2   0   0   1   0   0   1   1   1    0    0
#> 14_1   0   1   1   0   1   0   0   0    0    0
#> 14_2   1   1   1   0   0   1   1   1    0    1
#> 16_1   0   1   1   1   1   0   1   1    0    0
#> 16_2   1   0   1   1   1   1   1   0    1    0
#> 18_1   0   1   1   1   1   0   1   1    0    0
#> 18_2   1   0   1   0   1   1   1   0    1    0
#> 20_1   1   0   1   0   1   1   1   0    1    0
#> 20_2   0   1   1   0   0   0   0   0    1    0
#> 22_1   1   0   1   1   1   0   1   0    1    0
#> 22_2   1   0   0   0   0   0   0   0    0    0
#> attr(,"source")
#>    level2
#> 1     3_7
#> 2     3_7
#> 3     3_7
#> 4     3_7
#> 5     4_5
#> 6     4_5
#> 7     4_5
#> 8     4_5
#> 9    5_10
#> 10   5_10
#> 11   5_10
#> 12   5_10
#> 
pullQtlHaplo(mp1, simplify=TRUE, level=1, simParam=SP)
#>      1_1 1_2 1_3 1_4 1_5 1_6 1_7 1_8 1_13 1_14
#> 11_1   0   1   1   0   1   0   0   0    0    0
#> 11_2   0   0   1   0   0   1   1   1    0    0
#> 13_1   1   1   0   1   0   0   1   0    0    1
#> 13_2   1   1   1   0   1   1   1   1    0    1
#> 15_1   0   1   1   1   1   0   1   1    0    0
#> 15_2   1   0   1   0   1   1   1   0    1    0
#> 17_1   0   1   1   1   1   1   1   1    0    0
#> 17_2   1   0   1   0   1   1   1   0    1    0
#> 19_1   1   0   1   0   1   1   1   0    1    0
#> 19_2   1   0   0   1   0   0   1   1    1    0
#> 21_1   1   0   1   1   1   0   1   0    1    0
#> 21_2   1   1   1   1   0   0   1   1    0    0
#> 12_1   1   1   0   1   0   0   1   0    0    1
#> 12_2   0   0   1   0   0   1   1   1    0    0
#> 14_1   0   1   1   0   1   0   0   0    0    0
#> 14_2   1   1   1   0   0   1   1   1    0    1
#> 16_1   0   1   1   1   1   0   1   1    0    0
#> 16_2   1   0   1   1   1   1   1   0    1    0
#> 18_1   0   1   1   1   1   0   1   1    0    0
#> 18_2   1   0   1   0   1   1   1   0    1    0
#> 20_1   1   0   1   0   1   1   1   0    1    0
#> 20_2   0   1   1   0   0   0   0   0    1    0
#> 22_1   1   0   1   1   1   0   1   0    1    0
#> 22_2   1   0   0   0   0   0   0   0    0    0
#> attr(,"source")
#>    level1 level2
#> 1       A    3_7
#> 2       A    3_7
#> 3       A    3_7
#> 4       A    3_7
#> 5       A    4_5
#> 6       A    4_5
#> 7       A    4_5
#> 8       A    4_5
#> 9       A   5_10
#> 10      A   5_10
#> 11      A   5_10
#> 12      A   5_10
#> 13      B    3_7
#> 14      B    3_7
#> 15      B    3_7
#> 16      B    3_7
#> 17      B    4_5
#> 18      B    4_5
#> 19      B    4_5
#> 20      B    4_5
#> 21      B   5_10
#> 22      B   5_10
#> 23      B   5_10
#> 24      B   5_10
```
