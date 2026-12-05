# Pull allele frequencies

Calculate and retrieve allele frequencies from:  
- all segregating sites (`pullSegSiteAf`)  
- quantitative trait loci (QTL) for a trait (`pullQtlAf`)  
- SNP chip markers (`pullSnpAf`)  
- a user-defined set of markers by name (`pullMarkerAf`)

Supports
[`Pop-class`](https://gaynorr.github.io/AlphaSimR/reference/Pop-class.md)
and
[`MultiPop-class`](https://gaynorr.github.io/AlphaSimR/reference/MultiPop-class.md)
inputs. For `MultiPop` objects, output can optionally be simplified to a
chosen nesting level.

[`MapPop-class`](https://gaynorr.github.io/AlphaSimR/reference/MapPop-class.md)
objects are supported by `pullSegSiteAf` and `pullMarkerAf`.

## Usage

``` r
pullSegSiteAf(
  pop,
  chr = NULL,
  sample = NULL,
  simParam = NULL,
  nThreads = NULL,
  simplify = FALSE,
  level = 1L
)

pullQtlAf(
  pop,
  trait = 1,
  chr = NULL,
  sample = NULL,
  simParam = NULL,
  nThreads = NULL,
  simplify = FALSE,
  level = 1L
)

pullSnpAf(
  pop,
  snpChip = 1,
  chr = NULL,
  sample = NULL,
  simParam = NULL,
  nThreads = NULL,
  simplify = FALSE,
  level = 1L
)

pullMarkerAf(
  pop,
  markers,
  sample = NULL,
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
  objects are only supported by `pullSegSiteAf` and `pullMarkerAf`.

- chr:

  Integer vector of chromosomes to retrieve. If `NULL`, all chromosomes
  are retrieved.

- sample:

  A positive integer giving the number of individuals to sample from
  `pop` at random for allele frequency calculation. Passed to
  [`sample`](https://rdrr.io/r/base/sample.html) as
  `sample(seq_len(nInd(pop)), size=sample)`. If `NULL`, no sampling is
  done and all individuals in `pop` are used.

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

  An integer or a trait name. Indicates which trait's QTL allele
  frequencies to retrieve.

- snpChip:

  SNP chip whose allele frequencies are calculated and retrieved. Either
  an integer index or a SNP chip name.

- markers:

  Character vector of marker names to calculate and retrieve.

## Value

For
[`Pop-class`](https://gaynorr.github.io/AlphaSimR/reference/Pop-class.md)
or
[`MapPop-class`](https://gaynorr.github.io/AlphaSimR/reference/MapPop-class.md)
input, a one-row matrix of allele frequencies (*\\0\\=all (sampled)
individuals carry the ancestral allele and \\1\\=all (sampled)
individuals carry the mutant allele*).

For a
[`MultiPop-class`](https://gaynorr.github.io/AlphaSimR/reference/MultiPop-class.md)
input:  
- if `simplify=FALSE`, a nested list matching the `MultiPop` structure,
with a one-row matrix of allele-frequencies per terminal population.  
- if `simplify=TRUE`, a simplified object where terminal
allele-frequency matrices are combined (within each retained branch)
using [`rbind`](https://rdrr.io/r/base/cbind.html). A `"source"`
attribute records row origins. When `level=1`, the result is a single
allele-frequency matrix.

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
[`pullGeno`](https://gaynorr.github.io/AlphaSimR/reference/pullGeno.md)

## Examples

``` r
# Create founder haplotypes
founderPop = quickHaplo(nInd=10, nChr=1, segSites=15)

# Retrieve allele frequencies from all segregating
# loci in founder haplotypes
pullSegSiteAf(founderPop)
#>      1_1  1_2 1_3 1_4 1_5 1_6  1_7 1_8  1_9 1_10 1_11 1_12 1_13 1_14 1_15
#> [1,] 0.7 0.35 0.7 0.6 0.6 0.5 0.45 0.3 0.65 0.45  0.5  0.4 0.35  0.4  0.6

# Retrieve allele frequencies from a specific
# set of markers in founder haplotypes
pullMarkerAf(founderPop, markers=c("1_1","1_2"))
#>      1_1  1_2
#> [1,] 0.7 0.35

# Set simulation parameters
SP = SimParam$new(founderPop)

# Add an additive trait with 10 QTL
SP$addTraitA(10, name="Trait1")

# Add a SNP chip
SP$addSnpChip(nSnpPerChr=5, name="5SNPchip")

# Create population
pop = newPop(founderPop, simParam=SP)

# Retrieve allele frequencies from all segregating loci
pullSegSiteAf(pop, simParam=SP)
#>      1_1  1_2 1_3 1_4 1_5 1_6  1_7 1_8  1_9 1_10 1_11 1_12 1_13 1_14 1_15
#> [1,] 0.7 0.35 0.7 0.6 0.6 0.5 0.45 0.3 0.65 0.45  0.5  0.4 0.35  0.4  0.6

# Retrieve allele frequencies from QTL for a specific trait
pullQtlAf(pop, trait="Trait1", simParam=SP)
#>      1_1 1_4 1_5 1_8  1_9 1_10 1_11 1_12 1_13 1_15
#> [1,] 0.7 0.6 0.6 0.3 0.65 0.45  0.5  0.4 0.35  0.6

# Retrieve allele frequencies from a SNP chip
pullSnpAf(pop, snpChip="5SNPchip", simParam=SP)
#>       1_2 1_3 1_6  1_7 1_14
#> [1,] 0.35 0.7 0.5 0.45  0.4

# Retrieve allele frequencies from a specific set of markers
pullMarkerAf(pop, markers=c("1_1","1_2"), simParam=SP)
#>      1_1  1_2
#> [1,] 0.7 0.35

# Create a nested MultiPop
pop2 = randCross(pop, nCrosses=3, nProgeny=4, simParam=SP)
mp1 = splitPop(
  pop2,
  by = list(
    function(x) rep(LETTERS[1:2], length.out=length(x)),
    function(x) paste(x@mother, x@father, sep="_")
  )
)

# Retrieve QTL allele frequencies at different simplification levels
pullQtlAf(mp1, simplify=FALSE, simParam=SP)
#> $A
#> $A$`4_5`
#>      1_1 1_4 1_5 1_8 1_9 1_10 1_11 1_12 1_13 1_15
#> [1,]   1 0.5 0.5   1   1    0    1  0.5 0.75 0.75
#> 
#> $A$`4_7`
#>      1_1 1_4 1_5  1_8 1_9 1_10 1_11 1_12 1_13 1_15
#> [1,]   1   0 0.5 0.75   1 0.75  0.5    0  0.5    1
#> 
#> $A$`6_10`
#>      1_1  1_4  1_5 1_8 1_9 1_10 1_11 1_12 1_13 1_15
#> [1,]   1 0.75 0.75 0.5 0.5 0.75  0.5  0.5  0.5    1
#> 
#> 
#> $B
#> $B$`4_5`
#>      1_1 1_4 1_5  1_8 1_9 1_10 1_11 1_12 1_13 1_15
#> [1,]   1 0.5   1 0.25   1 0.75  0.5 0.25 0.75 0.75
#> 
#> $B$`4_7`
#>      1_1 1_4 1_5  1_8 1_9 1_10 1_11 1_12 1_13 1_15
#> [1,]   1   0 0.5 0.75   1 0.75 0.25    0  0.5    1
#> 
#> $B$`6_10`
#>      1_1 1_4  1_5 1_8 1_9 1_10 1_11 1_12 1_13 1_15
#> [1,]   1   1 0.75   0 0.5    0  0.5  0.5  0.5  0.5
#> 
#> 
pullQtlAf(mp1, simplify=TRUE, level=2, simParam=SP)
#> $A
#>      1_1  1_4  1_5  1_8 1_9 1_10 1_11 1_12 1_13 1_15
#> [1,]   1 0.50 0.50 1.00 1.0 0.00  1.0  0.5 0.75 0.75
#> [2,]   1 0.00 0.50 0.75 1.0 0.75  0.5  0.0 0.50 1.00
#> [3,]   1 0.75 0.75 0.50 0.5 0.75  0.5  0.5 0.50 1.00
#> attr(,"source")
#>   level2
#> 1    4_5
#> 2    4_7
#> 3   6_10
#> 
#> $B
#>      1_1 1_4  1_5  1_8 1_9 1_10 1_11 1_12 1_13 1_15
#> [1,]   1 0.5 1.00 0.25 1.0 0.75 0.50 0.25 0.75 0.75
#> [2,]   1 0.0 0.50 0.75 1.0 0.75 0.25 0.00 0.50 1.00
#> [3,]   1 1.0 0.75 0.00 0.5 0.00 0.50 0.50 0.50 0.50
#> attr(,"source")
#>   level2
#> 1    4_5
#> 2    4_7
#> 3   6_10
#> 
pullQtlAf(mp1, simplify=TRUE, level=1, simParam=SP)
#>      1_1  1_4  1_5  1_8 1_9 1_10 1_11 1_12 1_13 1_15
#> [1,]   1 0.50 0.50 1.00 1.0 0.00 1.00 0.50 0.75 0.75
#> [2,]   1 0.00 0.50 0.75 1.0 0.75 0.50 0.00 0.50 1.00
#> [3,]   1 0.75 0.75 0.50 0.5 0.75 0.50 0.50 0.50 1.00
#> [4,]   1 0.50 1.00 0.25 1.0 0.75 0.50 0.25 0.75 0.75
#> [5,]   1 0.00 0.50 0.75 1.0 0.75 0.25 0.00 0.50 1.00
#> [6,]   1 1.00 0.75 0.00 0.5 0.00 0.50 0.50 0.50 0.50
#> attr(,"source")
#>   level1 level2
#> 1      A    4_5
#> 2      A    4_7
#> 3      A   6_10
#> 4      B    4_5
#> 5      B    4_7
#> 6      B   6_10
```
