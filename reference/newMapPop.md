# New MapPop

Creates a new
[`MapPop-class`](https://gaynorr.github.io/AlphaSimR/reference/MapPop-class.md)
from user supplied genetic maps and haplotypes.

## Usage

``` r
newMapPop(genMap, haplotypes, inbred = FALSE, ploidy = 2L, genLen = NULL)
```

## Arguments

- genMap:

  a list of genetic maps

- haplotypes:

  a list of matrices or data.frames that can be coerced to matrices. See
  details.

- inbred:

  are individuals fully inbred

- ploidy:

  ploidy level of the organism

- genLen:

  an optional vector of chromosome genetic lengths in Morgans, either
  one value or one per chromosome. Each must be at least the position of
  the chromosome's last locus. If NULL, each chromosome ends at its last
  locus.

## Value

an object of
[`MapPop-class`](https://gaynorr.github.io/AlphaSimR/reference/MapPop-class.md)

## Details

Each item of genMap must be a vector of ordered genetic positions in
Morgans. Positions are absolute, measured from the start of the
chromosome, so they must be non-negative but the first need not be zero.
The length of the vector determines the number of segregating sites on
the chromosome.

A chromosome runs from position 0 to its genetic length, which can
extend past the last locus. Crossovers are simulated over the whole
chromosome. The centromere is placed at half of the genetic length.

Each item of haplotypes must be coercible to a matrix. The columns of
this matrix correspond to segregating sites. The number of rows must
match the number of individuals times the ploidy if using inbred=FALSE.
If using inbred=TRUE, the number of rows must equal the number of
individuals. The haplotypes can be stored as numeric, integer or raw.
The underlying C++ function will use raw.

## Examples

``` r
# Create genetic map for two chromosomes, each 1 Morgan long
# Each chromosome contains 11 equally spaced segregating sites
genMap = list(seq(0,1,length.out=11),
               seq(0,1,length.out=11))

# Create haplotypes for 10 outbred individuals
chr1 = sample(x=0:1,size=20*11,replace=TRUE)
chr1 = matrix(chr1,nrow=20,ncol=11)
chr2 = sample(x=0:1,size=20*11,replace=TRUE)
chr2 = matrix(chr2,nrow=20,ncol=11)
haplotypes = list(chr1,chr2)

founderPop = newMapPop(genMap=genMap, haplotypes=haplotypes)
```
