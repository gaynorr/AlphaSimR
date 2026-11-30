# Penalty kernel from a relationship matrix

Builds the kernel of
[`.ocsKernel`](https://gaynorr.github.io/AlphaSimR/reference/dot-ocsKernel.md)
from a matrix \\K\\ with \\K/(s \cdot nLoci)\\ equal to the kinship
matrix. For genotypes, \\K = YY'\\, \\s = k^2\\ and `nLoci` is the
number of loci. For a pedigree, \\K\\ is the relationship matrix divided
by the ploidy, with \\s\\ and `nLoci` both 1.

## Usage

``` r
.ocsKernelK(K, s, nLoci)
```

## Arguments

- K:

  a symmetric matrix for the candidates

- s:

  the divisor that turns \\K\\ into \\ZZ'\\

- nLoci:

  the number of loci, or 1 for a kinship matrix

## Value

a kernel, as returned by
[`.ocsKernel`](https://gaynorr.github.io/AlphaSimR/reference/dot-ocsKernel.md),
with a further function giving a column of \\ZZ'\\
