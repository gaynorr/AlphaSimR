# Penalty kernel for restricted inbreeding selection

Precomputes what the restricted inbreeding helpers need from the
genotypes. With \\Z = Y/k\\, the penalty on candidate \\i\\ is \\z_i'u\\
with \\u = Z'c\\, which equals \\(ZZ'c)\_i\\. When there are no more
individuals than loci, \\YY'\\ is computed once, so each iteration works
with individuals rather than loci and is no larger in memory than \\Y\\.
Otherwise the penalty is computed from \\Y\\ directly.

## Usage

``` r
.ocsKernel(Y, ploidy, useK = nrow(Y) <= ncol(Y))
```

## Arguments

- Y:

  a genotype matrix coded as \\2x - k\\, where \\x\\ is the allele
  dosage and \\k\\ the ploidy

- ploidy:

  the ploidy, \\k\\

- useK:

  should \\YY'\\ be precomputed

## Value

a list with the number of loci, the penalty for the whole population,
each individual's \\z_i'z_i\\, and functions for the penalty and the
expected fixation of a selected set
