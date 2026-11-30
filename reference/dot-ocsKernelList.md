# Assemble a penalty kernel

Adds the expected fixation of a selected set to the functions supplied
by
[`.ocsKernel`](https://gaynorr.github.io/AlphaSimR/reference/dot-ocsKernel.md)
or
[`.ocsKernelK`](https://gaynorr.github.io/AlphaSimR/reference/dot-ocsKernelK.md).

## Usage

``` r
.ocsKernelList(nInd, nLoci, s, self, zu, cross)
```

## Arguments

- nInd:

  the number of candidates

- nLoci:

  the number of loci, or 1 for a kinship matrix

- s:

  the divisor that turns the results of `cross` into sums of \\z_i'z_j\\

- self:

  each candidate's \\z_i'z_i\\

- zu:

  a function giving \\Zu\\ for a selected set

- cross:

  a function giving the sum of \\K\\ over two sets

## Value

a kernel, as returned by
[`.ocsKernel`](https://gaynorr.github.io/AlphaSimR/reference/dot-ocsKernel.md)
