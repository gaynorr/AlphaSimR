# Check if OpenMP is available

Checks if OpenMP is available

## Usage

``` r
isOpenMPAvailable()
```

## Value

logical

## See also

[`vignette("parallelization", package="AlphaSimR")`](https://gaynorr.github.io/AlphaSimR/articles/parallelization.md)
for setup details and
[`getNumThreads`](https://gaynorr.github.io/AlphaSimR/reference/getNumThreads.md).

## Examples

``` r
isOpenMPAvailable()
#> [1] TRUE
getNumThreads()
#> [1] 4
```
