# Number of available threads

Gets the number of available threads by calling the OpenMP function
`omp_get_max_threads()`

## Usage

``` r
getNumThreads()
```

## Value

integer

## See also

[`vignette("parallelization", package="AlphaSimR")`](https://gaynorr.github.io/AlphaSimR/articles/parallelization.md)
for setup details and
[`isOpenMPAvailable`](https://gaynorr.github.io/AlphaSimR/reference/isOpenMPAvailable.md).

## Examples

``` r
isOpenMPAvailable()
#> [1] TRUE
getNumThreads()
#> [1] 4
```
