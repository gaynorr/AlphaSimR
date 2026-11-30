# Check a correlation matrix

Stops with an informative error if a trait correlation argument is not a
valid correlation matrix of the right size

## Usage

``` r
checkCorMat(R, nTraits)
```

## Arguments

- R:

  the matrix supplied by the user

- nTraits:

  number of traits

## Value

invisibly TRUE

## Details

The matrix must be numeric, nTraits by nTraits, free of missing values,
symmetric, with ones on the diagonal and every entry in \[-1, 1\].
Positive semi-definiteness is not required here:
[`transMat`](https://gaynorr.github.io/AlphaSimR/reference/transMat.md)
smooths a matrix that fails it and warns.
