# Add a trait from a LociMap

Manually add a new trait to the simulation. Trait must be formatted as a
[`LociMap-class`](https://gaynorr.github.io/AlphaSimR/reference/LociMap-class.md).
If the trait is not already formatted, consider using importTrait.

## Usage

    SP$manAddTrait(
      lociMap,
      varE = NA_real_,
      force = FALSE,
      nThreads = NULL
    )

## Arguments

- `lociMap`:

  a new object descended from
  [`LociMap-class`](https://gaynorr.github.io/AlphaSimR/reference/LociMap-class.md)

- `varE`:

  default error variance for phenotype, optional

- `force`:

  should the check for a running simulation be ignored. Only set to TRUE
  if you know what you are doing

- `nThreads`:

  number of threads to use if OpenMP is available. If `NULL`, the number
  is obtained from `self$nThreads`.

## See also

[`SimParam`](https://gaynorr.github.io/AlphaSimR/reference/SimParam.md),
which lists every method
