# Select parents with restricted inbreeding

The implementation behind
[`selectOC`](https://gaynorr.github.io/AlphaSimR/reference/selectOC.md).
See the details section of
[`selectOC`](https://gaynorr.github.io/AlphaSimR/reference/selectOC.md)
for the method.

## Usage

``` r
.ocsSelectParents(
  pop,
  nInd,
  nFemale,
  nMale,
  trait,
  use,
  selectTop,
  inbrTarget,
  inbrType,
  snpChip,
  useQtl,
  simParam,
  nThreads,
  onShortfall = "warning",
  call = sys.call(-1),
  usePed = FALSE,
  ...
)
```

## Arguments

- pop:

  an object of
  [`Pop-class`](https://gaynorr.github.io/AlphaSimR/reference/Pop-class.md)

- nInd:

  the number of individuals to select, or NULL

- nFemale:

  the number of females to select

- nMale:

  the number of males to select

- trait:

  the trait for selection

- use:

  the selection criterion

- selectTop:

  selects highest values if true

- inbrTarget:

  the target for expected fixation

- inbrType:

  "relative" or "absolute"

- snpChip:

  which SNP chip, or which trait's QTL if `useQtl`

- useQtl:

  use QTL genotypes instead of a SNP chip

- simParam:

  an object of class
  [`SimParam`](https://gaynorr.github.io/AlphaSimR/reference/SimParam.md)

- nThreads:

  number of threads to use if OpenMP is available

- onShortfall:

  "warning", "error" or "none"

- call:

  the call of selectOC, for messages

- usePed:

  use the pedigree relationship matrix instead of genotypes

- ...:

  additional arguments if using a function for trait

## Value

indices of the selected individuals
