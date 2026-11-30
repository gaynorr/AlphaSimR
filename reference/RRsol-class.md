# RR-BLUP Solution

Contains output from AlphaSimR's genomic selection functions.

## Slots

- `gv`:

  Trait(s) for estimating genetic values

- `bv`:

  Trait(s) for estimating breeding values

- `female`:

  Trait(s) for estimating GCA in the female pool

- `male`:

  Trait(s) for estimating GCA in the male pool

- `Vu`:

  Estimated marker variance(s). For a model fitted to several traits,
  the covariance matrix of the marker effects among traits. For a
  multiple trait model with several random terms, such as
  [`RRBLUP_D`](https://gaynorr.github.io/AlphaSimR/reference/RRBLUP_D.md),
  [`RRBLUP_GCA`](https://gaynorr.github.io/AlphaSimR/reference/RRBLUP_GCA.md)
  or
  [`RRBLUP_SCA`](https://gaynorr.github.io/AlphaSimR/reference/RRBLUP_SCA.md),
  a block diagonal matrix holding one covariance matrix per term, with
  rows and columns named "term:trait".

- `Ve`:

  Estimated error variance, or for several traits the covariance matrix
  of the errors among traits

- `model`:

  The model that was fitted, named by the function that fits it without
  a trailing 2, so that
  [`RRBLUP`](https://gaynorr.github.io/AlphaSimR/reference/RRBLUP.md)
  and
  [`RRBLUP2`](https://gaynorr.github.io/AlphaSimR/reference/RRBLUP2.md)
  both give "RRBLUP". It lets a fit be passed back as varComp to the
  same model only. Empty when no model is recorded, as for an object
  created directly.
