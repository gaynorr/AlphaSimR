# Starting values of the direct route

Puts variance components supplied to a model whose solver is "direct",
with estVarComp TRUE, in the form its C++ solver starts REML from: a
list with one nTraits by nTraits matrix per random term and an nTraits
by nTraits matrix. Returns an empty list and matrix when none were
supplied, and the solver then uses its own starting values. A term at
zero is allowed, and the solver raises it a little so that REML can move
off it.

## Usage

``` r
directStart(vc, nTerm, nTraits, estVarComp)
```

## Arguments

- vc:

  the result of
  [`suppliedVarComp`](https://gaynorr.github.io/AlphaSimR/reference/suppliedVarComp.md)

- nTerm:

  the number of random terms of the model

- nTraits:

  the number of traits being fitted

- estVarComp:

  the estVarComp argument of the model. When it is FALSE, the values are
  held fixed instead, and nothing is returned to start from.
