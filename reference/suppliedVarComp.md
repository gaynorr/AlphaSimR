# Variance components supplied to a model

Takes the variance components supplied to a model, as Vu and Ve or as an
earlier fit in varComp, and checks them against estVarComp. With
estVarComp TRUE they are the values REML starts from, and with
estVarComp FALSE they are held fixed, so they must then be supplied. Vu
and Ve go together, because one of them alone would be ignored without
notice.

## Usage

``` r
suppliedVarComp(
  Vu,
  Ve,
  varComp,
  estVarComp,
  model,
  nTraits,
  lociPerChr,
  lociLoc
)
```

## Arguments

- Vu:

  the Vu argument of the model

- Ve:

  the Ve argument of the model

- varComp:

  the varComp argument of the model

- estVarComp:

  the estVarComp argument of the model

- model:

  the name of the model being fitted

- nTraits:

  the number of traits being fitted

- lociPerChr:

  the number of markers on each chromosome

- lociLoc:

  the positions of the markers on their chromosomes

## Value

A list with Vu and Ve, both NULL when none were supplied, and given,
whether they were.
