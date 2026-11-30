# Fixed variance components of the direct route

Takes the variance components supplied to a model whose solver is
"direct", with estVarComp FALSE, and puts them in the form the C++
solvers hold fixed: one variance per random term followed by the error
variance. Holding them fixed is for one trait, so they are refused for
several.

## Usage

``` r
directVarComp(Vu, Ve, nTerm, nTraits)
```

## Arguments

- Vu:

  the supplied Vu

- Ve:

  the supplied Ve

- nTerm:

  the number of random terms of the model

- nTraits:

  the number of traits being fitted
