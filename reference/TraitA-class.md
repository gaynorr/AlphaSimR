# Additive trait

Extends
[`LociMap-class`](https://gaynorr.github.io/AlphaSimR/reference/LociMap-class.md)
to model additive traits

## Details

Trait effects and intercept are parameters of the trait model described
in
[`vignette("traits", package = "AlphaSimR")`](https://gaynorr.github.io/AlphaSimR/articles/traits.md).
Multiplying effects by the corresponding scaled genotype dosages from a
population gives corresponding contributions to genetic values.

## Slots

- `addEff`:

  additive genotypic effects

- `intercept`:

  trait intercept in the genotypic parameterization of genetic values
  calibrated to obtain the requested founder mean
