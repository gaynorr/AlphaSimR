# Additive and epistatic trait

Extends
[`TraitA-class`](https://gaynorr.github.io/AlphaSimR/reference/TraitA-class.md)
to add epistasis

## Details

Trait effects and intercept are parameters of the trait model described
in
[`vignette("traits", package = "AlphaSimR")`](https://gaynorr.github.io/AlphaSimR/articles/traits.md).
Multiplying effects by the corresponding scaled genotype dosages from a
population gives corresponding contributions to genetic values.

## Slots

- `epiEff`:

  additive-by-additive epistatic genotypic effects
