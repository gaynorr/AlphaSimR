# Additive, dominance, epistasis, and GxE trait

Extends
[`TraitADE-class`](https://gaynorr.github.io/AlphaSimR/reference/TraitADE-class.md)
to add GxE effects

## Details

Trait effects and intercept are parameters of the trait model described
in
[`vignette("traits", package = "AlphaSimR")`](https://gaynorr.github.io/AlphaSimR/articles/traits.md).
Multiplying effects by the corresponding scaled genotype dosages from a
population gives corresponding contributions to genetic values.

## Slots

- `gxeEff`:

  genotype-by-environment genotypic effects

- `gxeInt`:

  GxE intercept

- `envVar`:

  Environmental variance
