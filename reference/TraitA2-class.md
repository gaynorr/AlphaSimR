# Sex specific additive trait

Extends
[`TraitA-class`](https://gaynorr.github.io/AlphaSimR/reference/TraitA-class.md)
to model separate additive effects for parent of origin. Used
exclusively for genomic selection.

## Details

Trait effects and intercept are parameters of the trait model described
in
[`vignette("traits", package = "AlphaSimR")`](https://gaynorr.github.io/AlphaSimR/articles/traits.md).
Multiplying effects by the corresponding scaled genotype dosages from a
population gives corresponding contributions to genetic values.

## Slots

- `addEffMale`:

  additive genotypic effects of paternally inherited alleles
