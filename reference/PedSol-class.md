# Pedigree BLUP solution

Contains output from
[`pedBLUP`](https://gaynorr.github.io/AlphaSimR/reference/pedBLUP.md),
which is used with
[`setEBV`](https://gaynorr.github.io/AlphaSimR/reference/setEBV.md) to
set estimated breeding values or genetic values.

## Slots

- `iid`:

  the internal IDs of the individuals in the fitted pedigree, which are
  the phenotyped individuals and all of their ancestors

- `ebv`:

  the estimated breeding values of those individuals, as deviations from
  the base population

- `fixEff`:

  the estimated fixed effects, one for each level of the fixEff slot of
  the training population, named by level

- `center`:

  the mean estimated breeding value of the records in the training
  population, which setEBV removes when value is "bv"

- `trait`:

  the name of the trait

- `Vu`:

  the estimated additive genetic variance, as a 1 by 1 matrix

- `Ve`:

  the estimated error variance, as a 1 by 1 matrix

- `model`:

  the model that was fitted, "pedBLUP"

- `nPedResets`:

  the number of times the pedigree had been reset with
  [`resetPed`](https://gaynorr.github.io/AlphaSimR/reference/SimParam-resetPed.md)
  when the model was fitted. A fit is refused by setEBV once a later
  reset has discarded any of its individuals, whose iids new individuals
  can then take.
