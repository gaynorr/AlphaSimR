# Remove a trait

Remove a trait from the simulation

## Usage

    SP$removeTrait(
      traits,
      force = FALSE
    )

## Arguments

- `traits`:

  an integer vector or a character vector of trait names indicating
  which traits to remove

- `force`:

  should the check for a running simulation be ignored. Only set to TRUE
  if you know what you are doing

## See also

[`SimParam`](https://gaynorr.github.io/AlphaSimR/reference/SimParam.md),
which lists every method
