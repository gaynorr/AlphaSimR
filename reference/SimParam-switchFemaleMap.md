# Replace the female genetic map

Replaces existing female genetic map.

## Usage

    SP$switchFemaleMap(
      genMap,
      centromere = NULL,
      genLen = NULL
    )

## Arguments

- `genMap`:

  a list of length nChr containing numeric vectors for the absolute
  position of each segregating site on a chromosome.

- `centromere`:

  a numeric vector of centromere positions. If NULL, the centromeres are
  assumed to be metacentric, sitting at half of each chromosome's
  genetic length.

- `genLen`:

  an optional vector of chromosome genetic lengths in Morgans, either
  one value or one per chromosome. Each must be at least the position of
  the chromosome's last locus. If NULL, each chromosome ends at its last
  locus.

## See also

[`SimParam`](https://gaynorr.github.io/AlphaSimR/reference/SimParam.md),
which lists every method
