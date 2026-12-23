# Add structured SNP chips

Randomly selects the number of snps in structure and then assigns them
to chips based on structure

## Usage

    SP$addStructuredSnpChip(
      nSnpPerChr,
      structure,
      force = FALSE
    )

## Arguments

- `nSnpPerChr`:

  number of SNPs per chromosome. Can be a single value or nChr values.

- `structure`:

  a logical matrix, or a matrix of 0 and 1. Rows are SNP chips and
  columns are SNPs, `sum(nSnpPerChr)` of them. If a value is `TRUE` or
  1, that SNP is on that chip.

- `force`:

  should the check for a running simulation be ignored. Only set to TRUE
  if you know what you are doing.

## See also

[`SimParam`](https://gaynorr.github.io/AlphaSimR/reference/SimParam.md),
which lists every method
