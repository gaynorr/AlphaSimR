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

  a matrix. Rows are snp chips, columns are chips. If value is true then
  that snp is on that chip.

- `force`:

  should the check for a running simulation be ignored. Only set to TRUE
  if you know what you are doing.

## See also

[`SimParam`](https://gaynorr.github.io/AlphaSimR/reference/SimParam.md),
which lists every method
