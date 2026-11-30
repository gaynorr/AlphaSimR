# Deprecation message of a numbered model

The message given when one of the numbered genomic selection models is
called, naming the unnumbered model that replaces it and how its
variance components are passed there.

## Usage

``` r
numberedDeprecation(old, new, vu)
```

## Arguments

- old:

  the name of the numbered model

- new:

  the name of the model that replaces it

- vu:

  how the numbered model's marker variances are written as Vu
