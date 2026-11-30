# Fill a preallocated flattening result.

The returned `namesValid` value describes whether this subtree has a
complete and unique name vector under the requested naming mode. The
value is needed because the existing "auto" behavior drops names for an
invalid child subtree, while "concatenate" and "force" can synthesize
names for it.

## Usage

``` r
.flattenMultiPopFill(mp, preserveNames, state)
```

## Arguments

- mp:

  MultiPop object

- preserveNames:

  name preservation mode

- state:

  environment containing preallocated output vectors

## Value

A list containing the subtree name validity
