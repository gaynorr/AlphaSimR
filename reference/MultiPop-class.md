# Multi-Population

The multi-population holds multiple
[`Pop-class`](https://gaynorr.github.io/AlphaSimR/reference/Pop-class.md)
and `MultiPop-class` objects. It is designed to behave like a list and
can hence have a nested structure - see examples in
[`newMultiPop`](https://gaynorr.github.io/AlphaSimR/reference/newMultiPop.md).

## Usage

``` r
# S4 method for class 'MultiPop'
show(object)

# S4 method for class 'MultiPop,ANY,ANY,ANY'
x[i]

# S4 method for class 'MultiPop'
x[[i]]

# S4 method for class 'MultiPop'
x$name

# S4 method for class 'MultiPop'
names(x)

# S4 method for class 'MultiPop,ANY,ANY,ANY'
x[i] <- value

# S4 method for class 'MultiPop'
x[[i]] <- value

# S4 method for class 'MultiPop'
x$name <- value

# S4 method for class 'MultiPop'
names(x) <- value

# S4 method for class 'MultiPop'
c(x, ...)

# S4 method for class 'MultiPop'
length(x)

isMultiPop(x)
```

## Arguments

- object:

  a `MultiPop` object

- x:

  a `MultiPop` object

- i:

  index of `MultiPop` or `Pop` objects

- name:

  name used by \`\$\` and \`\$\<-\` methods

- value:

  replacement value for \`\$\<-\`, \`\[\[\<-\` or \`names\<-\`

- ...:

  additional `MultiPop` or `Pop` objects

## Methods (by generic)

- `show(MultiPop)`: Show MultiPop object summary

- `x = MultiPop[i = ANY, j = ANY, drop = ANY]`: Subset MultiPop by index

- `MultiPop[[]]`: Extract a population by index

- `$`: Extract a population by name

- `names(MultiPop)`: Access names of pops in MultiPop

- `x = MultiPop[i = ANY, j = ANY] <- value`: Replace contents of a
  subset of elements in MultiPop

- `MultiPop[[]] <- value`: Replace contents of a single element in
  MultiPop

- `` `$`(MultiPop) <- value ``: Replace contents of a single element in
  MultiPop by name

- `names(MultiPop) <- value`: Replace names of pops in MultiPop

- `c(MultiPop)`: Combine multiple MultiPops (without level control)

- `length(MultiPop)`: Number of pops in MultiPop

## Functions

- `isMultiPop()`: Test if object is of a MultiPop class

## Slots

- `pops`:

  list of
  [`Pop-class`](https://gaynorr.github.io/AlphaSimR/reference/Pop-class.md)
  or `MultiPop-class` objects (the latter gives nested structure)

## See also

[`newMultiPop`](https://gaynorr.github.io/AlphaSimR/reference/newMultiPop.md),
[`newEmptyMultiPop`](https://gaynorr.github.io/AlphaSimR/reference/newEmptyMultiPop.md),
and
[`mergeMultiPops`](https://gaynorr.github.io/AlphaSimR/reference/mergeMultiPops.md)
on how to merge one or more `MultiPop` with control over the level of
nesting.
