# Convert a normal (Gaussian) trait to an ordered categorical (threshold) trait

Convert a normal (Gaussian) trait to an ordered categorical (threshold)
trait

## Usage

``` r
asCategorical(
  x,
  p = NULL,
  mean = 0,
  var = 1,
  threshold = c(-Inf, -sqrt(var), sqrt(var), Inf),
  include.lowest = TRUE,
  right = FALSE
)
```

## Arguments

- x:

  matrix, values for one or more traits (if not a matrix, we cast to a
  matrix).

- p:

  `NULL`, numeric, or list, when `NULL` `threshold` is used; when
  numeric, provide a vector of category probabilities to convert
  continuous values into for a single trait (if probabilities do not sum
  to 1, another category is added and a warning is raised); when list,
  provide a list of probabilities - list node with `NULL` will skip
  conversion for a specific trait (see examples). If `p` is provided, it
  takes precedence over `threshold`. Internally `p` is converted to
  `threshold`, and any supplied `threshold` values are ignored.

- mean:

  numeric, assumed latent mean(s) of `x`; used only when `p` is given to
  convert category probabilities to thresholds. See also details.

- var:

  numeric, assumed latent variance(s) of `x`; used only when `p` is
  given to convert category probabilities to thresholds. See also
  details.

- threshold:

  `NULL`, numeric, or list, when numeric, provide a vector of category
  thresholds to convert continuous values into for a single trait (the
  thresholds specify left-closed and right-opened intervals \[t1, t2),
  which can be changed with `include.lowest` and `right`; ensure you add
  `-Inf` and `Inf` or min and max to cover the whole range of values;
  otherwise you will get `NA` values); when list, provide a list of
  numeric thresholds - list node with `NULL` will skip conversion for a
  specific trait (see examples). The default values are set somewhat
  arbitrarily to get a ratio of (0.16, 0.68, 0.16) of records in each of
  the categories with most of the outlying individuals scored
  differently than individuals close to the "average".

- include.lowest:

  logical, see [`cut`](https://rdrr.io/r/base/cut.html).

- right:

  logical, see [`cut`](https://rdrr.io/r/base/cut.html).

## Value

matrix of values with some traits recorded as ordered categories in the
form of `1:nC` with `nC` being the number of categories.

## Details

If the input trait is normal (Gaussian) then this function generates a
categorical trait according to the ordered probit model. No sampling
happens in this function, which makes it deterministic.

When `p` is used, `mean` and `var` describe the latent distribution of
`x` and are used only to derive thresholds. In a normal AlphaSimR
workflow, this latent mean and variance are usually set via
`SP$addTrait*(..., mean = ..., var = ...)` in the founding population
and `SP$setVarE`. `p` or `threshold` values should be established at the
start of simulation and kept constant for most use cases.

## See also

`finalizePop` and `finalizePheno` functions in
[`SimParam`](https://gaynorr.github.io/AlphaSimR/reference/SimParam.md)
for automatic conversion (also demonstrated below).

## Examples

``` r
#Simulate a founder pop, set latent trait parameters, and create a population
founderPop = quickHaplo(nInd=10, nChr=1, segSites=10)
SP = SimParam$new(founderPop)
trtMean = c(0, 0)
trtVarG = c(1, 2)
SP$addTraitA(nQtlPerChr = 10, mean = trtMean, var = trtVarG,
             corA = matrix(data = c(1.0, 0.6,
                                    0.6, 1.0), ncol = 2))
trtVarE = c(1, 1)
trtVarP = trtVarG + trtVarE
SP$setVarE(varE = trtVarE)
pop = newPop(founderPop, simParam = SP)
pheno(pop)
#>           Trait1     Trait2
#>  [1,] -2.9959358 -3.5294374
#>  [2,]  1.2619693  3.8658961
#>  [3,]  0.5405545  1.7069446
#>  [4,] -1.6966468 -0.1459104
#>  [5,] -0.3917209 -0.7302770
#>  [6,]  3.0663331  1.4497426
#>  [7,]  1.4140146 -3.3457526
#>  [8,] -1.5803269  2.8383889
#>  [9,]  2.2633095  0.9224891
#> [10,] -0.9489506 -2.6271422

#Convert a single input trait
asCategorical(pheno(pop)[, 1])
#>       [,1]
#>  [1,]    1
#>  [2,]    3
#>  [3,]    2
#>  [4,]    1
#>  [5,]    2
#>  [6,]    3
#>  [7,]    3
#>  [8,]    1
#>  [9,]    3
#> [10,]    2

#Demonstrate threshold argument (in units of pheno SD)
asCategorical(pheno(pop)[, 1], threshold = c(-1, 0, 1) * sqrt(trtVarP[1]))
#>       [,1]
#>  [1,]   NA
#>  [2,]    2
#>  [3,]    2
#>  [4,]   NA
#>  [5,]    1
#>  [6,]   NA
#>  [7,]    2
#>  [8,]   NA
#>  [9,]   NA
#> [10,]    1
asCategorical(pheno(pop)[, 1], threshold = c(-Inf, -1, 0, 1, Inf) * sqrt(trtVarP[1]))
#>       [,1]
#>  [1,]    1
#>  [2,]    3
#>  [3,]    3
#>  [4,]    1
#>  [5,]    2
#>  [6,]    4
#>  [7,]    3
#>  [8,]    1
#>  [9,]    4
#> [10,]    2
asCategorical(pheno(pop)[, 1], threshold = c(-Inf, 0, Inf))
#>       [,1]
#>  [1,]    1
#>  [2,]    2
#>  [3,]    2
#>  [4,]    1
#>  [5,]    1
#>  [6,]    2
#>  [7,]    2
#>  [8,]    1
#>  [9,]    2
#> [10,]    1

#Demonstrate p argument
asCategorical(pheno(pop)[, 1], p = 0.5, var = trtVarP[1])
#> Warning: Probabilities do not sum to 1 for trait 1! Creating one more category!
#>       [,1]
#>  [1,]    1
#>  [2,]    2
#>  [3,]    2
#>  [4,]    1
#>  [5,]    1
#>  [6,]    2
#>  [7,]    2
#>  [8,]    1
#>  [9,]    2
#> [10,]    1
asCategorical(pheno(pop)[, 1], p = c(0.5, 0.5), var = trtVarP[1])
#>       [,1]
#>  [1,]    1
#>  [2,]    2
#>  [3,]    2
#>  [4,]    1
#>  [5,]    1
#>  [6,]    2
#>  [7,]    2
#>  [8,]    1
#>  [9,]    2
#> [10,]    1
asCategorical(pheno(pop)[, 1], p = c(0.25, 0.5, 0.25), var = trtVarP[1])
#>       [,1]
#>  [1,]    1
#>  [2,]    3
#>  [3,]    2
#>  [4,]    1
#>  [5,]    2
#>  [6,]    3
#>  [7,]    3
#>  [8,]    1
#>  [9,]    3
#> [10,]    2

#Convert multiple input traits (via threshold or p argument)
try(asCategorical(pheno(pop)))
#> Error in asCategorical(pheno(pop)) : 
#>   When x contains more than one column, you must supply a list of thresholds! See examples.
asCategorical(pheno(pop),
              threshold = list(c(-Inf, 0, Inf),
                               NULL))
#>       Trait1     Trait2
#>  [1,]      1 -3.5294374
#>  [2,]      2  3.8658961
#>  [3,]      2  1.7069446
#>  [4,]      1 -0.1459104
#>  [5,]      1 -0.7302770
#>  [6,]      2  1.4497426
#>  [7,]      2 -3.3457526
#>  [8,]      1  2.8383889
#>  [9,]      2  0.9224891
#> [10,]      1 -2.6271422
try(asCategorical(pheno(pop), p = c(0.5, 0.5)))
#> Error in asCategorical(pheno(pop), p = c(0.5, 0.5)) : 
#>   When x contains more than one column, you must supply a list of probabilities! See examples.
asCategorical(pheno(pop),
              p = list(c(0.5, 0.5),
                       NULL),
              mean = trtMean, var = trtVarP)
#>       Trait1     Trait2
#>  [1,]      1 -3.5294374
#>  [2,]      2  3.8658961
#>  [3,]      2  1.7069446
#>  [4,]      1 -0.1459104
#>  [5,]      1 -0.7302770
#>  [6,]      2  1.4497426
#>  [7,]      2 -3.3457526
#>  [8,]      1  2.8383889
#>  [9,]      2  0.9224891
#> [10,]      1 -2.6271422

asCategorical(pheno(pop),
              threshold = list(c(-Inf, 0, Inf),
                               c(-Inf, -2, -1, 0, 1, 2, Inf) * sqrt(trtVarP[2])))
#>       Trait1 Trait2
#>  [1,]      1      1
#>  [2,]      2      6
#>  [3,]      2      4
#>  [4,]      1      3
#>  [5,]      1      3
#>  [6,]      2      4
#>  [7,]      2      2
#>  [8,]      1      5
#>  [9,]      2      4
#> [10,]      1      2
q = c(-2, -1, 0, 1, 2)
p = pnorm(q)
p = c(p[1], p[2]-p[1], p[3]-p[2], p[4]-p[3], p[5]-p[4], 1-p[5])
asCategorical(pheno(pop),
              p = list(c(0.5, 0.5),
                       p),
              mean = trtMean, var = trtVarP)
#>       Trait1 Trait2
#>  [1,]      1      1
#>  [2,]      2      6
#>  [3,]      2      4
#>  [4,]      1      3
#>  [5,]      1      3
#>  [6,]      2      4
#>  [7,]      2      2
#>  [8,]      1      5
#>  [9,]      2      4
#> [10,]      1      2

#Store the recoded trait manually
pheno(pop)
#>           Trait1     Trait2
#>  [1,] -2.9959358 -3.5294374
#>  [2,]  1.2619693  3.8658961
#>  [3,]  0.5405545  1.7069446
#>  [4,] -1.6966468 -0.1459104
#>  [5,] -0.3917209 -0.7302770
#>  [6,]  3.0663331  1.4497426
#>  [7,]  1.4140146 -3.3457526
#>  [8,] -1.5803269  2.8383889
#>  [9,]  2.2633095  0.9224891
#> [10,] -0.9489506 -2.6271422
pop@pheno[, 1] = asCategorical(pheno(pop)[, 1])
pheno(pop)
#>       Trait1     Trait2
#>  [1,]      1 -3.5294374
#>  [2,]      3  3.8658961
#>  [3,]      2  1.7069446
#>  [4,]      1 -0.1459104
#>  [5,]      2 -0.7302770
#>  [6,]      3  1.4497426
#>  [7,]      3 -3.3457526
#>  [8,]      1  2.8383889
#>  [9,]      3  0.9224891
#> [10,]      2 -2.6271422

#Apply and store the transformation automatically via SimParam$finalizePop()
finalizePopDefault = SP$finalizePop
SP$finalizePop = function(pop, simParam = SP, ...) {
  pop@pheno[, 1] = asCategorical(pheno(pop)[, 1])
  return(pop)
}
pop = newPop(founderPop, simParam = SP)
pheno(pop)
#>       Trait1     Trait2
#>  [1,]      2 -1.9826867
#>  [2,]      3  2.6476082
#>  [3,]      1  2.6984889
#>  [4,]      2 -0.5802721
#>  [5,]      1 -1.5870490
#>  [6,]      3  0.4541809
#>  [7,]      3  0.5146199
#>  [8,]      2  2.6000761
#>  [9,]      1 -2.3404852
#> [10,]      1 -3.2538414

#Apply and store the transformation automatically via SimParam$finalizePheno()
SP$finalizePop = finalizePopDefault
SP$finalizePheno = function(pheno, pop, simParam = SP, ...) {
  pheno[, 1] = asCategorical(pheno[, 1])
  return(pheno)
}
pop = newPop(founderPop, simParam = SP)
pheno(pop)
#>       Trait1     Trait2
#>  [1,]      2 -1.3041087
#>  [2,]      2  1.1603953
#>  [3,]      1  3.3961965
#>  [4,]      2  1.2363729
#>  [5,]      2 -3.1688514
#>  [6,]      3  1.6785107
#>  [7,]      3 -0.4433104
#>  [8,]      2  0.7031849
#>  [9,]      1  0.6457102
#> [10,]      1 -1.5091631
```
