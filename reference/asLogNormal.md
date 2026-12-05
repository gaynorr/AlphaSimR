# Convert a normal (Gaussian) trait to a log-normal trait

Convert a normal (Gaussian) trait to a log-normal trait

## Usage

``` r
asLogNormal(x, meanLogShift = NULL)
```

## Arguments

- x:

  matrix, values for one or more traits (if not a matrix, we cast to a
  matrix).

- meanLogShift:

  `NULL`, numeric or list, additional additive shift(s) on the latent
  log scale; when `NULL` a shift of 0 is assumed, when numeric shifts
  for all traits in `x` must be provided, and when list shifts for all
  traits in `x` must be provided with possibility to pass a `NULL` list
  node to skip the conversion for the trait (see examples).

## Value

matrix of log-normal values.

## Details

If the input trait is normal (Gaussian) then this function generates a
log-normal trait by applying exponential link function on the input. No
sampling happens in this function, which makes it deterministic.

Note the possible terminological confusion, a log-normal trait is
expressed on exponential scale and its underlying (latent) values are on
the log scale (see examples). If the supplied latent values `x` have
mean `mu` and variance `sigma2`, then the recoded trait has expected
value `exp(meanLogShift + mu + sigma2/2)` and variance
`E(y)^2 * (exp(sigma2) - 1)`; therefore, to target an observed mean `M`,
set `meanLogShift = log(M) - mu - sigma2/2`. See
[`rlnorm`](https://rdrr.io/r/stats/Lognormal.html) for the same
expressions in the standard log-normal parameterization. Note that
`asLogNormal` does not provide the `sdlog` argument because latent trait
variation is already controlled by other parameters.

The name `meanLogShift` is used to emphasize that this argument is an
additional mean shift applied during transformation, not the primary way
to set the latent trait mean. In a normal AlphaSimR workflow, the latent
mean is usually already set via `SP$addTrait*(..., mean = ...)` in the
founding population and `meanLogShift` should be left at its default
unless an extra transformation-specific shift on the latent (log) scale
is needed. One example is to control the mean of the observed values as
shown below. This value should be established at the start of simulation
and kept constant for most use cases.

## See also

`finalizePop` and `finalizePheno` functions in
[`SimParam`](https://gaynorr.github.io/AlphaSimR/reference/SimParam.md)
for automatic conversion (also demonstrated below).

## Examples

``` r
#Simulate a founder pop, set latent trait parameters, and create a population
founderPop = quickHaplo(nInd=10, nChr=1, segSites=10)
SP = SimParam$new(founderPop)
trtMeanLog = c(0, 0)
trtVarGLog = c(1, 2)
SP$addTraitA(nQtlPerChr = 10, mean = trtMeanLog, var = trtVarGLog,
             corA = matrix(data = c(1.0, 0.6,
                                    0.6, 1.0), ncol = 2))
trtVarELog = c(1, 1)
trtVarPLog = trtVarGLog + trtVarELog
SP$setVarE(varE = trtVarELog)
pop = newPop(founderPop, simParam = SP)
popLarge = randCross(pop, nCrosses = 1000, simParam = SP)

meanVarFun = function(x) list(mean = mean(x), var = var(x))

#Latent phenotypes and parameters
(phenoLog = pheno(pop))
#>            Trait1      Trait2
#>  [1,]  0.81001201  1.58933517
#>  [2,] -1.28181359 -0.77540885
#>  [3,]  0.06236343  0.38619036
#>  [4,]  1.34156349  0.04201217
#>  [5,] -0.40896078  1.62372260
#>  [6,]  0.50023700  0.40548972
#>  [7,]  1.06736587  0.01202650
#>  [8,] -1.07504033  0.73183882
#>  [9,] -0.09185310 -0.05576507
#> [10,]  0.01267442 -1.40796377
phenoLogLarge = pheno(popLarge)
apply(X = phenoLog, MARGIN = 2, FUN = meanVarFun)
#> $Trait1
#> $Trait1$mean
#> [1] 0.09365484
#> 
#> $Trait1$var
#> [1] 0.7484667
#> 
#> 
#> $Trait2
#> $Trait2$mean
#> [1] 0.2551478
#> 
#> $Trait2$var
#> [1] 0.8832501
#> 
#> 
apply(X = phenoLogLarge, MARGIN = 2, FUN = meanVarFun)
#> $Trait1
#> $Trait1$mean
#> [1] 0.03426639
#> 
#> $Trait1$var
#> [1] 3.762548
#> 
#> 
#> $Trait2
#> $Trait2$mean
#> [1] -0.04702836
#> 
#> $Trait2$var
#> [1] 3.102996
#> 
#> 

#Convert a single input trait
(phenoExpMeanLog0 = asLogNormal(pheno(pop)[, 1]))
#>            [,1]
#>  [1,] 2.2479350
#>  [2,] 0.2775335
#>  [3,] 1.0643491
#>  [4,] 3.8250192
#>  [5,] 0.6643403
#>  [6,] 1.6491121
#>  [7,] 2.9077101
#>  [8,] 0.3412840
#>  [9,] 0.9122391
#> [10,] 1.0127551
meanVarFun(phenoExpMeanLog0)
#> $mean
#> [1] 1.490228
#> 
#> $var
#>          [,1]
#> [1,] 1.364009
#> 

#Demonstrate meanLogShift argument
#Here we aim to obtain observed trait values with the mean of 1.
#Since E(trtExp)=exp(meanLogShift + mean(trtLog) + var(trtLog)/2),
#trait 1 is centered on the latent scale (mean(trtLog)=0), and
#trtVarPLog[1] is the latent variance, we set meanLogShift to -trtVarPLog[1]/2.
#See also ?rlnorm for the expression of variance.
(phenoExpMeanExp1 = asLogNormal(pheno(pop)[, 1], meanLogShift = -trtVarPLog[1]/2))
#>            [,1]
#>  [1,] 0.8269691
#>  [2,] 0.1020989
#>  [3,] 0.3915521
#>  [4,] 1.4071459
#>  [5,] 0.2443971
#>  [6,] 0.6066744
#>  [7,] 1.0696868
#>  [8,] 0.1255514
#>  [9,] 0.3355940
#> [10,] 0.3725718
meanVarFun(phenoExpMeanExp1)
#> $mean
#> [1] 0.5482242
#> 
#> $var
#>           [,1]
#> [1,] 0.1845986
#> 
exp(trtVarPLog[1] - 1)
#> [1] 2.718282
cbind(phenoLog = phenoLog[, 1],
  phenoExpMeanLog0 = phenoExpMeanLog0,
  phenoExpMeanExp1 = phenoExpMeanExp1)
#>          phenoLog                    
#>  [1,]  0.81001201 2.2479350 0.8269691
#>  [2,] -1.28181359 0.2775335 0.1020989
#>  [3,]  0.06236343 1.0643491 0.3915521
#>  [4,]  1.34156349 3.8250192 1.4071459
#>  [5,] -0.40896078 0.6643403 0.2443971
#>  [6,]  0.50023700 1.6491121 0.6066744
#>  [7,]  1.06736587 2.9077101 1.0696868
#>  [8,] -1.07504033 0.3412840 0.1255514
#>  [9,] -0.09185310 0.9122391 0.3355940
#> [10,]  0.01267442 1.0127551 0.3725718

tmp = cbind(phenoLog = phenoLogLarge[, 1],
  phenoExpMeanLog0 = c(asLogNormal(phenoLogLarge[, 1])),
  phenoExpMeanExp1 = c(asLogNormal(phenoLogLarge[, 1], meanLogShift = -trtVarPLog[1]/2)))
(tmp2 = apply(X = tmp, MARGIN = 2, FUN = meanVarFun))
#> $phenoLog
#> $phenoLog$mean
#> [1] 0.03426639
#> 
#> $phenoLog$var
#> [1] 3.762548
#> 
#> 
#> $phenoExpMeanLog0
#> $phenoExpMeanLog0$mean
#> [1] 6.372207
#> 
#> $phenoExpMeanLog0$var
#> [1] 488.2015
#> 
#> 
#> $phenoExpMeanExp1
#> $phenoExpMeanExp1$mean
#> [1] 2.344204
#> 
#> $phenoExpMeanExp1$var
#> [1] 66.07089
#> 
#> 
hist(tmp[, "phenoLog"], main = paste0("Mean: ", v=tmp2$phenoLog$mean))
abline(v=tmp2$phenoLog$mean, col = "red")

hist(tmp[, "phenoExpMeanLog0"], main = paste0("Mean: ", v=tmp2$phenoExpMeanLog0$mean))
abline(v = tmp2$phenoExpMeanLog0$mean, col = "red")

hist(tmp[, "phenoExpMeanExp1"], main = paste0("Mean: ", v=tmp2$phenoExpMeanExp1$mean))
abline(v= tmp2$phenoExpMeanExp1$mean, col = "red")


#Convert multiple input traits
asLogNormal(pheno(pop))
#>          Trait1    Trait2
#>  [1,] 2.2479350 4.9004898
#>  [2,] 0.2775335 0.4605155
#>  [3,] 1.0643491 1.4713647
#>  [4,] 3.8250192 1.0429072
#>  [5,] 0.6643403 5.0719360
#>  [6,] 1.6491121 1.5000369
#>  [7,] 2.9077101 1.0120991
#>  [8,] 0.3412840 2.0788998
#>  [9,] 0.9122391 0.9457613
#> [10,] 1.0127551 0.2446409
try(asLogNormal(pheno(pop), meanLogShift = 0))
#> Error in asLogNormal(pheno(pop), meanLogShift = 0) : 
#>   You must supply meanLogShift for all traits in x!
asLogNormal(pheno(pop), meanLogShift = c(0, 1))
#>          Trait1    Trait2
#>  [1,] 2.2479350 13.320913
#>  [2,] 0.2775335  1.251811
#>  [3,] 1.0643491  3.999584
#>  [4,] 3.8250192  2.834916
#>  [5,] 0.6643403 13.786951
#>  [6,] 1.6491121  4.077523
#>  [7,] 2.9077101  2.751171
#>  [8,] 0.3412840  5.651036
#>  [9,] 0.9122391  2.570846
#> [10,] 1.0127551  0.665003
asLogNormal(pheno(pop), meanLogShift = list(0, NULL))
#>          Trait1      Trait2
#>  [1,] 2.2479350  1.58933517
#>  [2,] 0.2775335 -0.77540885
#>  [3,] 1.0643491  0.38619036
#>  [4,] 3.8250192  0.04201217
#>  [5,] 0.6643403  1.62372260
#>  [6,] 1.6491121  0.40548972
#>  [7,] 2.9077101  0.01202650
#>  [8,] 0.3412840  0.73183882
#>  [9,] 0.9122391 -0.05576507
#> [10,] 1.0127551 -1.40796377

#Store the recoded trait manually
pheno(pop)
#>            Trait1      Trait2
#>  [1,]  0.81001201  1.58933517
#>  [2,] -1.28181359 -0.77540885
#>  [3,]  0.06236343  0.38619036
#>  [4,]  1.34156349  0.04201217
#>  [5,] -0.40896078  1.62372260
#>  [6,]  0.50023700  0.40548972
#>  [7,]  1.06736587  0.01202650
#>  [8,] -1.07504033  0.73183882
#>  [9,] -0.09185310 -0.05576507
#> [10,]  0.01267442 -1.40796377
pop@pheno[, 1] = asLogNormal(pheno(pop)[, 1])
pheno(pop)
#>          Trait1      Trait2
#>  [1,] 2.2479350  1.58933517
#>  [2,] 0.2775335 -0.77540885
#>  [3,] 1.0643491  0.38619036
#>  [4,] 3.8250192  0.04201217
#>  [5,] 0.6643403  1.62372260
#>  [6,] 1.6491121  0.40548972
#>  [7,] 2.9077101  0.01202650
#>  [8,] 0.3412840  0.73183882
#>  [9,] 0.9122391 -0.05576507
#> [10,] 1.0127551 -1.40796377

#Apply and store the transformation automatically via SimParam$finalizePop()
finalizePopDefault = SP$finalizePop
SP$finalizePop = function(pop, simParam = SP, ...) {
  pop@pheno[, 1] = asLogNormal(pheno(pop)[, 1])
  return(pop)
}
pop = newPop(founderPop, simParam = SP)
pheno(pop)
#>          Trait1      Trait2
#>  [1,] 3.3798995  0.18528273
#>  [2,] 0.4967968  0.09459109
#>  [3,] 2.5855853  3.03002668
#>  [4,] 6.3849323 -0.78475362
#>  [5,] 1.3711592 -0.18790273
#>  [6,] 1.3929969  1.85262373
#>  [7,] 1.1748592 -0.19215917
#>  [8,] 0.2081927 -2.13555858
#>  [9,] 4.4191118  1.92216420
#> [10,] 0.5786772 -3.03991741

#Apply and store the transformation automatically via SimParam$finalizePheno()
SP$finalizePop = finalizePopDefault
SP$finalizePheno = function(pheno, pop, simParam = SP, ...) {
  pheno[, 1] = asLogNormal(pheno[, 1])
  return(pheno)
}
pop = newPop(founderPop, simParam = SP)
pheno(pop)
#>           Trait1      Trait2
#>  [1,] 1.27915474 -0.02770702
#>  [2,] 0.18607683  0.13690311
#>  [3,] 0.77114275  0.88700970
#>  [4,] 1.07513582 -2.45616110
#>  [5,] 0.29661547  2.19550341
#>  [6,] 1.96987907  1.26262962
#>  [7,] 0.08139975 -1.01329257
#>  [8,] 1.55020265 -1.42549929
#>  [9,] 0.36304813  0.58824549
#> [10,] 0.34096917 -0.44401458
```
