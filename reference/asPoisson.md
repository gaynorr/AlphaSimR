# Convert a normal (Gaussian) trait to a count (Poisson) trait

Convert a normal (Gaussian) trait to a count (Poisson) trait

## Usage

``` r
asPoisson(x, meanLogShift = NULL)
```

## Arguments

- x:

  matrix, values for one or more traits (if not a matrix, we cast to a
  matrix).

- meanLogShift:

  `NULL`, numeric or list, additional additive shift(s) on the latent
  log scale; when `NULL` a shift of 0 is assumed, when numeric shifts
  for all traits in `x` must be provided, and when list shifts for all
  traits in `x` must be provided with the possibility to pass a `NULL`
  list node to skip the conversion for a trait (see examples).

## Value

matrix of values with some traits recoded as counts

## Details

If the input trait is normal (Gaussian) then this function generates a
count trait by sampling from the Poisson generalized linear model. As
such, this function's output is stochastic.

Specifically, it generates `y | x ~ Poisson(lambda)` with
`lambda = exp(meanLogShift + x)`. If the supplied latent values `x` have
mean `mu` and variance `sigma2`, then the marginal expected value of the
counts is `exp(meanLogShift + mu + sigma2/2)`, which is the same mean
formula as in the log-normal case. Therefore, to target an expected
count mean `M`, set `meanLogShift = log(M) - mu - sigma2/2`. The
marginal variance differs from the log-normal case and is
`E(y) + E(y)^2 * (exp(sigma2) - 1)`, because Poisson sampling adds the
extra `E(y)` term on top of the latent-scale heterogeneity.
Consequently, latent variance can be used to correct the expected mean
and to induce overdispersion, but it does not fully determine the
observed variance. If `x` already contains an added Gaussian residual
term, that latent variance contributes to the overdispersion as well.

The name `meanLogShift` is used to emphasize that this argument is an
additional shift applied during transformation, not the primary way to
set the latent trait mean. In a normal AlphaSimR workflow, the latent
mean and variance are usually already set via
`SP$addTrait*(..., mean = ..., var = ...)` in the founding population
and `SP$setVarE`. Hence, `meanLogShift` should be left at its default
unless an extra transformation-specific shift is needed. One example is
to control the mean of the observed values as shown below. This value
should be established at the start of simulation and kept constant for
most use cases.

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
pheno(pop)
#>            Trait1     Trait2
#>  [1,] -3.22672103 -2.9625527
#>  [2,] -2.31715911 -0.7927151
#>  [3,]  0.79147813  0.9560334
#>  [4,] -0.91050793 -1.4601825
#>  [5,]  0.35330959  1.1342988
#>  [6,]  0.06789259 -2.2591942
#>  [7,]  3.01533880  2.6108649
#>  [8,]  0.87300993 -0.4998787
#>  [9,] -0.20527622 -2.9725172
#> [10,] -0.84269494  1.2456377

meanVarFun = function(x) list(mean = mean(x), var = var(x))

#Convert a single input trait
(countGv = asPoisson(gv(pop)[, 1]))
#>       [,1]
#>  [1,]    0
#>  [2,]    0
#>  [3,]    0
#>  [4,]    1
#>  [5,]    3
#>  [6,]    1
#>  [7,]    2
#>  [8,]    4
#>  [9,]    2
#> [10,]    1
meanVarFun(countGv)
#> $mean
#> [1] 1.4
#> 
#> $var
#>          [,1]
#> [1,] 1.822222
#> 

#Demonstrate meanLogShift argument
#For Y|x ~ Poisson(exp(meanLogShift + x)), the expected count is
#E(Y)=exp(meanLogShift + mean(x) + var(x)/2). Trait 1 is centered on the
#latent scale, so we use -variance/2 to target expected mean 1.
(countGvMean1 = asPoisson(gv(pop)[, 1], meanLogShift = -trtVarGLog[1]/2))
#>       [,1]
#>  [1,]    0
#>  [2,]    0
#>  [3,]    0
#>  [4,]    1
#>  [5,]    3
#>  [6,]    1
#>  [7,]    5
#>  [8,]    6
#>  [9,]    0
#> [10,]    0
meanVarFun(countGvMean1)
#> $mean
#> [1] 1.6
#> 
#> $var
#>          [,1]
#> [1,] 5.155556
#> 

#If x already contains Gaussian residual variance, use the corresponding
#latent variance in the same correction.
(countPhenoMean1 = asPoisson(pheno(pop)[, 1], meanLogShift = -trtVarPLog[1]/2))
#>       [,1]
#>  [1,]    0
#>  [2,]    0
#>  [3,]    1
#>  [4,]    0
#>  [5,]    0
#>  [6,]    1
#>  [7,]    3
#>  [8,]    1
#>  [9,]    0
#> [10,]    0
meanVarFun(countPhenoMean1)
#> $mean
#> [1] 0.6
#> 
#> $var
#>           [,1]
#> [1,] 0.9333333
#> 

#Large population example to inspect means and variances
gvLarge = gv(popLarge)[, 1]
phenoLarge = pheno(popLarge)[, 1]
tmp = cbind(
  gv = gvLarge,
  countGv = c(asPoisson(gvLarge)),
  countGvMean1 = c(asPoisson(gvLarge, meanLogShift = -trtVarGLog[1]/2)),
  pheno = phenoLarge,
  countPhenoMean1 = c(asPoisson(phenoLarge, meanLogShift = -trtVarPLog[1]/2))
)
(tmp2 = apply(X = tmp, MARGIN = 2, FUN = meanVarFun))
#> $gv
#> $gv$mean
#> [1] 0.02048954
#> 
#> $gv$var
#> [1] 0.9553386
#> 
#> 
#> $countGv
#> $countGv$mean
#> [1] 1.667
#> 
#> $countGv$var
#> [1] 5.483595
#> 
#> 
#> $countGvMean1
#> $countGvMean1$mean
#> [1] 0.948
#> 
#> $countGvMean1$var
#> [1] 2.335632
#> 
#> 
#> $pheno
#> $pheno$mean
#> [1] 0.01227826
#> 
#> $pheno$var
#> [1] 1.963249
#> 
#> 
#> $countPhenoMean1
#> $countPhenoMean1$mean
#> [1] 1.017
#> 
#> $countPhenoMean1$var
#> [1] 5.322033
#> 
#> 
hist(tmp[, "gv"], main = paste0("Mean: ", v = tmp2$gv$mean,
  ", Var: ", v = tmp2$gv$var))
abline(v = tmp2$gv$mean, col = "red")

hist(tmp[, "countGv"], main = paste0("Mean: ", v = tmp2$countGv$mean,
  ", Var: ", v = tmp2$countGv$var))
abline(v = tmp2$countGv$mean, col = "red")

hist(tmp[, "countGvMean1"], main = paste0("Mean: ", v = tmp2$countGvMean1$mean,
  ", Var: ", v = tmp2$countGvMean1$var))
abline(v = tmp2$countGvMean1$mean, col = "red")

hist(tmp[, "pheno"], main = paste0("Mean: ", v = tmp2$pheno$mean,
", Var: ", v = tmp2$pheno$var))
abline(v = tmp2$pheno$mean, col = "red")

hist(tmp[, "countPhenoMean1"], main = paste0("Mean: ", v = tmp2$countPhenoMean1$mean,
  ", Var: ", v = tmp2$countPhenoMean1$var))
abline(v = tmp2$countPhenoMean1$mean, col = "red")


#Convert multiple input traits
try(asPoisson(pheno(pop), meanLogShift = 0))
#> Error in asPoisson(pheno(pop), meanLogShift = 0) : 
#>   You must supply meanLogShift for all traits in x!
asPoisson(gv(pop), meanLogShift = c(-trtVarGLog[1]/2, -trtVarGLog[2]/2))
#>       Trait1 Trait2
#>  [1,]      0      0
#>  [2,]      0      0
#>  [3,]      0      3
#>  [4,]      1      1
#>  [5,]      1      3
#>  [6,]      0      0
#>  [7,]      4      0
#>  [8,]      6      1
#>  [9,]      0      0
#> [10,]      0      0
asPoisson(pheno(pop), meanLogShift = list(-trtVarPLog[1]/2, NULL))
#>       Trait1     Trait2
#>  [1,]      0 -2.9625527
#>  [2,]      1 -0.7927151
#>  [3,]      0  0.9560334
#>  [4,]      0 -1.4601825
#>  [5,]      1  1.1342988
#>  [6,]      0 -2.2591942
#>  [7,]      7  2.6108649
#>  [8,]      0 -0.4998787
#>  [9,]      0 -2.9725172
#> [10,]      0  1.2456377

#Store the recoded trait manually
pheno(pop)
#>            Trait1     Trait2
#>  [1,] -3.22672103 -2.9625527
#>  [2,] -2.31715911 -0.7927151
#>  [3,]  0.79147813  0.9560334
#>  [4,] -0.91050793 -1.4601825
#>  [5,]  0.35330959  1.1342988
#>  [6,]  0.06789259 -2.2591942
#>  [7,]  3.01533880  2.6108649
#>  [8,]  0.87300993 -0.4998787
#>  [9,] -0.20527622 -2.9725172
#> [10,] -0.84269494  1.2456377
pop@pheno[, 1] = asPoisson(pheno(pop)[, 1])
pheno(pop)
#>       Trait1     Trait2
#>  [1,]      0 -2.9625527
#>  [2,]      0 -0.7927151
#>  [3,]      3  0.9560334
#>  [4,]      1 -1.4601825
#>  [5,]      0  1.1342988
#>  [6,]      3 -2.2591942
#>  [7,]     19  2.6108649
#>  [8,]      3 -0.4998787
#>  [9,]      0 -2.9725172
#> [10,]      0  1.2456377

#Apply and store the transformation automatically via SimParam$finalizePop()
finalizePopDefault = SP$finalizePop
SP$finalizePop = function(pop, simParam = SP, ...) {
  pop@pheno[, 1] = asPoisson(pheno(pop)[, 1])
  return(pop)
}
pop = newPop(founderPop, simParam = SP)
pheno(pop)
#>       Trait1     Trait2
#>  [1,]      0 -2.1858739
#>  [2,]      0  1.4019237
#>  [3,]      0  0.3556387
#>  [4,]      0  0.1889649
#>  [5,]     78  3.0110208
#>  [6,]      1 -1.0126901
#>  [7,]      4  1.6004376
#>  [8,]     14 -0.8771718
#>  [9,]      0 -4.1882047
#> [10,]      0  0.7913302

#Apply and store the transformation automatically via SimParam$finalizePheno()
SP$finalizePop = finalizePopDefault
SP$finalizePheno = function(pheno, pop, simParam = SP, ...) {
  pheno[, 1] = asPoisson(pheno[, 1])
  return(pheno)
}
pop = newPop(founderPop, simParam = SP)
pheno(pop)
#>       Trait1     Trait2
#>  [1,]      1 -1.5692837
#>  [2,]      0  0.5755024
#>  [3,]      1  1.2599921
#>  [4,]      0  0.3640367
#>  [5,]     11  1.4854936
#>  [6,]      2 -1.8163854
#>  [7,]      5  1.4666674
#>  [8,]      4 -0.8107239
#>  [9,]      0 -2.8986051
#> [10,]      0  0.3507517
```
