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
pop = newPop(founderPop)
#> Error in getSimParam(simParam): simParam was not supplied and there is no SimParam called SP in the global environment. Supply simParam or create SP with SimParam$new()
popLarge = randCross(pop, nCrosses = 1000)
#> Error in getSimParam(simParam): simParam was not supplied and there is no SimParam called SP in the global environment. Supply simParam or create SP with SimParam$new()

meanVarFun = function(x) list(mean = mean(x), var = var(x))

#Latent phenotypes and parameters
(phenoLog = pheno(pop))
#> Error: object 'pop' not found
phenoLogLarge = pheno(popLarge)
#> Error: object 'popLarge' not found
apply(X = phenoLog, MARGIN = 2, FUN = meanVarFun)
#> Error: object 'phenoLog' not found
apply(X = phenoLogLarge, MARGIN = 2, FUN = meanVarFun)
#> Error: object 'phenoLogLarge' not found

#Convert a single input trait
(phenoExpMeanLog0 = asLogNormal(pheno(pop)[, 1]))
#> Error: object 'pop' not found
meanVarFun(phenoExpMeanLog0)
#> Error: object 'phenoExpMeanLog0' not found

#Demonstrate meanLogShift argument
#Here we aim to obtain observed trait values with the mean of 1.
#Since E(trtExp)=exp(meanLogShift + mean(trtLog) + var(trtLog)/2),
#trait 1 is centered on the latent scale (mean(trtLog)=0), and
#trtVarPLog[1] is the latent variance, we set meanLogShift to -trtVarPLog[1]/2.
#See also ?rlnorm for the expression of variance.
(phenoExpMeanExp1 = asLogNormal(pheno(pop)[, 1], meanLogShift = -trtVarPLog[1]/2))
#> Error: object 'pop' not found
meanVarFun(phenoExpMeanExp1)
#> Error: object 'phenoExpMeanExp1' not found
exp(trtVarPLog[1] - 1)
#> [1] 2.718282
cbind(phenoLog = phenoLog[, 1],
  phenoExpMeanLog0 = phenoExpMeanLog0,
  phenoExpMeanExp1 = phenoExpMeanExp1)
#> Error: object 'phenoLog' not found

tmp = cbind(phenoLog = phenoLogLarge[, 1],
  phenoExpMeanLog0 = c(asLogNormal(phenoLogLarge[, 1])),
  phenoExpMeanExp1 = c(asLogNormal(phenoLogLarge[, 1], meanLogShift = -trtVarPLog[1]/2)))
#> Error: object 'phenoLogLarge' not found
(tmp2 = apply(X = tmp, MARGIN = 2, FUN = meanVarFun))
#> Error: object 'tmp' not found
hist(tmp[, "phenoLog"], main = paste0("Mean: ", v=tmp2$phenoLog$mean))
#> Error: object 'tmp' not found
abline(v=tmp2$phenoLog$mean, col = "red")
#> Error: object 'tmp2' not found
hist(tmp[, "phenoExpMeanLog0"], main = paste0("Mean: ", v=tmp2$phenoExpMeanLog0$mean))
#> Error: object 'tmp' not found
abline(v = tmp2$phenoExpMeanLog0$mean, col = "red")
#> Error: object 'tmp2' not found
hist(tmp[, "phenoExpMeanExp1"], main = paste0("Mean: ", v=tmp2$phenoExpMeanExp1$mean))
#> Error: object 'tmp' not found
abline(v= tmp2$phenoExpMeanExp1$mean, col = "red")
#> Error: object 'tmp2' not found

#Convert multiple input traits
asLogNormal(pheno(pop))
#> Error: object 'pop' not found
try(asLogNormal(pheno(pop), meanLogShift = 0))
#> Error in eval(expr, envir) : object 'pop' not found
asLogNormal(pheno(pop), meanLogShift = c(0, 1))
#> Error: object 'pop' not found
asLogNormal(pheno(pop), meanLogShift = list(0, NULL))
#> Error: object 'pop' not found

#Store the recoded trait manually
pheno(pop)
#> Error: object 'pop' not found
pop@pheno[, 1] = asLogNormal(pheno(pop)[, 1])
#> Error: object 'pop' not found
pheno(pop)
#> Error: object 'pop' not found

#Apply and store the transformation automatically via SimParam$finalizePop()
finalizePopDefault = SP$finalizePop
SP$finalizePop = function(pop, simParam = SP, ...) {
  pop@pheno[, 1] = asLogNormal(pheno(pop)[, 1])
  return(pop)
}
pop = newPop(founderPop)
#> Error in getSimParam(simParam): simParam was not supplied and there is no SimParam called SP in the global environment. Supply simParam or create SP with SimParam$new()
pheno(pop)
#> Error: object 'pop' not found

#Apply and store the transformation automatically via SimParam$finalizePheno()
SP$finalizePop = finalizePopDefault
SP$finalizePheno = function(pheno, pop, simParam = SP, ...) {
  pheno[, 1] = asLogNormal(pheno[, 1])
  return(pheno)
}
pop = newPop(founderPop)
#> Error in getSimParam(simParam): simParam was not supplied and there is no SimParam called SP in the global environment. Supply simParam or create SP with SimParam$new()
pheno(pop)
#> Error: object 'pop' not found
```
