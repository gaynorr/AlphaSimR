# RR-BLUP with Dominance Model 2

This function is deprecated. Use
[`RRBLUP_D`](https://gaynorr.github.io/AlphaSimR/reference/RRBLUP_D.md),
which takes known variance components as Vu and Ve or as an earlier fit
in varComp.

Fits the single trait model of
[`RRBLUP_D`](https://gaynorr.github.io/AlphaSimR/reference/RRBLUP_D.md)
with variance components estimated by the EM algorithm, or taken as
given. See details.

## Usage

``` r
RRBLUP_D2(
  pop,
  traits = 1,
  use = "pheno",
  snpChip = 1,
  useQtl = FALSE,
  maxIter = 10,
  Va = NULL,
  Vd = NULL,
  Ve = NULL,
  useEM = TRUE,
  tol = 1e-06,
  simParam = NULL,
  nThreads = NULL,
  ...
)
```

## Arguments

- pop:

  a
  [`Pop-class`](https://gaynorr.github.io/AlphaSimR/reference/Pop-class.md)
  to serve as the training population

- traits:

  an integer indicating the trait to model, a trait name, or a function
  of the traits returning a single value.

- use:

  train model using phenotypes "pheno", genetic values "gv", estimated
  breeding values "ebv", breeding values "bv", or randomly "rand"

- snpChip:

  an integer indicating which SNP chip genotype to use

- useQtl:

  should QTL genotypes be used instead of a SNP chip. If TRUE, snpChip
  specifies which trait's QTL to use, and thus these QTL may not match
  the QTL underlying the phenotype supplied in traits.

- maxIter:

  maximum number of iterations of the EM algorithm.

- Va:

  marker effect variance for additive effects. If value is NULL, a
  reasonable starting point is chosen automatically.

- Vd:

  marker effect variance for dominance effects. If value is NULL, a
  reasonable starting point is chosen automatically.

- Ve:

  error variance. If value is NULL, a reasonable starting point is
  chosen automatically.

- useEM:

  use EM to solve variance components. If false, the initial values are
  considered true.

- tol:

  tolerance for EM algorithm convergence

- simParam:

  an object of class
  [`SimParam`](https://gaynorr.github.io/AlphaSimR/reference/SimParam.md).
  If `NULL`, the function uses the object named `SP` from the global
  environment.

- nThreads:

  number of threads to use if OpenMP is available. If `NULL`, the number
  is obtained from `simParam$nThreads`.

- ...:

  additional arguments if using a function for traits

## Details

### The model

The model is the single trait model of
[`RRBLUP_D`](https://gaynorr.github.io/AlphaSimR/reference/RRBLUP_D.md),
\$\$y = X\beta + hb + M_au_a + M_du_d + e,\$\$ with \\u_a \sim N(0,
I\sigma^2_a)\\, \\u_d \sim N(0, I\sigma^2_d)\\ and \\e \sim N(0,
I\sigma^2_e)\\, where h is each individual's sum of dominance codings,
fitted as a covariate for inbreeding depression (Xiang et al. 2016) .
The marker effects are the BLUPs (Henderson 1975) given the variance
components. When useEM is TRUE, the variance components are estimated by
EM-REML (Dempster et al. 1977; Patterson and Thompson 1971) , starting
from Va, Vd and Ve and iterating until the change is below tol or
maxIter is reached. When useEM is FALSE, Va, Vd and Ve are taken as the
true values. Only one trait can be modeled. The estimated breeding
values use average effects of allele substitution, as described for
[`RRBLUP_D`](https://gaynorr.github.io/AlphaSimR/reference/RRBLUP_D.md).

### Replacing it

This function was for retraining a model cheaply when the variance
components are already known.
[`RRBLUP_D`](https://gaynorr.github.io/AlphaSimR/reference/RRBLUP_D.md)
now does the same: called with an earlier fit as varComp, or with
Vu=c(Va, Vd) and Ve, with estVarComp FALSE and solver "direct", it
solves the mixed model equations directly with the solver of its own
REML fit and gives the same result, to rounding, as this function with
useEM FALSE. With solver "cg" it does so for several traits as well.
When the variance components are unknown, use
[`RRBLUP_D`](https://gaynorr.github.io/AlphaSimR/reference/RRBLUP_D.md)
without them: the EM algorithm here is generally far slower than its
average information REML, and the default maxIter is typically too small
for convergence. When the algorithm fails to converge a warning is
displayed and the last iteration is returned.

## References

Dempster AP, Laird NM, Rubin DB (1977). “Maximum Likelihood from
Incomplete Data via the EM Algorithm.” *Journal of the Royal Statistical
Society: Series B (Methodological)*, **39**(1), 1–38.
[doi:10.1111/j.2517-6161.1977.tb01600.x](https://doi.org/10.1111/j.2517-6161.1977.tb01600.x)
.  
  
Henderson CR (1975). “Best linear unbiased estimation and prediction
under a selection model.” *Biometrics*, **31**(2), 423–447.
[doi:10.2307/2529430](https://doi.org/10.2307/2529430) .  
  
Patterson HD, Thompson R (1971). “Recovery of inter-block information
when block sizes are unequal.” *Biometrika*, **58**(3), 545–554.
[doi:10.1093/biomet/58.3.545](https://doi.org/10.1093/biomet/58.3.545)
.  
  
Xiang T, Christensen OF, Vitezica ZG, Legarra A (2016). “Genomic
evaluation by including dominance effects and inbreeding depression for
purebred and crossbred performance with an application in pigs.”
*Genetics Selection Evolution*, **48**(1), 92.
[doi:10.1186/s12711-016-0271-4](https://doi.org/10.1186/s12711-016-0271-4)
.

## Examples

``` r
#Create founder haplotypes
founderPop = quickHaplo(nInd=10, nChr=1, segSites=20)

#Set simulation parameters
SP = SimParam$new(founderPop)
SP$addTraitAD(10, meanDD=0.5)
SP$setVarE(h2=0.5)
SP$addSnpChip(10)

#Create population
pop = newPop(founderPop, simParam=SP)

#Run GS model, then refit with its variance components held fixed,
#which replaces RRBLUP_D2 with useEM=FALSE
ans = RRBLUP_D(pop, simParam=SP)
ans = RRBLUP_D(pop, varComp=ans, estVarComp=FALSE, simParam=SP)
pop = setEBV(pop, ans, simParam=SP)

#Evaluate accuracy
cor(gv(pop), ebv(pop))
#>        est_GV_Trait1
#> Trait1     0.8597429
```
