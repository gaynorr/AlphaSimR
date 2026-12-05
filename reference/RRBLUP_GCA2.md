# RR-BLUP GCA Model 2

This function is deprecated. Use
[`RRBLUP_GCA`](https://gaynorr.github.io/AlphaSimR/reference/RRBLUP_GCA.md),
which takes known variance components as Vu and Ve or as an earlier fit
in varComp.

Fits the single trait model of
[`RRBLUP_GCA`](https://gaynorr.github.io/AlphaSimR/reference/RRBLUP_GCA.md)
with variance components estimated by the EM algorithm, or taken as
given. See details.

## Usage

``` r
RRBLUP_GCA2(
  pop,
  traits = 1,
  use = "pheno",
  snpChip = 1,
  useQtl = FALSE,
  maxIter = 10,
  VuF = NULL,
  VuM = NULL,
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

  maximum number of iterations for convergence.

- VuF:

  marker effect variance for females. If value is NULL, a reasonable
  starting point is chosen automatically.

- VuM:

  marker effect variance for males. If value is NULL, a reasonable
  starting point is chosen automatically.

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
[`RRBLUP_GCA`](https://gaynorr.github.io/AlphaSimR/reference/RRBLUP_GCA.md),
\$\$y = X\beta + M_fu_f + M_mu_m + e,\$\$ with \\u_f \sim N(0,
I\sigma^2_f)\\, \\u_m \sim N(0, I\sigma^2_m)\\ and \\e \sim N(0,
I\sigma^2_e)\\, where \\M_f\\ and \\M_m\\ hold the marker dosages an
individual inherited from its female and male parents. The marker
effects are the BLUPs (Henderson 1975) given the variance components.
When useEM is TRUE, the variance components are estimated by EM-REML
(Dempster et al. 1977; Patterson and Thompson 1971) , starting from VuF,
VuM and Ve and iterating until the change is below tol or maxIter is
reached. When useEM is FALSE, VuF, VuM and Ve are taken as the true
values. Only one trait can be modeled.

### Replacing it

This function was for retraining a model cheaply when the variance
components are already known.
[`RRBLUP_GCA`](https://gaynorr.github.io/AlphaSimR/reference/RRBLUP_GCA.md)
now does the same: called with an earlier fit as varComp, or with
Vu=c(VuF, VuM) and Ve, with estVarComp FALSE and solver "direct", it
solves the mixed model equations directly with the solver of its own
REML fit and gives the same result, to rounding, as this function with
useEM FALSE. With solver "cg" it does so for several traits as well.
When the variance components are unknown, use
[`RRBLUP_GCA`](https://gaynorr.github.io/AlphaSimR/reference/RRBLUP_GCA.md)
without them: the EM algorithm here is generally far slower than its
average information REML, and the default maxIter is typically too small
for convergence. When the algorithm fails to converge a warning is
displayed and the last iteration is returned.

### Using the solution

The solution can be applied with
[`setEBV`](https://gaynorr.github.io/AlphaSimR/reference/setEBV.md):
`value="female"` or `value="male"` gives parental predictions, while
`value="gv"` predicts total hybrid genetic value. These model
predictions obviously differ from the observed cross means returned by
[`calcGCA`](https://gaynorr.github.io/AlphaSimR/reference/calcGCA.md).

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
[doi:10.1093/biomet/58.3.545](https://doi.org/10.1093/biomet/58.3.545) .

## Examples

``` r
#Create founder haplotypes
founderPop = quickHaplo(nInd=10, nChr=1, segSites=20)

#Set simulation parameters
SP = SimParam$new(founderPop)
SP$addTraitA(10)
SP$setVarE(h2=0.5)
SP$addSnpChip(10)

#Create population
pop = newPop(founderPop, simParam=SP)

#Run GS model, then refit with its variance components held fixed,
#which replaces RRBLUP_GCA2 with useEM=FALSE
ans = RRBLUP_GCA(pop, simParam=SP)
ans = RRBLUP_GCA(pop, varComp=ans, estVarComp=FALSE, simParam=SP)
pop = setEBV(pop, ans, simParam=SP)

#Evaluate accuracy
cor(gv(pop), ebv(pop))
#>        est_GV_Trait1
#> Trait1     0.6863608
```
