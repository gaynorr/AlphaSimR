# RR-BLUP Model 2

This function is deprecated. Use
[`RRBLUP`](https://gaynorr.github.io/AlphaSimR/reference/RRBLUP.md),
which takes known variance components as Vu and Ve or as an earlier fit
in varComp.

Fits the single trait model of
[`RRBLUP`](https://gaynorr.github.io/AlphaSimR/reference/RRBLUP.md) with
variance components estimated by the EM algorithm, or taken as given.
See details.

## Usage

``` r
RRBLUP2(
  pop,
  traits = 1,
  use = "pheno",
  snpChip = 1,
  useQtl = FALSE,
  maxIter = 10,
  Vu = NULL,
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
  of the traits returning a single value. Unlike
  [`RRBLUP`](https://gaynorr.github.io/AlphaSimR/reference/RRBLUP.md),
  only univariate models are supported.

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

  maximum number of iterations.

- Vu:

  marker effect variance. If value is NULL, a reasonable starting point
  is chosen automatically.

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

The model is the single trait ridge regression model of Whittaker et al.
(2000) , applied to genome-wide markers by Meuwissen et al. (2001) ,
\$\$y = X\beta + Mu + e,\$\$ where y holds the records, X is the design
matrix of the fixed effects, formed from the levels of the population's
fixEff slot, M holds the marker dosages, \\u \sim N(0, I\sigma^2_u)\\
the marker effects and \\e \sim N(0, I\sigma^2_e)\\ the errors. The
marker effects are the BLUPs (Henderson 1975) given the variance
components. When useEM is TRUE, the variance components are estimated by
EM-REML (Dempster et al. 1977; Patterson and Thompson 1971) , starting
from Vu and Ve and iterating until the change is below tol or maxIter is
reached. When useEM is FALSE, Vu and Ve are taken as the true values.
Only one trait can be modeled.

### Replacing it

RRBLUP2 was for retraining a model cheaply when the variance components
are already known.
[`RRBLUP`](https://gaynorr.github.io/AlphaSimR/reference/RRBLUP.md) now
does the same: called with Vu and Ve, or with an earlier fit as varComp,
estVarComp FALSE and solver "direct", it solves the mixed model
equations directly and gives the same result, to rounding, as RRBLUP2
with useEM FALSE. With solver "cg" it does so for several traits as
well.

When the variance components are unknown, use
[`RRBLUP`](https://gaynorr.github.io/AlphaSimR/reference/RRBLUP.md)
without them. RRBLUP2 estimates them with the EM algorithm, which is
generally far slower than the spectral REML approach of
[`RRBLUP`](https://gaynorr.github.io/AlphaSimR/reference/RRBLUP.md), and
its default maxIter is typically too small for convergence. When the
algorithm fails to converge a warning is displayed and the last
iteration is returned.

### How the model is solved

There are two ways to solve this model with the variance components
fixed, and RRBLUP2, like
[`RRBLUP`](https://gaynorr.github.io/AlphaSimR/reference/RRBLUP.md)
given Vu and Ve, uses whichever is cheaper.

Henderson's mixed model equations work with a square matrix whose
dimensions are the number of fixed effects plus the number of markers.
Written on the records instead, the model works with a square matrix
whose dimensions are the number of records, which is the same shape the
EMMA approach of
[`RRBLUP`](https://gaynorr.github.io/AlphaSimR/reference/RRBLUP.md)
works with. The two give the same answer. The cost of each is the cost
of the other with the number of records and the number of markers
exchanged, so the smaller of those two numbers names the cheaper method,
and the crossover sits where they are equal. Memory crosses over at the
same place.

Estimating variance components needs a quantity that only Henderson's
equations supply, so useEM = TRUE always uses the marker side, and there
the old advice holds: it works best when the markers do not greatly
outnumber the records. With useEM = FALSE the choice is free and the
cheaper method is taken, so more markers than records is no longer a
problem.
[`RRBLUPMemUse`](https://gaynorr.github.io/AlphaSimR/reference/RRBLUPMemUse.md)
takes a useEM argument for this reason and will tell you what either
choice costs.

## References

Dempster AP, Laird NM, Rubin DB (1977). “Maximum Likelihood from
Incomplete Data via the EM Algorithm.” *Journal of the Royal Statistical
Society: Series B (Methodological)*, **39**(1), 1–38.
[doi:10.1111/j.2517-6161.1977.tb01600.x](https://doi.org/10.1111/j.2517-6161.1977.tb01600.x)
.  
  
Henderson CR (1975). “Best linear unbiased estimation and prediction
under a selection model.” *Biometrics*, **31**(2), 423–447.
[doi:10.2307/2529430](https://doi.org/10.2307/2529430) .  
  
Meuwissen THE, Hayes BJ, Goddard ME (2001). “Prediction of Total Genetic
Value Using Genome-Wide Dense Marker Maps.” *Genetics*, **157**(4),
1819–1829.
[doi:10.1093/genetics/157.4.1819](https://doi.org/10.1093/genetics/157.4.1819)
.  
  
Patterson HD, Thompson R (1971). “Recovery of inter-block information
when block sizes are unequal.” *Biometrika*, **58**(3), 545–554.
[doi:10.1093/biomet/58.3.545](https://doi.org/10.1093/biomet/58.3.545)
.  
  
Whittaker JC, Thompson R, Denham MC (2000). “Marker-assisted selection
using ridge regression.” *Genetical Research*, **75**(2), 249–252.
[doi:10.1017/S0016672399004462](https://doi.org/10.1017/S0016672399004462)
.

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
#which replaces RRBLUP2 with useEM=FALSE
ans = RRBLUP(pop, simParam=SP)
ans = RRBLUP(pop, Vu=ans@Vu, Ve=ans@Ve, estVarComp=FALSE, simParam=SP)
pop = setEBV(pop, ans, simParam=SP)

#Evaluate accuracy
cor(gv(pop), ebv(pop))
#>        est_GV_Trait1
#> Trait1     0.8604671
```
