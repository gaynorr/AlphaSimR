# RR-BLUP Model

Fits an additive ridge regression BLUP (RR-BLUP) model for genomic
prediction. One trait is fitted with a single trait model and several
traits with a multiple trait model; see details for both.

## Usage

``` r
RRBLUP(
  pop,
  traits = 1,
  use = "pheno",
  snpChip = 1,
  useQtl = FALSE,
  maxIter = 1000L,
  simParam = NULL,
  nThreads = NULL,
  ...,
  solver = c("cg", "direct"),
  Vu = NULL,
  Ve = NULL,
  varComp = NULL,
  estVarComp = TRUE
)
```

## Arguments

- pop:

  a
  [`Pop-class`](https://gaynorr.github.io/AlphaSimR/reference/Pop-class.md)
  to serve as the training population

- traits:

  an integer indicating the trait or traits to model, a vector of trait
  names, or a function of the traits returning a single value. More than
  one trait gives a multiple trait model. See details.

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

  maximum number of iterations. With solver "cg", it limits the
  iterations of the conjugate gradient solver. Otherwise it is only used
  when the number of traits is greater than 1, and limits the iterations
  of the REML fit of the multiple trait model.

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

- solver:

  how the model is solved. The default, "cg", solves it by
  preconditioned conjugate gradient, which needs far less memory, and
  estimates the variance components by REML with Monte Carlo traces.
  "direct" fits it directly, from an eigendecomposition of the markers
  or the records, gives the exact REML estimates, and is the faster when
  the records far outnumber the markers. See details.

- Vu:

  marker effect variance, or for several traits the covariance matrix of
  the marker effects among traits. Supplied with Ve, it is the value
  REML starts from, or with estVarComp FALSE the value held fixed. If
  value is NULL, REML uses its own starting values. See details.

- Ve:

  error variance, or for several traits the covariance matrix of the
  errors among traits, which must be positive definite. It is supplied
  together with Vu; see Vu.

- varComp:

  an earlier fit of this model, from which Vu and Ve are taken in place
  of supplying them. Not used together with Vu and Ve. The fit must be
  of RRBLUP or RRBLUP2, to the same number of traits, on the same
  markers. See Vu, estVarComp and the genomic selection vignette.

- estVarComp:

  should the variance components be estimated by REML? TRUE, the
  default, estimates them, starting from Vu and Ve, or varComp, when
  they are supplied. FALSE holds the supplied values fixed and solves
  only for the marker effects, so they must be supplied. See details.

## Details

### The model

The model is the ridge regression model of Whittaker et al. (2000) ,
applied to genome-wide markers by Meuwissen et al. (2001) , \$\$y =
X\beta + Mu + e,\$\$ where y holds the records, X is the design matrix
of the fixed effects, formed from the levels of the population's fixEff
slot, M holds the marker dosages, u the marker effects and e the errors.
The marker effects are the BLUPs (Henderson 1975) given variance
components estimated by REML (Patterson and Thompson 1971) . The
estimated breeding values and genetic values use the same marker effects
and differ only in their intercepts.

### One trait

When traits gives a single trait, or is a function returning a single
value, \\u \sim N(0, I\sigma^2_u)\\ and \\e \sim N(0, I\sigma^2_e)\\.
With solver "direct", REML is reduced to a one dimensional search over
the ratio of the two variances using the spectral approach of FaST-LMM
(Lippert et al. 2011) . One eigendecomposition, of whichever of the
marker and record cross products is smaller, supplies the likelihood,
the fixed effects and the marker effects, so the model is fitted without
iteration and maxIter is not used. With solver "cg" it is fitted as
described under conjugate gradient below.

### Several traits

When traits gives more than one trait, the traits are fitted together as
a multiple trait model. The effects of each marker on the traits have an
unstructured covariance matrix \\V_u\\, the errors of each record have
an unstructured covariance matrix \\V_e\\, and markers and records are
independent of each other. With solver "direct", these matrices are
estimated by REML using the algorithm of Zhou and Stephens (2014) ,
which rotates the records by an eigendecomposition of the markers and
the traits by a transformation that diagonalizes \\V_u\\ and \\V_e\\
together, so that each evaluation of the likelihood costs time linear in
the number of records. Starting values come from single trait fits, and
the estimates are refined by EM steps followed by Newton steps using the
average information matrix (Gilmour et al. 1995) , for at most maxIter
iterations. The Vu and Ve slots of the result hold the two covariance
matrices.

### Conjugate gradient

With solver "cg", the default, the model is fitted fast and in little
memory, also on training populations too large to fit directly. It fits
the same model as solver "direct" does. The mixed model equations are
then solved by preconditioned conjugate gradient, iterating over the
genotypes rather than over a stored coefficient matrix (Strandén and
Lidauer 1999) . Neither the coefficient matrix nor a numeric copy of the
genotypes is formed, so memory use stays close to the size of the
genotypes, and the iteration is shared across nThreads.

The preconditioner deflates the largest eigenvalues of the equations,
without first scaling them by their diagonal, which took more iterations
than no scaling at all on breeding populations. Relationships between
individuals, above all the family structure of a breeding program, give
the equations a few hundred to a few thousand eigenvalues far above the
rest, and those set how many iterations conjugate gradient takes, as
found for single-step SNP-BLUP (Vandenplas et al. 2018) . Their
eigenvectors are estimated from the genotypes of a subset of the
records, evenly spaced through the population so that no random numbers
are drawn, and the preconditioner moves the eigenvalues down to the
level of the rest. This is the preconditioner of Frangella et al. (2023)
, which estimates the eigenvectors from a random sketch instead. It
changes how quickly the iteration converges, not the solution it
converges to.

For several traits, every trait must be recorded on every individual,
and the effects of every trait are solved for together as one system.

The model is fitted as
[`RRBLUP_D`](https://gaynorr.github.io/AlphaSimR/reference/RRBLUP_D.md)
fits its own with solver "cg", with a single additive term. Unless they
are held fixed, the variance components are estimated by average
information REML on every record, with every solve done by conjugate
gradient. The traces REML needs are estimated by Monte Carlo from five
sets of records simulated from the model, drawn once per fit from the
simulation's random numbers, so a fit is repeated exactly by `set.seed`,
whatever nThreads is. The estimates carry the Monte Carlo error of five
samples, but the predictions barely do: on 5,000 to 50,000 records with
4,000 markers, and 5,000 with 20,000, the estimated breeding values
correlated with those of the direct fit above 0.99999. Solver "direct"
is the faster when the records far outnumber the markers, as they do
with 4,000 markers and 50,000 records, where it took 9 seconds and
solver "cg" 14, but its memory grows with the square of the smaller of
the two.

The variance components can instead be estimated on a subset of the
records, which costs less time on a large training population: fit the
model to the subset, and then to every record with that fit as varComp
and estVarComp FALSE.

### Starting from an earlier fit

A model refitted to a population much like the one it was last fitted
to, such as the next cycle of a breeding program, can be given the
earlier fit as varComp, or its Vu and Ve. With estVarComp TRUE, the
default, REML starts from those values instead of its own, and reaches
the same estimates. With solver "direct" the REML of one trait searches
over the ratio of the two variances and takes no starting value, so
there the values are not used for one trait.

With estVarComp FALSE the values are held fixed, and only the marker
effects are solved for. With solver "cg" the solve is by conjugate
gradient, for any number of traits. With solver "direct" the mixed model
equations of one trait are solved directly, written on whichever of the
markers and the records is the smaller, so the result is exact rather
than to the tolerance of an iterative solver. This takes the place of
[`RRBLUP2`](https://gaynorr.github.io/AlphaSimR/reference/RRBLUP2.md)
with useEM FALSE, which is deprecated.

## References

Frangella Z, Tropp JA, Udell M (2023). “Randomized Nyström
preconditioning.” *SIAM Journal on Matrix Analysis and Applications*,
**44**(2), 718–752.
[doi:10.1137/21M1466244](https://doi.org/10.1137/21M1466244) .  
  
Gilmour AR, Thompson R, Cullis BR (1995). “Average Information REML: An
Efficient Algorithm for Variance Parameter Estimation in Linear Mixed
Models.” *Biometrics*, **51**(4), 1440–1450.
[doi:10.2307/2533274](https://doi.org/10.2307/2533274) .  
  
Henderson CR (1975). “Best linear unbiased estimation and prediction
under a selection model.” *Biometrics*, **31**(2), 423–447.
[doi:10.2307/2529430](https://doi.org/10.2307/2529430) .  
  
Lippert C, Listgarten J, Liu Y, Kadie CM, Davidson RI, Heckerman D
(2011). “FaST linear mixed models for genome-wide association studies.”
*Nature Methods*, **8**(10), 833–835.
[doi:10.1038/nmeth.1681](https://doi.org/10.1038/nmeth.1681) .  
  
Meuwissen THE, Hayes BJ, Goddard ME (2001). “Prediction of Total Genetic
Value Using Genome-Wide Dense Marker Maps.” *Genetics*, **157**(4),
1819–1829.
[doi:10.1093/genetics/157.4.1819](https://doi.org/10.1093/genetics/157.4.1819)
.  
  
Patterson HD, Thompson R (1971). “Recovery of inter-block information
when block sizes are unequal.” *Biometrika*, **58**(3), 545–554.
[doi:10.1093/biomet/58.3.545](https://doi.org/10.1093/biomet/58.3.545)
.  
  
Strandén I, Lidauer M (1999). “Solving large mixed linear models using
preconditioned conjugate gradient iteration.” *Journal of Dairy
Science*, **82**(12), 2779–2787.
[doi:10.3168/jds.S0022-0302(99)75535-9](https://doi.org/10.3168/jds.S0022-0302%2899%2975535-9)
.  
  
Vandenplas J, Eding H, Calus MPL, Vuik C (2018). “Deflated
preconditioned conjugate gradient method for solving single-step BLUP
models efficiently.” *Genetics Selection Evolution*, **50**, 51.
[doi:10.1186/s12711-018-0429-3](https://doi.org/10.1186/s12711-018-0429-3)
.  
  
Whittaker JC, Thompson R, Denham MC (2000). “Marker-assisted selection
using ridge regression.” *Genetical Research*, **75**(2), 249–252.
[doi:10.1017/S0016672399004462](https://doi.org/10.1017/S0016672399004462)
.  
  
Zhou X, Stephens M (2014). “Efficient multivariate linear mixed model
algorithms for genome-wide association studies.” *Nature Methods*,
**11**(4), 407–409.
[doi:10.1038/nmeth.2848](https://doi.org/10.1038/nmeth.2848) .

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

#Run GS model and set EBV
ans = RRBLUP(pop, simParam=SP)
pop = setEBV(pop, ans, simParam=SP)

#Evaluate accuracy
cor(gv(pop), ebv(pop))
#>        est_GV_Trait1
#> Trait1      0.754643

#Run GS model directly
ans = RRBLUP(pop, solver="direct", simParam=SP)

#Refit by conjugate gradient with the variance components of that fit
#held fixed
ans = RRBLUP(pop, varComp=ans, estVarComp=FALSE, simParam=SP)

#Refit directly with the same variance components held fixed
ans = RRBLUP(pop, solver="direct", varComp=ans, estVarComp=FALSE,
             simParam=SP)
```
