# RR-BLUP SCA Model

An extension of
[`RRBLUP_GCA`](https://gaynorr.github.io/AlphaSimR/reference/RRBLUP_GCA.md)
that adds dominance effects. One trait is fitted with a single trait
model and several traits with a multiple trait model; see details for
both. Only diploids are supported. Note that we have not seen any
consistent benefit of this model over
[`RRBLUP_GCA`](https://gaynorr.github.io/AlphaSimR/reference/RRBLUP_GCA.md).

## Usage

``` r
RRBLUP_SCA(
  pop,
  traits = 1,
  use = "pheno",
  snpChip = 1,
  useQtl = FALSE,
  maxIter = NULL,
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
  names, or a function of the traits returning a single value. Several
  traits are fitted together as a multiple trait model, which needs
  every trait recorded on every individual. See details.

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
  iterations of each conjugate gradient solve, and NULL gives 1000.
  Otherwise it limits the iterations of the REML fit, and NULL gives
  100.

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
  preconditioned conjugate gradient, which needs far less memory and is
  faster for most training populations, and estimates the variance
  components by REML with Monte Carlo traces. "direct" fits it directly,
  on the variance matrix of the records or Henderson's mixed model
  equations, gives the exact REML estimates, is the more accurate on a
  few thousand records or fewer, and is the faster with few markers and
  many records. See details.

- Vu:

  the variances of the marker effects, one per random term. For one
  trait, a vector, and for several traits, a list of covariance matrices
  among the traits, one per term, or the block diagonal matrix held in
  the Vu slot of a fit. Supplied with Ve, it is the value REML starts
  from, or with estVarComp FALSE the value held fixed. If value is NULL,
  REML uses its own starting values. See details.

- Ve:

  the error variance, or for several traits the covariance matrix of the
  errors among traits, which must be positive definite. It is supplied
  together with Vu; see Vu.

- varComp:

  an earlier fit of this model, from which Vu and Ve are taken in place
  of supplying them. Not used together with Vu and Ve. The fit must be
  of this model or of its counterpart ending in 2, to the same number of
  traits, on the same markers. See Vu, estVarComp and the genomic
  selection vignette.

- estVarComp:

  should the variance components be estimated by REML? TRUE, the
  default, estimates them, starting from Vu and Ve, or varComp, when
  they are supplied. FALSE holds the supplied values fixed and solves
  only for the marker effects, so they must be supplied. See details.

## Details

### The model

The model is \$\$y = X\beta + hb + M_fu_f + M_mu_m + M_du_d + e,\$\$
where y holds the records, X is the design matrix of the fixed effects,
formed from the levels of the population's fixEff slot, \\M_f\\ and
\\M_m\\ hold the marker dosages an individual inherited from its female
and male parents, \\M_d\\ holds the dominance codings, \\u_f\\, \\u_m\\
and \\u_d\\ are their effects, and e the errors. h is each individual's
sum of dominance codings, and its fixed regression b captures
directional dominance, as in
[`RRBLUP_D`](https://gaynorr.github.io/AlphaSimR/reference/RRBLUP_D.md).
The dominance effects allow cross-specific deviations from the parents'
GCA (Massman et al. 2013) . The marker effects are the BLUPs (Henderson
1975) given variance components estimated by REML (Patterson and
Thompson 1971) .

### One trait

When traits gives a single trait, or is a function returning a single
value, \\u_f \sim N(0, I\sigma^2_f)\\, \\u_m \sim N(0, I\sigma^2_m)\\,
\\u_d \sim N(0, I\sigma^2_d)\\ and \\e \sim N(0, I\sigma^2_e)\\. The
four variances are estimated by average information REML (Gilmour et al.
1995; Johnson and Thompson 1995) , with EM-REML steps taken where an
average information step fails to increase the likelihood, for at most
maxIter iterations. The model is fitted in whichever of two equivalent
forms is cheaper: on the variance matrix of the records when there are
fewer records than marker effects, and on Henderson's mixed model
equations otherwise.

### Several traits

When traits gives more than one trait, the traits are fitted together as
a multiple trait model, which needs every trait recorded on every
individual. The female, male and dominance effects of each marker and
the errors of each record each have an unstructured covariance matrix
among the traits. These are estimated by REML, with Newton steps using
the average information matrix (Gilmour et al. 1995) and an EM step in
place of any Newton step that fails, for at most maxIter iterations. The
Vu slot of the result holds the covariance matrices of the marker
effects as a block diagonal matrix, with rows and columns named
"female:trait", "male:trait" and "d:trait".

### Using the solution

The solution can be applied with
[`setEBV`](https://gaynorr.github.io/AlphaSimR/reference/setEBV.md):
`value="female"` or `value="male"` gives parental predictions, while
`value="gv"` predicts total hybrid genetic value. These model
predictions obviously differ from the observed cross means returned by
[`calcGCA`](https://gaynorr.github.io/AlphaSimR/reference/calcGCA.md).
The dominance effects contribute to the predicted genetic value, but
SCA's are not returned.

### Conjugate gradient

With solver "cg", the default, the model is fitted fast and in little
memory, also on training populations too large to fit directly. The
mixed model equations of every random term and trait are solved together
by preconditioned conjugate gradient, iterating over the genotypes
rather than over a stored coefficient matrix (Strandén and Lidauer 1999)
, so memory use stays close to the size of the genotypes. The
preconditioner scales each term and trait and deflates the largest
eigenvalues of the equations, as
[`RRBLUP`](https://gaynorr.github.io/AlphaSimR/reference/RRBLUP.md) does
with solver "cg", with the eigenvectors estimated from the codes of
every term on a subset of the records. Given the variance components,
the result is the BLUP of the same model that is fitted when solver is
"direct".

The variance components are estimated by average information REML on
every record, with every solve done by conjugate gradient, unless they
are held fixed with estVarComp FALSE; supplied Vu and Ve otherwise only
start the REML. REML needs traces of the inverse of the mixed model
equations, which conjugate gradient does not give, so they are estimated
by Monte Carlo: five sets of records of every trait are simulated from
the model, drawn once per fit, and solved for along with the records at
every iteration. The simulated records are drawn from the simulation's
random numbers, so a fit is repeated exactly by `set.seed`, whatever
nThreads is. For several traits, each covariance matrix is kept positive
semidefinite, so a genetic correlation of one, or a term with no
variance, is reached without leaving the parameter space. The estimates
carry the Monte Carlo error of five samples, and so differ a little from
those of the direct fit, but the predictions barely do. Fitting each of
the three multikernel models to one, two and three traits on 2,000 to
50,000 individuals with 500 to 4,000 markers, the estimated breeding
values correlated with those of the direct fit above 0.997, and above
0.9996 from 8,000 individuals, and their accuracy differed from that of
the direct fit by at most 0.01. The error is largest on small training
populations, and larger still with little genetic variance, so on a few
thousand records or fewer solver "direct" is the better choice, being
more accurate there as well as quick: the lowest correlation, 0.997, was
at 2,000 records. Direct TRUE is also the faster of the two when the
records far outnumber the marker effects: with 500 markers and 50,000
records, by up to six times.

### Starting from an earlier fit

A model refitted to a population much like the one it was last fitted
to, such as the next cycle of a breeding program, can be given the
earlier fit as varComp, or its Vu and Ve. With estVarComp TRUE, the
default, REML starts from those values instead of its own, for one trait
or several and by either route, and reaches the same estimates, to
within the tolerance of its test of convergence. A variance of zero, or
for several traits a singular matrix, is first raised a little, so that
REML can move off it. Refitted to 8,000 records and 4,000 markers from a
fit to the 4,000 of the cycle before, the conjugate gradient fits of
RRBLUP_D, RRBLUP_GCA and RRBLUP_SCA took 2 or 3 REML iterations instead
of 4 to 6, and 25 to 50 percent less time, for one trait and two, with
the same accuracy. The direct fit of one trait took 24 percent less
time, and of two traits the same time, because most of it goes on
decompositions that do not depend on where REML starts.

With estVarComp FALSE the values are held fixed, and only the marker
effects are solved for. With solver "cg" the solve is by conjugate
gradient, for any number of traits. With solver "direct" the mixed model
equations of one trait are solved directly, on whichever of the markers
and the records is cheaper, with Vu holding one variance per term. A
variance of zero, as REML often estimates for a dominance term, leaves
its term out. This takes the place of
[`RRBLUP_SCA2`](https://gaynorr.github.io/AlphaSimR/reference/RRBLUP_SCA2.md)
with useEM FALSE, which is deprecated, and Vu is its VuF, VuM and VuD in
that order.

## References

Gilmour AR, Thompson R, Cullis BR (1995). “Average Information REML: An
Efficient Algorithm for Variance Parameter Estimation in Linear Mixed
Models.” *Biometrics*, **51**(4), 1440–1450.
[doi:10.2307/2533274](https://doi.org/10.2307/2533274) .  
  
Henderson CR (1975). “Best linear unbiased estimation and prediction
under a selection model.” *Biometrics*, **31**(2), 423–447.
[doi:10.2307/2529430](https://doi.org/10.2307/2529430) .  
  
Johnson DL, Thompson R (1995). “Restricted maximum likelihood estimation
of variance components for univariate animal models using sparse matrix
techniques and average information.” *Journal of Dairy Science*,
**78**(2), 449–456.
[doi:10.3168/jds.S0022-0302(95)76654-1](https://doi.org/10.3168/jds.S0022-0302%2895%2976654-1)
.  
  
Massman JM, Gordillo A, Lorenzana RE, Bernardo R (2013). “Genomewide
Predictions from Maize Single-Cross Data.” *Theoretical and Applied
Genetics*, **126**(1), 13–22.
[doi:10.1007/s00122-012-1955-y](https://doi.org/10.1007/s00122-012-1955-y)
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

## Examples

``` r
#Create founder haplotypes
founderPop = quickHaplo(nInd=100, nChr=1, segSites=20)

#Set simulation parameters
SP = SimParam$new(founderPop)
SP$addTraitA(10)
SP$setVarE(h2=0.5)
SP$addSnpChip(10)

#Create population
pop = newPop(founderPop, simParam=SP)

#Run GS model and set EBV
ans = RRBLUP_SCA(pop, simParam=SP)
pop = setEBV(pop, ans, simParam=SP)

#Evaluate accuracy
cor(gv(pop), ebv(pop))
#>        est_GV_Trait1
#> Trait1     0.3559247

#Run GS model directly
ans = RRBLUP_SCA(pop, solver="direct", simParam=SP)
```
