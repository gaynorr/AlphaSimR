# Calculate quantitative genetic quantities

Calculates quantitative genetic quantities and their variances for an
object of
[`Pop-class`](https://gaynorr.github.io/AlphaSimR/reference/Pop-class.md)

## Usage

``` r
genParam(pop, simParam = NULL, nThreads = NULL)
```

## Arguments

- pop:

  an object of
  [`Pop-class`](https://gaynorr.github.io/AlphaSimR/reference/Pop-class.md)

- simParam:

  an object of class
  [`SimParam`](https://gaynorr.github.io/AlphaSimR/reference/SimParam.md).
  If `NULL`, the function uses the object named `SP` from the global
  environment.

- nThreads:

  number of threads to use if OpenMP is available. If `NULL`, the number
  is obtained from `simParam$nThreads`.

## Value

- varG:

  an nTraits by nTraits matrix of total genetic variances and
  covariances between traits

- varA:

  an nTraits by nTraits matrix of additive genetic variances and
  covariances between traits

- varD:

  an nTraits by nTraits matrix of dominance genetic variances and
  covariances between traits

- varAA:

  an nTraits by nTraits matrix of additive-by-additive epistatic genetic
  variances and covariances between traits

- varN:

  an nTraits by nTraits matrix of non-additive genetic variances and
  covariances between traits

- genicVarG:

  an nTraits vector of total genic variances

- genicVarA:

  an nTraits vector of additive genic variances

- genicVarD:

  an nTraits vector of dominance genic variances

- genicVarAA:

  an nTraits vector of additive-by-additive epistatic genic variances

- genicVarN:

  an nTraits vector of non-additive genic variances

- covG_HW:

  an nTraits vector of adjustments to total genic variances due to
  departures from Hardy-Weinberg genotype frequencies

- covA_HW:

  an nTraits vector of adjustments to additive genic variances due to
  departures from Hardy-Weinberg genotype frequencies

- covD_HW:

  an nTraits vector of adjustments to dominance genic variances due to
  departures from Hardy-Weinberg genotype frequencies

- covAA_HW:

  an nTraits vector of adjustments to additive-by-additive epistatic
  genic variances due to departures from Hardy-Weinberg genotype
  frequencies

- covN_HW:

  an nTraits vector of adjustments to non-additive genic variances due
  to departures from Hardy-Weinberg genotype frequencies

- covG_L:

  an nTraits vector of contributions to total genetic variances due to
  linkage disequilibrium

- covA_L:

  an nTraits vector of contributions to additive genetic variances due
  to linkage disequilibrium

- covD_L:

  an nTraits vector of contributions to dominance genetic variances due
  to linkage disequilibrium

- covAA_L:

  an nTraits vector of contributions to additive-by-additive epistatic
  genetic variances due to linkage disequilibrium

- covN_L:

  an nTraits vector of contributions to non-additive genetic variances
  due to linkage disequilibrium

- covAD_L:

  an nTraits vector of within-trait covariances between breeding values
  and dominance deviations

- covAAA_L:

  an nTraits vector of within-trait covariances between breeding values
  and additive-by-additive epistatic deviations

- covDAA_L:

  an nTraits vector of within-trait covariances between dominance
  deviations and additive-by-additive epistatic deviations

- covAN_L:

  an nTraits vector of within-trait covariances between breeding values
  and non-additive deviations

- genicCovG:

  an nTraits by nTraits matrix of total genic variances and covariances
  between traits

- genicCovA:

  an nTraits by nTraits matrix of additive genic variances and
  covariances between traits

- genicCovD:

  an nTraits by nTraits matrix of dominance genic variances and
  covariances between traits

- genicCovAA:

  an nTraits by nTraits matrix of additive-by-additive epistatic genic
  variances and covariances between traits

- genicCovN:

  an nTraits by nTraits matrix of non-additive genic variances and
  covariances between traits

- covG_HWMat:

  an nTraits by nTraits matrix of adjustments to total genic variances
  and covariances due to departures from Hardy-Weinberg genotype
  frequencies

- covA_HWMat:

  as `covG_HWMat`, for additive genic variances and covariances

- covD_HWMat:

  as `covG_HWMat`, for dominance genic variances and covariances

- covAA_HWMat:

  as `covG_HWMat`, for additive-by-additive epistatic genic variances
  and covariances

- covN_HWMat:

  as `covG_HWMat`, for non-additive genic variances and covariances

- covG_LMat:

  an nTraits by nTraits matrix of contributions to total genetic
  variances and covariances due to linkage disequilibrium

- covA_LMat:

  as `covG_LMat`, for additive genetic variances and covariances

- covD_LMat:

  as `covG_LMat`, for dominance genetic variances and covariances

- covAA_LMat:

  as `covG_LMat`, for additive-by-additive epistatic genetic variances
  and covariances

- covN_LMat:

  as `covG_LMat`, for non-additive genetic variances and covariances

- gv:

  a matrix of genetic values with dimensions nInd by nTraits

- mu:

  an nTraits vector of population mean of genetic values \\\bar{G}\\
  (breeding value parameterization)

- mu_HW:

  an nTraits vector of genetic value means expected under Hardy-Weinberg
  and linkage equilibrium at the observed allele frequencies

- mu_LE:

  an nTraits vector of genetic value means expected under linkage
  equilibrium at the observed genotype frequencies of each locus

- bv:

  an nInd by nTraits matrix of breeding values (breeding value
  parameterization)

- dd:

  an nInd by nTraits matrix of dominance deviations (breeding value
  parameterization)

- aa:

  an nInd by nTraits matrix of additive-by-additive epistatic deviations
  (breeding value parameterization)

- nd:

  an nInd by nTraits matrix of non-additive deviations (breeding value
  parameterization)

- gv_mu:

  an nTraits vector of trait intercepts \\\mu_0\\ (genotypic
  parameterization)

- gv_a:

  an nInd by nTraits matrix of additive genotypic effect contributions
  to genetic values (genotypic parameterization)

- gv_d:

  an nInd by nTraits matrix of dominance genotypic effect contributions
  to genetic values (genotypic parameterization)

- gv_aa:

  an nInd by nTraits matrix of additive-by-additive epistatic genotypic
  effect contributions to genetic values (genotypic parameterization)

- gv_n:

  an nInd by nTraits matrix of non-additive genotypic effects
  contributions to genetic values (genotypic parameterization)

- alpha:

  a list of average effects of allele substitution calculated using the
  observed genotype frequencies of each locus, with the loci treated as
  independent, with length nTraits

- alpha_HW:

  a list of average effects of allele substitution calculated using
  Hardy-Weinberg genotype frequencies at the observed allele
  frequencies, with length nTraits

## Details

See
[`vignette("traits", package = "AlphaSimR")`](https://gaynorr.github.io/AlphaSimR/articles/traits.md)
and the [Quantitative Genetics
article](https://gaynorr.github.io/AlphaSimR/articles/QuanGen.html) for
background theory on trait and quantitative genetics implementation in
AlphaSimR. The text below is a very short summary of the theory.

In quantitative genetics and AlphaSimR we use different
parameterizations of genetic values. While these are equivalent in the
sense that they all parameterize the variation of genetic values, the
terms within each parameterization can have different meanings.

To generate trait genetic values, AlphaSimR uses a trait model with the
genotypic parameterization of genetic values into the trait intercept
(`gv_mu`; fixed for a given trait definition) and contributions from
additive (`gv_a`), dominance (`gv_d`), and additive-by-additive
epistatic (`gv_aa`) genotypic effects. For trait `t`,
`gv[, t] = gv_mu[t] + gv_a[, t] + gv_d[, t] + gv_aa[, t] = gv_mu[t] + gv_a[, t] + gv_n[, t]`.
Here, `gv_n = gv_d + gv_aa`. These contributions need not have the
population mean of zero. The intercept is calibrated to achieve the
requested founder mean and need not equal the population mean genetic
value. This genotypic parameterization is also called the "functional"
or "biological" model, though it is a simplified representation of the
underlying trait biology.

To generate classic quantitative genetic quantities, AlphaSimR uses the
breeding value parameterization of genetic values into the population
mean genetic value (`mu`; variable), breeding value (`bv`), dominance
deviation (`dd`), and additive-by-additive epistatic deviation (`aa`).
For trait `t`,
`gv[, t] = mu[t] + bv[, t] + dd[, t] + aa[, t] = mu[t] + bv[, t] + nd[, t]`.
Here, `nd = dd + aa`. The breeding values and all deviations have mean
zero in `pop`. The reference quantities are calculated from `pop`, so
the same individual can have different breeding values and deviations
when evaluated in different populations. This breeding value
parameterization is also called the "statistical" model because it
depends on statistical decomposition of genetic values.

Breeding values and deviations are defined in a reference population of
infinite size that has the observed genotype frequencies at each locus,
with the genotypes at different loci independent. A locus's average
effect is the regression of its genetic value on its own dosage under
its own genotype frequencies, and the epistatic value of a pair of loci
is averaged over each partner's genotype frequencies. These are the
least squares effects of the reference population at any ploidy and any
level of inbreeding, and in it the breeding values, dominance deviations
and epistatic deviations are uncorrelated. Variances are then taken over
the individuals in `pop`, so linkage disequilibrium between loci,
including between the two loci of an epistatic pair, appears in the
variances and covariances rather than in the effects (Wang and Zeng
2006) .

The breeding values are therefore not always the least squares fit of
genetic values to all dosages in `pop` itself. For a diploid trait
without epistasis they are, even with linkage disequilibrium, when
genotypes arise from random union of gametes, and when only two
genotypes segregate at each locus, as in a backcross. They are not when
dominance, linkage disequilibrium and departures from Hardy-Weinberg
proportions occur together, as after selfing a segregating population:
breeding values and dominance deviations are then correlated in `pop`,
which `covAD_L` reports, and `varA` can be above or below the additive
variance of a joint fit. The difference is usually small, and the
Quantitative Genetics article demonstrates it. With epistasis, linkage
disequilibrium within a pair likewise leaves variance in the epistatic
deviations, and in `covAAA_L` and `covDAA_L`, that a joint fit to the
pair's two dosages would call additive or dominance. A least squares
decomposition of `pop` itself needs a multilocus regression
(Álvarez-Castro and Crujeiras 2019) , and single locus effects lose some
properties of breeding values away from Hardy-Weinberg and linkage
equilibrium (Vitezica et al. 2017; Wang et al. 1998) . A joint fit is
not used, because it is only meaningful with many more individuals than
loci: with at least as many segregating loci as individuals it generally
reproduces the genetic values exactly. For polyploids, whether the
per-locus and joint fits agree under random mating has not been
established.

Note, the output `gv_mu` is the trait intercept \\\mu_0\\, whereas `mu`
is the population mean of genetic value \\\bar{G}\\. Despite its name,
`gv_mu` is not the mean of `gv`. For the returned quantities, the
following identity holds `mu = gv_mu + colMeans(gv_a + gv_d + gv_aa)`.
After scaling the genotypic effects, the trait intercept is chosen as
the requested founder mean minus the mean contribution of the genotypic
effects in the founder population. With the trait definition held fixed,
the intercept remains constant while the population mean can change.

The population mean is split in the same way as the variances. `mu_HW`
is the mean under Hardy-Weinberg and linkage equilibrium at the observed
allele frequencies, `mu_LE` is the mean with the observed genotype
frequencies at each locus but no linkage disequilibrium, and `mu` is the
observed mean. So `mu_LE - mu_HW` is the change in the mean from
departures from Hardy-Weinberg genotype frequencies, which comes from
dominance effects, and `mu - mu_LE` is the change from linkage
disequilibrium, which comes from epistatic effects: for a diploid it is
the sum over epistatic pairs of each pair's epistatic effect times the
covariance of its two dosages. Without epistasis, `mu_LE` equals `mu`.

Each `covX_HW` is the difference between the corresponding genic
variance calculated using observed and Hardy-Weinberg genotype
frequencies. Each `covX_L`, for `X` in `G`, `A`, `D`, `AA`, and `N`, is
calculated as `diag(varX) - genicVarX - covX_HW`. These are within-trait
variance contributions, which can be negative, rather than covariances
between traits. The cross-component terms `covAD_L`, `covAAA_L`,
`covDAA_L`, and `covAN_L` are covariances. Variances and covariances use
the population divisor `nInd`, rather than sample divisor `nInd - 1`,
because the individuals in `pop` are treated as the whole population
rather than as a sample from it.

The same decomposition is also given between traits, as nTraits by
nTraits matrices. `genicCovX` is the genic covariance under
Hardy-Weinberg and linkage equilibrium at the observed allele
frequencies, `covX_HWMat` is the adjustment for departures from
Hardy-Weinberg genotype frequencies, and `covX_LMat` is
`varX - genicCovX - covX_HWMat`, the contribution of linkage
disequilibrium, so the three add up to `varX`. Their diagonals are the
vectors `genicVarX`, `covX_HW` and `covX_L`. Genic covariances between
traits come only from loci that both traits have as QTL, so traits on
disjoint QTL have no genic covariance, and any observed covariance
between them is due to linkage disequilibrium. Additive-by-additive
genic covariances come only from pairs of loci that both traits treat as
interacting. These matrices are covariances between traits within one
component; the within-trait covariances between components, such as
`covAD_L`, are only given as vectors.

## References

Álvarez-Castro JM, Crujeiras RM (2019). “Orthogonal Decomposition of the
Genetic Variance for Epistatic Traits Under Linkage
Disequilibrium–Applications to the Analysis of Bateson-Dobzhansky-Müller
Incompatibilities and Sign Epistasis.” *Frontiers in Genetics*, **10**,
54.
[doi:10.3389/fgene.2019.00054](https://doi.org/10.3389/fgene.2019.00054)
.  
  
Vitezica ZG, Legarra A, Toro MA, Varona L (2017). “Orthogonal estimates
of variances for additive, dominance, and epistatic effects in
populations.” *Genetics*, **206**(3), 1297–1307.
[doi:10.1534/genetics.116.199406](https://doi.org/10.1534/genetics.116.199406)
.  
  
Wang J, Caballero A, Hill WG (1998). “The effect of linkage
disequilibrium and deviation from Hardy-Weinberg proportions on the
changes in genetic variance with bottlenecking.” *Heredity*, **81**(2),
174–186.
[doi:10.1046/j.1365-2540.1998.00390.x](https://doi.org/10.1046/j.1365-2540.1998.00390.x)
.  
  
Wang T, Zeng Z (2006). “Models and Partition of Variance for
Quantitative Trait Loci with Epistasis and Linkage Disequilibrium.” *BMC
Genetics*, **7**(1), 9.
[doi:10.1186/1471-2156-7-9](https://doi.org/10.1186/1471-2156-7-9) .

## Examples

``` r
#Create founder haplotypes
founderPop = quickHaplo(nInd=10, nChr=1, segSites=10)

#Set simulation parameters
SP = SimParam$new(founderPop)
SP$addTraitADE(10, meanDD=0.5, relAA=0.2)

#Create population
pop = newPop(founderPop, simParam=SP)
genParam(pop, simParam=SP)
#> $varG
#>           Trait1
#> Trait1 0.9228464
#> 
#> $varA
#>        Trait1
#> Trait1      1
#> 
#> $varD
#>           Trait1
#> Trait1 0.2341479
#> 
#> $varAA
#>           Trait1
#> Trait1 0.2609461
#> 
#> $varN
#>           Trait1
#> Trait1 0.6037465
#> 
#> $genicVarG
#>   Trait1 
#> 2.362975 
#> 
#> $genicVarA
#>   Trait1 
#> 1.862173 
#> 
#> $genicVarD
#>    Trait1 
#> 0.2581954 
#> 
#> $genicVarAA
#>    Trait1 
#> 0.2426059 
#> 
#> $genicVarN
#>    Trait1 
#> 0.5008014 
#> 
#> $covG_HW
#>     Trait1 
#> -0.7754405 
#> 
#> $covA_HW
#>     Trait1 
#> -0.6846536 
#> 
#> $covD_HW
#>      Trait1 
#> -0.04815447 
#> 
#> $covAA_HW
#>      Trait1 
#> -0.04263252 
#> 
#> $covN_HW
#>      Trait1 
#> -0.09078699 
#> 
#> $covG_L
#>     Trait1 
#> -0.6646878 
#> 
#> $covA_L
#>     Trait1 
#> -0.1775198 
#> 
#> $covD_L
#>     Trait1 
#> 0.02410696 
#> 
#> $covAA_L
#>     Trait1 
#> 0.06097268 
#> 
#> $covN_L
#>    Trait1 
#> 0.1937321 
#> 
#> $covAD_L
#>      Trait1 
#> -0.06373612 
#> 
#> $covAAA_L
#>     Trait1 
#> -0.2767139 
#> 
#> $covDAA_L
#>     Trait1 
#> 0.05432622 
#> 
#> $covAN_L
#>     Trait1 
#> -0.3404501 
#> 
#> $genicCovG
#>          Trait1
#> Trait1 2.362975
#> 
#> $genicCovA
#>          Trait1
#> Trait1 1.862173
#> 
#> $genicCovD
#>           Trait1
#> Trait1 0.2581954
#> 
#> $genicCovAA
#>           Trait1
#> Trait1 0.2426059
#> 
#> $genicCovN
#>           Trait1
#> Trait1 0.5008014
#> 
#> $covG_HWMat
#>            Trait1
#> Trait1 -0.7754405
#> 
#> $covA_HWMat
#>            Trait1
#> Trait1 -0.6846536
#> 
#> $covD_HWMat
#>             Trait1
#> Trait1 -0.04815447
#> 
#> $covAA_HWMat
#>             Trait1
#> Trait1 -0.04263252
#> 
#> $covN_HWMat
#>             Trait1
#> Trait1 -0.09078699
#> 
#> $covG_LMat
#>            Trait1
#> Trait1 -0.6646878
#> 
#> $covA_LMat
#>            Trait1
#> Trait1 -0.1775198
#> 
#> $covD_LMat
#>            Trait1
#> Trait1 0.02410696
#> 
#> $covAA_LMat
#>            Trait1
#> Trait1 0.06097268
#> 
#> $covN_LMat
#>           Trait1
#> Trait1 0.1937321
#> 
#> $gv
#>            Trait1
#>  [1,]  1.26653929
#>  [2,] -0.52301742
#>  [3,] -0.50025311
#>  [4,] -0.58247503
#>  [5,] -0.08644347
#>  [6,] -1.82474722
#>  [7,]  0.33429640
#>  [8,]  1.19504498
#>  [9,]  1.26170544
#> [10,] -0.54064985
#> 
#> $mu
#>        Trait1 
#> -2.220446e-16 
#> 
#> $mu_HW
#>     Trait1 
#> -0.3393794 
#> 
#> $mu_LE
#>     Trait1 
#> 0.02406975 
#> 
#> $bv
#>             Trait1
#>  [1,]  0.073247505
#>  [2,] -1.068296340
#>  [3,] -0.064698000
#>  [4,]  0.001123179
#>  [5,]  0.658716453
#>  [6,] -1.898619559
#>  [7,]  1.839726452
#>  [8,]  0.313583077
#>  [9,]  0.884105770
#> [10,] -0.738888536
#> 
#> $dd
#>           Trait1
#>  [1,]  0.6165298
#>  [2,] -0.2571026
#>  [3,] -0.1242694
#>  [4,]  0.2665644
#>  [5,] -0.1350395
#>  [6,] -0.2361682
#>  [7,] -1.0715105
#>  [8,]  0.6343201
#>  [9,]  0.4152885
#> [10,] -0.1086127
#> 
#> $aa
#>            Trait1
#>  [1,]  0.57676195
#>  [2,]  0.80238148
#>  [3,] -0.31128568
#>  [4,] -0.85016257
#>  [5,] -0.61012044
#>  [6,]  0.31004057
#>  [7,] -0.43391959
#>  [8,]  0.24714180
#>  [9,] -0.03768886
#> [10,]  0.30685135
#> 
#> $nd
#>            Trait1
#>  [1,]  1.19329178
#>  [2,]  0.54527891
#>  [3,] -0.43555510
#>  [4,] -0.58359821
#>  [5,] -0.74515992
#>  [6,]  0.07387234
#>  [7,] -1.50543006
#>  [8,]  0.88146191
#>  [9,]  0.37759966
#> [10,]  0.19823869
#> 
#> $gv_mu
#>    Trait1 
#> -1.866483 
#> 
#> $gv_a
#>            Trait1
#>  [1,]  0.71826090
#>  [2,] -1.85943100
#>  [3,]  0.35596419
#>  [4,] -0.00488494
#>  [5,]  2.14343218
#>  [6,] -2.18966502
#>  [7,]  0.94123608
#>  [8,]  0.66577831
#>  [9,]  0.79909922
#> [10,] -0.28880427
#> 
#> $gv_d
#>         Trait1
#>  [1,] 2.414761
#>  [2,] 1.621820
#>  [3,] 1.810406
#>  [4,] 2.060418
#>  [5,] 1.208273
#>  [6,] 1.431260
#>  [7,] 1.031160
#>  [8,] 2.395749
#>  [9,] 2.329089
#> [10,] 1.376843
#> 
#> $gv_aa
#>           Trait1
#>  [1,]  0.0000000
#>  [2,]  1.5810763
#>  [3,] -0.8001404
#>  [4,] -0.7715251
#>  [5,] -1.5716656
#>  [6,]  0.8001404
#>  [7,]  0.2283833
#>  [8,]  0.0000000
#>  [9,]  0.0000000
#> [10,]  0.2377940
#> 
#> $gv_n
#>           Trait1
#>  [1,]  2.4147611
#>  [2,]  3.2028963
#>  [3,]  1.0102654
#>  [4,]  1.2888926
#>  [5,] -0.3633929
#>  [6,]  2.2314005
#>  [7,]  1.2595430
#>  [8,]  2.3957494
#>  [9,]  2.3290889
#> [10,]  1.6146371
#> 
#> $alpha
#> $alpha$Trait1
#>              [,1]
#>  [1,]  0.07940894
#>  [2,] -0.88572139
#>  [3,]  0.68452753
#>  [4,]  0.88357262
#>  [5,]  0.35556734
#>  [6,] -0.22549722
#>  [7,]  0.22583693
#>  [8,]  0.45324562
#>  [9,]  1.02376831
#> [10,]  0.29265869
#> 
#> 
#> $alpha_HW
#> $alpha_HW$Trait1
#>              [,1]
#>  [1,]  0.06611328
#>  [2,] -0.88572139
#>  [3,]  0.69268480
#>  [4,]  0.95460493
#>  [5,]  0.38393744
#>  [6,] -0.36079556
#>  [7,]  0.21147311
#>  [8,]  0.51419407
#>  [9,]  1.02376831
#> [10,]  0.25539142
#> 
#> 
```
