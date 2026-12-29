# Prototype: AGV, BV, GCA and SCA with matePop, refPop, role and imprinting,
# on top of AlphaSimR PR 402 (branch feature/imprinting, checked at 284fd32).
#
# This file prototypes the interfaces proposed in working_document.qmd
# ("Definitions and population roles" and "Value accessors"). It does not
# modify AlphaSimR. The functions carry the suffix "Proto" so that they never
# mask PR 402's bv(), gca() and sca(); without the suffix they have the
# proposed names and argument order.
#
# Population roles (working_document.qmd, "Definitions and population roles"):
#   pop      evaluated population: the individuals whose values are returned
#   matePop  mate population: the mates whose expected progeny define GCA, BV
#   refPop   reference population: its average member scores zero; for AGV it
#            is also where effects are fitted
#   role     parental role: "female", "male", their "average", or by "sex"
#
# Defaults make pop also the mate and reference population, as in PR 402.
# Once matePop and refPop are supplied, each value depends only on its own
# individual (for SCA, its own cross), so subsetting, reordering or merging
# pop leaves every value unchanged.
#
# Quantities:
#   agvProto()  Full AGV. For each locus, its genetic value is regressed on
#               dosage, then on the part of the scaled paternal less maternal
#               dosage that dosage does not explain; an epistatic partner sits
#               at its mean. Fitted in refPop and evaluated in pop without
#               refitting. This is PR 402's locus-wise genParam(splitImp=TRUE)
#               fit, so agvProto(pop) equals bv(pop) + id(pop). Every trait
#               class except TraitA2 and TraitA2D, any even ploidy.
#   gcaProto()  GCA: expected progeny with matePop, less that of the average
#               member of refPop mated to the same matePop in the same role.
#               Expected progeny come from PR 402's gca(center=FALSE), so they
#               are exact for every trait PR 402 supports: dominance,
#               imprinting, epistasis with linkage, and polyploid meiosis.
#   bvProto()   BV = 2*GCA, always centered.
#   scaProto()  SCA over the reference factorial refPop$female x refPop$male,
#               each reference population serving as the other's mates.
#
# Not yet prototyped: crossPlan other than "testcross" for GCA and BV (the
# contract in "Cross plans for GCA and BV" comes first), refPop given as
# allele frequencies, prepared (frozen) reference contexts, refPop for gv(),
# meanG(), the other genParam() components and the variance summaries, and
# passing these arguments through use=.

# ---------------------------------------------------------------- helpers ----

# Variances below this are treated as zero, as in PR 402's calcGenParam.cpp
.kNoVariance = 1e-14

.getSP = function(simParam){
  if(is.null(simParam)) simParam = get("SP", envir=.GlobalEnv)
  if(!inherits(simParam, "SimParam")) stop("simParam must be a SimParam")
  simParam
}

.needPR402 = function(){
  ns = asNamespace("AlphaSimR")
  have = vapply(c("gca", "sca", "id"), exists, logical(1), envir=ns,
                inherits=FALSE)
  if(!all(have)){
    stop("These prototypes need AlphaSimR from PR 402 (branch ",
         "feature/imprinting); see README.md")
  }
  invisible(TRUE)
}

.checkPop = function(x, label){
  if(!methods::is(x, "Pop") || x@nInd < 1L){
    stop(label, " must be a non-empty Pop")
  }
  invisible(x)
}

.checkGcaPlan = function(crossPlan){
  if(!identical(crossPlan, "testcross")){
    stop("crossPlan other than \"testcross\" is not prototyped for GCA and ",
         "BV: it needs the contract in working_document.qmd, \"Cross plans ",
         "for GCA and BV\"")
  }
  invisible(TRUE)
}

# Maternal and paternal allele dosages at one trait's QTL. The first
# ploidy/2 haplotypes of an individual are maternal (PR 402, src/getGv.cpp).
.originDosage = function(pop, t, simParam){
  P = pop@ploidy
  if(P%%2L != 0L) stop("agvProto() needs an even ploidy")
  H = AlphaSimR::pullQtlHaplo(pop, trait=t, simParam=simParam)
  storage.mode(H) = "double"
  hap = rep(seq_len(P), times=pop@nInd)
  ind = rep(seq_len(pop@nInd), each=P)
  mat = hap <= P/2
  list(m=unname(rowsum(H[mat, , drop=FALSE], ind[mat])),
       p=unname(rowsum(H[!mat, , drop=FALSE], ind[!mat])),
       ploidy=P)
}

# ---------------------------------------------------------------- AGV -------

# Locus-wise AGV fit of one trait in refPop, as PR 402's
# genParam(splitImp=TRUE) fits it in its own population. Each locus's genetic
# value, with an epistatic partner at its mean in refPop, is regressed on
# dosage (the breeding-value slope alpha), and then on the part of the scaled
# paternal less maternal dosage that dosage does not explain (the imprinting
# slope gamma). Loci without variation get zero slopes, as in PR 402.
.agvFit = function(refPop, t, simParam){
  trait = simParam$traits[[t]]
  cls = as.character(class(trait))[1L]
  if(cls %in% c("TraitA2", "TraitA2D")){
    stop("agvProto() does not yet support ", cls)
  }
  o = .originDosage(refPop, t, simParam)
  P = o$ploidy
  z = o$m + o$p
  xa = (z - P/2)*(2/P)
  xi = (o$p - o$m)*(2/P)
  g = sweep(xa, 2, trait@addEff, "*")
  if(methods::.hasSlot(trait, "domEff")){
    g = g + sweep(z*(P - z)*(2/P)^2, 2, trait@domEff, "*")
  }
  if(methods::.hasSlot(trait, "impEff")){
    g = g + sweep(xi, 2, trait@impEff, "*")
  }
  if(methods::.hasSlot(trait, "epiEff")){
    E = trait@epiEff
    k = as.integer(E[, 1]); l = as.integer(E[, 2]); e = as.numeric(E[, 3])
    mxa = colMeans(xa)
    g[, k] = g[, k] + sweep(xa[, k, drop=FALSE], 2, e*mxa[l], "*")
    g[, l] = g[, l] + sweep(xa[, l, drop=FALSE], 2, e*mxa[k], "*")
  }
  zc = sweep(z, 2, colMeans(z))
  gc = sweep(g, 2, colMeans(g))
  xic = sweep(xi, 2, colMeans(xi))
  vz = colMeans(zc^2)
  alpha = ifelse(vz > .kNoVariance, colMeans(zc*gc)/vz, 0)
  sigma = ifelse(vz > .kNoVariance, colMeans(zc*xic)/vz, 0)
  s = xic - sweep(zc, 2, sigma, "*")
  vs = colMeans(s^2)
  gamma = ifelse(vs > .kNoVariance, colMeans(gc*s)/vs, 0)
  list(alpha=alpha, sigma=sigma, gamma=gamma,
       meanZ=colMeans(z), meanXi=colMeans(xi), ploidy=P)
}

# Evaluates pop with a fit from .agvFit, without refitting
.agvEval = function(fit, pop, t, simParam){
  o = .originDosage(pop, t, simParam)
  z = o$m + o$p
  xi = (o$p - o$m)*(2/o$ploidy)
  zc = sweep(z, 2, fit$meanZ)
  s = sweep(xi, 2, fit$meanXi) - sweep(zc, 2, fit$sigma, "*")
  as.numeric(zc %*% fit$alpha + s %*% fit$gamma)
}

#' Full additive genetic value of pop, with effects fitted in refPop and zero
#' at refPop's mean. agvProto(pop) equals PR 402's bv(pop) + id(pop).
agvProto = function(pop, simParam=NULL, nThreads=NULL, refPop=pop){
  simParam = .getSP(simParam)
  .checkPop(pop, "pop")
  .checkPop(refPop, "refPop")
  if(pop@ploidy != refPop@ploidy){
    stop("pop and refPop must have the same ploidy")
  }
  output = matrix(NA_real_, nrow=pop@nInd, ncol=simParam$nTraits)
  colnames(output) = simParam$traitNames
  for(t in seq_len(simParam$nTraits)){
    output[, t] = .agvEval(.agvFit(refPop, t, simParam), pop, t, simParam)
  }
  output
}

# ---------------------------------------------------------- GCA and BV ------

#' General combining ability: expected progeny of each individual of pop with
#' matePop, less that of the average member of refPop mated to the same
#' matePop in the same role. Arguments in PR 402's positions come first;
#' mates= is an alias of the preferred matePop=. With role="sex" each sex is
#' compared with refPop's members of the same sex, mated to matePop's members
#' of the opposite sex. center=FALSE returns absolute expectations and ignores
#' refPop.
gcaProto = function(pop, mates=NULL, role=c("sex","female","male","average"),
                    center=TRUE, selfing=TRUE, simParam=NULL, nThreads=NULL,
                    refPop=pop, matePop=NULL, crossPlan="testcross"){
  .needPR402()
  simParam = .getSP(simParam)
  .checkPop(pop, "pop")
  role = match.arg(role)
  if(!is.null(mates) && !is.null(matePop)){
    stop("supply mates or matePop, not both; matePop is the preferred name")
  }
  if(is.null(matePop)) matePop = if(is.null(mates)) pop else mates
  .checkPop(matePop, "matePop")
  .checkGcaPlan(crossPlan)
  # Absolute expected progeny means, exact, from PR 402
  progeny = function(cand, mp, r){
    AlphaSimR::gca(cand, mates=mp, role=r, center=FALSE, selfing=selfing,
                   simParam=simParam, nThreads=nThreads)
  }
  if(!center){
    return(progeny(pop, matePop, role))
  }
  .checkPop(refPop, "refPop")
  # As in PR 402, hermaphrodites are used equally as mothers and fathers
  if(role == "sex" && all(pop@sex == "H")) role = "average"
  if(role != "sex"){
    m = progeny(pop, matePop, role)
    refProgeny = if(identical(refPop, pop)) m else progeny(refPop, matePop, role)
    return(sweep(m, 2, colMeans(refProgeny)))
  }
  if(!all(pop@sex %in% c("F", "M"))){
    stop("role=\"sex\" needs every individual in pop to be \"F\" or \"M\", ",
         "or every one to be \"H\"")
  }
  output = matrix(NA_real_, nrow=pop@nInd, ncol=simParam$nTraits)
  colnames(output) = simParam$traitNames
  for(s in unique(pop@sex)){
    r = if(s == "F") "female" else "male"
    other = if(s == "F") "M" else "F"
    if(!any(matePop@sex == other)){
      stop("matePop has no individuals of sex \"", other, "\" to mate with ",
           "pop's individuals of sex \"", s, "\"")
    }
    if(!any(refPop@sex == s)){
      stop("refPop has no individuals of sex \"", s, "\" to be the ",
           "reference population for pop's individuals of that sex")
    }
    take = pop@sex == s
    mp = matePop[matePop@sex == other]
    m = progeny(pop[take], mp, r)
    refProgeny = progeny(refPop[refPop@sex == s], mp, r)
    output[take, ] = sweep(m, 2, colMeans(refProgeny))
  }
  output
}

#' Breeding value: twice the GCA, for the same mate and reference populations
#' and parental role. There is no center=FALSE mode.
bvProto = function(pop, simParam=NULL, nThreads=NULL, matePop=pop, refPop=pop,
                   role=c("sex","female","male","average"), selfing=TRUE,
                   crossPlan="testcross"){
  role = match.arg(role)
  2*gcaProto(pop, role=role, center=TRUE, selfing=selfing,
             simParam=simParam, nThreads=nThreads, refPop=refPop,
             matePop=matePop, crossPlan=crossPlan)
}

# ---------------------------------------------------------------- SCA -------

# Positions of each cross's female and male, as PR 402's sca() matches them
.crossIndex = function(crossPlan, females, males){
  if(is.character(crossPlan) && length(crossPlan) == 1L){
    nF = females@nInd
    nM = males@nInd
    return(cbind(rep(seq_len(nF), each=nM), rep(seq_len(nM), nF)))
  }
  matchPlan = utils::getFromNamespace(".matchCrossPlan", "AlphaSimR")
  matchPlan(crossPlan, females@id, males@id)
}

#' Specific combining ability over the reference factorial
#' refPop$female x refPop$male. refPop=R makes R both reference populations.
#' The reported crosses, their order and names follow PR 402's sca().
#' center=FALSE returns the absolute expected values G(i,j) and ignores refPop.
scaProto = function(females, males, crossPlan="testcross", center=TRUE,
                    simParam=NULL, nThreads=NULL,
                    refPop=list(female=females, male=males)){
  .needPR402()
  simParam = .getSP(simParam)
  # Expected genetic values G(i,j) of the requested crosses, exact, from PR 402
  G = AlphaSimR::sca(females, males, crossPlan=crossPlan, center=FALSE,
                     simParam=simParam, nThreads=nThreads)
  if(!center){
    return(G)
  }
  if(methods::is(refPop, "Pop")){
    refPop = list(female=refPop, male=refPop)
  }
  if(!is.list(refPop) || !all(c("female", "male") %in% names(refPop))){
    stop("refPop must be a Pop or a list with elements female and male")
  }
  refF = refPop$female
  refM = refPop$male
  .checkPop(refF, "refPop$female")
  .checkPop(refM, "refPop$male")
  cp = .crossIndex(crossPlan, females, males)
  # The reference factorial includes selves when IDs overlap
  progeny = function(cand, mp, r){
    AlphaSimR::gca(cand, mates=mp, role=r, center=FALSE, selfing=TRUE,
                   simParam=simParam, nThreads=nThreads)
  }
  femaleMargin = progeny(females, refM, "female") # E over refM of G(i, v)
  maleMargin = progeny(males, refF, "male")       # E over refF of G(u, j)
  mu = colMeans(progeny(refF, refM, "female"))    # mean of refF x refM
  output = G - femaleMargin[cp[, 1], , drop=FALSE] -
    maleMargin[cp[, 2], , drop=FALSE]
  output = sweep(output, 2, mu, "+")
  dimnames(output) = dimnames(G)
  output
}
