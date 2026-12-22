#' @title Convert traits to a vector of names
#' 
#' @description This function processes the traits arguments from GS models. It usually 
#' receives a number indicating the trait, but may also be the trait name 
#' itself or a custom function.
#'
#' @param traits the traits argument from a GS model
#' @param simParam simulation parameters. If \code{NULL}, the function uses
#' the object named \code{SP} from the global environment.
#'
#' @returns a vector of names for traits
#' 
#' @keywords internal
convertTraitsToNames = function(traits, simParam=NULL){
  simParam = getSimParam(simParam)
  if(is.character(traits)){
    # Suspect trait is a name
    take = match(traits, simParam$traitNames)
    if(any(is.na(take))){
      stop("'",traits[is.na(take)],"' did not match any trait names")
    }
    # The function returns names, so a validated name is returned as it
    # stands rather than as the index it happened to match.
    traits = simParam$traitNames[take]
  }else if(is.function(traits)){
    traits = "Custom Function"
  }else{
    traits = simParam$traitNames[traits]
  }
  return(traits)
}

#' @title Convert traits to indices
#'
#' @description Returns the position of each trait within the SimParam, or
#' NULL when the response is a custom function and so has no trait behind
#' it. Vectors such as varA and varE are unnamed and indexed by position,
#' so they need this rather than \code{convertTraitsToNames}.
#'
#' @param traits an integer, a character or a function
#' @param simParam an object of class \code{\link{SimParam}}
#'
#' @keywords internal
convertTraitsToIndex = function(traits, simParam=NULL){
  simParam = getSimParam(simParam)
  if(is.function(traits)){
    return(NULL)
  }
  if(is.character(traits)){
    take = match(traits, simParam$traitNames)
    if(any(is.na(take))){
      stop("'",traits[is.na(take)],"' did not match any trait names")
    }
    return(take)
  }
  return(as.integer(traits))
}

# Checks that a multiple trait model with missing records can be fitted:
# each trait needs more records than levels of the fixed effects those
# records are in. Traits are named by the columns of y when it has names.
checkPartialRecords = function(y, fixEff){
  traits = colnames(y)
  if(is.null(traits)){
    traits = seq_len(ncol(y))
  }
  for(i in seq_len(ncol(y))){
    take = !is.na(y[,i])
    if(sum(take)<=length(unique(fixEff[take]))){
      stop("trait ", traits[i], " is recorded on too few individuals to be ",
           "fitted: ", sum(take), " in ", length(unique(fixEff[take])),
           " levels of the fixed effects")
    }
  }
  invisible(NULL)
}

# Leaves out individuals without records, as onMissing directs. With
# onMissing "error", any missing value stops the fit, as it always did.
# Otherwise individuals with no value for any trait, such as a cohort that
# has not been phenotyped yet, are left out of the fit and can be predicted
# with setEBV. An individual with some traits recorded and others missing
# is kept, once checkPartialRecords has seen that the model can be fitted.
# Returns a list with the population and the response.
dropUnrecorded = function(pop, y, onMissing, call=sys.call(-1)){
  n = NROW(y)
  keep = dropMissing(y, seq_len(n), onMissing, call=call)
  if(length(keep)<n){
    pop = pop[keep]
    if(is.matrix(y)){
      y = y[keep, , drop=FALSE]
    }else{
      y = y[keep]
    }
  }
  if((NCOL(y)>1L) && anyNA(y)){
    checkPartialRecords(y, pop@fixEff)
    if(onMissing=="warning"){
      warning(simpleWarning(paste0(
        sum(rowSums(is.na(y))>0L), " of ", nrow(y), " individuals fitted ",
        "have only some of the traits recorded"), call))
    }
  }
  return(list(pop=pop, y=y))
}

#' @title Marker variances of a multiple trait multikernel fit
#'
#' @description Stores the covariance matrices among traits of each random
#' term of a multiple trait fit as one block diagonal matrix, so they fit the
#' Vu slot of \code{\link{RRsol-class}}. The blocks are in the order of the
#' terms, and the rows and columns are named "term:trait".
#'
#' @param Vu a list of covariance matrices, one per term
#' @param terms the names of the terms
#' @param traits the names of the traits
#'
#' @keywords internal
blockVu = function(Vu, terms, traits){
  nT = length(traits)
  out = matrix(0, length(Vu)*nT, length(Vu)*nT)
  for(i in seq_along(Vu)){
    take = (i-1)*nT + seq_len(nT)
    out[take, take] = as.matrix(Vu[[i]])
  }
  labels = paste0(rep(terms, each=nT), ":", rep(traits, length(Vu)))
  dimnames(out) = list(labels, labels)
  return(out)
}

#' @title Error variance of a model fit
#'
#' @description Ve as a matrix, with the traits' names on its rows and
#' columns when there is more than one trait
#'
#' @param Ve the error variance or covariance matrix
#' @param traits the names of the traits
#'
#' @keywords internal
traitMatrix = function(Ve, traits){
  Ve = as.matrix(Ve)
  if( (length(traits)>1) & (nrow(Ve)==length(traits)) ){
    dimnames(Ve) = list(traits, traits)
  }
  return(Ve)
}

#' @title Names of the responses
#'
#' @description The names given to a fit's traits. They are the names of the
#' traits asked for when there is one per column of the responses. A
#' response that is not one column per trait, such as random values or a
#' function of the traits returning several columns, is named "Response1",
#' "Response2" and so on, unless it is a single column, which keeps the name
#' it has always had.
#'
#' @param traits the names of the traits asked for
#' @param nResponse the number of columns of the responses
#'
#' @keywords internal
responseNames = function(traits, nResponse){
  if( (nResponse==1) | (length(traits)==nResponse) ){
    return(traits)
  }
  return(paste0("Response", seq_len(nResponse)))
}

# Checks the solver of a genomic selection model, and refuses the direct
# argument it replaced, which would otherwise go into ... unnoticed.
# Returns TRUE for the direct solver.
.gsDirect = function(solver, ...){
  if("direct" %in% ...names()){
    stop("direct has been replaced by solver: use solver=\"direct\" for ",
         "direct=TRUE and solver=\"cg\" for direct=FALSE")
  }
  solver = match.arg(solver, c("cg", "direct"))
  return(solver=="direct")
}

# The records a genomic selection model is fitted to, with the
# individuals that have none dropped as onMissing says
.gsRecords = function(pop, traits, use, onMissing, simParam, nThreads, ...){
  y = getResponse(pop=pop,trait=traits,use=use,
                  simParam=simParam,nThreads=nThreads,
                  allowNA=TRUE,...)
  return(dropUnrecorded(pop, y, resolveOnMissing(onMissing, simParam),
                        call=sys.call(-1)))
}

# The loci a genomic selection model is fitted to: a SNP chip, or with
# useQtl the QTL of a trait
.gsLoci = function(simParam, snpChip, useQtl){
  if(useQtl){
    return(simParam$traits[[snpChip]])
  }
  return(simParam$snpChips[[snpChip]])
}

# Fits a model of nTerm random terms by the conjugate gradient route.
# callFast is the C++ fit, such as callFastRRBLUP_D. vc holds the supplied
# Vu and Ve, and whether both were given; supplied values are the start of
# REML, or with estVarComp FALSE are held fixed, and are then checked by
# the solver.
.gsFitFast = function(callFast, nTerm, y, fixEff, pop, lociPerChr, lociLoc,
                      vc, maxIter, estVarComp, simParam, nThreads){
  mk = fastMKVarComp(vc$Vu, vc$Ve, nTerm, ncol(y))
  if(vc$given & estVarComp){
    checkVarComp(mk$Vu, mk$Ve)
  }
  precond = fastDeflation(nrow(y))
  fitRead = .fitLoci(pop, lociPerChr, lociLoc, simParam, nThreads)
  return(callFast(y, fixEff, fitRead$pop, lociPerChr, fitRead$lociLoc,
                  mk$Vu, mk$Ve, maxIter, estVarComp, vc$given,
                  precond$nRecords, precond$maxRank,
                  fastRemlControl(nrow(y)), nThreads))
}

#' @title Fast RR-BLUP fit
#'
#' @description \code{\link{RRBLUP}} with solver "cg", which solves the
#' mixed model equations by preconditioned conjugate gradient and estimates
#' the variance components by REML on every record, as the conjugate gradient
#' route of \code{\link{RRBLUP_D}} does, with a single additive term. See
#' \code{\link{RRBLUP}} for what it fits and for its arguments. simParam and
#' nThreads have already been resolved by the caller.
#'
#' @param pop the training population
#' @param y the response, as getResponse returns it
#' @param traits the trait or traits to model, as given to RRBLUP
#' @param snpChip the SNP chip, or trait whose QTL, to use
#' @param useQtl whether QTL genotypes are used instead of a SNP chip
#' @param maxIter maximum number of conjugate gradient iterations
#' @param Vu marker effect variance or covariance matrix, or NULL
#' @param Ve error variance or covariance matrix, or NULL
#' @param estVarComp whether the variance components are estimated, starting
#' from Vu and Ve when they are supplied, or Vu and Ve are held fixed
#' @param simParam an object of class \code{\link{SimParam}}
#' @param nThreads number of threads
#'
#' @keywords internal
fitFastRRBLUP = function(pop, y, traits, snpChip, useQtl, maxIter,
                         Vu, Ve, estVarComp, simParam, nThreads){
  # A function of the traits can return a plain vector, which has no columns
  # to count
  y = as.matrix(y)

  traits = convertTraitsToNames(traits, simParam)
  nTraits = ncol(y)
  traits = responseNames(traits, nTraits)

  fixEff = as.integer(factor(pop@fixEff))

  chip = .gsLoci(simParam, snpChip, useQtl)
  nLoci = chip@nLoci
  lociPerChr = chip@lociPerChr
  lociLoc = chip@lociLoc

  # The model of one additive term, fitted by the conjugate gradient route of
  # the multikernel models. Supplied values are the start of REML, or with
  # estVarComp FALSE are held fixed, and are then checked by the solver.
  vc = list(Vu=Vu, Ve=Ve, given=!is.null(Vu) & !is.null(Ve))
  ans = .gsFitFast(callFastRRBLUP, 1L, y, fixEff, pop, lociPerChr, lociLoc,
                   vc, maxIter, estVarComp, simParam, nThreads)
  alpha = as.matrix(ans$alpha)

  bv = gv = vector("list",nTraits)

  for(i in seq_len(nTraits)){
    bv[[i]] = new("TraitA",
                  nLoci=nLoci,
                  lociPerChr=lociPerChr,
                  lociLoc=lociLoc,
                  addEff=alpha[,i],
                  intercept=c(ans$beta)[i],
                  name=paste0("est_BV_",traits[i]))

    gv[[i]] = new("TraitA",
                  nLoci=nLoci,
                  lociPerChr=lociPerChr,
                  lociLoc=lociLoc,
                  addEff=alpha[,i],
                  intercept=c(ans$mu)[i],
                  name=paste0("est_GV_",traits[i]))
  }

  Vu = as.matrix(ans$Vu)
  Ve = as.matrix(ans$Ve)
  if(nTraits>1){
    dimnames(Vu) = dimnames(Ve) = list(traits, traits)
  }

  output = new("RRsol",
               bv = bv,
               gv = gv,
               female = as.list(NULL),
               male = as.list(NULL),
               Vu = Vu,
               Ve = Ve,
               model = "RRBLUP")

  return(output)
}

#' @title Size of the deflation preconditioner
#'
#' @description The number of records the deflation preconditioner of
#' \code{\link{RRBLUP}}, \code{\link{RRBLUP_D}}, \code{\link{RRBLUP_GCA}} and
#' \code{\link{RRBLUP_SCA}} with solver "cg" is estimated from, and the most
#' eigenvalues it deflates. The preconditioner costs about the square of the
#' number of records it is estimated from times the number of markers, and a
#' cube of the number of records for its eigendecomposition, while each
#' iteration it saves costs the number of records times the number of
#' markers, so it is estimated from five times the square root of the number
#' of records. On a breeding population of 50,000 records and 20,000 markers
#' that was the fastest choice, and anywhere between 1,000 and 1,500 records
#' was within five percent of it. Never more than 3000 records are used. The
#' records are evenly spaced through the population
#' rather than sampled, so that the preconditioner draws no random numbers
#' and supplying Vu and Ve leaves the random number stream where it was. The
#' sizes are for one term and trait. A model with more spreads the records
#' over the traits and caps the eigenvalues deflated at maxRank over the
#' number of terms times traits.
#'
#' The models always call it with maxRank at its default. A maxRank of zero
#' turns the deflation off, leaving the models with their scaling of each
#' term and trait, which the tests reach by replacing this function for the
#' length of a test.
#'
#' @param nRecords the number of records
#' @param maxRank the most eigenvalues deflated
#'
#' @keywords internal
fastDeflation = function(nRecords, maxRank=1000L){
  nPrecond = min(3000, nRecords, round(5*sqrt(nRecords)))
  return(list(nRecords=as.integer(nPrecond), maxRank=as.integer(maxRank)))
}

#' @title Settings of the REML fit on every record
#'
#' @description The settings that the conjugate gradient route of
#' \code{\link{RRBLUP_D}}, \code{\link{RRBLUP_GCA}} and
#' \code{\link{RRBLUP_SCA}} passes to C++ for the REML fit of one trait on
#' every record. The models always call it with the number of records and
#' the other defaults.
#'
#' The number of Monte Carlo samples grows as the records get fewer, as
#' \code{min(50, max(5, ceiling(5000/nRecords)))}: five from 1,000 records
#' up, and fifty at 100 records and below. With five samples on small
#' populations, the Monte Carlo error of the components cost accuracy. Over
#' 100 replicate populations from runMacs, with h2 0.3 and 2,000 markers,
#' the correlation of the predictions of untested progeny with their true
#' genetic values fell short of that from the direct REML by 0.011 for
#' RRBLUP and 0.017 for RRBLUP_D on 100 records, and 0.011 for RRBLUP_D on
#' 200, and single fits lost up to 0.2 when the error variance was driven to
#' zero. Fifty samples closed the gap to within 0.002, and from 600 records
#' up five samples lost no measurable accuracy. Samples are cheap on few
#' records, and the cap keeps the samples' marker effects small on many
#' markers.
#'
#' The other values are for the tests, which reach them by replacing this
#' function for the length of a test. Exact traces form and invert a square
#' matrix of the records, so they are only for small populations, and give
#' a reference free of Monte Carlo error. The report of each iteration lets
#' a test count them, and the standard step is what the augmented one is
#' checked against.
#'
#' @param nRecords the number of individuals with records
#' @param nMC the number of Monte Carlo samples, or NULL for the number
#' set by nRecords
#' @param maxIter the most REML iterations
#' @param exact whether the traces are worked out exactly instead
#' @param verbose whether each iteration is reported
#' @param tol the tolerance of the test of convergence
#' @param augmented whether the step is the augmented one rather than the
#' standard one
#'
#' @keywords internal
fastRemlControl = function(nRecords, nMC=NULL, maxIter=20L, exact=FALSE,
                           verbose=FALSE, tol=1e-2, augmented=TRUE){
  if(is.null(nMC)){
    nMC = min(50L, max(5L, as.integer(ceiling(5000/nRecords))))
  }
  return(c(nMC, maxIter, as.numeric(exact), as.numeric(verbose), tol,
           as.numeric(augmented)))
}

#' @title Variance components from an earlier fit
#'
#' @description Takes Vu and Ve from a fit passed to a model as varComp,
#' after checking that it was fitted with the same model, to the same number
#' of traits and on the same markers. Vu is the variance of a marker effect,
#' so it carries over only to the markers it was estimated on. A fit that
#' records no model, as one created directly or saved before the model slot
#' existed, cannot be checked and is refused.
#'
#' @param varComp the earlier fit, an object of \code{\link{RRsol-class}}
#' @param Vu the Vu argument of the model, which must be NULL
#' @param Ve the Ve argument of the model, which must be NULL
#' @param model the name of the model being fitted
#' @param nTraits the number of traits being fitted
#' @param lociPerChr the number of markers on each chromosome
#' @param lociLoc the positions of the markers on their chromosomes
#'
#' @keywords internal
varCompFromFit = function(varComp, Vu, Ve, model, nTraits, lociPerChr,
                          lociLoc){
  if(!is.null(Vu) | !is.null(Ve)){
    stop("supply either varComp or Vu and Ve, not both")
  }
  if(!isRRsol(varComp)){
    stop("varComp must be the result of a genomic selection model, ",
         "an object of class RRsol")
  }
  fitModel = if(.hasSlot(varComp, "model")) varComp@model else ""
  if((length(fitModel)!=1L) || is.na(fitModel) || (fitModel=="")){
    stop("varComp does not record the model it was fitted with, so its ",
         "variance components cannot be checked; supply Vu and Ve instead")
  }
  if(fitModel!=model){
    stop("varComp was fitted with ", fitModel, ", not ", model)
  }
  if(nrow(varComp@Ve)!=nTraits){
    stop("varComp was fitted to ", nrow(varComp@Ve), " trait(s), not ",
         nTraits)
  }
  fitTrait = varComp@gv[[1]]
  if(!identical(as.integer(fitTrait@lociPerChr), as.integer(lociPerChr)) ||
     !identical(as.integer(fitTrait@lociLoc), as.integer(lociLoc))){
    stop("varComp was fitted on different markers, and its Vu is the ",
         "variance of an effect of those markers")
  }
  return(list(Vu=varComp@Vu, Ve=varComp@Ve))
}

#' @title Variance components supplied to a model
#'
#' @description Takes the variance components supplied to a model, as Vu and
#' Ve or as an earlier fit in varComp, and checks them against estVarComp.
#' With estVarComp TRUE they are the values REML starts from, and with
#' estVarComp FALSE they are held fixed, so they must then be supplied. Vu
#' and Ve go together, because one of them alone would be ignored without
#' notice.
#'
#' @param Vu the Vu argument of the model
#' @param Ve the Ve argument of the model
#' @param varComp the varComp argument of the model
#' @param estVarComp the estVarComp argument of the model
#' @param model the name of the model being fitted
#' @param nTraits the number of traits being fitted
#' @param lociPerChr the number of markers on each chromosome
#' @param lociLoc the positions of the markers on their chromosomes
#'
#' @return A list with Vu and Ve, both NULL when none were supplied, and
#' given, whether they were.
#'
#' @keywords internal
suppliedVarComp = function(Vu, Ve, varComp, estVarComp, model, nTraits,
                           lociPerChr, lociLoc){
  if(!isTRUE(estVarComp) & !isFALSE(estVarComp)){
    stop("estVarComp must be TRUE or FALSE")
  }
  if(!is.null(varComp)){
    vc = varCompFromFit(varComp, Vu, Ve, model, nTraits, lociPerChr,
                        lociLoc)
    Vu = vc$Vu
    Ve = vc$Ve
  }
  if(xor(is.null(Vu), is.null(Ve))){
    stop("supply both Vu and Ve, or neither")
  }
  given = !is.null(Vu)
  if(!estVarComp & !given){
    stop("estVarComp is FALSE, so the variance components to hold fixed ",
         "must be supplied, as an earlier fit in varComp or as Vu and Ve")
  }
  return(list(Vu=Vu, Ve=Ve, given=given))
}

#' @title Check supplied starting values
#'
#' @description Stops unless every matrix in Vu, one per random term, is a
#' positive semidefinite covariance matrix and Ve a positive definite one,
#' allowing for rounding. A variance of zero is accepted, as REML often
#' estimates for a dominance or SCA term. Used for the values REML starts
#' from; values held fixed are checked by the solvers that use them.
#'
#' The matrices are checked with each trait divided by its standard
#' deviation in the matrix. In the units of the traits, the eigenvalues of traits recorded
#' on very different scales differ by the square of the ratio of the scales,
#' and a valid matrix could not be told from a singular one.
#'
#' @param Vu a list of square matrices, one per random term
#' @param Ve a square matrix
#'
#' @keywords internal
checkVarComp = function(Vu, Ve){
  eigenvalues = function(V){
    eigen(0.5*(V+t(V)), symmetric=TRUE, only.values=TRUE)$values
  }
  isCov = function(V, strict){
    V = as.matrix(V)
    if((nrow(V)!=ncol(V)) || any(!is.finite(V)) || any(diag(V)<0 & strict)){
      return(FALSE)
    }
    # Each trait divided by its standard deviation, and one with no variance
    # left as it is
    s = sqrt(abs(diag(V)))
    s[s==0] = 1
    val = eigenvalues(V/tcrossprod(s))
    if(strict){
      # REML can estimate error correlations close to one, leaving an
      # eigenvalue of about 1e-8, and such a fit can be started from, because
      # the solvers raise the small eigenvalues of a start. A singular matrix
      # has one at rounding level, far below this.
      return(all(val>1e-12*max(abs(val))))
    }
    tol = sqrt(.Machine$double.eps)
    if(all(val>=-tol*max(abs(val)))){
      return(TRUE)
    }
    # A variance at rounding level next to the others, as a term can be left
    # with on the boundary, makes the correlations of its trait meaningless
    val = eigenvalues(V)
    return(all(val>=-tol*max(abs(val))))
  }
  if(!all(vapply(Vu, isCov, logical(1), strict=FALSE)) ||
     !isCov(Ve, TRUE)){
    stop("Vu must not be negative, or for several traits positive ",
         "semidefinite, and Ve must be positive, or positive definite")
  }
  invisible(NULL)
}

#' @title Starting values of the direct route
#'
#' @description Puts variance components supplied to a model whose solver
#' is "direct", with estVarComp TRUE, in the form its C++ solver starts REML
#' from: a list with one nTraits by nTraits matrix per random term and an
#' nTraits by nTraits matrix. Returns an empty list and matrix when none
#' were supplied, and the solver then uses its own starting values. A term
#' at zero is allowed, and the solver raises it a little so that REML can
#' move off it.
#'
#' @param vc the result of \code{\link{suppliedVarComp}}
#' @param nTerm the number of random terms of the model
#' @param nTraits the number of traits being fitted
#' @param estVarComp the estVarComp argument of the model. When it is
#' FALSE, the values are held fixed instead, and nothing is returned to
#' start from.
#'
#' @keywords internal
directStart = function(vc, nTerm, nTraits, estVarComp){
  if(!vc$given | !estVarComp){
    return(list(Vu=list(), Ve=matrix(0, 0, 0)))
  }
  mk = fastMKVarComp(vc$Vu, vc$Ve, nTerm, nTraits)
  checkVarComp(mk$Vu, mk$Ve)
  return(list(Vu=mk$Vu, Ve=mk$Ve))
}

#' @title Fixed variance components of the direct route
#'
#' @description Takes the variance components supplied to a model whose
#' solver is "direct", with estVarComp FALSE, and puts them in the form the C++
#' solvers hold fixed: one variance per random term followed by the error
#' variance. Holding them fixed is for one trait, so they are refused for
#' several.
#'
#' @param Vu the supplied Vu
#' @param Ve the supplied Ve
#' @param nTerm the number of random terms of the model
#' @param nTraits the number of traits being fitted
#'
#' @keywords internal
directVarComp = function(Vu, Ve, nTerm, nTraits){
  if(nTraits>1){
    stop("variance components can be held fixed for several traits only ",
         "when solver is \"cg\"")
  }
  Vu = unlist(fastMKVarComp(Vu, Ve, nTerm, 1L)$Vu)
  Ve = as.numeric(Ve)
  if(length(Ve)!=1L){
    stop("Ve must be a single value for one trait")
  }
  # A term with no variance has no effects, as REML often estimates for a
  # dominance or SCA term, and the solver leaves it out
  if(any(!is.finite(c(Vu, Ve))) | any(Vu<0) | !(Ve>0)){
    stop("Vu must not be negative and Ve must be positive")
  }
  return(c(Vu, Ve))
}

#' @title Deprecation message of a numbered model
#'
#' @description The message given when one of the numbered genomic selection
#' models is called, naming the unnumbered model that replaces it and how its
#' variance components are passed there.
#'
#' @param old the name of the numbered model
#' @param new the name of the model that replaces it
#' @param vu how the numbered model's marker variances are written as Vu
#'
#' @keywords internal
numberedDeprecation = function(old, new, vu){
  return(paste0(
    old, " is deprecated. To hold the variance components fixed, pass an ",
    "earlier fit to ", new, " as varComp, or call ", new, " with Vu=", vu,
    " and Ve=Ve, and estVarComp=FALSE. To estimate them, call ", new,
    " without them, or with them as the values to start from. See help(\"",
    old, "\")."))
}

#' @title Variance components for a fast multikernel model
#'
#' @description Puts Vu and Ve in the form the conjugate gradient route of
#' \code{\link{RRBLUP_D}}, \code{\link{RRBLUP_GCA}} and
#' \code{\link{RRBLUP_SCA}} passes to C++: a list with one nTraits by nTraits
#' matrix per random term, and an nTraits by nTraits matrix. For one trait,
#' Vu may be a vector with one value per term, and for several traits a list
#' of covariance matrices or the block diagonal matrix held in the Vu slot of
#' a fit, so a fit's own values can be passed back. When either is NULL, both
#' are estimated, and placeholders are returned.
#'
#' @param Vu the marker effect variances, or NULL
#' @param Ve the error variance, or NULL
#' @param nTerm the number of random terms of the model
#' @param nTraits the number of traits fitted
#'
#' @keywords internal
fastMKVarComp = function(Vu, Ve, nTerm, nTraits){
  if(is.null(Vu) | is.null(Ve)){
    # Values are not used, but something has to be passed
    return(list(est=TRUE, Vu=rep(list(diag(nTraits)), nTerm),
                Ve=diag(nTraits)))
  }
  if(is.list(Vu)){
    if(length(Vu)!=nTerm){
      stop("Vu must have one entry per random term, ", nTerm,
           " for this model")
    }
    Vu = lapply(Vu, as.matrix)
  }else if(nTraits==1){
    Vu = as.numeric(Vu)
    if(length(Vu)!=nTerm){
      stop("Vu must have one value per random term, ", nTerm,
           " for this model")
    }
    Vu = lapply(Vu, as.matrix)
  }else{
    Vu = as.matrix(Vu)
    n = nTerm*nTraits
    if(!all(dim(Vu)==n)){
      stop("Vu must be a list of ", nTerm, " covariance matrices, or a ",
           "block diagonal matrix with ", n, " rows, as in the Vu slot of ",
           "a fit")
    }
    blocks = lapply(seq_len(nTerm),
                    function(i) (i-1L)*nTraits+seq_len(nTraits))
    offBlock = Vu
    for(b in blocks){
      offBlock[b,b] = 0
    }
    if(any(offBlock!=0)){
      stop("Vu given as a matrix must be block diagonal, as in the Vu slot ",
           "of a fit")
    }
    Vu = lapply(blocks, function(b) Vu[b,b,drop=FALSE])
  }
  Vu = lapply(Vu, unname)
  return(list(est=FALSE, Vu=Vu, Ve=unname(as.matrix(Ve))))
}

#' @title RR-BLUP Model
#'
#' @description
#' Fits an additive ridge regression BLUP (RR-BLUP) model for genomic
#' prediction. One trait is fitted with a single trait model and several
#' traits with a multiple trait model; see details for both.
#'
#' @details
#' \subsection{The model}{
#' The model is the ridge regression model of
#' \insertCite{whittaker2000Marker;textual}{AlphaSimR}, applied to
#' genome-wide markers by
#' \insertCite{meuwissen2001Prediction;textual}{AlphaSimR},
#' \deqn{y = X\beta + Mu + e,}
#' where y holds the records, X is the design matrix of the fixed effects,
#' formed from the levels of the population's fixEff slot, M holds the
#' marker dosages, u the marker effects and e the errors. The marker effects
#' are the BLUPs \insertCite{henderson1975Best}{AlphaSimR} given variance
#' components estimated by REML
#' \insertCite{patterson1971Recovery}{AlphaSimR}. The estimated breeding
#' values and genetic values use the same marker effects and differ only in
#' their intercepts.
#' }
#'
#' \subsection{One trait}{
#' When traits gives a single trait, or is a function returning a single
#' value, \eqn{u \sim N(0, I\sigma^2_u)} and \eqn{e \sim N(0, I\sigma^2_e)}.
#' With solver "direct", REML is reduced to a one dimensional search over the
#' ratio of the two variances using the spectral approach of FaST-LMM
#' \insertCite{lippert2011FaST}{AlphaSimR}. One eigendecomposition, of
#' whichever of the marker and record cross products is smaller, supplies
#' the likelihood, the fixed effects and the marker effects, so the model is
#' fitted without iteration and maxIter is not used. With solver "cg" it is
#' fitted as described under conjugate gradient below.
#' }
#'
#' \subsection{Several traits}{
#' When traits gives more than one trait, the traits are fitted together as a
#' multiple trait model. The effects of each marker on the traits have an
#' unstructured covariance matrix \eqn{V_u}, the errors of each record have an
#' unstructured covariance matrix \eqn{V_e}, and markers and records are
#' independent of each other. With solver "direct", these matrices are estimated
#' by REML using the
#' algorithm of \insertCite{zhou2014Efficient;textual}{AlphaSimR}, which
#' rotates the records by an eigendecomposition of the markers and the traits
#' by a transformation that diagonalizes \eqn{V_u} and \eqn{V_e} together, so
#' that each evaluation of the likelihood costs time linear in the number of
#' records. Starting values come from single trait fits, and the estimates
#' are refined by EM steps followed by Newton steps using the average
#' information matrix \insertCite{gilmour1995Average}{AlphaSimR}, for at most
#' maxIter iterations. The Vu and Ve slots of the result hold the two
#' covariance matrices.
#' }
#'
#' \subsection{Missing records}{
#' A multiple trait model can be fitted when some traits are missing on some
#' individuals, as when an expensive trait is measured only on the
#' individuals kept for a later stage of testing, or a trait is recorded on
#' one sex. Set onMissing to "warning" or "none" to allow it. Every recorded
#' value is used, and nothing is imputed: each record has the rows and
#' columns of \eqn{V_e} for the traits it has. Each trait's fixed effects are
#' fitted to its own records. A trait that is not recorded in some levels of
#' fixEff has as its intercept the mean of the levels it is recorded in.
#'
#' REML allows for values that are missing because of selection only when
#' the trait selected on is in the model. If only the best individuals for
#' one trait are measured for a second, fit the two together, with the first
#' recorded on every candidate.
#'
#' The records say nothing about the residual covariance of two traits that
#' are never recorded on the same individual. It is set to the value that
#' makes their errors independent given those of the other traits, which is
#' zero for two traits. It does not affect the predictions.
#'
#' Solver "direct" uses a different method with missing records, the one of
#' \code{\link{RRBLUP_D}} with a single term, because the rotation of the
#' records needs every trait on every record. It takes more time and memory;
#' see \code{\link{RRBLUPMemUse}}. The Monte Carlo error of solver "cg" is
#' largest with few records of a trait, so solver "direct" is the better
#' choice for a small training population.
#' }
#'
#' \subsection{Conjugate gradient}{
#' With solver "cg", the default, the model is fitted fast and in little
#' memory, also on training populations too large to fit directly. It fits
#' the same model as solver "direct" does.
#' The mixed model equations are then solved by preconditioned conjugate gradient,
#' iterating over the genotypes rather than over a stored coefficient matrix
#' \insertCite{stranden1999Solving}{AlphaSimR}. Neither the coefficient
#' matrix nor a numeric copy of the genotypes is formed, so memory use stays
#' close to the size of the genotypes, and the iteration is shared across
#' nThreads.
#'
#' The preconditioner deflates the largest eigenvalues of the equations,
#' without first scaling them by their diagonal, which took more iterations
#' than no scaling at all on breeding populations. Relationships between
#' individuals, above all the family structure of a breeding program, give
#' the equations a few hundred to a few thousand eigenvalues far above the
#' rest, and those set how many iterations conjugate gradient takes, as found
#' for single-step SNP-BLUP \insertCite{vandenplas2018Deflated}{AlphaSimR}.
#' Their eigenvectors are
#' estimated from the genotypes of a subset of the records, evenly spaced
#' through the population so that no random numbers are drawn, and the
#' preconditioner moves the eigenvalues down to the level of the rest. This is
#' the preconditioner of \insertCite{frangella2023Randomized;textual}{AlphaSimR},
#' which estimates the eigenvectors from a random sketch instead. It changes
#' how quickly the iteration converges, not the solution it converges to.
#'
#' For several traits, the effects of every trait are solved for together as
#' one system.
#'
#' The model is fitted as \code{\link{RRBLUP_D}} fits its own with solver
#' "cg", with a single additive term. Unless they are held fixed, the
#' variance components are estimated by average information REML on every
#' record, with every solve done by conjugate gradient. The traces REML needs
#' are estimated by Monte Carlo from five sets of records simulated from the
#' model, drawn once per fit from the simulation's random numbers, so a fit
#' is repeated exactly by \code{set.seed}, whatever nThreads is. The
#' estimates carry the Monte Carlo error of five samples, but the predictions
#' barely do: on 5,000 to 50,000 records with 4,000 markers, and 5,000 with
#' 20,000, the estimated breeding values correlated with those of the
#' direct fit above 0.9999. Solver "direct" is the faster when the records far
#' outnumber the markers, as they do with 500 markers and 10,000 records or
#' more, where it was about seven to fifteen times faster. With 4,000
#' markers and 50,000 records the two were about even, at about 9 seconds
#' for solver "direct" and 10 for solver "cg". Solver "direct" is also the
#' faster on about a thousand records, although with 2,000 markers the two
#' were about even. In between, solver "cg" was the faster by up to about
#' seven times, the margin growing with both the records and the markers,
#' although the two were close with 5,000 markers and 2,000 records. The
#' memory of solver "direct" holds the markers as a dense matrix as well as
#' a square matrix the size of the smaller of the records and the markers.
#'
#' The variance components can instead be estimated on a subset of the
#' records, which costs less time on a large training population: fit the
#' model to the subset, and then to every record with that fit as varComp
#' and estVarComp FALSE.
#' }
#'
#' \subsection{Starting from an earlier fit}{
#' A model refitted to a population much like the one it was last fitted to,
#' such as the next cycle of a breeding program, can be given the earlier
#' fit as varComp, or its Vu and Ve. With estVarComp TRUE, the default, REML
#' starts from those values instead of its own, and reaches the same
#' estimates. With solver "direct" the REML of one trait searches over the ratio
#' of the two variances and takes no starting value, so there the values are
#' not used for one trait.
#'
#' With estVarComp FALSE the values are held fixed, and only the marker
#' effects are solved for. With solver "cg" the solve is by conjugate
#' gradient, for any number of traits. With solver "direct" the mixed model
#' equations of one trait are solved directly, written on whichever of the
#' markers and the records is the smaller, so the result is exact rather
#' than to the tolerance of an iterative solver. This takes the place of
#' \code{\link{RRBLUP2}} with useEM FALSE, which is deprecated.
#' }
#'
#' @param pop a \code{\link{Pop-class}} to serve as the training population
#' @param traits an integer indicating the trait or traits to model, a vector of trait names,
#' or a function of the traits returning a single value. More than one trait
#' gives a multiple trait model. See details.
#' @param use train model using phenotypes "pheno", genetic values "gv",
#' estimated breeding values "ebv", breeding values "bv", or randomly "rand"
#' @param snpChip an integer indicating which SNP chip genotype
#' to use
#' @param useQtl should QTL genotypes be used instead of a SNP chip.
#' If TRUE, snpChip specifies which trait's QTL to use, and thus these
#' QTL may not match the QTL underlying the phenotype supplied in traits.
#' @param maxIter maximum number of iterations. With solver "cg", it limits
#' the iterations of the conjugate gradient solver. Otherwise it is only used
#' when the number of traits is greater than 1, and limits the iterations of
#' the REML fit of the multiple trait model.
#' @param solver how the model is solved. The default, "cg", solves it by
#' preconditioned conjugate gradient, which needs far less memory, and
#' estimates the variance components by REML with Monte Carlo traces.
#' "direct" fits it directly, from an eigendecomposition of the markers or
#' the records, gives the exact REML estimates, and is the faster when the
#' records are few or far outnumber the markers. See details.
#' @param Vu marker effect variance, or for several traits the covariance
#' matrix of the marker effects among traits. Supplied with Ve, it is the
#' value REML starts from, or with estVarComp FALSE the value held fixed. If
#' value is NULL, REML uses its own starting values. See details.
#' @param Ve error variance, or for several traits the covariance matrix of
#' the errors among traits, which must be positive definite. It is supplied
#' together with Vu; see Vu.
#' @param varComp an earlier fit of this model, from which Vu and Ve are
#' taken in place of supplying them. Not used together with Vu and Ve. The
#' fit must be of RRBLUP or RRBLUP2, to the same number of traits, on the
#' same markers. See Vu, estVarComp and the genomic selection vignette.
#' @param estVarComp should the variance components be estimated by REML?
#' TRUE, the default, estimates them, starting from Vu and Ve, or varComp,
#' when they are supplied. FALSE holds the supplied values fixed and solves
#' only for the marker effects, so they must be supplied. See details.
#' @param simParam an object of class \code{\link{SimParam}}. If
#' \code{NULL}, the function uses the object named \code{SP} from the
#' global environment.
#' @param nThreads number of threads to use if OpenMP is available.
#' If \code{NULL}, the number is obtained from \code{simParam$nThreads}.
#' @param ... additional arguments if using a function for
#' traits
#' @param onMissing what to do when individuals have no value for the
#' traits. "error" stops, because a missing value usually means that
#' phenotypes were never set. "warning" fits the model without them and
#' warns, and "none" does so silently. Those individuals can still be
#' predicted with \code{\link{setEBV}}. If \code{NULL}, the value of
#' \code{simParam$onMissing} is used, which is "error" unless it has been
#' changed. When several traits are fitted, an individual with only some of
#' them recorded counts as missing for "error", and is otherwise kept in the
#' fit, with a warning for "warning". This argument occurs after
#' ..., so the argument name must be matched exactly.
#'
#' @references
#' \insertAllCited{}
#'
#' @examples
#' #Create founder haplotypes
#' founderPop = quickHaplo(nInd=10, nChr=1, segSites=20)
#'
#' #Set simulation parameters
#' SP = SimParam$new(founderPop)
#' \dontshow{SP$nThreads = 1L}
#' SP$addTraitA(10)
#' SP$setVarE(h2=0.5)
#' SP$addSnpChip(10)
#'
#' #Create population
#' pop = newPop(founderPop, simParam=SP)
#'
#' #Run GS model and set EBV
#' ans = RRBLUP(pop, simParam=SP)
#' pop = setEBV(pop, ans, simParam=SP)
#'
#' #Evaluate accuracy
#' cor(gv(pop), ebv(pop))
#'
#' #Run GS model directly
#' ans = RRBLUP(pop, solver="direct", simParam=SP)
#'
#' #Refit by conjugate gradient with the variance components of that fit
#' #held fixed
#' ans = RRBLUP(pop, varComp=ans, estVarComp=FALSE, simParam=SP)
#'
#' #Refit directly with the same variance components held fixed
#' ans = RRBLUP(pop, solver="direct", varComp=ans, estVarComp=FALSE,
#'              simParam=SP)
#'
#' @export
RRBLUP = function(pop, traits=1, use="pheno", snpChip=1,
                  useQtl=FALSE, maxIter=1000L,
                  simParam=NULL, nThreads=NULL, ...,
                  solver=c("cg", "direct"), Vu=NULL, Ve=NULL,
                  varComp=NULL, estVarComp=TRUE, onMissing=NULL){
  .checkPopClass(pop)
  simParam = getSimParam(simParam)
  direct = .gsDirect(solver, ...)
  nThreads = .getNThreads(nThreads, simParam)

  rec = .gsRecords(pop, traits, use, onMissing, simParam, nThreads, ...)
  pop = rec$pop
  y = rec$y

  # Supplied variance components are held fixed with estVarComp FALSE, and
  # are otherwise the values REML starts from
  chip = .gsLoci(simParam, snpChip, useQtl)
  vc = suppliedVarComp(Vu, Ve, varComp, estVarComp, "RRBLUP", NCOL(y),
                       chip@lociPerChr, chip@lociLoc)
  if(!direct){
    return(fitFastRRBLUP(pop=pop, y=y, traits=traits, snpChip=snpChip,
                         useQtl=useQtl, maxIter=maxIter, Vu=vc$Vu, Ve=vc$Ve,
                         estVarComp=estVarComp, simParam=simParam,
                         nThreads=nThreads))
  }
  # A function of the traits can return a plain vector, which has no columns
  # to count
  y = as.matrix(y)

  traits = convertTraitsToNames(traits, simParam)

  fixEff = as.integer(factor(pop@fixEff))

  chip = .gsLoci(simParam, snpChip, useQtl)
  nLoci = chip@nLoci
  lociPerChr = chip@lociPerChr
  lociLoc = chip@lociLoc
  fixedVc = numeric(0)
  if(!estVarComp){
    fixedVc = directVarComp(vc$Vu, vc$Ve, 1L, ncol(y))
  }
  # A start is checked for one trait too, although the REML of one trait
  # below is a one dimensional search that takes no starting value, so that
  # values refused for several traits are refused for one
  start = directStart(vc, 1L, ncol(y), estVarComp)

  #Fit model
  if(ncol(y)>1){
    VuStart = if(length(start$Vu)>0) start$Vu[[1]] else matrix(0, 0, 0)
    fitRead = .fitLoci(pop, lociPerChr, lociLoc, simParam, nThreads)
    ans = callRRBLUP_MV(y, fixEff, fitRead$pop, lociPerChr,
                        fitRead$lociLoc, maxIter, nThreads, VuStart, start$Ve)
  }else{
    fitRead = .fitLoci(pop, lociPerChr, lociLoc, simParam, nThreads)
    ans = callRRBLUP(y, fixEff, fitRead$pop, lociPerChr, fitRead$lociLoc,
                     nThreads, fixedVc)
  }

  markerEff=ans$u

  bv = gv = vector("list",ncol(y))
  
  for(i in seq_len(ncol(y))){
    bv[[i]] = new("TraitA",
                  nLoci=nLoci,
                  lociPerChr=lociPerChr,
                  lociLoc=lociLoc,
                  addEff=ans$alpha[,i],
                  intercept=ans$beta[i],
                  name=paste0("est_BV_",traits[i]))

    gv[[i]] = new("TraitA",
                  nLoci=nLoci,
                  lociPerChr=lociPerChr,
                  lociLoc=lociLoc,
                  addEff=ans$alpha[,i],
                  intercept=ans$mu[i],
                  name=paste0("est_GV_",traits[i]))
  }

  output = new("RRsol",
               bv = bv,
               gv = gv,
               female = as.list(NULL),
               male = as.list(NULL),
               Vu = as.matrix(ans$Vu),
               Ve = as.matrix(ans$Ve),
               model = "RRBLUP")

  return(output)
}

#' @title RR-BLUP Model 2
#'
#' @description
#' This function is deprecated. Use \code{\link{RRBLUP}}, which takes known
#' variance components as Vu and Ve or as an earlier fit in varComp.
#'
#' Fits the single trait model of \code{\link{RRBLUP}} with variance
#' components estimated by the EM algorithm, or taken as given. See details.
#'
#' @param pop a \code{\link{Pop-class}} to serve as the training population
#' @param traits an integer indicating the trait to model, a trait name, or a
#' function of the traits returning a single value. Unlike \code{\link{RRBLUP}},
#' only univariate models are supported.
#' @param use train model using phenotypes "pheno", genetic values "gv",
#' estimated breeding values "ebv", breeding values "bv", or randomly "rand"
#' @param snpChip an integer indicating which SNP chip genotype
#' to use
#' @param useQtl should QTL genotypes be used instead of a SNP chip.
#' If TRUE, snpChip specifies which trait's QTL to use, and thus these
#' QTL may not match the QTL underlying the phenotype supplied in traits.
#' @param maxIter maximum number of iterations.
#' @param Vu marker effect variance. If value is NULL, a
#' reasonable starting point is chosen automatically.
#' @param Ve error variance. If value is NULL, a
#' reasonable starting point is chosen automatically.
#' @param useEM use EM to solve variance components. If false,
#' the initial values are considered true.
#' @param tol tolerance for EM algorithm convergence
#' @param simParam an object of class \code{\link{SimParam}}. If
#' \code{NULL}, the function uses the object named \code{SP} from the
#' global environment.
#' @param nThreads number of threads to use if OpenMP is available.
#' If \code{NULL}, the number is obtained from \code{simParam$nThreads}.
#' @param ... additional arguments if using a function for
#' traits
#'
#' @details
#' \subsection{The model}{
#' The model is the single trait ridge regression model of
#' \insertCite{whittaker2000Marker;textual}{AlphaSimR}, applied to
#' genome-wide markers by
#' \insertCite{meuwissen2001Prediction;textual}{AlphaSimR},
#' \deqn{y = X\beta + Mu + e,}
#' where y holds the records, X is the design matrix of the fixed effects,
#' formed from the levels of the population's fixEff slot, M holds the
#' marker dosages, \eqn{u \sim N(0, I\sigma^2_u)} the marker effects and
#' \eqn{e \sim N(0, I\sigma^2_e)} the errors. The marker effects are the BLUPs
#' \insertCite{henderson1975Best}{AlphaSimR} given the variance components.
#' When useEM is TRUE, the variance components are estimated by EM-REML
#' \insertCite{dempster1977Maximum,patterson1971Recovery}{AlphaSimR},
#' starting from Vu and Ve and iterating until the change is below tol or
#' maxIter is reached. When useEM is FALSE, Vu and Ve are taken as the true
#' values. Only one trait can be modeled.
#' }
#'
#' \subsection{Replacing it}{
#' RRBLUP2 was for retraining a model cheaply when the variance components
#' are already known. \code{\link{RRBLUP}} now does the same: called with Vu
#' and Ve, or with an earlier fit as varComp, estVarComp FALSE and solver
#' "direct", it solves the mixed model equations directly and gives the same
#' result, to rounding, as RRBLUP2 with useEM FALSE. With solver "cg" it
#' does so for several traits as well.
#'
#' When the variance components are unknown, use \code{\link{RRBLUP}}
#' without them. RRBLUP2 estimates them with the EM algorithm, which is
#' generally far slower than the spectral REML approach of
#' \code{\link{RRBLUP}}, and its default maxIter is typically too small for
#' convergence. When the algorithm fails to converge a warning is displayed
#' and the last iteration is returned.
#' }
#'
#' \subsection{How the model is solved}{
#' There are two ways to solve this model with the variance components
#' fixed, and RRBLUP2, like \code{\link{RRBLUP}} given Vu and Ve, uses
#' whichever is cheaper.
#'
#' Henderson's mixed model equations work with a square matrix whose
#' dimensions are the number of fixed effects plus the number of markers.
#' Written on the records instead, the model works with a square matrix whose
#' dimensions are the number of records, which is the same shape the EMMA
#' approach of \code{\link{RRBLUP}} works with. The two give the same answer.
#' The cost of each is the cost of the other with the number of records and
#' the number of markers exchanged, so the smaller of those two numbers names
#' the cheaper method, and the crossover sits where they are equal. Memory
#' crosses over at the same place.
#'
#' Estimating variance components needs a quantity that only Henderson's
#' equations supply, so useEM = TRUE always uses the marker side, and there
#' the old advice holds: it works best when the markers do not greatly
#' outnumber the records. With useEM = FALSE the choice is free and the
#' cheaper method is taken, so more markers than records is no longer a
#' problem. \code{\link{RRBLUPMemUse}} takes estVarComp for this reason
#' and will tell you what either choice costs.
#' }
#'
#' @references
#' \insertAllCited{}
#'
#' @examples
#' #Create founder haplotypes
#' founderPop = quickHaplo(nInd=10, nChr=1, segSites=20)
#'
#' #Set simulation parameters
#' SP = SimParam$new(founderPop)
#' \dontshow{SP$nThreads = 1L}
#' SP$addTraitA(10)
#' SP$setVarE(h2=0.5)
#' SP$addSnpChip(10)
#'
#' #Create population
#' pop = newPop(founderPop, simParam=SP)
#'
#' #Run GS model, then refit with its variance components held fixed,
#' #which replaces RRBLUP2 with useEM=FALSE
#' ans = RRBLUP(pop, simParam=SP)
#' ans = RRBLUP(pop, Vu=ans@Vu, Ve=ans@Ve, estVarComp=FALSE, simParam=SP)
#' pop = setEBV(pop, ans, simParam=SP)
#'
#' #Evaluate accuracy
#' cor(gv(pop), ebv(pop))
#'
#' @export
RRBLUP2 = function(pop, traits=1, use="pheno", snpChip=1,
                   useQtl=FALSE, maxIter=10, Vu=NULL, Ve=NULL,
                   useEM=TRUE, tol=1e-6, simParam=NULL,
                   nThreads=NULL, ...){
  .checkPopClass(pop)
  .Deprecated(msg=numberedDeprecation("RRBLUP2", "RRBLUP", "Vu"))
  simParam = getSimParam(simParam)
  nThreads = .getNThreads(nThreads, simParam)

  y = getResponse(pop=pop,trait=traits,use=use,
                  simParam=simParam,nThreads=nThreads,...)

  # varA and varE are unnamed and indexed by position, so the numeric
  # index is taken before traits is replaced by its name.
  traitIndex = convertTraitsToIndex(traits, simParam)
  traits = convertTraitsToNames(traits, simParam)

  fixEff = as.integer(factor(pop@fixEff))

  chip = .gsLoci(simParam, snpChip, useQtl)
  nLoci = chip@nLoci
  lociPerChr = chip@lociPerChr
  lociLoc = chip@lociLoc

  # Sort out Vu and Ve
  if(is.null(traitIndex)){
    if(is.null(Vu)){
      Vu = var(y)/nLoci
    }
    if(is.null(Ve)){
      Ve = var(y)/2
    }
  }else{
    stopifnot("this model fits a single trait, so traits must give one trait"=
                length(traits)==1)
    if(is.null(Vu)){
      Vu = 2*simParam$varA[traitIndex]/nLoci
      if(is.na(Vu)){
        Vu = var(y)/nLoci
      }
    }
    if(is.null(Ve)){
      Ve = simParam$varE[traitIndex]
      if(is.na(Ve)){
        Ve = var(y)/2
      }
    }
  }

  #Fit model
  fitRead = .fitLoci(pop, lociPerChr, lociLoc, simParam, nThreads)
  ans = callRRBLUP2(y, fixEff, fitRead$pop, lociPerChr,
                    fitRead$lociLoc, Vu, Ve, tol, maxIter, useEM,
                    nThreads)

  bv = new("TraitA",
           nLoci=nLoci,
           lociPerChr=lociPerChr,
           lociLoc=lociLoc,
           addEff=c(ans$alpha),
           intercept=c(ans$beta),
           name=paste0("est_BV_",traits))

  gv = new("TraitA",
           nLoci=nLoci,
           lociPerChr=lociPerChr,
           lociLoc=lociLoc,
           addEff=c(ans$alpha),
           intercept=c(ans$mu),
           name=paste0("est_GV_",traits))

  output = new("RRsol",
               bv = list(bv),
               gv = list(gv),
               female = as.list(NULL),
               male = as.list(NULL),
               Vu = as.matrix(ans$Vu),
               Ve = as.matrix(ans$Ve),
               model = "RRBLUP")

  return(output)
}

#' @title RR-BLUP Model with Dominance
#'
#' @description
#' Fits an RR-BLUP model for genomic prediction that includes dominance
#' effects. One trait is fitted with a single trait model and several traits
#' with a multiple trait model; see details for both.
#'
#' @param pop a \code{\link{Pop-class}} to serve as the training population
#' @param traits an integer indicating the trait or traits to model, a vector
#' of trait names, or a function of the traits returning a single value.
#' Several traits are fitted together as a multiple trait model. See details.
#' @param use train model using phenotypes "pheno", genetic values "gv",
#' estimated breeding values "ebv", breeding values "bv", or randomly "rand"
#' @param snpChip an integer indicating which SNP chip genotype
#' to use
#' @param useQtl should QTL genotypes be used instead of a SNP chip.
#' If TRUE, snpChip specifies which trait's QTL to use, and thus these
#' QTL may not match the QTL underlying the phenotype supplied in traits.
#' @param maxIter maximum number of iterations. With solver "cg", it limits
#' the iterations of each conjugate gradient solve, and NULL gives 1000.
#' Otherwise it limits the iterations of the REML fit, and NULL gives 100.
#' @param solver how the model is solved. The default, "cg", solves it by
#' preconditioned conjugate gradient, which needs far less memory and is
#' faster for most training populations, and estimates the variance
#' components by REML with Monte Carlo traces. "direct" fits it directly, on
#' the variance matrix of the records or Henderson's mixed model equations,
#' gives the exact REML estimates, and can be the faster for one trait on
#' about a thousand records, or with twenty or more records per marker.
#' See details.
#' @param Vu the variances of the marker effects, one per random term. For
#' one trait, a vector, and for several traits, a list of covariance
#' matrices among the traits, one per term, or the block diagonal matrix held
#' in the Vu slot of a fit. Supplied with Ve, it is the value REML starts
#' from, or with estVarComp FALSE the value held fixed. If value is NULL,
#' REML uses its own starting values. See details.
#' @param Ve the error variance, or for several traits the covariance matrix
#' of the errors among traits, which must be positive definite. It is
#' supplied together with Vu; see Vu.
#' @param varComp an earlier fit of this model, from which Vu and Ve are
#' taken in place of supplying them. Not used together with Vu and Ve. The
#' fit must be of this model or of its counterpart ending in 2, to the same
#' number of traits, on the same markers. See Vu, estVarComp and the genomic
#' selection vignette.
#' @param estVarComp should the variance components be estimated by REML?
#' TRUE, the default, estimates them, starting from Vu and Ve, or varComp,
#' when they are supplied. FALSE holds the supplied values fixed and solves
#' only for the marker effects, so they must be supplied. See details.
#' @param simParam an object of class \code{\link{SimParam}}. If
#' \code{NULL}, the function uses the object named \code{SP} from the
#' global environment.
#' @param nThreads number of threads to use if OpenMP is available.
#' If \code{NULL}, the number is obtained from \code{simParam$nThreads}.
#' @param ... additional arguments if using a function for
#' traits
#' @param onMissing what to do when individuals have no value for the
#' traits. "error" stops, because a missing value usually means that
#' phenotypes were never set. "warning" fits the model without them and
#' warns, and "none" does so silently. Those individuals can still be
#' predicted with \code{\link{setEBV}}. If \code{NULL}, the value of
#' \code{simParam$onMissing} is used, which is "error" unless it has been
#' changed. When several traits are fitted, an individual with only some of
#' them recorded counts as missing for "error", and is otherwise kept in the
#' fit, with a warning for "warning". This argument occurs after
#' ..., so the argument name must be matched exactly.
#'
#' @details
#' \subsection{The model}{
#' The model is
#' \deqn{y = X\beta + hb + M_au_a + M_du_d + e,}
#' where y holds the records, X is the design matrix of the fixed effects,
#' formed from the levels of the population's fixEff slot, \eqn{M_a} holds
#' the additive marker codings and \eqn{M_d} the dominance codings, with
#' \eqn{u_a} and \eqn{u_d} their effects, and e the errors. h is each
#' individual's sum of dominance codings, a measure of its genome-wide
#' heterozygosity, and its fixed regression b captures directional dominance
#' such as inbreeding depression \insertCite{xiang2016Genomic}{AlphaSimR}.
#' The marker effects are the BLUPs \insertCite{henderson1975Best}{AlphaSimR}
#' given variance components estimated by REML
#' \insertCite{patterson1971Recovery}{AlphaSimR}. The estimated genetic
#' values use the additive and dominance effects. The estimated breeding
#' values use the average effects of allele substitution
#' \insertCite{falconer1996Introduction}{AlphaSimR}, which are worked out
#' from those effects and the genotype frequencies in the training
#' population.
#' }
#'
#' \subsection{One trait}{
#' When traits gives a single trait, or is a function returning a single
#' value, \eqn{u_a \sim N(0, I\sigma^2_a)}, \eqn{u_d \sim N(0, I\sigma^2_d)}
#' and \eqn{e \sim N(0, I\sigma^2_e)}. The three variances are estimated by
#' average information REML
#' \insertCite{gilmour1995Average,johnson1995Restricted}{AlphaSimR}, with
#' EM-REML steps taken where an average information step fails to increase
#' the likelihood, for at most maxIter iterations. The model is fitted in
#' whichever of two equivalent forms is cheaper: on the variance matrix of the
#' records when there are fewer records than marker effects, and on
#' Henderson's mixed model equations otherwise.
#' }
#'
#' \subsection{Several traits}{
#' When traits gives more than one trait, the traits are fitted together as a
#' multiple trait model. Some traits can be missing on some individuals, see
#' the section on missing records in \code{\link{RRBLUP}}. The additive
#' effects of each marker, its dominance effects and
#' the errors of each record each have an unstructured covariance matrix
#' among the traits. These are estimated by REML, with Newton steps using
#' the average information matrix \insertCite{gilmour1995Average}{AlphaSimR}
#' and an EM step in place of any Newton step that fails, for at most
#' maxIter iterations. The Vu slot of the result holds the two covariance matrices
#' of the marker effects as a block diagonal matrix, additive first, with rows
#' and columns named "a:trait" and "d:trait".
#' }
#'
#' \subsection{Conjugate gradient}{
#' With solver "cg", the default, the model is fitted fast and in little
#' memory, also on training populations too large to fit directly. The mixed
#' model equations
#' of every random term and trait are solved together by preconditioned
#' conjugate gradient, iterating over the genotypes rather than over a stored
#' coefficient matrix \insertCite{stranden1999Solving}{AlphaSimR}, so memory
#' use stays close to the size of the genotypes. The preconditioner scales
#' each term and trait and deflates the largest eigenvalues of the
#' equations, as \code{\link{RRBLUP}} does with solver "cg", with the
#' eigenvectors estimated from the codes of every term on a subset of the
#' records. Given the variance components, the result is the BLUP of the
#' same model that is fitted when solver is "direct".
#'
#' The variance components are estimated by average information REML on
#' every record, with every solve done by conjugate gradient, unless they
#' are held fixed with estVarComp FALSE; supplied Vu and Ve otherwise only
#' start the REML. REML needs traces of the inverse of the mixed model
#' equations, which conjugate gradient does not give, so they are estimated
#' by Monte Carlo: five sets of records of every trait are simulated from
#' the model, drawn once per fit, and solved for along with the records at
#' every iteration. The simulated records are drawn from the simulation's
#' random numbers, so a fit is repeated exactly by \code{set.seed}, whatever
#' nThreads is. For several traits, each covariance matrix is kept positive
#' semidefinite, so a genetic correlation of one, or a term with no
#' variance, is reached without leaving the parameter space. The estimates
#' carry the Monte Carlo error of five samples, and so differ a little from
#' those of the direct fit, but the predictions barely do. In the authors'
#' testing of the three multikernel models with one and two traits, on
#' 1,000 to 50,000 records with 500 to 5,000 markers, the estimated breeding
#' values correlated with those of the direct fit above 0.995, and above
#' 0.998 from 2,000 records, and their accuracy differed from that of the
#' direct fit by at most 0.01. The error is largest on small training
#' populations, and larger still with little genetic variance, but the
#' choice of solver is mostly one of time and memory.
#'
#' Solver "direct" factors a square matrix by Cholesky decomposition at
#' every evaluation of the REML likelihood: the variance matrix of the
#' records, or Henderson's mixed model equations when the marker effects of
#' all the terms number fewer than about 1.25 times the records. Each
#' iteration of solver "cg" costs about the number of records times the
#' number of marker effects, for the records and the five simulated sets of
#' records together. In the authors' timings with one trait, solver "direct"
#' was the faster on about a thousand records with several thousand markers,
#' and when the records outnumbered the markers by about twenty times or
#' more: with 500 markers and 50,000 records it was about three times
#' faster. It was no faster with 500 markers and 5,000 records, or for two
#' traits on a thousand records. With a few thousand records and a few
#' thousand markers, solver "cg" was the faster by up to about ten times,
#' although the two were about even with 5,000 markers and 2,000 records.
#' Solver "direct" also depends more on the BLAS that R uses, because solver
#' "cg" takes its products with the genotypes without it.
#' }
#'
#' \subsection{Starting from an earlier fit}{
#' A model refitted to a population much like the one it was last fitted to,
#' such as the next cycle of a breeding program, can be given the earlier
#' fit as varComp, or its Vu and Ve. With estVarComp TRUE, the default, REML
#' starts from those values instead of its own, for one trait or several
#' and by either route, and reaches the same estimates, to within the
#' tolerance of its test of convergence. A variance of zero, or for several
#' traits a singular matrix, is first raised a little, so that REML can move
#' off it. Refitted to 8,000 records and 4,000 markers from a fit to the
#' 4,000 of the cycle before, the conjugate gradient fits of RRBLUP_D,
#' RRBLUP_GCA and RRBLUP_SCA took 2 or 3 REML iterations instead of 4 to 6,
#' and 25 to 50 percent less time, for one trait and two, with the same
#' accuracy. The direct fit of one trait took 24 percent less time, and of
#' two traits the same time, because most of it goes on decompositions that
#' do not depend on where REML starts.
#'
#' With estVarComp FALSE the values are held fixed, and only the marker
#' effects are solved for. With solver "cg" the solve is by conjugate
#' gradient, for any number of traits. With solver "direct" the mixed model
#' equations of one trait are solved directly, on whichever of the markers
#' and the records is cheaper, with Vu holding one variance per term. A
#' variance of zero,
#' as REML often estimates for a dominance term, leaves its term out. This
#' takes the place of \code{\link{RRBLUP_D2}} with useEM FALSE, which is
#' deprecated, and Vu is its Va and Vd in that order.
#' }
#'
#' @references
#' \insertAllCited{}
#'
#' @examples
#' #Create founder haplotypes
#' founderPop = quickHaplo(nInd=100, nChr=1, segSites=20)
#'
#' #Set simulation parameters
#' SP = SimParam$new(founderPop)
#' \dontshow{SP$nThreads = 1L}
#' SP$addTraitAD(10, meanDD=0.5)
#' SP$setVarE(h2=0.5)
#' SP$addSnpChip(10)
#'
#' #Create population
#' pop = newPop(founderPop, simParam=SP)
#'
#' #Run GS model and set EBV
#' ans = RRBLUP_D(pop, simParam=SP)
#' pop = setEBV(pop, ans, simParam=SP)
#'
#' #Evaluate accuracy
#' cor(gv(pop), ebv(pop))
#'
#' #Run GS model directly
#' ans = RRBLUP_D(pop, solver="direct", simParam=SP)
#'
#' #Refit, starting REML from that fit's variance components
#' ans = RRBLUP_D(pop, solver="direct", varComp=ans, simParam=SP)
#'
#' @export
RRBLUP_D = function(pop, traits=1, use="pheno", snpChip=1,
                    useQtl=FALSE, maxIter=NULL,
                    simParam=NULL, nThreads=NULL, ...,
                    solver=c("cg", "direct"), Vu=NULL, Ve=NULL, varComp=NULL,
                    estVarComp=TRUE, onMissing=NULL){
  .checkPopClass(pop)
  simParam = getSimParam(simParam)
  direct = .gsDirect(solver, ...)
  nThreads = .getNThreads(nThreads, simParam)

  rec = .gsRecords(pop, traits, use, onMissing, simParam, nThreads, ...)
  pop = rec$pop
  y = rec$y
  # A function of the traits can return a plain vector, which has no columns
  # to count
  y = as.matrix(y)

  traits = convertTraitsToNames(traits, simParam)

  fixEff = as.integer(factor(pop@fixEff))

  chip = .gsLoci(simParam, snpChip, useQtl)
  nLoci = chip@nLoci
  lociPerChr = chip@lociPerChr
  lociLoc = chip@lociLoc

  #Fit model
  nTraits = ncol(y)
  traits = responseNames(traits, nTraits)
  # Supplied variance components are held fixed with estVarComp FALSE, and
  # are otherwise the values REML starts from
  vc = suppliedVarComp(Vu, Ve, varComp, estVarComp, "RRBLUP_D", nTraits,
                       lociPerChr, lociLoc)
  if(is.null(maxIter)){
    maxIter = if(direct) 100L else 1000L
  }
  if(!direct){
    ans = .gsFitFast(callFastRRBLUP_D, 2L, y, fixEff, pop, lociPerChr,
                     lociLoc, vc, maxIter, estVarComp, simParam, nThreads)
  }else{
    fixedVc = numeric(0)
    if(!estVarComp){
      fixedVc = directVarComp(vc$Vu, vc$Ve, 2L, nTraits)
    }
    start = directStart(vc, 2L, nTraits, estVarComp)
    fitRead = .fitLoci(pop, lociPerChr, lociLoc, simParam, nThreads)
    ans = callRRBLUP_D(y, fixEff, fitRead$pop, lociPerChr,
                       fitRead$lociLoc, maxIter, nThreads, fixedVc, start$Vu,
                       start$Ve)
  }

  alpha = as.matrix(ans$alpha)
  a = as.matrix(ans$a)
  d = as.matrix(ans$d)
  bv = gv = vector("list",nTraits)

  for(i in seq_len(nTraits)){
    bv[[i]] = new("TraitA",
                  nLoci=nLoci,
                  lociPerChr=lociPerChr,
                  lociLoc=lociLoc,
                  addEff=alpha[,i],
                  intercept=c(ans$beta)[i],
                  name=paste0("est_BV_",traits[i]))

    gv[[i]] = new("TraitAD",
                  nLoci=nLoci,
                  lociPerChr=lociPerChr,
                  lociLoc=lociLoc,
                  addEff=a[,i],
                  domEff=d[,i],
                  intercept=c(ans$mu)[i],
                  name=paste0("est_GV_",traits[i]))
  }

  if(nTraits>1){
    Vu = blockVu(ans$Vu, c("a","d"), traits)
  }else{
    Vu = as.matrix(ans$Vu)
  }

  output = new("RRsol",
               bv = bv,
               gv = gv,
               female = as.list(NULL),
               male = as.list(NULL),
               Vu = Vu,
               Ve = traitMatrix(ans$Ve, traits),
               model = "RRBLUP_D")

  return(output)
}


#' @title RR-BLUP with Dominance Model 2
#'
#' @description
#' This function is deprecated. Use \code{\link{RRBLUP_D}}, which takes
#' known variance components as Vu and Ve or as an earlier fit in varComp.
#'
#' Fits the single trait model of \code{\link{RRBLUP_D}} with variance
#' components estimated by the EM algorithm, or taken as given. See details.
#'
#' @param pop a \code{\link{Pop-class}} to serve as the training population
#' @param traits an integer indicating the trait to model, a trait name, or a
#' function of the traits returning a single value.
#' @param use train model using phenotypes "pheno", genetic values "gv",
#' estimated breeding values "ebv", breeding values "bv", or randomly "rand"
#' @param snpChip an integer indicating which SNP chip genotype
#' to use
#' @param useQtl should QTL genotypes be used instead of a SNP chip.
#' If TRUE, snpChip specifies which trait's QTL to use, and thus these
#' QTL may not match the QTL underlying the phenotype supplied in traits.
#' @param maxIter maximum number of iterations of the EM algorithm.
#' @param Va marker effect variance for additive effects. If value is NULL,
#' a reasonable starting point is chosen automatically.
#' @param Vd marker effect variance for dominance effects. If value is NULL,
#' a reasonable starting point is chosen automatically.
#' @param Ve error variance. If value is NULL, a
#' reasonable starting point is chosen automatically.
#' @param useEM use EM to solve variance components. If false,
#' the initial values are considered true.
#' @param tol tolerance for EM algorithm convergence
#' @param simParam an object of class \code{\link{SimParam}}. If
#' \code{NULL}, the function uses the object named \code{SP} from the
#' global environment.
#' @param nThreads number of threads to use if OpenMP is available.
#' If \code{NULL}, the number is obtained from \code{simParam$nThreads}.
#' @param ... additional arguments if using a function for
#' traits
#'
#' @details
#' \subsection{The model}{
#' The model is the single trait model of \code{\link{RRBLUP_D}},
#' \deqn{y = X\beta + hb + M_au_a + M_du_d + e,}
#' with \eqn{u_a \sim N(0, I\sigma^2_a)}, \eqn{u_d \sim N(0, I\sigma^2_d)}
#' and \eqn{e \sim N(0, I\sigma^2_e)}, where h is each individual's sum of
#' dominance codings, fitted as a covariate for inbreeding depression
#' \insertCite{xiang2016Genomic}{AlphaSimR}. The marker effects are the BLUPs
#' \insertCite{henderson1975Best}{AlphaSimR} given the variance components.
#' When useEM is TRUE, the variance components are estimated by EM-REML
#' \insertCite{dempster1977Maximum,patterson1971Recovery}{AlphaSimR},
#' starting from Va, Vd and Ve and iterating until the change is below tol or
#' maxIter is reached. When useEM is FALSE, Va, Vd and Ve are taken as the
#' true values. Only one trait can be modeled. The estimated breeding values
#' use average effects of allele substitution, as described for
#' \code{\link{RRBLUP_D}}.
#' }
#'
#' \subsection{Replacing it}{
#' This function was for retraining a model cheaply when the variance
#' components are already known. \code{\link{RRBLUP_D}} now does the same:
#' called with an earlier fit as varComp, or with Vu=c(Va, Vd) and Ve,
#' with estVarComp FALSE and solver "direct", it solves the mixed model
#' equations directly with
#' the solver of its own REML fit and gives the same result, to rounding,
#' as this function with useEM FALSE. With solver "cg" it does so for
#' several traits as well. When the variance components are unknown, use
#' \code{\link{RRBLUP_D}} without them: the EM algorithm here is generally
#' far slower than its average information REML, and the default maxIter
#' is typically too small for convergence. When the algorithm fails to
#' converge a warning is displayed and the last iteration is returned.
#' }
#'
#' @references
#' \insertAllCited{}
#'
#' @examples
#' #Create founder haplotypes
#' founderPop = quickHaplo(nInd=10, nChr=1, segSites=20)
#'
#' #Set simulation parameters
#' SP = SimParam$new(founderPop)
#' \dontshow{SP$nThreads = 1L}
#' SP$addTraitAD(10, meanDD=0.5)
#' SP$setVarE(h2=0.5)
#' SP$addSnpChip(10)
#'
#' #Create population
#' pop = newPop(founderPop, simParam=SP)
#'
#' #Run GS model, then refit with its variance components held fixed,
#' #which replaces RRBLUP_D2 with useEM=FALSE
#' ans = RRBLUP_D(pop, simParam=SP)
#' ans = RRBLUP_D(pop, varComp=ans, estVarComp=FALSE, simParam=SP)
#' pop = setEBV(pop, ans, simParam=SP)
#'
#' #Evaluate accuracy
#' cor(gv(pop), ebv(pop))
#'
#' @export
RRBLUP_D2 = function(pop, traits=1, use="pheno", snpChip=1,
                     useQtl=FALSE, maxIter=10, Va=NULL, Vd=NULL,
                     Ve=NULL, useEM=TRUE, tol=1e-6,
                     simParam=NULL, nThreads=NULL, ...){
  .checkPopClass(pop)
  .Deprecated(msg=numberedDeprecation("RRBLUP_D2", "RRBLUP_D", "c(Va, Vd)"))
  simParam = getSimParam(simParam)
  nThreads = .getNThreads(nThreads, simParam)

  y = getResponse(pop=pop,trait=traits,use=use,
                  simParam=simParam,nThreads=nThreads,...)

  # varA and varE are unnamed and indexed by position, so the numeric
  # index is taken before traits is replaced by its name.
  traitIndex = convertTraitsToIndex(traits, simParam)
  traits = convertTraitsToNames(traits, simParam)

  fixEff = as.integer(factor(pop@fixEff))

  chip = .gsLoci(simParam, snpChip, useQtl)
  nLoci = chip@nLoci
  lociPerChr = chip@lociPerChr
  lociLoc = chip@lociLoc

  # Sort out Va, Vd and Ve
  if(is.null(traitIndex)){
    if(is.null(Va)){
      Va = var(y)/nLoci
    }
    if(is.null(Vd)){
      Vd = var(y)/nLoci
    }
    if(is.null(Ve)){
      Ve = var(y)/2
    }
  }else{
    stopifnot("this model fits a single trait, so traits must give one trait"=
                length(traits)==1)
    if(is.null(Va)){
      Va = 2*simParam$varA[traitIndex]/nLoci
      if(is.na(Va)){
        Va = var(y)/nLoci
      }
    }
    if(is.null(Vd)){
      Vd = 2*simParam$varA[traitIndex]/nLoci
      if(is.na(Vd)){
        Vd = var(y)/nLoci
      }
    }
    if(is.null(Ve)){
      Ve = simParam$varE[traitIndex]
      if(is.na(Ve)){
        Ve = var(y)/2
      }
    }
  }

  #Fit model
  stopifnot("this model fits a single trait, so the response must have one column"=
              ncol(y)==1)
  fitRead = .fitLoci(pop, lociPerChr, lociLoc, simParam, nThreads)
  ans = callRRBLUP_D2(y, fixEff, fitRead$pop, lociPerChr,
                      fitRead$lociLoc, maxIter, Va, Vd, Ve, tol, useEM,
                      nThreads)

  bv = new("TraitA",
           nLoci=nLoci,
           lociPerChr=lociPerChr,
           lociLoc=lociLoc,
           addEff=c(ans$alpha),
           intercept=c(ans$beta),
           name=paste0("est_BV_",traits))

  gv = new("TraitAD",
           nLoci=nLoci,
           lociPerChr=lociPerChr,
           lociLoc=lociLoc,
           addEff=c(ans$a),
           domEff=c(ans$d),
           intercept=c(ans$mu),
           name=paste0("est_GV_",traits))

  output = new("RRsol",
               bv = list(bv),
               gv = list(gv),
               female = as.list(NULL),
               male = as.list(NULL),
               Vu = as.matrix(ans$Vu),
               Ve = as.matrix(ans$Ve),
               model = "RRBLUP_D")

  return(output)
}

#' @title RR-BLUP GCA Model
#'
#' @description
#' Fits an RR-BLUP model that estimates separate marker effects for
#' females and males, for predicting the GCA of parents of single cross
#' hybrids. One trait is fitted with a single trait model and several traits
#' with a multiple trait model; see details for both.
#'
#' @param pop a \code{\link{Pop-class}} to serve as the training population
#' @param traits an integer indicating the trait or traits to model, a vector
#' of trait names, or a function of the traits returning a single value.
#' Several traits are fitted together as a multiple trait model. See details.
#' @param use train model using phenotypes "pheno", genetic values "gv",
#' estimated breeding values "ebv", breeding values "bv", or randomly "rand"
#' @param snpChip an integer indicating which SNP chip genotype
#' to use
#' @param useQtl should QTL genotypes be used instead of a SNP chip.
#' If TRUE, snpChip specifies which trait's QTL to use, and thus these
#' QTL may not match the QTL underlying the phenotype supplied in traits.
#' @param maxIter maximum number of iterations. With solver "cg", it limits
#' the iterations of each conjugate gradient solve, and NULL gives 1000.
#' Otherwise it limits the iterations of the REML fit, and NULL gives 100.
#' @param solver how the model is solved. The default, "cg", solves it by
#' preconditioned conjugate gradient, which needs far less memory and is
#' faster for most training populations, and estimates the variance
#' components by REML with Monte Carlo traces. "direct" fits it directly, on
#' the variance matrix of the records or Henderson's mixed model equations,
#' gives the exact REML estimates, and can be the faster for one trait on
#' about a thousand records, or with twenty or more records per marker.
#' See details.
#' @param Vu the variances of the marker effects, one per random term. For
#' one trait, a vector, and for several traits, a list of covariance
#' matrices among the traits, one per term, or the block diagonal matrix held
#' in the Vu slot of a fit. Supplied with Ve, it is the value REML starts
#' from, or with estVarComp FALSE the value held fixed. If value is NULL,
#' REML uses its own starting values. See details.
#' @param Ve the error variance, or for several traits the covariance matrix
#' of the errors among traits, which must be positive definite. It is
#' supplied together with Vu; see Vu.
#' @param varComp an earlier fit of this model, from which Vu and Ve are
#' taken in place of supplying them. Not used together with Vu and Ve. The
#' fit must be of this model or of its counterpart ending in 2, to the same
#' number of traits, on the same markers. See Vu, estVarComp and the genomic
#' selection vignette.
#' @param estVarComp should the variance components be estimated by REML?
#' TRUE, the default, estimates them, starting from Vu and Ve, or varComp,
#' when they are supplied. FALSE holds the supplied values fixed and solves
#' only for the marker effects, so they must be supplied. See details.
#' @param simParam an object of class \code{\link{SimParam}}. If
#' \code{NULL}, the function uses the object named \code{SP} from the
#' global environment.
#' @param nThreads number of threads to use if OpenMP is available.
#' If \code{NULL}, the number is obtained from \code{simParam$nThreads}.
#' @param ... additional arguments if using a function for
#' traits
#' @param onMissing what to do when individuals have no value for the
#' traits. "error" stops, because a missing value usually means that
#' phenotypes were never set. "warning" fits the model without them and
#' warns, and "none" does so silently. Those individuals can still be
#' predicted with \code{\link{setEBV}}. If \code{NULL}, the value of
#' \code{simParam$onMissing} is used, which is "error" unless it has been
#' changed. When several traits are fitted, an individual with only some of
#' them recorded counts as missing for "error", and is otherwise kept in the
#' fit, with a warning for "warning". This argument occurs after
#' ..., so the argument name must be matched exactly.
#'
#' @details
#' \subsection{The model}{
#' The model is
#' \deqn{y = X\beta + M_fu_f + M_mu_m + e,}
#' where y holds the records, X is the design matrix of the fixed effects,
#' formed from the levels of the population's fixEff slot, \eqn{M_f} and
#' \eqn{M_m} hold the marker dosages an individual inherited from its female
#' and male parents, \eqn{u_f} and \eqn{u_m} their effects, and e the errors.
#' Fitting separate effects for each parent lets an allele be worth something
#' different depending on the heterotic pool it came from
#' \insertCite{massman2013Genomewide,dejong2023Comparison}{AlphaSimR}. The
#' marker effects are the BLUPs \insertCite{henderson1975Best}{AlphaSimR}
#' given variance components estimated by REML
#' \insertCite{patterson1971Recovery}{AlphaSimR}.
#' }
#'
#' \subsection{One trait}{
#' When traits gives a single trait, or is a function returning a single
#' value, \eqn{u_f \sim N(0, I\sigma^2_f)}, \eqn{u_m \sim N(0, I\sigma^2_m)}
#' and \eqn{e \sim N(0, I\sigma^2_e)}. The three variances are estimated by
#' average information REML
#' \insertCite{gilmour1995Average,johnson1995Restricted}{AlphaSimR}, with
#' EM-REML steps taken where an average information step fails to increase
#' the likelihood, for at most maxIter iterations. The model is fitted in
#' whichever of two equivalent forms is cheaper: on the variance matrix of the
#' records when there are fewer records than marker effects, and on
#' Henderson's mixed model equations otherwise.
#' }
#'
#' \subsection{Several traits}{
#' When traits gives more than one trait, the traits are fitted together as a
#' multiple trait model. Some traits can be missing on some individuals, see
#' the section on missing records in \code{\link{RRBLUP}}. The female
#' effects of each marker, its male effects and the
#' errors of each record each have an unstructured covariance matrix among
#' the traits. These are estimated by REML, with Newton steps using the
#' average information matrix \insertCite{gilmour1995Average}{AlphaSimR} and
#' an EM step in place of any Newton step that fails, for at most maxIter
#' iterations. The Vu slot of the result holds the covariance matrices of the
#' marker effects as a block diagonal matrix, with rows and columns named
#' "female:trait" and "male:trait".
#' }
#'
#' \subsection{Using the solution}{
#' The solution can be applied with \code{\link{setEBV}}:
#' \code{value="female"} or \code{value="male"} gives parental
#' predictions, while \code{value="gv"} predicts total hybrid genetic value.
#' These model predictions obviously differ from the observed cross means
#' returned by \code{\link{calcGCA}}.
#' }
#'
#' \subsection{Conjugate gradient}{
#' With solver "cg", the default, the model is fitted fast and in little
#' memory, also on training populations too large to fit directly. The mixed
#' model equations
#' of every random term and trait are solved together by preconditioned
#' conjugate gradient, iterating over the genotypes rather than over a stored
#' coefficient matrix \insertCite{stranden1999Solving}{AlphaSimR}, so memory
#' use stays close to the size of the genotypes. The preconditioner scales
#' each term and trait and deflates the largest eigenvalues of the
#' equations, as \code{\link{RRBLUP}} does with solver "cg", with the
#' eigenvectors estimated from the codes of every term on a subset of the
#' records. Given the variance components, the result is the BLUP of the
#' same model that is fitted when solver is "direct".
#'
#' The variance components are estimated by average information REML on
#' every record, with every solve done by conjugate gradient, unless they
#' are held fixed with estVarComp FALSE; supplied Vu and Ve otherwise only
#' start the REML. REML needs traces of the inverse of the mixed model
#' equations, which conjugate gradient does not give, so they are estimated
#' by Monte Carlo: five sets of records of every trait are simulated from
#' the model, drawn once per fit, and solved for along with the records at
#' every iteration. The simulated records are drawn from the simulation's
#' random numbers, so a fit is repeated exactly by \code{set.seed}, whatever
#' nThreads is. For several traits, each covariance matrix is kept positive
#' semidefinite, so a genetic correlation of one, or a term with no
#' variance, is reached without leaving the parameter space. The estimates
#' carry the Monte Carlo error of five samples, and so differ a little from
#' those of the direct fit, but the predictions barely do. In the authors'
#' testing of the three multikernel models with one and two traits, on
#' 1,000 to 50,000 records with 500 to 5,000 markers, the estimated breeding
#' values correlated with those of the direct fit above 0.995, and above
#' 0.998 from 2,000 records, and their accuracy differed from that of the
#' direct fit by at most 0.01. The error is largest on small training
#' populations, and larger still with little genetic variance, but the
#' choice of solver is mostly one of time and memory.
#'
#' Solver "direct" factors a square matrix by Cholesky decomposition at
#' every evaluation of the REML likelihood: the variance matrix of the
#' records, or Henderson's mixed model equations when the marker effects of
#' all the terms number fewer than about 1.25 times the records. Each
#' iteration of solver "cg" costs about the number of records times the
#' number of marker effects, for the records and the five simulated sets of
#' records together. In the authors' timings with one trait, solver "direct"
#' was the faster on about a thousand records with several thousand markers,
#' and when the records outnumbered the markers by about twenty times or
#' more: with 500 markers and 50,000 records it was about three times
#' faster. It was no faster with 500 markers and 5,000 records, or for two
#' traits on a thousand records. With a few thousand records and a few
#' thousand markers, solver "cg" was the faster by up to about ten times,
#' although the two were about even with 5,000 markers and 2,000 records.
#' Solver "direct" also depends more on the BLAS that R uses, because solver
#' "cg" takes its products with the genotypes without it.
#' }
#'
#' \subsection{Starting from an earlier fit}{
#' A model refitted to a population much like the one it was last fitted to,
#' such as the next cycle of a breeding program, can be given the earlier
#' fit as varComp, or its Vu and Ve. With estVarComp TRUE, the default, REML
#' starts from those values instead of its own, for one trait or several
#' and by either route, and reaches the same estimates, to within the
#' tolerance of its test of convergence. A variance of zero, or for several
#' traits a singular matrix, is first raised a little, so that REML can move
#' off it. Refitted to 8,000 records and 4,000 markers from a fit to the
#' 4,000 of the cycle before, the conjugate gradient fits of RRBLUP_D,
#' RRBLUP_GCA and RRBLUP_SCA took 2 or 3 REML iterations instead of 4 to 6,
#' and 25 to 50 percent less time, for one trait and two, with the same
#' accuracy. The direct fit of one trait took 24 percent less time, and of
#' two traits the same time, because most of it goes on decompositions that
#' do not depend on where REML starts.
#'
#' With estVarComp FALSE the values are held fixed, and only the marker
#' effects are solved for. With solver "cg" the solve is by conjugate
#' gradient, for any number of traits. With solver "direct" the mixed model
#' equations of one trait are solved directly, on whichever of the markers
#' and the records is cheaper, with Vu holding one variance per term. A
#' variance of zero,
#' as REML often estimates for a dominance term, leaves its term out. This
#' takes the place of \code{\link{RRBLUP_GCA2}} with useEM FALSE, which is
#' deprecated, and Vu is its VuF and VuM in that order.
#' }
#'
#' @references
#' \insertAllCited{}
#'
#' @examples
#' #Create founder haplotypes
#' founderPop = quickHaplo(nInd=10, nChr=1, segSites=20)
#'
#' #Set simulation parameters
#' SP = SimParam$new(founderPop)
#' \dontshow{SP$nThreads = 1L}
#' SP$addTraitA(10)
#' SP$setVarE(h2=0.5)
#' SP$addSnpChip(10)
#'
#' #Create population
#' pop = newPop(founderPop, simParam=SP)
#'
#' #Run GS model and set EBV
#' ans = RRBLUP_GCA(pop, simParam=SP)
#' pop = setEBV(pop, ans, simParam=SP)
#'
#' #Evaluate accuracy
#' cor(gv(pop), ebv(pop))
#'
#' #Run GS model directly
#' ans = RRBLUP_GCA(pop, solver="direct", simParam=SP)
#'
#' @export
RRBLUP_GCA = function(pop, traits=1, use="pheno", snpChip=1,
                      useQtl=FALSE, maxIter=NULL,
                      simParam=NULL, nThreads=NULL, ...,
                      solver=c("cg", "direct"), Vu=NULL, Ve=NULL, varComp=NULL,
                      estVarComp=TRUE, onMissing=NULL){
  .checkPopClass(pop)
  simParam = getSimParam(simParam)
  direct = .gsDirect(solver, ...)
  nThreads = .getNThreads(nThreads, simParam)

  rec = .gsRecords(pop, traits, use, onMissing, simParam, nThreads, ...)
  pop = rec$pop
  y = rec$y
  # A function of the traits can return a plain vector, which has no columns
  # to count
  y = as.matrix(y)

  traits = convertTraitsToNames(traits, simParam)

  fixEff = as.integer(factor(pop@fixEff))

  chip = .gsLoci(simParam, snpChip, useQtl)
  nLoci = chip@nLoci
  lociPerChr = chip@lociPerChr
  lociLoc = chip@lociLoc

  #Fit model
  nTraits = ncol(y)
  traits = responseNames(traits, nTraits)
  # Supplied variance components are held fixed with estVarComp FALSE, and
  # are otherwise the values REML starts from
  vc = suppliedVarComp(Vu, Ve, varComp, estVarComp, "RRBLUP_GCA", nTraits,
                       lociPerChr, lociLoc)
  if(is.null(maxIter)){
    maxIter = if(direct) 100L else 1000L
  }
  if(!direct){
    ans = .gsFitFast(callFastRRBLUP_GCA, 2L, y, fixEff, pop, lociPerChr,
                     lociLoc, vc, maxIter, estVarComp, simParam, nThreads)
  }else{
    fixedVc = numeric(0)
    if(!estVarComp){
      fixedVc = directVarComp(vc$Vu, vc$Ve, 2L, nTraits)
    }
    start = directStart(vc, 2L, nTraits, estVarComp)
    fitRead = .fitLoci(pop, lociPerChr, lociLoc, simParam, nThreads)
    ans = callRRBLUP_GCA(y, fixEff, fitRead$pop,
                         lociPerChr, fitRead$lociLoc, maxIter,
                         nThreads, fixedVc, start$Vu, start$Ve)
  }

  alpha1 = as.matrix(ans$alpha1)
  alpha2 = as.matrix(ans$alpha2)
  gv = female = male = vector("list",nTraits)

  for(i in seq_len(nTraits)){
    gv[[i]] = new("TraitA2",
                  nLoci=nLoci,
                  lociPerChr=lociPerChr,
                  lociLoc=lociLoc,
                  addEff=alpha1[,i],
                  addEffMale=alpha2[,i],
                  intercept=c(ans$mu)[i],
                  name=paste0("est_GV_",traits[i]))

    female[[i]] = new("TraitA",
                      nLoci=nLoci,
                      lociPerChr=lociPerChr,
                      lociLoc=lociLoc,
                      addEff=alpha1[,i],
                      intercept=c(ans$beta1)[i],
                      name=paste0("est_female_",traits[i]))

    male[[i]] = new("TraitA",
                    nLoci=nLoci,
                    lociPerChr=lociPerChr,
                    lociLoc=lociLoc,
                    addEff=alpha2[,i],
                    intercept=c(ans$beta2)[i],
                    name=paste0("est_male_",traits[i]))
  }

  if(nTraits>1){
    Vu = blockVu(ans$Vu, c("female","male"), traits)
  }else{
    Vu = as.matrix(ans$Vu)
  }

  output = new("RRsol",
               gv = gv,
               bv = as.list(NULL),
               female = female,
               male = male,
               Vu = Vu,
               Ve = traitMatrix(ans$Ve, traits),
               model = "RRBLUP_GCA")

  return(output)
}

#' @title RR-BLUP GCA Model 2
#'
#' @description
#' This function is deprecated. Use \code{\link{RRBLUP_GCA}}, which takes
#' known variance components as Vu and Ve or as an earlier fit in varComp.
#'
#' Fits the single trait model of \code{\link{RRBLUP_GCA}} with variance
#' components estimated by the EM algorithm, or taken as given. See details.
#'
#' @param pop a \code{\link{Pop-class}} to serve as the training population
#' @param traits an integer indicating the trait to model, a trait name, or a
#' function of the traits returning a single value.
#' @param use train model using phenotypes "pheno", genetic values "gv",
#' estimated breeding values "ebv", breeding values "bv", or randomly "rand"
#' @param snpChip an integer indicating which SNP chip genotype
#' to use
#' @param useQtl should QTL genotypes be used instead of a SNP chip.
#' If TRUE, snpChip specifies which trait's QTL to use, and thus these
#' QTL may not match the QTL underlying the phenotype supplied in traits.
#' @param maxIter maximum number of iterations for convergence.
#' @param VuF marker effect variance for females. If value is NULL, a
#' reasonable starting point is chosen automatically.
#' @param VuM marker effect variance for males. If value is NULL, a
#' reasonable starting point is chosen automatically.
#' @param Ve error variance. If value is NULL, a
#' reasonable starting point is chosen automatically.
#' @param useEM use EM to solve variance components. If false,
#' the initial values are considered true.
#' @param tol tolerance for EM algorithm convergence
#' @param simParam an object of class \code{\link{SimParam}}. If
#' \code{NULL}, the function uses the object named \code{SP} from the
#' global environment.
#' @param nThreads number of threads to use if OpenMP is available.
#' If \code{NULL}, the number is obtained from \code{simParam$nThreads}.
#' @param ... additional arguments if using a function for
#' traits
#'
#' @details
#' \subsection{The model}{
#' The model is the single trait model of \code{\link{RRBLUP_GCA}},
#' \deqn{y = X\beta + M_fu_f + M_mu_m + e,}
#' with \eqn{u_f \sim N(0, I\sigma^2_f)}, \eqn{u_m \sim N(0, I\sigma^2_m)}
#' and \eqn{e \sim N(0, I\sigma^2_e)}, where \eqn{M_f} and \eqn{M_m} hold
#' the marker dosages an individual inherited from its female and male
#' parents. The marker effects are the BLUPs
#' \insertCite{henderson1975Best}{AlphaSimR} given the variance components.
#' When useEM is TRUE, the variance components are estimated by EM-REML
#' \insertCite{dempster1977Maximum,patterson1971Recovery}{AlphaSimR},
#' starting from VuF, VuM and Ve and iterating until the change is below tol
#' or maxIter is reached. When useEM is FALSE, VuF, VuM and Ve are taken as
#' the true values. Only one trait can be modeled.
#' }
#'
#' \subsection{Replacing it}{
#' This function was for retraining a model cheaply when the variance
#' components are already known. \code{\link{RRBLUP_GCA}} now does the same:
#' called with an earlier fit as varComp, or with Vu=c(VuF, VuM) and Ve,
#' with estVarComp FALSE and solver "direct", it solves the mixed model
#' equations directly with
#' the solver of its own REML fit and gives the same result, to rounding,
#' as this function with useEM FALSE. With solver "cg" it does so for
#' several traits as well. When the variance components are unknown,
#' use \code{\link{RRBLUP_GCA}} without them: the EM algorithm here is
#' generally far slower than its average information REML, and the default
#' maxIter is typically too small for convergence. When the algorithm fails
#' to converge a warning is displayed and the last iteration is returned.
#' }
#'
#' \subsection{Using the solution}{
#' The solution can be applied with \code{\link{setEBV}}:
#' \code{value="female"} or \code{value="male"} gives parental
#' predictions, while \code{value="gv"} predicts total hybrid genetic value.
#' These model predictions obviously differ from the observed cross means
#' returned by \code{\link{calcGCA}}.
#' }
#'
#' @references
#' \insertAllCited{}
#'
#' @examples
#' #Create founder haplotypes
#' founderPop = quickHaplo(nInd=10, nChr=1, segSites=20)
#'
#' #Set simulation parameters
#' SP = SimParam$new(founderPop)
#' \dontshow{SP$nThreads = 1L}
#' SP$addTraitA(10)
#' SP$setVarE(h2=0.5)
#' SP$addSnpChip(10)
#'
#' #Create population
#' pop = newPop(founderPop, simParam=SP)
#'
#' #Run GS model, then refit with its variance components held fixed,
#' #which replaces RRBLUP_GCA2 with useEM=FALSE
#' ans = RRBLUP_GCA(pop, simParam=SP)
#' ans = RRBLUP_GCA(pop, varComp=ans, estVarComp=FALSE, simParam=SP)
#' pop = setEBV(pop, ans, simParam=SP)
#'
#' #Evaluate accuracy
#' cor(gv(pop), ebv(pop))
#'
#' @export
RRBLUP_GCA2 = function(pop, traits=1, use="pheno", snpChip=1,
                       useQtl=FALSE, maxIter=10, VuF=NULL, VuM=NULL,
                       Ve=NULL, useEM=TRUE, tol=1e-6,
                       simParam=NULL, nThreads=NULL, ...){
  .checkPopClass(pop)
  .Deprecated(msg=numberedDeprecation("RRBLUP_GCA2", "RRBLUP_GCA",
                                      "c(VuF, VuM)"))
  simParam = getSimParam(simParam)
  nThreads = .getNThreads(nThreads, simParam)

  y = getResponse(pop=pop,trait=traits,use=use,
                  simParam=simParam,nThreads=nThreads,...)

  # varA and varE are unnamed and indexed by position, so the numeric
  # index is taken before traits is replaced by its name.
  traitIndex = convertTraitsToIndex(traits, simParam)
  traits = convertTraitsToNames(traits, simParam)

  fixEff = as.integer(factor(pop@fixEff))

  chip = .gsLoci(simParam, snpChip, useQtl)
  nLoci = chip@nLoci
  lociPerChr = chip@lociPerChr
  lociLoc = chip@lociLoc

  # Sort out VuF, VuM and Ve
  if(is.null(traitIndex)){
    if(is.null(VuF)){
      VuF = var(y)/nLoci
    }
    if(is.null(VuM)){
      VuM = var(y)/nLoci
    }
    if(is.null(Ve)){
      Ve = var(y)/2
    }
  }else{
    stopifnot("this model fits a single trait, so traits must give one trait"=
                length(traits)==1)
    if(is.null(VuF)){
      VuF = 2*simParam$varA[traitIndex]/nLoci
      if(is.na(VuF)){
        VuF = var(y)/nLoci
      }
    }
    if(is.null(VuM)){
      VuM = 2*simParam$varA[traitIndex]/nLoci
      if(is.na(VuM)){
        VuM = var(y)/nLoci
      }
    }
    if(is.null(Ve)){
      Ve = simParam$varE[traitIndex]
      if(is.na(Ve)){
        Ve = var(y)/2
      }
    }
  }

  #Fit model
  stopifnot("this model fits a single trait, so the response must have one column"=
              ncol(y)==1)

  fitRead = .fitLoci(pop, lociPerChr, lociLoc, simParam, nThreads)
  ans = callRRBLUP_GCA2(y, fixEff, fitRead$pop,
                        lociPerChr, fitRead$lociLoc, maxIter,
                        VuF, VuM, Ve, tol, useEM,
                        nThreads)

  gv = new("TraitA2",
           nLoci=nLoci,
           lociPerChr=lociPerChr,
           lociLoc=lociLoc,
           addEff=c(ans$alpha1),
           addEffMale=c(ans$alpha2),
           intercept=c(ans$mu),
           name=paste0("est_GV_",traits))

  female = new("TraitA",
               nLoci=nLoci,
               lociPerChr=lociPerChr,
               lociLoc=lociLoc,
               addEff=c(ans$alpha1),
               intercept=c(ans$beta1),
               name=paste0("est_female_",traits))

  male = new("TraitA",
               nLoci=nLoci,
               lociPerChr=lociPerChr,
               lociLoc=lociLoc,
               addEff=c(ans$alpha2),
               intercept=c(ans$beta2),
             name=paste0("est_male_",traits))

  output = new("RRsol",
               gv = list(gv),
               bv = as.list(NULL),
               female = list(female),
               male = list(male),
               Vu = as.matrix(ans$Vu),
               Ve = as.matrix(ans$Ve),
               model = "RRBLUP_GCA")

  return(output)
}

#' @title RR-BLUP SCA Model
#'
#' @description
#' An extension of \code{\link{RRBLUP_GCA}} that adds dominance effects.
#' One trait is fitted with a single trait model and several traits with a
#' multiple trait model; see details for both. Only diploids are supported.
#' Note that we have not seen any consistent benefit of this model over
#' \code{\link{RRBLUP_GCA}}.
#'
#' @param pop a \code{\link{Pop-class}} to serve as the training population
#' @param traits an integer indicating the trait or traits to model, a vector
#' of trait names, or a function of the traits returning a single value.
#' Several traits are fitted together as a multiple trait model. See details.
#' @param use train model using phenotypes "pheno", genetic values "gv",
#' estimated breeding values "ebv", breeding values "bv", or randomly "rand"
#' @param snpChip an integer indicating which SNP chip genotype
#' to use
#' @param useQtl should QTL genotypes be used instead of a SNP chip.
#' If TRUE, snpChip specifies which trait's QTL to use, and thus these
#' QTL may not match the QTL underlying the phenotype supplied in traits.
#' @param maxIter maximum number of iterations. With solver "cg", it limits
#' the iterations of each conjugate gradient solve, and NULL gives 1000.
#' Otherwise it limits the iterations of the REML fit, and NULL gives 100.
#' @param solver how the model is solved. The default, "cg", solves it by
#' preconditioned conjugate gradient, which needs far less memory and is
#' faster for most training populations, and estimates the variance
#' components by REML with Monte Carlo traces. "direct" fits it directly, on
#' the variance matrix of the records or Henderson's mixed model equations,
#' gives the exact REML estimates, and can be the faster for one trait on
#' about a thousand records, or with twenty or more records per marker.
#' See details.
#' @param Vu the variances of the marker effects, one per random term. For
#' one trait, a vector, and for several traits, a list of covariance
#' matrices among the traits, one per term, or the block diagonal matrix held
#' in the Vu slot of a fit. Supplied with Ve, it is the value REML starts
#' from, or with estVarComp FALSE the value held fixed. If value is NULL,
#' REML uses its own starting values. See details.
#' @param Ve the error variance, or for several traits the covariance matrix
#' of the errors among traits, which must be positive definite. It is
#' supplied together with Vu; see Vu.
#' @param varComp an earlier fit of this model, from which Vu and Ve are
#' taken in place of supplying them. Not used together with Vu and Ve. The
#' fit must be of this model or of its counterpart ending in 2, to the same
#' number of traits, on the same markers. See Vu, estVarComp and the genomic
#' selection vignette.
#' @param estVarComp should the variance components be estimated by REML?
#' TRUE, the default, estimates them, starting from Vu and Ve, or varComp,
#' when they are supplied. FALSE holds the supplied values fixed and solves
#' only for the marker effects, so they must be supplied. See details.
#' @param simParam an object of class \code{\link{SimParam}}. If
#' \code{NULL}, the function uses the object named \code{SP} from the
#' global environment.
#' @param nThreads number of threads to use if OpenMP is available.
#' If \code{NULL}, the number is obtained from \code{simParam$nThreads}.
#' @param ... additional arguments if using a function for
#' traits
#' @param onMissing what to do when individuals have no value for the
#' traits. "error" stops, because a missing value usually means that
#' phenotypes were never set. "warning" fits the model without them and
#' warns, and "none" does so silently. Those individuals can still be
#' predicted with \code{\link{setEBV}}. If \code{NULL}, the value of
#' \code{simParam$onMissing} is used, which is "error" unless it has been
#' changed. When several traits are fitted, an individual with only some of
#' them recorded counts as missing for "error", and is otherwise kept in the
#' fit, with a warning for "warning". This argument occurs after
#' ..., so the argument name must be matched exactly.
#'
#' @details
#' \subsection{The model}{
#' The model is
#' \deqn{y = X\beta + hb + M_fu_f + M_mu_m + M_du_d + e,}
#' where y holds the records, X is the design matrix of the fixed effects,
#' formed from the levels of the population's fixEff slot, \eqn{M_f} and
#' \eqn{M_m} hold the marker dosages an individual inherited from its female
#' and male parents, \eqn{M_d} holds the dominance codings, \eqn{u_f},
#' \eqn{u_m} and \eqn{u_d} are their effects, and e the errors. h is each
#' individual's sum of dominance codings, and its fixed regression b
#' captures directional dominance, as in \code{\link{RRBLUP_D}}. The
#' dominance effects allow cross-specific deviations from the parents'
#' GCA \insertCite{massman2013Genomewide}{AlphaSimR}. The marker effects are
#' the BLUPs \insertCite{henderson1975Best}{AlphaSimR} given variance
#' components estimated by REML \insertCite{patterson1971Recovery}{AlphaSimR}.
#' }
#'
#' \subsection{One trait}{
#' When traits gives a single trait, or is a function returning a single
#' value, \eqn{u_f \sim N(0, I\sigma^2_f)}, \eqn{u_m \sim N(0, I\sigma^2_m)},
#' \eqn{u_d \sim N(0, I\sigma^2_d)} and \eqn{e \sim N(0, I\sigma^2_e)}. The
#' four variances are estimated by average information REML
#' \insertCite{gilmour1995Average,johnson1995Restricted}{AlphaSimR}, with
#' EM-REML steps taken where an average information step fails to increase
#' the likelihood, for at most maxIter iterations. The model is fitted in
#' whichever of two equivalent forms is cheaper: on the variance matrix of the
#' records when there are fewer records than marker effects, and on
#' Henderson's mixed model equations otherwise.
#' }
#'
#' \subsection{Several traits}{
#' When traits gives more than one trait, the traits are fitted together as a
#' multiple trait model. Some traits can be missing on some individuals, see
#' the section on missing records in \code{\link{RRBLUP}}. The female, male and dominance effects of each marker and the
#' errors of each record each have an unstructured covariance matrix among
#' the traits. These are estimated by REML, with Newton steps using the
#' average information matrix \insertCite{gilmour1995Average}{AlphaSimR} and
#' an EM step in place of any Newton step that fails, for at most maxIter
#' iterations. The Vu slot of the result holds the covariance matrices of the
#' marker effects as a block diagonal matrix, with rows and columns named
#' "female:trait", "male:trait" and "d:trait".
#' }
#'
#' \subsection{Using the solution}{
#' The solution can be applied with \code{\link{setEBV}}:
#' \code{value="female"} or \code{value="male"} gives parental
#' predictions, while \code{value="gv"} predicts total hybrid genetic value.
#' These model predictions obviously differ from the observed cross means
#' returned by \code{\link{calcGCA}}. The dominance effects contribute to
#' the predicted genetic value, but SCA's are not returned.
#' }
#'
#' \subsection{Conjugate gradient}{
#' With solver "cg", the default, the model is fitted fast and in little
#' memory, also on training populations too large to fit directly. The mixed
#' model equations
#' of every random term and trait are solved together by preconditioned
#' conjugate gradient, iterating over the genotypes rather than over a stored
#' coefficient matrix \insertCite{stranden1999Solving}{AlphaSimR}, so memory
#' use stays close to the size of the genotypes. The preconditioner scales
#' each term and trait and deflates the largest eigenvalues of the
#' equations, as \code{\link{RRBLUP}} does with solver "cg", with the
#' eigenvectors estimated from the codes of every term on a subset of the
#' records. Given the variance components, the result is the BLUP of the
#' same model that is fitted when solver is "direct".
#'
#' The variance components are estimated by average information REML on
#' every record, with every solve done by conjugate gradient, unless they
#' are held fixed with estVarComp FALSE; supplied Vu and Ve otherwise only
#' start the REML. REML needs traces of the inverse of the mixed model
#' equations, which conjugate gradient does not give, so they are estimated
#' by Monte Carlo: five sets of records of every trait are simulated from
#' the model, drawn once per fit, and solved for along with the records at
#' every iteration. The simulated records are drawn from the simulation's
#' random numbers, so a fit is repeated exactly by \code{set.seed}, whatever
#' nThreads is. For several traits, each covariance matrix is kept positive
#' semidefinite, so a genetic correlation of one, or a term with no
#' variance, is reached without leaving the parameter space. The estimates
#' carry the Monte Carlo error of five samples, and so differ a little from
#' those of the direct fit, but the predictions barely do. In the authors'
#' testing of the three multikernel models with one and two traits, on
#' 1,000 to 50,000 records with 500 to 5,000 markers, the estimated breeding
#' values correlated with those of the direct fit above 0.995, and above
#' 0.998 from 2,000 records, and their accuracy differed from that of the
#' direct fit by at most 0.01. The error is largest on small training
#' populations, and larger still with little genetic variance, but the
#' choice of solver is mostly one of time and memory.
#'
#' Solver "direct" factors a square matrix by Cholesky decomposition at
#' every evaluation of the REML likelihood: the variance matrix of the
#' records, or Henderson's mixed model equations when the marker effects of
#' all the terms number fewer than about 1.25 times the records. Each
#' iteration of solver "cg" costs about the number of records times the
#' number of marker effects, for the records and the five simulated sets of
#' records together. In the authors' timings with one trait, solver "direct"
#' was the faster on about a thousand records with several thousand markers,
#' and when the records outnumbered the markers by about twenty times or
#' more: with 500 markers and 50,000 records it was about three times
#' faster. It was no faster with 500 markers and 5,000 records, or for two
#' traits on a thousand records. With a few thousand records and a few
#' thousand markers, solver "cg" was the faster by up to about ten times,
#' although the two were about even with 5,000 markers and 2,000 records.
#' Solver "direct" also depends more on the BLAS that R uses, because solver
#' "cg" takes its products with the genotypes without it.
#' }
#'
#' \subsection{Starting from an earlier fit}{
#' A model refitted to a population much like the one it was last fitted to,
#' such as the next cycle of a breeding program, can be given the earlier
#' fit as varComp, or its Vu and Ve. With estVarComp TRUE, the default, REML
#' starts from those values instead of its own, for one trait or several
#' and by either route, and reaches the same estimates, to within the
#' tolerance of its test of convergence. A variance of zero, or for several
#' traits a singular matrix, is first raised a little, so that REML can move
#' off it. Refitted to 8,000 records and 4,000 markers from a fit to the
#' 4,000 of the cycle before, the conjugate gradient fits of RRBLUP_D,
#' RRBLUP_GCA and RRBLUP_SCA took 2 or 3 REML iterations instead of 4 to 6,
#' and 25 to 50 percent less time, for one trait and two, with the same
#' accuracy. The direct fit of one trait took 24 percent less time, and of
#' two traits the same time, because most of it goes on decompositions that
#' do not depend on where REML starts.
#'
#' With estVarComp FALSE the values are held fixed, and only the marker
#' effects are solved for. With solver "cg" the solve is by conjugate
#' gradient, for any number of traits. With solver "direct" the mixed model
#' equations of one trait are solved directly, on whichever of the markers
#' and the records is cheaper, with Vu holding one variance per term. A
#' variance of zero,
#' as REML often estimates for a dominance term, leaves its term out. This
#' takes the place of \code{\link{RRBLUP_SCA2}} with useEM FALSE, which is
#' deprecated, and Vu is its VuF, VuM and VuD in that order.
#' }
#'
#' @references
#' \insertAllCited{}
#'
#' @examples
#' #Create founder haplotypes
#' founderPop = quickHaplo(nInd=100, nChr=1, segSites=20)
#'
#' #Set simulation parameters
#' SP = SimParam$new(founderPop)
#' \dontshow{SP$nThreads = 1L}
#' SP$addTraitA(10)
#' SP$setVarE(h2=0.5)
#' SP$addSnpChip(10)
#'
#' #Create population
#' pop = newPop(founderPop, simParam=SP)
#'
#' #Run GS model and set EBV
#' ans = RRBLUP_SCA(pop, simParam=SP)
#' pop = setEBV(pop, ans, simParam=SP)
#'
#' #Evaluate accuracy
#' cor(gv(pop), ebv(pop))
#'
#' #Run GS model directly
#' ans = RRBLUP_SCA(pop, solver="direct", simParam=SP)
#'
#' @export
RRBLUP_SCA = function(pop, traits=1, use="pheno", snpChip=1,
                      useQtl=FALSE, maxIter=NULL,
                      simParam=NULL, nThreads=NULL, ...,
                      solver=c("cg", "direct"), Vu=NULL, Ve=NULL, varComp=NULL,
                      estVarComp=TRUE, onMissing=NULL){
  .checkPopClass(pop)
  simParam = getSimParam(simParam)
  direct = .gsDirect(solver, ...)
  nThreads = .getNThreads(nThreads, simParam)
  # The model splits each individual's genome into one maternal and one
  # paternal haplotype, which is the design of a diploid single cross
  if(pop@ploidy!=2L){
    stop("RRBLUP_SCA: only diploids are supported")
  }

  rec = .gsRecords(pop, traits, use, onMissing, simParam, nThreads, ...)
  pop = rec$pop
  y = rec$y
  # A function of the traits can return a plain vector, which has no columns
  # to count
  y = as.matrix(y)

  traits = convertTraitsToNames(traits, simParam)

  fixEff = as.integer(factor(pop@fixEff))

  chip = .gsLoci(simParam, snpChip, useQtl)
  nLoci = chip@nLoci
  lociPerChr = chip@lociPerChr
  lociLoc = chip@lociLoc

  #Fit model
  nTraits = ncol(y)
  traits = responseNames(traits, nTraits)
  # Supplied variance components are held fixed with estVarComp FALSE, and
  # are otherwise the values REML starts from
  vc = suppliedVarComp(Vu, Ve, varComp, estVarComp, "RRBLUP_SCA", nTraits,
                       lociPerChr, lociLoc)
  if(is.null(maxIter)){
    maxIter = if(direct) 100L else 1000L
  }
  if(!direct){
    ans = .gsFitFast(callFastRRBLUP_SCA, 3L, y, fixEff, pop, lociPerChr,
                     lociLoc, vc, maxIter, estVarComp, simParam, nThreads)
  }else{
    fixedVc = numeric(0)
    if(!estVarComp){
      fixedVc = directVarComp(vc$Vu, vc$Ve, 3L, nTraits)
    }
    start = directStart(vc, 3L, nTraits, estVarComp)
    fitRead = .fitLoci(pop, lociPerChr, lociLoc, simParam, nThreads)
    ans = callRRBLUP_SCA(y, fixEff, fitRead$pop,
                         lociPerChr, fitRead$lociLoc, maxIter,
                         nThreads, fixedVc, start$Vu, start$Ve)
  }

  a1 = as.matrix(ans$a1)
  a2 = as.matrix(ans$a2)
  d = as.matrix(ans$d)
  alpha1 = as.matrix(ans$alpha1)
  alpha2 = as.matrix(ans$alpha2)
  gv = female = male = vector("list",nTraits)

  for(i in seq_len(nTraits)){
    gv[[i]] = new("TraitA2D",
                  nLoci=nLoci,
                  lociPerChr=lociPerChr,
                  lociLoc=lociLoc,
                  addEff=a1[,i],
                  addEffMale=a2[,i],
                  domEff=d[,i],
                  intercept=c(ans$mu)[i],
                  name=paste0("est_GV_",traits[i]))

    female[[i]] = new("TraitA",
                      nLoci=nLoci,
                      lociPerChr=lociPerChr,
                      lociLoc=lociLoc,
                      addEff=alpha1[,i],
                      intercept=c(ans$beta1)[i],
                      name=paste0("est_female_",traits[i]))

    male[[i]] = new("TraitA",
                    nLoci=nLoci,
                    lociPerChr=lociPerChr,
                    lociLoc=lociLoc,
                    addEff=alpha2[,i],
                    intercept=c(ans$beta2)[i],
                    name=paste0("est_male_",traits[i]))
  }

  if(nTraits>1){
    Vu = blockVu(ans$Vu, c("female","male","d"), traits)
  }else{
    Vu = as.matrix(ans$Vu)
  }

  output = new("RRsol",
               gv = gv,
               bv = as.list(NULL),
               female = female,
               male = male,
               Vu = Vu,
               Ve = traitMatrix(ans$Ve, traits),
               model = "RRBLUP_SCA")

  return(output)
}

#' @title RR-BLUP SCA Model 2
#'
#' @description
#' This function is deprecated. Use \code{\link{RRBLUP_SCA}}, which takes
#' known variance components as Vu and Ve or as an earlier fit in varComp.
#'
#' Fits the single trait model of \code{\link{RRBLUP_SCA}} with variance
#' components estimated by the EM algorithm, or taken as given. Only
#' diploids are supported. See details.
#'
#' @param pop a \code{\link{Pop-class}} to serve as the training population
#' @param traits an integer indicating the trait to model, a trait name, or a
#' function of the traits returning a single value.
#' @param use train model using phenotypes "pheno", genetic values "gv",
#' estimated breeding values "ebv", breeding values "bv", or randomly "rand"
#' @param snpChip an integer indicating which SNP chip genotype
#' to use
#' @param useQtl should QTL genotypes be used instead of a SNP chip.
#' If TRUE, snpChip specifies which trait's QTL to use, and thus these
#' QTL may not match the QTL underlying the phenotype supplied in traits.
#' @param maxIter maximum number of iterations for convergence.
#' @param VuF marker effect variance for females. If value is NULL, a
#' reasonable starting point is chosen automatically.
#' @param VuM marker effect variance for males. If value is NULL, a
#' reasonable starting point is chosen automatically.
#' @param VuD marker effect variance for dominance. If value is NULL, a
#' reasonable starting point is chosen automatically.
#' @param Ve error variance. If value is NULL, a
#' reasonable starting point is chosen automatically.
#' @param useEM use EM to solve variance components. If false,
#' the initial values are considered true.
#' @param tol tolerance for EM algorithm convergence
#' @param simParam an object of class \code{\link{SimParam}}. If
#' \code{NULL}, the function uses the object named \code{SP} from the
#' global environment.
#' @param nThreads number of threads to use if OpenMP is available.
#' If \code{NULL}, the number is obtained from \code{simParam$nThreads}.
#' @param ... additional arguments if using a function for
#' traits
#'
#' @details
#' \subsection{The model}{
#' The model is the single trait model of \code{\link{RRBLUP_SCA}},
#' \deqn{y = X\beta + hb + M_fu_f + M_mu_m + M_du_d + e,}
#' with \eqn{u_f \sim N(0, I\sigma^2_f)}, \eqn{u_m \sim N(0, I\sigma^2_m)},
#' \eqn{u_d \sim N(0, I\sigma^2_d)} and \eqn{e \sim N(0, I\sigma^2_e)}, where
#' \eqn{M_f} and \eqn{M_m} hold the marker dosages an individual inherited
#' from its female and male parents, \eqn{M_d} the dominance codings, and h
#' is each individual's sum of dominance codings. The marker effects are the
#' BLUPs \insertCite{henderson1975Best}{AlphaSimR} given the variance
#' components. When useEM is TRUE, the variance components are estimated by
#' EM-REML \insertCite{dempster1977Maximum,patterson1971Recovery}{AlphaSimR},
#' starting from VuF, VuM, VuD and Ve and iterating until the change is below
#' tol or maxIter is reached. When useEM is FALSE, VuF, VuM, VuD and Ve are
#' taken as the true values. Only one trait can be modeled.
#' }
#'
#' \subsection{Replacing it}{
#' This function was for retraining a model cheaply when the variance
#' components are already known. \code{\link{RRBLUP_SCA}} now does the same:
#' called with an earlier fit as varComp, or with Vu=c(VuF, VuM, VuD) and Ve,
#' with estVarComp FALSE and solver "direct", it solves the mixed model
#' equations directly with
#' the solver of its own REML fit and gives the same result, to rounding,
#' as this function with useEM FALSE. With solver "cg" it does so for
#' several traits as well. When the variance components are unknown,
#' use \code{\link{RRBLUP_SCA}} without them: the EM algorithm here is
#' generally far slower than its average information REML, and the default
#' maxIter is typically too small for convergence. When the algorithm fails
#' to converge a warning is displayed and the last iteration is returned.
#' }
#'
#' \subsection{Using the solution}{
#' The solution can be applied with \code{\link{setEBV}}:
#' \code{value="female"} or \code{value="male"} gives parental
#' predictions, while \code{value="gv"} predicts total hybrid genetic value.
#' These model predictions obviously differ from the observed cross means
#' returned by \code{\link{calcGCA}}. The dominance effects contribute to
#' the predicted genetic value, but SCA's are not returned.
#' }
#'
#' @references
#' \insertAllCited{}
#'
#' @examples
#' #Create founder haplotypes
#' founderPop = quickHaplo(nInd=10, nChr=1, segSites=20)
#'
#' #Set simulation parameters
#' SP = SimParam$new(founderPop)
#' \dontshow{SP$nThreads = 1L}
#' SP$addTraitA(10)
#' SP$setVarE(h2=0.5)
#' SP$addSnpChip(10)
#'
#' #Create population
#' pop = newPop(founderPop, simParam=SP)
#'
#' #Run GS model, then refit with its variance components held fixed,
#' #which replaces RRBLUP_SCA2 with useEM=FALSE
#' ans = RRBLUP_SCA(pop, simParam=SP)
#' ans = RRBLUP_SCA(pop, varComp=ans, estVarComp=FALSE, simParam=SP)
#' pop = setEBV(pop, ans, simParam=SP)
#'
#' #Evaluate accuracy
#' cor(gv(pop), ebv(pop))
#'
#' @export
RRBLUP_SCA2 = function(pop, traits=1, use="pheno", snpChip=1,
                       useQtl=FALSE, maxIter=10, VuF=NULL, VuM=NULL,
                       VuD=NULL, Ve=NULL, useEM=TRUE, tol=1e-6,
                       simParam=NULL, nThreads=NULL, ...){
  .checkPopClass(pop)
  .Deprecated(msg=numberedDeprecation("RRBLUP_SCA2", "RRBLUP_SCA",
                                      "c(VuF, VuM, VuD)"))
  # The model splits each individual's genome into one maternal and one
  # paternal haplotype, which is the design of a diploid single cross
  if(pop@ploidy!=2L){
    stop("RRBLUP_SCA2: only diploids are supported")
  }
  simParam = getSimParam(simParam)
  nThreads = .getNThreads(nThreads, simParam)

  y = getResponse(pop=pop,trait=traits,use=use,
                  simParam=simParam,nThreads=nThreads,...)

  # varA and varE are unnamed and indexed by position, so the numeric
  # index is taken before traits is replaced by its name.
  traitIndex = convertTraitsToIndex(traits, simParam)
  traits = convertTraitsToNames(traits, simParam)

  fixEff = as.integer(factor(pop@fixEff))

  chip = .gsLoci(simParam, snpChip, useQtl)
  nLoci = chip@nLoci
  lociPerChr = chip@lociPerChr
  lociLoc = chip@lociLoc

  # Sort out VuF, VuM, VuD and Ve
  if(is.null(traitIndex)){
    if(is.null(VuF)){
      VuF = var(y)/nLoci
    }
    if(is.null(VuM)){
      VuM = var(y)/nLoci
    }
    if(is.null(VuD)){
      VuD = var(y)/nLoci/2
    }
    if(is.null(Ve)){
      Ve = var(y)/2
    }
  }else{
    stopifnot("this model fits a single trait, so traits must give one trait"=
                length(traits)==1)
    if(is.null(VuF)){
      VuF = 2*simParam$varA[traitIndex]/nLoci
      if(is.na(VuF)){
        VuF = var(y)/nLoci
      }
    }
    if(is.null(VuM)){
      VuM = 2*simParam$varA[traitIndex]/nLoci
      if(is.na(VuM)){
        VuM = var(y)/nLoci
      }
    }
    if(is.null(VuD)){
      VuD = simParam$varA[traitIndex]/nLoci
      if(is.na(VuD)){
        VuD = var(y)/nLoci/2
      }
    }
    if(is.null(Ve)){
      Ve = simParam$varE[traitIndex]
      if(is.na(Ve)){
        Ve = var(y)/2
      }
    }
  }

  #Fit model
  stopifnot("this model fits a single trait, so the response must have one column"=
              ncol(y)==1)
  fitRead = .fitLoci(pop, lociPerChr, lociLoc, simParam, nThreads)
  ans = callRRBLUP_SCA2(y, fixEff, fitRead$pop,
                        lociPerChr, fitRead$lociLoc, maxIter,
                        VuF, VuM, VuD, Ve, tol, useEM,
                        nThreads)

  gv = new("TraitA2D",
           nLoci=nLoci,
           lociPerChr=lociPerChr,
           lociLoc=lociLoc,
           addEff=c(ans$a1),
           addEffMale=c(ans$a2),
           domEff=c(ans$d),
           intercept=c(ans$mu),
           name=paste0("est_GV_",traits))

  female = new("TraitA",
               nLoci=nLoci,
               lociPerChr=lociPerChr,
               lociLoc=lociLoc,
               addEff=c(ans$alpha1),
               intercept=c(ans$beta1),
               name=paste0("est_female_",traits))

  male = new("TraitA",
             nLoci=nLoci,
             lociPerChr=lociPerChr,
             lociLoc=lociLoc,
             addEff=c(ans$alpha2),
             intercept=c(ans$beta2),
             name=paste0("est_male_",traits))

  output = new("RRsol",
               gv = list(gv),
               bv = as.list(NULL),
               female = list(female),
               male = list(male),
               Vu = as.matrix(ans$Vu),
               Ve = as.matrix(ans$Ve),
               model = "RRBLUP_SCA")

  return(output)
}

#' @title Set estimated breeding values (EBV)
#'
#' @description
#' Adds estimated values to a population's EBV slot using
#' output from a genomic selection model or from
#' \code{\link{pedBLUP}}.
#' The estimated values can be either estimated
#' breeding values, estimated genetic values, or
#' estimated general combining values.
#'
#' @param pop an object of \code{\link{Pop-class}}
#' @param solution an object of \code{\link{RRsol-class}} or
#' \code{\link{PedSol-class}}
#' @param value the genomic value to be estimated. Can be
#' either "gv", "bv", "female", or "male".
#' @param targetPop an optional target population that can
#' be used when value is "bv", "female", or "male". When
#' supplied, the values are calculated for targetPop rather
#' than the training population and centered on the mean of
#' its individuals; see Details.
#' @param append should estimated values be appended to
#' existing data in the EBV slot. If TRUE, a new column is
#' added. If FALSE, existing data is replaced with the
#' new estimates.
#' @param simParam an object of class \code{\link{SimParam}}. If
#' \code{NULL}, the function uses the object named \code{SP} from the
#' global environment.
#' @param nThreads number of threads to use if OpenMP is available.
#' If \code{NULL}, the number is obtained from \code{simParam$nThreads}.
#' @param onlyValues should only the estimated values be returned,
#' see return. When TRUE, append is ignored and the population is
#' not changed.
#'
#' @details
#' For a genomic selection model, value "bv" gives estimated breeding values
#' and values "female" and "male" estimated general combining abilities
#' (GCA). A GCA is on the scale of a single gamete, so it is half of a
#' breeding value when the two agree.
#'
#' With a targetPop, the estimated marker effects are used as if they were a
#' trait's effects, at any even ploidy. Value "bv" then uses the average
#' effects of the markers over targetPop's genotype frequencies, with loci
#' treated as independent, which is how \code{\link{genParam}} defines
#' breeding values. Without a targetPop, \code{\link{RRBLUP_D}} uses the
#' same definition for its training population, so supplying the training
#' population as targetPop gives the same values. Values
#' "female" and "male" give the expected genetic value of an individual's
#' progeny with a random individual of targetPop, which plays the role of
#' the mates, as \code{\link{gca}} defines it.
#'
#' The values are centered on what an individual of targetPop would have in
#' place of an individual of pop. When pop and targetPop differ in ploidy,
#' an individual of targetPop cannot take that place, and the values are
#' instead centered on an individual of pop's ploidy with Hardy-Weinberg
#' genotype frequencies at targetPop's allele frequencies.
#'
#' For output from \code{\link{pedBLUP}}, value "gv" gives the estimated
#' breeding value plus the estimate for the first level of the fixed
#' effects, and value "bv" gives the estimated breeding value centered on
#' the training population, or on targetPop when it is supplied. Values
#' "female" and "male" are not available. Individuals that were not in
#' the fitted pedigree get the average of their parents' estimates, which
#' is their best linear unbiased prediction. Such a fit is refused once
#' \code{\link[=SimParam-resetPed]{resetPed}} has discarded any of its
#' individuals, whose internal IDs can then belong to others, and with a
#' \code{\link{SimParam}} saved by an older version of AlphaSimR, which
#' does not record resets.
#'
#' @return Returns an object of \code{\link{Pop-class}} if
#' onlyValues=FALSE, if onlyValues=TRUE a matrix is returned
#'
#' @examples
#' #Create founder haplotypes
#' founderPop = quickHaplo(nInd=10, nChr=1, segSites=20)
#'
#' #Set simulation parameters
#' SP = SimParam$new(founderPop)
#' \dontshow{SP$nThreads = 1L}
#' SP$addTraitA(10)
#' SP$setVarE(h2=0.5)
#' SP$addSnpChip(10)
#'
#' #Create population
#' pop = newPop(founderPop, simParam=SP)
#'
#' #Run GS model and set EBV
#' ans = RRBLUP(pop, simParam=SP)
#' pop = setEBV(pop, ans, simParam=SP)
#'
#' #Evaluate accuracy
#' cor(gv(pop), ebv(pop))
#'
#' #Return the estimates without changing the population
#' est = setEBV(pop, ans, onlyValues=TRUE, simParam=SP)
#'
#' @export
setEBV = function(pop, solution, value="gv", targetPop=NULL,
                  append=FALSE, simParam=NULL, nThreads=NULL,
                  onlyValues=FALSE){
  simParam = getSimParam(simParam)
  nThreads = .getNThreads(nThreads, simParam)

  if(is(solution, "PedSol")){
    return(.setEBVPed(pop=pop, solution=solution, value=value,
                      targetPop=targetPop, append=append,
                      simParam=simParam, onlyValues=onlyValues))
  }

  nTraits = length(solution@gv)

  ebv = matrix(NA_real_,
               nrow=pop@nInd,
               ncol=nTraits)

  # Placeholder names
  colnames(ebv) = as.character(1:nTraits)

  value = tolower(value)

  if(value=="gv"){
    for(i in seq_len(nTraits)){
      tmp = .getGv(solution@gv[[i]], pop, simParam, nThreads)
      ebv[,i] = tmp[[1]]
      colnames(ebv)[i] = solution@gv[[i]]@name
    }

  }else if(value=="bv"){

    if(is.null(targetPop)){

      if(length(solution@bv)==0){
        stop("This genomic selection model does not produce breeding value estimates.")
      }
      
      for(i in seq_len(nTraits)){
        tmp = .getGv(solution@bv[[i]], pop, simParam, nThreads)
        ebv[,i] = tmp[[1]]
        colnames(ebv)[i] = solution@bv[[i]]@name
      }

    }else{
      
      for(i in seq_len(nTraits)){
        trait = solution@gv[[i]]
        if(.hasEffect(trait, "addEffMale")){
          stop("This genomic selection model does not produce breeding value estimates. Try value='male' or value='female' instead.")
        }

        trait = .targetValueTrait(trait, "bv", pop, targetPop,
                                  simParam, nThreads)

        tmp = .getGv(trait, pop, simParam, nThreads)
        ebv[,i] = tmp[[1]]

        # changing original name from "est_GV_..." to "est_BV_..."
        tmp = solution@gv[[i]]@name
        tmp = strsplit(tmp, "_")[[1]]
        tmp[2] = "BV"
        colnames(ebv)[i] = paste(tmp,collapse="_")
      }

    }

  }else if(value=="female"){

    if(is.null(targetPop)){

      if(length(solution@female)==0){
        stop("This genomic selection model does not produce GCA estimates for females.")
      }

      for(i in seq_len(nTraits)){
        tmp = .getGv(solution@female[[i]], pop, simParam, nThreads)
        ebv[,i] = tmp[[1]]
        colnames(ebv)[i] = solution@female[[i]]@name
      }

    }else{

      for(i in seq_len(nTraits)){
        trait = solution@gv[[i]]
        trait = .targetValueTrait(trait, "female", pop, targetPop,
                                  simParam, nThreads)

        tmp = .getGv(trait, pop, simParam, nThreads)
        ebv[,i] = tmp[[1]]

        # changing original name from "est_GV_..." to "est_female_..."
        tmp = solution@gv[[i]]@name
        tmp = strsplit(tmp, "_")[[1]]
        tmp[2] = "female"
        colnames(ebv)[i] = paste(tmp,collapse="_")
      }

    }

  }else if(value=="male"){

    if(is.null(targetPop)){

      if(length(solution@male)==0){
        stop("This genomic selection model does not produce GCA estimates for males.")
      }
      
      for(i in seq_len(nTraits)){
        tmp = .getGv(solution@male[[i]], pop, simParam, nThreads)
        ebv[,i] = tmp[[1]]
        colnames(ebv)[i] = solution@male[[i]]@name
      }

    }else{

      for(i in seq_len(nTraits)){
        trait = solution@gv[[i]]
        trait = .targetValueTrait(trait, "male", pop, targetPop,
                                  simParam, nThreads)

        tmp = .getGv(trait, pop, simParam, nThreads)
        ebv[,i] = tmp[[1]]

        # changing original name from "est_BV_..." to "est_male_..."
        tmp = solution@gv[[i]]@name
        tmp = strsplit(tmp, "_")[[1]]
        tmp[2] = "male"
        colnames(ebv)[i] = paste(tmp,collapse="_")
      }

    }

  }else{
    stop(paste0("value=",value," is not a valid option"))
  }

  if(onlyValues){
    return(ebv)
  }

  if(append){
    pop@ebv = cbind(pop@ebv,ebv)
  }else{
    pop@ebv = ebv
  }

  return(pop)
}

# A trait whose genetic values in pop are the values setEBV gives for one
# trait of a solution when a targetPop is supplied, centered on the mean of
# those values over the individuals of targetPop. When pop and targetPop
# differ in ploidy they are centered instead on an individual of pop's
# ploidy with Hardy-Weinberg genotype frequencies at targetPop's allele
# frequencies.
#
# trait: one trait of the solution, whose effects are the estimated marker
#   effects and whose loci are the markers
# value: "bv", "female" or "male", as for setEBV
# pop: the population the values are for, which sets the ploidy of the
#   returned trait
# targetPop: the population whose genotype frequencies define breeding
#   values for "bv", and the mates for "female" and "male"
# simParam, nThreads: as for setEBV
#
# Returns a TraitAD with the loci of trait, so that getGv of it in pop gives
# the values.
#
# For value "bv", the average effect of each locus is the regression of its
# genetic value on dosage over the genotype frequencies of targetPop, with
# loci treated as independent. That is how genParam defines breeding values
# and how RRBLUP_D sets them for its training population, so the two agree
# when targetPop is the training population.
#
# For value "female" or "male", the value is the expected genetic value of
# the progeny of a cross with a random individual of targetPop, as gca
# gives it. A parent of ploidy P and dosage x passes on a gamete of dosage g
# with E(g)=x/2 and E(g^2)=x/2+x(x-1)h(h-1)/(P(P-1)), h=P/2, when meiosis
# forms only bivalents. Quadrivalents add 2D(x/P-x(x-1)/(P(P-1))) to E(g^2),
# where D is the expected number of pairs of the gamete's copies that double
# reduction makes copies of the same homolog, as .quadTerms gives it for
# gca. The progeny's dominance code is (g+m)(Q-g-m)(2/Q)^2 for progeny
# ploidy Q and a mate's gamete of dosage m, so the value of a locus is
# c1*x+c2*x^2, plus terms of the mates alone, which centering removes.
# Dominance makes it quadratic in x unless P is 2, and the additive and
# dominance codes of pop's ploidy express it exactly.
.targetValueTrait = function(trait, value, pop, targetPop, simParam,
                             nThreads){
  read = .decodedGeno(targetPop, trait@lociPerChr, trait@lociLoc,
                      simParam, nThreads)
  # Moments of dosage in targetPop. The dosages are read a block of loci at
  # a time, so that a large targetPop with many markers is never held as one
  # matrix of doubles. Each locus's moments come from its own column, so the
  # block size does not change them.
  nLoci = length(read$lociLoc)
  m1 = m2 = m3 = numeric(nLoci)
  chr = rep(seq_along(read$lociPerChr), read$lociPerChr)
  blockSize = max(1L, as.integer(1e7%/%max(1L, targetPop@nInd)))
  for(start in seq.int(1L, by=blockSize, length.out=ceiling(nLoci/blockSize))){
    take = start:min(nLoci, start+blockSize-1L)
    X = getGeno(read$geno,
                tabulate(chr[take], nbins=length(read$lociPerChr)),
                read$lociLoc[take], nThreads)
    storage.mode(X) = "double"
    m1[take] = colMeans(X)
    m2[take] = colMeans(X^2)
    m3[take] = colMeans(X^3)
    rm(X)
  }
  P = pop@ploidy
  Pt = targetPop@ploidy
  a = trait@addEff
  if(.hasEffect(trait, "domEff")){
    d = trait@domEff
  }else{
    d = rep(0, length(a))
  }
  if(value=="bv"){
    # A locus's genetic value in targetPop is a*(2/Pt)*x+d*(2/Pt)^2*x*(Pt-x)
    # plus a constant. The threshold for a locus without variance is the
    # one genParam uses.
    varX = m2-m1^2
    covXG = a*(2/Pt)*varX + d*(2/Pt)^2*(Pt*varX-(m3-m1*m2))
    c1 = ifelse(varX>1e-14, covXG/varX, 0)
    c2 = rep(0, length(a))
  }else{
    if(P%%2!=0 || Pt%%2!=0){
      stop("You can not cross individuals with odd ploidy levels")
    }
    if(.hasEffect(trait, "addEffMale")){
      # A trait with separate effects for each parent codes each parent's
      # half of the progeny's haplotypes separately, (y-Q/4)*(4/Q) for a
      # gamete with dosage y, and the whole genotype for dominance
      if(P!=Pt){
        stop("pop and targetPop must have the same ploidy level for a trait with separate effects for each parent")
      }
      if(value=="male"){
        a = trait@addEffMale
      }
      Q = P
      addPart = a*(2/Q)
    }else{
      Q = (P+Pt)/2
      addPart = a/Q
    }
    h = P/2
    k = h*(h-1)/(P*(P-1))
    # Double reduction in pop's meiosis, on the map of the sex whose role
    # pop takes, or zero without quadrivalents
    female = value=="female"
    D = .quadTerms(if(female) simParam$femaleMap else simParam$maleMap,
                   .simGenLen(simParam, female=female),
                   if(female) simParam$femaleCentromere else
                     simParam$maleCentromere,
                   trait, P, numeric(), simParam)$Dr
    if(length(D)==0L){
      D = 0
    }
    mBar = m1/2 # Mean dosage of a gamete of targetPop
    c1 = addPart + d*(4/Q^2)*(Q/2-1/2+k-2*D/P-2*D/(P*(P-1))-mBar)
    c2 = -d*(4/Q^2)*(k-2*D/(P*(P-1)))
  }
  if(P==Pt){
    # The value of targetPop's individuals as if they were in pop's place,
    # which the values are centered on
    center = sum(c1*m1+c2*m2)
  }else{
    # An individual of targetPop cannot take the place of one of another
    # ploidy, so the reference is an individual of pop's ploidy with
    # Hardy-Weinberg genotype frequencies at targetPop's allele frequencies.
    # Its dosage is binomial, with mean P*q and variance P*q*(1-q).
    q = m1/Pt
    center = sum(c1*P*q+c2*(P*q*(1-q)+(P*q)^2))
  }
  # c1*x+c2*x^2 in the codes of ploidy P, (x-P/2)*(2/P) and x*(P-x)*(2/P)^2
  dNew = -c2*P^2/4
  aNew = (c1+c2*P)*P/2
  return(new("TraitAD",
             nLoci=trait@nLoci,
             lociPerChr=trait@lociPerChr,
             lociLoc=trait@lociLoc,
             addEff=aNew,
             domEff=dNew,
             intercept=sum(aNew)-center))
}

#' @title RRBLUP Memory Usage
#'
#' @description
#' Estimates the amount of RAM needed to fit one of AlphaSimR's genomic
#' selection models to a training population of a given size. The estimate
#' covers the matrices the solvers hold at their peak, which is what decides
#' whether a model can be fitted at all. It does not cover the population
#' object itself or anything else in the R session, so it is a lower bound
#' on what the whole simulation needs. Every model reads its markers
#' straight from the population's genotypes, so fitting one does not copy
#' the genotypes of the loci that are not markers.
#'
#' @param nInd the number of individuals in the training population
#' @param nMarker the number of markers per individual
#' @param model the model being fitted, given as the name of the function
#' that fits it. One of "RRBLUP", "RRBLUP2", "RRBLUP_D", "RRBLUP_D2",
#' "RRBLUP_GCA", "RRBLUP_GCA2", "RRBLUP_SCA" or "RRBLUP_SCA2".
#' The older values "REG", "GCA" and "SCA" are still accepted and are read as
#' "RRBLUP", "RRBLUP_GCA" and "RRBLUP_SCA", and "fastRRBLUP" is read as
#' "RRBLUP" with solver "cg".
#' @param nTraits the number of traits fitted at once.
#' \code{\link{RRBLUP}}, \code{\link{RRBLUP_D}},
#' \code{\link{RRBLUP_GCA}} and \code{\link{RRBLUP_SCA}} fit more than one;
#' the numbered models fit one.
#' @param nFixEff the number of fixed effect levels, which is the number of
#' distinct values in the population's fixEff slot.
#' @param solver the solver of \code{\link{RRBLUP}}, \code{\link{RRBLUP_D}},
#' \code{\link{RRBLUP_GCA}} and \code{\link{RRBLUP_SCA}}: "cg", conjugate
#' gradient, their default and this one's, or "direct". Ignored by every
#' other model.
#' @param estVarComp whether the variance components will be estimated. FALSE
#' is for a model with estVarComp FALSE, or a numbered model with useEM FALSE,
#' which solves without estimating them. With solver "direct" that is for one
#' trait only. Starting values do not change the memory needed.
#' @param nRecords the number of recorded values over every trait, when
#' several traits are fitted and some are missing on some individuals. If
#' \code{NULL}, every trait is recorded on every individual.
#' @param useEM deprecated, the former name of estVarComp
#'
#' @details
#' The models differ in what they have to hold in memory, and the differences
#' are large enough to decide which one is usable.
#'
#' \code{\link{RRBLUP}} with solver "direct" decomposes a square matrix whose dimensions are the
#' smaller of the number of records and the number of markers, because a
#' matrix and its transpose share their nonzero eigenvalues. Fitted to several
#' traits, it does the same, decomposing the cross product of the markers
#' when they are fewer than the records.
#'
#' The numbered models estimate variance components with Henderson's mixed
#' model equations, whose coefficient matrix is square with dimensions equal
#' to the number of fixed effects plus the number of random effects, so they
#' grow with the number of markers rather than the number of records.
#' Estimating variance components needs the trace of part of the inverse of
#' that matrix, which is reached through the inverse of its Cholesky factor,
#' so it costs one more matrix of the same size.
#'
#' With the variance components fixed, which is estVarComp FALSE, the numbered
#' models write the model on the records instead when there are fewer
#' records than marker effects, so their estimate depends on estVarComp, and
#' with estVarComp FALSE it grows with the number of records once the marker effects
#' outnumber them. The unnumbered models given Vu and Ve with solver "direct"
#' use the solver of the REML fit of the GCA, SCA and dominance models,
#' with a single term for \code{\link{RRBLUP}}, and are estimated as that
#' fit is, which is an upper bound.
#'
#' The four unnumbered models with solver "cg" hold the markers packed to
#' one bit per allele, assumed here to be a diploid's two bits per marker,
#' and no square matrix of the markers or the records. \code{\link{RRBLUP}}
#' has one random term, the dominance and GCA models two and the SCA model
#' three. Their iteration holds a few matrices of markers by terms and
#' traits. It also holds the eigenvectors its preconditioner deflates, each
#' with one value per marker, term and trait, in as much memory as 1,000
#' eigenvectors of one term and trait. The variance components are estimated
#' on every record, which
#' solves the records together with five sets of simulated records, so the
#' iteration holds six times as much, along with the random deviates the
#' simulated records are made from. Fewer than 1,000 individuals take more
#' sets, 5,000 divided by the number of individuals, rounded up, and at most
#' fifty, and
#' the iteration holds correspondingly more. Between the solves, the step for
#' several traits holds a vector of markers by terms and traits and a vector
#' of records by traits for each covariance parameter, whose number grows
#' with the square of the number of traits.
#'
#' The GCA, SCA and dominance models fit more than one random effect. They
#' work with whichever of two forms is cheaper: a square matrix of the
#' records, holding several of them when there are more marker effects than
#' records, or Henderson's equations, whose coefficient matrix grows with the
#' number of marker effects, when there are fewer. They are the most
#' demanding of the set when the marker effects outnumber the records.
#' Fitted to several traits, both forms grow with the number of traits: the
#' square matrix of the records has one row per record and trait, and
#' Henderson's equations one per marker effect and trait, so the memory
#' needed grows with the square of the number of traits. With missing
#' records the matrix of the records has one row per recorded value, and
#' \code{\link{RRBLUP}} is fitted in the same way as the other three. The
#' estimate then assumes that every combination of missing traits occurs.
#'
#' @return Returns an estimate for the required gigabytes of RAM
#'
#' @examples
#' RRBLUPMemUse(nInd=1000, nMarker=5000)
#'
#' # The same training data, fitted several ways
#' RRBLUPMemUse(nInd=5000, nMarker=2000, model="RRBLUP")
#' RRBLUPMemUse(nInd=5000, nMarker=2000, model="RRBLUP", solver="direct")
#' RRBLUPMemUse(nInd=5000, nMarker=2000, model="RRBLUP_SCA", solver="direct")
#' RRBLUPMemUse(nInd=5000, nMarker=2000, model="RRBLUP_SCA")
#'
#' # RRBLUP fitted directly with more markers than records, estimating the
#' # variance components and given them
#' RRBLUPMemUse(nInd=1000, nMarker=10000, model="RRBLUP", solver="direct")
#' RRBLUPMemUse(nInd=1000, nMarker=10000, model="RRBLUP", solver="direct",
#'              estVarComp=FALSE)
#'
#' @export
RRBLUPMemUse = function(nInd, nMarker, model="RRBLUP", nTraits=1L,
                        nFixEff=1L, solver=c("cg", "direct"),
                        estVarComp=TRUE, nRecords=NULL, useEM=NULL){
  solver = match.arg(solver)
  if(!is.null(useEM)){
    .Deprecated(msg="The useEM argument of RRBLUPMemUse is deprecated. Use estVarComp.")
    estVarComp = useEM
  }
  n = as.double(nInd)
  m = as.double(nMarker)
  q = as.double(nFixEff)
  nT = as.double(nTraits)

  # Names used before the models were named after their functions
  model = switch(toupper(model),
                 "REG" = "RRBLUP",
                 "GCA" = "RRBLUP_GCA",
                 "SCA" = "RRBLUP_SCA",
                 model)
  # fastRRBLUP was a function of its own before it became RRBLUP with
  # solver "cg"
  if(model=="fastRRBLUP"){
    model = "RRBLUP"
    solver = "cg"
  }
  direct = (solver=="direct")
  # Missing records make a difference only to a multiple trait fit, whose
  # number of patterns of recorded traits is at most that of every
  # combination of them
  partial = FALSE
  if(!is.null(nRecords)){
    if((length(nRecords)!=1L) || !is.finite(nRecords) || (nRecords<nInd) ||
       (nRecords>nInd*nTraits)){
      stop("nRecords must be between nInd and nInd times nTraits")
    }
    partial = (nRecords<nInd*nTraits)
  }
  nPattern = min(2^nT-1, n)
  # With solver "direct", a model given its variance components solves one trait
  # with the solver of its REML fit, which for RRBLUP is the multikernel
  # solver with one term rather than the spectral one, evaluated once. The
  # estimate for the REML fit holds a little more than a single evaluation
  # does, so it serves as an upper bound.
  fixedVc = direct & !estVarComp &
    (model %in% c("RRBLUP","RRBLUP_D","RRBLUP_GCA","RRBLUP_SCA"))
  if(fixedVc & (nTraits>1)){
    stop("variance components can be supplied for several traits only ",
         "when solver is \"cg\"")
  }

  # Genotypes are read as one byte per locus before being turned into
  # dosages, so both are held while the conversion runs
  genoBytes = n*m

  if((model=="RRBLUP") & !fixedVc & direct & !partial){
    if(nT>1){
      # The Newton steps of the REML fit work with square matrices over the
      # t*(t+1) parameters of Vu and Ve, which grow with the fourth power of
      # the number of traits: the average information, the Jacobian and
      # curvature of the Cholesky parameterization, the Hessian and a
      # product formed on the way to it, the Hessian's eigenvectors and the
      # eigensolver's workspace
      optimDoubles = 8*(nT*(nT+1))^2
      # The fixed effects: each likelihood evaluation holds a q by q inverse
      # per trait, and the current and trial points coexist, with a few
      # q by q temporaries and copies of the fixed design on the records,
      # its orthonormal basis, its rotation and its part in the null space
      fixDoubles = 2*nT*q^2+4*q^2+5*n*q
      if(m<n){
        # Rotation by the eigenvectors of the marker cross product, which is
        # held, symmetrized and copied into the eigensolver, with its
        # eigenvectors and their scaled copy, as for one trait, and the
        # eigenvectors of the record cross product formed from them, plus one
        # small inverse per record
        doubles = 2*n*m+5*m^2+nT^2*n+optimDoubles+fixDoubles
      }else{
        # Rotation by the eigenvectors of the record cross product, which
        # is held while a symmetrized copy is decomposed, with the
        # eigenvectors and the workspace of LAPACK's divide and conquer
        # routine, which is twice their size
        doubles = n*m+5*n^2+nT^2*n+optimDoubles+fixDoubles
      }
    }else if(m<n){
      # Decomposition of the marker cross product, which is copied into the
      # eigensolver, with its eigenvectors and two matrices derived from them
      doubles = n*m+5*m^2
    }else{
      # Decomposition of the record cross product, which is kept while a
      # copy is decomposed, with its eigenvectors and the workspace of
      # LAPACK's divide and conquer routine, which is twice their size
      doubles = n*m+5*n^2
    }
  }else if(model=="RRBLUP2"){
    if(estVarComp | (m<=n)){
      # Henderson's equations, whose coefficient matrix is the fixed effects
      # plus the markers. The EM algorithm also holds the inverse of its
      # Cholesky factor, because that is what supplies the trace it needs
      if(estVarComp){
        doubles = n*m+3*(q+m)^2
      }else{
        doubles = n*m+2*(q+m)^2
      }
    }else{
      # The model written on the records, which holds a square matrix of the
      # records instead. Reached only when the variance components are fixed
      # and there are fewer records than markers
      doubles = n*m+2*n^2
    }
  }else if(model %in% c("RRBLUP","RRBLUP_D","RRBLUP_GCA","RRBLUP_SCA") & !direct){
    nKernel = switch(model, RRBLUP=1, RRBLUP_SCA=3, 2)
    # No dosages are decoded. The markers are packed to one bit per allele,
    # a quarter of a byte per marker for a diploid
    genoBytes = n*m/4
    # The iteration: the stacked effects, residuals, preconditioned
    # residuals, search directions and their products, with a row per term
    # and trait; each term's effects and products on the scale of the traits
    # and its lookup tables; the cross products of the terms for every
    # marker; a few vectors of records per trait; and the fixed effects with
    # their orthonormal basis
    nR = nKernel*nT
    # The lookup tables of a pass of r rows, in doubles per marker and term:
    # two tables of 16 entries for each row and byte of 8 markers, or for a
    # single row, as every pass of one trait has, one table of 256 entries
    # for each byte, see tableRows in src/mmeFastMK.cpp. The workspace is
    # sized for each pass, so the larger of the two can be held at once.
    tabDoubles = function(r){
      if(r==1) 32 else 4*r
    }
    iterDoubles = 5*nR*m+(2*nT+tabDoubles(nT))*nKernel*m+nKernel^2*m+
      3*nT*n+2*(q+1)*n
    if(estVarComp){
      # REML on every record solves the records together with sets of
      # simulated records of every trait, each with its own copy of the
      # iteration's matrices, which also keeps each block's right hand side
      # and last effects, and holds the deviates the simulated records are
      # made from. The models take the number of sets from fastRemlControl,
      # which sets more of them for fewer individuals.
      nMC = fastRemlControl(n)[1]
      nB = 1+nMC
      drawDoubles = nMC*nT*(nKernel*m+n)
      solveDoubles = 7*nR*m*nB+
        (2*nT*nB+max(tabDoubles(nT*nB), tabDoubles(nT)))*nKernel*m+
        nKernel^2*m+3*nT*nB*n+2*(q+1)*n
      # Between the solves the blocks' effects and right hand sides are kept,
      # with one pass forward of every term's effects for the records and the
      # samples and its result on the records. The augmented step adds a
      # vector of records per trait and one of the iteration's matrices for
      # each covariance parameter, with a reduced copy of both, and solves
      # one system of the iteration's size.
      nFwd = (2*nKernel+nMC)*nT
      nFree = (nKernel+1)*nT*(nT+1)/2
      stepDoubles = 2*nB*nR*m+nKernel*nFwd*m+nFwd*n+nB*nT*n+
        2*nFree*(nT*n+nR*m)+5*nR*m+(2*nT+tabDoubles(nT))*nKernel*m+
        nKernel^2*m+3*nT*n+2*(q+1)*n
      iterDoubles = drawDoubles+max(solveDoubles, stepDoubles)
    }
    # The deflation of the preconditioner, built once the variance components
    # are known. It holds eigenvectors with a value for every term, trait and
    # marker, at most maxRank divided by the terms times traits of them, and
    # a copy of the residuals while it is applied. Building them decomposes
    # the smaller of two cross products: that of a subset of records and
    # traits, about as many as RRBLUP decomposes for one trait with solver
    # "cg", formed a panel of markers at a time, or that of every term,
    # trait and marker. Each peak below counts everything held at that point.
    precond = fastDeflation(n)
    nRow = min(max(floor(precond$nRecords/nT), 1), n)*nT
    nDir = nR*m
    k = min(floor(precond$maxRank/nR), min(nRow, nDir)-1)
    if(k<1){
      deflDoubles = 0
    }else if(nDir<nRow){
      # The whole panel with its cross product, then the cross product with
      # its eigenvectors and the workspace of LAPACK's divide and conquer
      # routine, twice their size, then the eigenvectors with the basis
      # taken from them and a copy of its columns
      buildDoubles = max(nRow*nDir+nDir^2, 4*nDir^2, nDir^2+2*nDir*k)
      deflDoubles = max(nDir*(k+1), buildDoubles)
    }else{
      # A panel with the cross product of the rows, then that cross product
      # with its eigenvectors and the workspace of the decomposition, then
      # the basis, the leading eigenvectors and a panel together while the
      # basis is filled, each panel's product with the eigenvectors taking a
      # temporary of its own before it is copied in
      width = nR*min(m, max(16, floor(8388608/(nRow*nR))))
      panel = nRow*width
      buildDoubles = max(nRow^2+panel, 4*nRow^2,
                         nDir*k+nRow*k+panel+width*k)
      deflDoubles = max(nDir*(k+1), buildDoubles)
    }
    doubles = iterDoubles+deflDoubles
    if(partial){
      # The whitened fixed effects of every trait, their orthonormal basis and
      # the copies its decomposition takes, and a copy of each block's records
      # while the fixed effects are absorbed: the records with each set of
      # simulated records, or one block for each covariance parameter in the
      # augmented step, whichever is more
      nBlock = if(estVarComp) max(1+nMC, (nKernel+1)*nT*(nT+1)/2) else 1
      doubles = doubles+4*(nT*n)*(nT*(q+1))+2*nT*n*nBlock
    }
  }else if(partial & (model %in% c("RRBLUP","RRBLUP_D","RRBLUP_GCA",
                                   "RRBLUP_SCA"))){
    nKernel = switch(model, RRBLUP=1, RRBLUP_SCA=3, 2)
    # The side is chosen by the costs of usePartialCoefficient in
    # src/mmeMultiKernel.cpp. Both hold the optimizer's square matrices over
    # the parameters and the working variates with their products with P.
    nRec = as.double(nRecords)
    nCoef = nT*(q+nKernel*m)
    nPar = (nKernel+1)*nT*(nT+1)/2
    optimDoubles = 8*nPar^2+2*n*nT*nPar
    if(nCoef^3+70*nPattern*nCoef^2 < nRec^3){
      # The dosages and a scaled copy of them, the design of all the effects,
      # its cross product for each pattern, and the coefficient matrix as for
      # complete records, with the right hand sides of the traces, which are
      # about as large, and their solution
      c = nT*q+nKernel*m
      doubles = 3*nKernel*n*m+nPattern*c^2+5*nCoef^2+optimDoubles
    }else{
      # The dosages and a scaled copy of them, the kernel of each term, and
      # the variance matrix of the recorded values as for complete records
      doubles = 2*nKernel*n*m+(nKernel+1)*n^2+5*nRec^2+optimDoubles
    }
  }else if(model %in% c("RRBLUP_D","RRBLUP_GCA","RRBLUP_SCA") & (nT>1)){
    nKernel = if(model=="RRBLUP_SCA") 3 else 2
    # The multiple trait form chooses between the same two sides, on the
    # costs of useCoefficientSide with a record and a coefficient per trait
    nRec = n*nT
    nCoef = nT*(q+nKernel*m)
    nPar = (nKernel+1)*nT*(nT+1)/2
    nEval = 10
    recordCost = nEval*(nRec^3+nRec^2*nCoef)
    coefCost = nRec*nCoef^2+nEval*(nCoef^3+nRec*nCoef*(nPar+2))
    # The optimizer's square matrices over the parameters, and the working
    # variates of the derivatives with their products with P, one vector of
    # records per parameter each
    optimDoubles = 8*nPar^2+2*nRec*nPar
    if(coefCost<recordCost){
      # The dosages and a scaled copy of them, the design of all the effects,
      # its cross product and that of each term, and the coefficient matrix
      # with the Cholesky factors of the current and trial points, its
      # inverse and the inverse of a factor
      c = q+nKernel*m
      doubles = 3*nKernel*n*m+(nKernel+1)*c^2+5*nCoef^2+optimDoubles
    }else{
      # The dosages and a scaled copy of them, the kernel of each term, and
      # the variance matrix of the records with the factors of the current
      # and trial points, the inverse of a factor and P
      doubles = 2*nKernel*n*m+nKernel*n^2+5*nRec^2+optimDoubles
    }
  }else if((model %in% c("RRBLUP_D","RRBLUP_GCA","RRBLUP_SCA")) | fixedVc){
    nKernel = switch(model, RRBLUP=1, RRBLUP_SCA=3, 2)
    # The solver works with whichever of the variance matrix of the records
    # and Henderson's equations is cheaper, and chooses by the same costs as
    # useCoefficientSide in src/mme.h
    nCoef = q+nKernel*m
    nEval = 10
    recordCost = nEval*(n^3+n^2*nCoef)
    coefCost = n*nCoef^2+nEval*(nCoef^3+n*nCoef*(nKernel+2))
    if(coefCost<recordCost){
      # Henderson's equations: a copy of the dosages as the design of all
      # the effects, its cross product, and the coefficient matrix with the
      # Cholesky factors of the current and trial points and the inverse of
      # a factor
      doubles = 2*nKernel*n*m+5*nCoef^2
    }else if(8*m<n){
      # The average information matrix is reached through the dosages
      doubles = 2*nKernel*n*m+(nKernel+3)*n^2
    }else{
      # and through square matrices of the records, which the REML fit keeps
      # for any term with at least an eighth as many markers as records
      doubles = nKernel*n*m+(3*nKernel+3)*n^2
    }
  }else if(model %in% c("RRBLUP_D2","RRBLUP_GCA2","RRBLUP_SCA2")){
    nKernel = if(model=="RRBLUP_SCA2") 3 else 2
    if(estVarComp){
      doubles = nKernel*n*m+3*(q+nKernel*m)^2
    }else if(n<(nKernel*m)){
      # With the variance components fixed and fewer records than marker
      # effects, the model is written on the records, which holds the
      # variance matrix of the records, its inverse and a product of a term
      # with its transpose on the way to it
      doubles = nKernel*n*m+3*n^2
    }else{
      doubles = nKernel*n*m+2*(q+nKernel*m)^2
    }
  }else{
    stop(paste0("model=",model," not recognized"))
  }

  # Using base 10 rather than base 2, which is the more conservative of the
  # two and leaves a little room for what is not counted here
  return((8*doubles+genoBytes)/10^9) #GB
}
