# Converts a matrix to integer type
# Intended for genotype matrices of raw type
convToImat = function(X){
  return(matrix(as.integer(X), nrow=nrow(X) ,ncol=ncol(X)))
}

# Returns the SimParam a function should use: the one supplied, or the object
# called SP in the global environment when none is. Every function that takes
# simParam calls this rather than looking up SP itself, so that a missing or
# invalid SimParam gives the same clear error everywhere instead of failing
# later with an unrelated message. The object is returned without cloning it,
# so it keeps the reference semantics of R6. Only the global environment is
# searched, not environments attached to the search path.
getSimParam = function(simParam=NULL){
  if(is.null(simParam)){
    simParam = get0("SP", envir=.GlobalEnv, inherits=FALSE)
    if(!inherits(simParam, "SimParam")){
      stop(paste("simParam was not supplied and there is no SimParam called",
                 "SP in the global environment. Supply simParam or create SP",
                 "with SimParam$new()"))
    }
  }else if(!inherits(simParam, "SimParam")){
    stop("simParam must be a SimParam object or NULL")
  }
  return(simParam)
}

# Returns the number of threads a function should use: the one supplied, as
# an integer, or the SimParam's default when none is
.getNThreads = function(nThreads, simParam){
  if(is.null(nThreads)){
    return(simParam$nThreads)
  }
  return(as.integer(nThreads))
}

# Stops with a clear error when a function that works on the individuals of
# a single population is given a MultiPop or a HybridPop. Without it, the
# function fails on the first slot the class lacks, with a message about the
# slot rather than about the input. A MultiPop holds populations rather than
# individuals, and a HybridPop holds only genetic values and phenotypes, with
# no genotypes, pedigree records or EBVs. The error is reported as coming
# from the function that called this one. It uses inherits rather than is,
# which takes several times as long, because it runs on every cross.
.checkPopClass = function(pop, multiPop=FALSE, hybridPop=FALSE,
                          call=sys.call(-1L)){
  if(!multiPop && inherits(pop, "MultiPop")){
    stop(simpleError(paste("a MultiPop is not accepted here; apply the",
                           "function to each population it holds"),
                     call))
  }
  if(!hybridPop && inherits(pop, "HybridPop")){
    stop(simpleError(paste("a HybridPop is not accepted here, because it",
                           "holds only genetic values and phenotypes"),
                     call))
  }
  invisible(NULL)
}

# Stops with a clear error when a population has no individuals, for the
# functions that have no sensible result for one, such as a variance. The
# error is reported as coming from the function that called this one.
.checkNotEmpty = function(pop, call=sys.call(-1L)){
  if(pop@nInd==0L){
    stop(simpleError("pop has no individuals", call))
  }
  invisible(NULL)
}

# Positions of the individuals with the given IDs, in the order the IDs are
# given. IDs need not be unique, so an ID shared by several individuals
# gives all of them, in population order. A membership mask with %in% is not
# used, because it returns the population's own order, collapses an ID asked
# for twice, and ignores an ID that is not there.
.matchId = function(i, id){
  take = match(i, id)
  if(anyNA(take)){
    stop("Trying to select invalid individuals")
  }
  if(anyDuplicated(id)==0L){
    return(take)
  }
  # Every position of each requested ID, grouped by ID
  hit = which(id%in%i)
  byId = split(hit, factor(id[hit], levels=unique(i)))
  return(unlist(byId[match(i, names(byId))], use.names=FALSE))
}

# Converts a cross plan given as a matrix of ids to one of row numbers in
# the female and male parents, the form the crossing functions use
.matchCrossPlan = function(crossPlan, femaleId, maleId){
  if(is.character(crossPlan)){
    crossPlan = cbind(match(crossPlan[,1],femaleId),
                      match(crossPlan[,2],maleId))
    if(any(is.na(crossPlan))){
      stop("Failed to match supplied IDs")
    }
  }
  return(crossPlan)
}

# Checks the level argument of the functions that flatten or merge a
# MultiPop
.checkLevel = function(level){
  if (!is.numeric(level) || length(level) != 1L || is.na(level) ||
      !is.finite(level) || level != trunc(level) ||
      abs(level) > .Machine$integer.max) {
    stop("`level` must be a single non-NA integer value.")
  }
  invisible(NULL)
}

#' @rdname isFemale
#' @title Test if individuals of a population are female or male
#'
#' @description Test if individuals of a population are female or male
#'
#' @param x \code{\link{Pop-class}}
#'
#' @return logical
#'
#' @examples
#' founderGenomes <- quickHaplo(nInd = 3, nChr = 1, segSites = 100)
#' SP <- SimParam$new(founderGenomes)
#' \dontshow{SP$nThreads = 1L}
#' SP$setSexes(sexes = "yes_sys")
#' pop <- newPop(founderGenomes, simParam = SP)
#'
#' isFemale(pop)
#' isMale(pop)
#'
#' pop[isFemale(pop)]
#' pop[isFemale(pop)]@sex
#'
#' @export
isFemale <- function(x) {
  if (isPop(x)) {
    ret <- x@sex == "F"
  } else {
    stop("Argument x must be a Pop class object!")
  }
  return(ret)
}

##Test

#' @describeIn isFemale Test if individuals of a population are female or male
#' @export
isMale <- function(x) {
  if (isPop(x)) {
    ret <- x@sex == "M"
  } else {
    stop("Argument x must be a Pop class object!")
  }
  return(ret)
}

#' @title Get pedigree
#'
#' @description
#' Returns the population's pedigree, giving each individual both by the
#' name in its id slot and by its internal ID. NULL is returned if the
#' input population lacks the required information.
#' With \code{nGen} greater than 1, ancestors are added
#' from the pedigree recorded in \code{\link{SimParam}}.
#'
#' @param pop a population
#' @param nGen number of generations of pedigree to return, counting
#' \code{pop} itself as the first. The default of 1 returns the
#' individuals in \code{pop} only, and 2 adds their parents. A larger
#' value, or \code{Inf} for all ancestors, follows the pedigree
#' recorded in \code{simParam}, which requires pedigree tracking to be
#' turned on with \code{SimParam$setTrackPed(TRUE)} before the
#' individuals were created.
#' @param simParam an object of \code{\link{SimParam}}. If
#' \code{NULL}, the function uses the object named \code{SP} from the
#' global environment. With \code{nGen} equal to 1 it is only used for
#' the parents' internal IDs, and if none is found those are \code{NA}.
#'
#' @details
#' The names in the first three columns come from the id, mother and
#' father slots of \code{pop}, and the internal IDs in the last three
#' come from the pedigree recorded in \code{simParam}. The two are kept
#' apart because they can differ.
#'
#' A name is the one an individual has in \code{pop}, which need not be
#' the name it was created with: \code{\link{pedigreeCross}} gives the
#' individuals it returns the names in the pedigree supplied to it,
#' including founders sampled from another population. Only the
#' individuals in \code{pop} have names that are known, so with
#' \code{nGen} greater than 1 the ancestors outside \code{pop} have
#' \code{NA} in the name columns and are identified by internal ID
#' alone. An internal ID is unique within a simulation and never
#' changes.
#'
#' The parents can also differ. The slots of a population made by
#' \code{\link{self}} or \code{\link{makeDH}} with
#' \code{keepParents=TRUE} name the parents of the individuals that
#' were selfed, while the pedigree in \code{simParam} always records
#' the immediate parents. The mother and father columns keep the
#' names in the slots, so on such a row they name different
#' individuals from motherIid and fatherIid. With \code{nGen} greater
#' than 1 the pedigree is walked through the internal IDs, so every
#' meiosis, including each generation of selfing and each doubled
#' haploid, counts as one generation.
#'
#' With \code{nGen} equal to 1, the returned pedigree has one row per
#' individual in \code{pop}, in the same order. The internal ID columns
#' are \code{NA} where they are not known: all three for a population
#' that has no internal IDs, such as a \code{\link{HybridPop-class}},
#' and the parents' for a simulation that is not tracking the
#' pedigree.
#'
#' With \code{nGen} greater than 1, the returned pedigree contains the
#' individuals in \code{pop} and their ancestors up to \code{nGen - 1}
#' generations back, each once, ordered so that parents come before
#' their progeny. The internal ID columns then form a complete
#' pedigree: ancestors whose own parents are not included have their
#' parents given as 0, as do founders. If \code{pop} holds the same
#' individual more than once under different names, the first is used
#' with a warning.
#'
#' @return a data.frame with columns id, mother, father, iid,
#' motherIid and fatherIid, or NULL. The first three are names, with
#' an unknown parent as "0", and the last three are internal IDs, with
#' an unknown parent as 0.
#'
#' @examples
#' # Create a founder population
#' founderPop = quickHaplo(2,1,2)
#'
#' # Set simulation parameters
#' SP = SimParam$new(founderPop)
#' \dontshow{SP$nThreads = 1L}
#'
#' # Create a population
#' pop = newPop(founderPop, simParam=SP)
#'
#' # Get the pedigree. The parents' internal IDs are NA because the
#' # pedigree is not being tracked.
#' getPed(pop)
#'
#' # Returns NULL when a population lacks a pedigree
#' getPed(founderPop)
#'
#' # Pedigree for more than one generation, which needs pedigree
#' # tracking from the start of the simulation
#' SP = SimParam$new(founderPop)
#' \dontshow{SP$nThreads = 1L}
#' SP$setTrackPed(TRUE)
#' pop = newPop(founderPop, simParam=SP)
#' pop2 = randCross(pop, nCrosses=2, simParam=SP)
#' pop3 = randCross(pop2, nCrosses=2, simParam=SP)
#' getPed(pop3, nGen=2, simParam=SP)
#'
#' @export
getPed = function(pop, nGen=1, simParam=NULL){
  if(!(is.numeric(nGen) && length(nGen)==1L && !is.na(nGen) && nGen>=1 &&
       (is.infinite(nGen) || nGen==round(nGen)))){
    stop("nGen must be a whole number of at least 1, or Inf")
  }
  if(!(.hasSlot(pop, "id") &
       .hasSlot(pop, "mother") &
       .hasSlot(pop, "father"))){
    return(NULL)
  }
  hasIid = .hasSlot(pop, "iid")

  if(nGen==1){
    # The names have always been available without a SimParam, so the
    # internal IDs are added where they can be found rather than required
    iid = if(hasIid) pop@iid else rep(NA_integer_, length(pop@id))
    parentIid = matrix(NA_integer_, nrow=length(iid), ncol=2L)
    if(hasIid){
      if(is.null(simParam)){
        simParam = get0("SP", envir=.GlobalEnv, inherits=FALSE)
        if(!inherits(simParam, "SimParam")){
          simParam = NULL
        }
      }else{
        simParam = getSimParam(simParam)
      }
      if(!is.null(simParam) && .pedCoversIid(simParam, iid)){
        ped = simParam$pedigree
        parentIid[] = as.integer(ped[iid,1:2])
      }
    }
    df = data.frame(id = pop@id,
                    mother = pop@mother,
                    father = pop@father,
                    iid = iid,
                    motherIid = parentIid[,1],
                    fatherIid = parentIid[,2])
    return(df)
  }

  simParam = getSimParam(simParam)
  if(!hasIid){
    stop("nGen > 1 needs internal IDs, which this population lacks")
  }
  if(!simParam$isTrackPed){
    stop("nGen > 1 needs pedigree tracking; turn it on with ",
         "SimParam$setTrackPed(TRUE) before creating individuals")
  }
  if(!.pedCoversIid(simParam, pop@iid)){
    stop("pop contains individuals not recorded in simParam's pedigree")
  }
  ped = simParam$pedigree

  # Walk up the recorded pedigree one generation at a time. An individual
  # already reached is not walked again, so each appears once however many
  # paths lead to it.
  keep = logical(nrow(ped))
  cur = unique(pop@iid)
  keep[cur] = TRUE
  gen = 1
  while(gen<nGen && length(cur)>0L){
    cur = unique(c(ped[cur,1:2]))
    # Drop unknown parents (0) first: keep[0] returns nothing, which would
    # misalign the two conditions when founders and non-founders are
    # reached in the same generation
    cur = cur[cur>0L]
    cur = cur[!keep[cur]]
    keep[cur] = TRUE
    gen = gen + 1
  }

  # Parents always have smaller internal IDs than their progeny, so
  # ordering by internal ID puts parents first. A parent left outside the
  # walk is reported as unknown.
  iid = which(keep)
  parentIid = function(x){
    x = as.integer(x)
    x[x>0L & !keep[pmax(x,1L)]] = 0L
    x
  }

  # Names are taken from pop, because the pedigree's row names are the
  # names individuals were created with, which pedigreeCross or the user
  # may since have changed. An ancestor outside pop has no known name.
  take = match(iid, pop@iid)
  inPop = which(!is.na(take))
  if(anyDuplicated(pop@iid)){
    first = match(pop@iid, pop@iid)
    if(any(pop@id!=pop@id[first] | pop@mother!=pop@mother[first] |
           pop@father!=pop@father[first])){
      warning("pop holds the same individual under different names; ",
              "the first is used")
    }
  }
  name = function(slotValue){
    out = rep(NA_character_, length(iid))
    out[inPop] = slotValue[take[inPop]]
    out
  }
  df = data.frame(id = name(pop@id),
                  mother = name(pop@mother),
                  father = name(pop@father),
                  iid = iid,
                  motherIid = parentIid(ped[iid,1]),
                  fatherIid = parentIid(ped[iid,2]))
  return(df)
}

# Whether the pedigree recorded in simParam can be read by internal ID for
# the individuals given. It can only if tracking has been on since the
# first individual was created: tracking turned on later with force=TRUE,
# or off for a while, leaves the pedigree shorter than the internal IDs
# handed out, and its rows then belong to other individuals.
.pedCoversIid = function(simParam, iid){
  if(!simParam$isTrackPed){
    return(FALSE)
  }
  nPed = nrow(simParam$pedigree)
  nPed==simParam$lastId && !anyNA(iid) && all(iid>=1L & iid<=nPed)
}


#' @title Selection intensity
#'
#' @description
#' Calculates the standardized selection intensity
#'
#' @param p the proportion of individuals selected
#'
#' @examples
#' selInt(0.1)
#'
#' @export
selInt = function(p){
  return(dnorm(qnorm(1-p))/p)
}

#' @title Calculate Smith-Hazel weights
#'
#' @description
#' Calculates weights for Smith-Hazel index given economic weights
#' and phenotypic and genotypic variance-covariance matrices.
#'
#' @param econWt vector of economic weights
#' @param varG the genetic variance-covariance matrix
#' @param varP the phenotypic variance-covariance matrix
#'
#' @return a vector of weights for calculating index values
#'
#' @examples
#' G = 1.5*diag(2)-0.5
#' E = diag(2)
#' P = G+E
#' wt = c(1,1)
#' smithHazel(wt, G, P)
#'
#' @export
smithHazel = function(econWt,varG,varP){
  return(solve(varP)%*%varG%*%econWt)
}

#' @title Selection index
#'
#' @description
#' Calculates values of a selection index given trait values and
#' weights. This function is intended to be used in combination with
#' selection functions working on populations such as
#' \code{\link{selectInd}}.
#'
#' @param Y a matrix of trait values
#' @param b a vector of weights
#' @param scale should Y be scaled and centered
#'
#' @examples
#' #Create founder haplotypes
#' founderPop = quickHaplo(nInd=10, nChr=1, segSites=10)
#'
#' #Set simulation parameters
#' SP = SimParam$new(founderPop)
#' \dontshow{SP$nThreads = 1L}
#' #Model two genetically correlated traits
#' G = 1.5*diag(2)-0.5 #Genetic correlation matrix
#' SP$addTraitA(10, mean=c(0,0), var=c(1,1), corA=G)
#' SP$setVarE(h2=c(0.5,0.5))
#'
#' #Create population
#' pop = newPop(founderPop, simParam=SP)
#'
#' #Calculate Smith-Hazel weights
#' econWt = c(1, 1)
#' b = smithHazel(econWt, varG(pop), varP(pop))
#'
#' #Selection 2 best individuals using Smith-Hazel index
#' #selIndex is used as a trait
#' pop2 = selectInd(pop, nInd=2, trait=selIndex,
#'                  simParam=SP, b=b)
#'
#' @export
selIndex = function(Y,b,scale=FALSE){
  if(scale){
    return(scale(Y)%*%b)
  }
  return(Y%*%b)
}

#' @title Edit genome
#'
#' @description
#' Edits selected loci of selected individuals to a homozygous
#' state for either the 1 or 0 allele. The gv slot is recalculated to
#' reflect any changes due to editing, but other slots remain the same.
#'
#' @param pop an object of \code{\link{Pop-class}}
#' @param ind a vector of individuals to edit
#' @param chr a vector of chromosomes to edit.
#' Length must match length of segSites.
#' @param segSites a vector of segregating sites to edit. Length must
#' match length of chr.
#' @param allele either 0 or 1 for desired allele
#' @param simParam an object of class \code{\link{SimParam}}. If
#' \code{NULL}, the function uses the object named \code{SP} from the
#' global environment.
#' @param nThreads number of threads to use if OpenMP is available.
#' If \code{NULL}, the number is obtained from \code{simParam$nThreads}.
#'
#' @return Returns an object of \code{\link{Pop-class}}
#'
#' @examples
#' #Create founder haplotypes
#' founderPop = quickHaplo(nInd=2, nChr=1, segSites=10)
#'
#' #Set simulation parameters
#' SP = SimParam$new(founderPop)
#' \dontshow{SP$nThreads = 1L}
#' SP$addTraitA(10)
#'
#' #Create population
#' pop = newPop(founderPop, simParam=SP)
#'
#' #Change individual 1 to homozygous for the 1 allele
#' #at locus 1, chromosome 1
#' pop2 = editGenome(pop, ind=1, chr=1, segSites=1,
#'                   allele=1, simParam=SP)
#'
#' @export
editGenome = function (pop, ind, chr, segSites, allele, simParam = NULL,
                       nThreads=NULL) {
  simParam = getSimParam(simParam)
  nThreads = .getNThreads(nThreads, simParam)
  ind = unique(as.integer(ind))
  stopifnot("ind must index individuals in pop"=all(ind %in% (1:pop@nInd)))
  chr = as.integer(chr)
  segSites = as.integer(segSites)
  stopifnot("chr and segSites must have the same length"=
              length(chr) == length(segSites))
  allele = as.integer(allele)
  stopifnot("allele must be 0 or 1"=all(allele == 0L | allele == 1L))
  allele = as.raw(allele)
  if(length(allele) == 1L){
    allele = rep(allele, length(segSites))
  }
  stopifnot("allele must have length 1 or the same length as segSites"=
              length(allele) == length(segSites))
  # Genotypes in the dense layout, decoded first for the individuals to be
  # edited if pop is stored by founder haplotype
  edit = .editableGeno(pop, ind, simParam, nThreads)
  for (selChr in unique(chr)) {
    sel = which(chr == selChr)
    for (i in sel) {
      BYTE = (segSites[i] - 1L)%/%8L + 1L
      BIT = (segSites[i] - 1L)%%8L + 1L
      for (selInd in edit$pos[ind]) {
        for (j in seq_len(pop@ploidy)) {
          TMP = edit$geno[[selChr]][BYTE, j, selInd]
          TMP = rawToBits(TMP)
          TMP[BIT] = allele[i]
          TMP = packBits(TMP)
          edit$geno[[selChr]][BYTE, j, selInd] = TMP
          edit$touched[(selInd-1L)*pop@ploidy + j, selChr] = TRUE
        }
      }
    }
  }
  pop = .storeEditedGeno(pop, edit, simParam)
  PHENO = pop@pheno
  EBV = pop@ebv
  pop = resetPop(pop = pop, simParam = simParam, nThreads=nThreads)
  pop@pheno = PHENO
  pop@ebv = EBV
  return(pop)
}

#' @title Edit genome - the top QTL
#'
#' @description
#' Edits the top QTL (with the largest additive effect) to a homozygous
#' state for the allele that increases the trait, or decreases it when
#' \code{increase} is \code{FALSE}. QTL already homozygous for that allele
#' and QTL with no additive effect are not edited, so fewer than \code{nQtl}
#' QTL may be edited. The gv slot is recalculated to reflect any changes due
#' to editing, but other slots remain the same.
#'
#' @param pop an object of \code{\link{Pop-class}}
#' @param ind a vector of individuals to edit
#' @param nQtl number of QTL to edit
#' @param trait which trait effects should guide selection of the top QTL,
#' given as an integer or a trait name
#' @param increase should the trait value be increased or decreased
#' @param simParam an object of class \code{\link{SimParam}}. If
#' \code{NULL}, the function uses the object named \code{SP} from the
#' global environment.
#' @param nThreads number of threads to use if OpenMP is available.
#' If \code{NULL}, the number is obtained from \code{simParam$nThreads}.
#'
#' @return Returns an object of \code{\link{Pop-class}}
#'
#' @examples
#' #Create founder haplotypes
#' founderPop = quickHaplo(nInd=2, nChr=1, segSites=10)
#'
#' #Set simulation parameters
#' SP = SimParam$new(founderPop)
#' \dontshow{SP$nThreads = 1L}
#' SP$addTraitA(10)
#'
#' #Create population
#' pop = newPop(founderPop, simParam=SP)
#'
#' #Change up to 10 loci for individual 1
#' pop2 = editGenomeTopQtl(pop, ind=1, nQtl=10, simParam=SP)
#'
#' @export
editGenomeTopQtl = function(pop, ind, nQtl, trait = 1, increase = TRUE,
                            simParam = NULL, nThreads=NULL) {
  simParam = getSimParam(simParam)
  nThreads = .getNThreads(nThreads, simParam)
  trait = convertTraitsToIndex(trait, simParam)
  stopifnot("trait must be a single trait"=length(trait) == 1L,
            "trait must be between 1 and nTraits"=
              trait > 0L && trait <= simParam$nTraits)
  ind = unique(as.integer(ind))
  stopifnot("ind must index individuals in pop"=all(ind %in% (1:pop@nInd)))
  nQtl = as.integer(nQtl)
  stopifnot("nQtl must be between 1 and the trait's number of QTL"=
              nQtl > 0 & nQtl <= simParam$traits[[trait]]@nLoci)

  findTopQtl = function(pop, ind, nQtl, trait, increase, simParam,
                        nThreads) {
    # @title Find the top non fixed QTL for use in editGenome()
    # @param pop an object of \code{\link{Pop-class}}
    # @param ind a vector of individuals to edit
    # @param nQtl number of QTL to edit
    # @param trait which trait effects should guide selection of the top QTL
    # @param increase should the trait value be increased or decreased
    # @param simParam an object of \code{\link{SimParam}}
    # @return: a list of four vectors with the:
    #         first  indicating which QTL (of all genome QTL) are the top,
    #         second indicating which segsite (of all segsites within a chromosome) are the top,
    #         third  indicating chromosome of the QTL
    #         fourth indicates which allele we want to fix (edit to)
    QtlGeno = pullQtlGeno(pop=pop[ind],trait=trait,simParam=simParam,
                          nThreads=nThreads)

    QtlEff = simParam$traits[[trait]]@addEff
    ret = vector(mode = "list", length = 4)
    ret[[1]] = ret[[2]] = ret[[3]] = ret[[4]] = rep(NA, times = nQtl)
    QtlEffRank = order(abs(QtlEff), decreasing = TRUE)
    nQtlInd = 0
    Qtl = 0

    while (nQtlInd < nQtl) {
      Qtl = Qtl + 1
      # QTL are ranked by the size of their effect, so the first one with
      # no effect means that none of the rest can change the trait either.
      # Editing them would spend edits without changing the genetic value.
      if(Qtl>ncol(QtlGeno) || QtlEff[QtlEffRank[Qtl]] == 0){
        ret[[1]] = ret[[1]][seq_len(nQtlInd)]
        ret[[2]] = ret[[2]][seq_len(nQtlInd)]
        ret[[3]] = ret[[3]][seq_len(nQtlInd)]
        ret[[4]] = ret[[4]][seq_len(nQtlInd)]
        nQtl = nQtlInd
        break()
      }
      QtlGenoLoc = QtlGeno[QtlEffRank[Qtl]]
      if (QtlEff[QtlEffRank[Qtl]] > 0) {
        targetAllele = if (increase) 1 else 0
      } else {
        targetAllele = if (increase) 0 else 1
      }
      if ((targetAllele == 1 && QtlGenoLoc < pop@ploidy) ||
          (targetAllele == 0 && QtlGenoLoc > 0)) {
        nQtlInd = nQtlInd + 1
        ret[[1]][nQtlInd] = QtlEffRank[Qtl]
        ret[[2]][nQtlInd] = simParam$traits[[trait]]@lociLoc[QtlEffRank[Qtl]]
        ret[[4]][nQtlInd] = targetAllele
      }
    }

    # Locate QTL segsite to chromosomes
    tmp = cumsum(simParam$traits[[trait]]@lociPerChr)
    for (Qtl in seq_len(nQtl)) {
      ret[[3]][Qtl] = which(ret[[1]][Qtl] <= tmp)[1]
    }
    ret
  }

  for (ind2 in ind) {
    targetQtl = findTopQtl(pop = pop, ind = ind2, nQtl = nQtl, trait = trait,
                           increase = increase, simParam = simParam,
                           nThreads = nThreads)
    pop = editGenome(pop = pop,
                     ind = ind2,
                     chr = targetQtl[[3]],
                     segSites = targetQtl[[2]],
                     allele = targetQtl[[4]],
                     simParam = simParam,
                     nThreads = nThreads)
  }
  return(pop)
}

#' @title Usefulness criterion
#'
#' @description Calculates the usefulness criterion
#'
#' @param pop an object of \code{\link{Pop-class}} or
#' \code{\link{HybridPop-class}}
#' @param trait the trait for selection. Either a number indicating
#' a single trait or a function returning a vector of length nInd.
#' @param use select on genetic values (\code{gv}, default), estimated
#' breeding values (\code{ebv}), breeding values (\code{bv}),
#' or phenotypes (\code{pheno})
#' @param p the proportion of individuals selected
#' @param selectTop selects highest values if true.
#' Selects lowest values if false.
#' @param simParam an object of class \code{\link{SimParam}}. If
#' \code{NULL}, the function uses the object named \code{SP} from the
#' global environment.
#' @param nThreads number of threads to use if OpenMP is available.
#' If \code{NULL}, the number is obtained from \code{simParam$nThreads}.
#' @param ... additional arguments if using a function for
#' trait
#'
#' @return Returns a numeric value
#'
#' @examples
#' #Create founder haplotypes
#' founderPop = quickHaplo(nInd=2, nChr=1, segSites=10)
#'
#' #Set simulation parameters
#' SP = SimParam$new(founderPop)
#' \dontshow{SP$nThreads = 1L}
#' SP$addTraitA(10)
#'
#' #Create population
#' pop = newPop(founderPop, simParam=SP)
#'
#' #Determine usefulness of population
#' usefulness(pop, simParam=SP)
#'
#' #Should be equivalent to GV of best individual
#' max(gv(pop))
#'
#' @export
usefulness = function(pop,trait=1,use="gv",p=0.1,
                      selectTop=TRUE,simParam=NULL,nThreads=NULL,...){
  .checkPopClass(pop)
  simParam = getSimParam(simParam)
  nThreads = .getNThreads(nThreads, simParam)
  response = getResponse(pop=pop, trait=trait, use=use,
                         simParam=simParam, nThreads=nThreads, ...)
  response = sort(response, decreasing=selectTop)
  response = response[1:ceiling(p*length(response))]
  return(mean(response))
}

#' @title Linear transformation matrix
#'
#' @description
#' Creates an m by m linear transformation matrix that
#' can be applied to n by m uncorrelated deviates
#' sampled from a standard normal distribution to produce
#' correlated deviates with an arbitrary correlation
#' of R. If R is not positive semi-definite, the function
#' applies smoothing and returns a warning (see details).
#'
#' @param R a correlation matrix
#'
#' @details
#' An eigendecomposition is applied to the correlation
#' matrix and used to test if it is positive semi-definite.
#' If the matrix is not positive semi-definite, it is not a
#' valid correlation matrix. In this case, smoothing is
#' applied to the matrix (as described in the 'cor.smooth' function of
#' the 'psych' library) to obtain a valid correlation matrix.
#' The resulting deviates will thus not exactly match the
#' desired correlation, but will hopefully be close if the
#' input matrix wasn't too far removed from a valid
#' correlation matrix.
#'
#'
#' @keywords internal
transMat = function(R){
  # Check if matrix is symmetric
  # Stop if it is not
  nameR = deparse(substitute(R))
  if(!isSymmetric(R)){
    stop(nameR, " is not a symmetric matrix")
  }

  # R may be a covariance matrix rather than a correlation matrix, so the
  # scale is taken out before anything else. The smoothing below calls
  # cov2cor and compares eigenvalues against a fixed tolerance, neither of
  # which is meaningful until the diagonal is one.
  scale = sqrt(diag(as.matrix(R)))
  if(any(scale<=0)){
    stop(nameR, " must have a positive diagonal")
  }
  corR = R/tcrossprod(scale)

  # Check if matrix is positive semi-definite
  # Provide a warning if it is not
  eig = eigen(corR, symmetric=TRUE)

  # Relative to the largest eigenvalue, because an absolute tolerance is
  # only the right size for a matrix whose entries are already order one.
  tol = ncol(corR)*max(abs(eig$values))*.Machine$double.eps

  if(min(eig$values)<tol){
    warning("Matrix is not positive semi-definite, see ?transMat for details")
    # Performing correlation matrix smoothing
    eig$values[eig$values<tol] = 100*tol
    m = ncol(corR)
    totVar = sum(eig$values)
    eig$values = eig$values * m/totVar
    newR = eig$vectors%*%diag(eig$values)%*%t(eig$vectors)
    newR = cov2cor(newR)
    eig = eigen(newR, symmetric=TRUE)
  }

  # Symmetric square root of the correlation matrix, with the scale put
  # back so that crossprod of the result returns R and not corR.
  L = t(eig$vectors %*%
          (t(eig$vectors)*sqrt(pmax(eig$values, 0)))
  )

  return(L %*% diag(scale, nrow=length(scale)))
}

#' @title Add Random Mutations
#'
#' @description
#' Adds random mutations to individuals in a
#' population. Note that any existing phenotypes
#' or EBVs are kept. Thus, the user will need to run
#' \code{\link{setPheno}} and/or \code{\link{setEBV}}
#' to generate new phenotypes or EBVs that reflect
#' changes introduced by the new mutations.
#'
#' @param pop an object of \code{\link{Pop-class}}
#' @param mutRate rate of new mutations
#' @param returnPos should the positions of mutations be returned
#' @param simParam an object of class \code{\link{SimParam}}. If
#' \code{NULL}, the function uses the object named \code{SP} from the
#' global environment.
#' @param nThreads number of threads to use if OpenMP is available.
#' If \code{NULL}, the number is obtained from \code{simParam$nThreads}.
#' @param ... arguments passed on to the method, or to another package's
#' \code{mutate} when pop is not a population. See details.
#'
#' @return an object of \code{\link{Pop-class}} if
#' returnPos=FALSE or a list containing a
#' \code{\link{Pop-class}} and a data.frame containing the
#' positions of mutations if returnPos=TRUE
#'
#' @details
#' \code{mutate} is a generic, and dispatches on its first argument. This
#' is so that attaching AlphaSimR does not take \code{mutate} away from a
#' package that also provides one, such as dplyr. Anything that is not a
#' \code{\link{Pop-class}} is passed on to the next \code{mutate} on the
#' search path, and an error is raised only when there is no other one to
#' pass it to.
#'
#' The reverse is not true. If AlphaSimR is attached first and another
#' package providing \code{mutate} is attached after it, that package's
#' function is found first and this one is not reached. Call
#' \code{AlphaSimR::mutate} in that case.
#'
#' @examples
#' #Create founder haplotypes
#' founderPop = quickHaplo(nInd=2, nChr=1, segSites=10)
#'
#' #Set simulation parameters
#' SP = SimParam$new(founderPop)
#' \dontshow{SP$nThreads = 1L}
#' SP$addTraitA(10)
#'
#' #Create population
#' pop = newPop(founderPop, simParam=SP)
#' hapBefore = pullSegSiteHaplo(pop, simParam=SP)
#'
#' #Introduce mutations
#' mutate(pop, mutRate = 0.1, returnPos=TRUE, simParam=SP)
#' pop = mutate(pop, mutRate = 0.1, simParam=SP)
#' hapAfter = pullSegSiteHaplo(pop, simParam=SP)
#' hapAfter - hapBefore
#'
#' @rdname mutate
#' @export
setGeneric("mutate", function(pop, ...) standardGeneric("mutate"))

# This is the package's only setGeneric. The generic and both of its
# methods are kept in this one file because DESCRIPTION has no Collate
# field, so files are sourced in alphabetical order and a method defined
# in an earlier file would not find the generic. Moving either method
# elsewhere means adding Collate.

#' @rdname mutate
#' @export
setMethod("mutate",
          signature(pop = "Pop"),
          function(pop, mutRate=2.5e-8, returnPos=FALSE, simParam=NULL,
                   nThreads=NULL){
  simParam = getSimParam(simParam)
  nThreads = .getNThreads(nThreads, simParam)

  # Mutation history variable
  IND=NULL; CHR=NULL; HAP=NULL; SITE=NULL

  # Number of haplotypes per chromosome
  nHap = pop@nInd*pop@ploidy

  # Number of total sites
  s = sum(pop@nLoci)

  # Number of mutations per haplotype
  nMut = rbinom(nHap, s, mutRate)

  if(any(nMut>0L)){
    # Genotypes in the dense layout, decoded first for the individuals to
    # be mutated if pop is stored by founder haplotype
    edit = .editableGeno(pop, (which(nMut>0L)-1L)%/%pop@ploidy + 1L,
                         simParam, nThreads)
    for(take in which(nMut>0L)){
      # Determine haplotype and individual
      ind = (take-1L)%/%pop@ploidy + 1L
      hap = (take-1L)%%pop@ploidy + 1L

      # Sample mutation sites
      sites = sample.int(size = nMut[take], n = s)

      # Resolve all mutations. sites comes back from sample.int in no
      # particular order and the walk below only ever moves forward, so
      # the search has to start from the first chromosome each time.
      for(i in sites){
        chr = 1L
        # Find chromosome
        repeat{
          if(i > sum(pop@nLoci[1L:chr])){
            chr = chr + 1L
          }else{
            break
          }
        }

        # Find site
        if(chr>1L){
          site = i - sum(pop@nLoci[1L:(chr-1L)])
        }else{
          site = i
        }

        # Create mutation
        BYTE = (site-1L)%/%8L + 1L
        BIT = (site-1L)%%8L + 1L
        TMP = edit$geno[[chr]][BYTE,hap,edit$pos[ind]]
        TMP = rawToBits(TMP)
        TMP[BIT] = ifelse(TMP[BIT], as.raw(0L), as.raw(1L))
        TMP = packBits(TMP)
        edit$geno[[chr]][BYTE,hap,edit$pos[ind]] = TMP
        edit$touched[(edit$pos[ind]-1L)*pop@ploidy + hap, chr] = TRUE

        # Record results
        if(returnPos){
          IND = c(IND, ind)
          CHR = c(CHR, chr)
          HAP = c(HAP, hap)
          SITE = c(SITE, site)
        }
      }
    }

    pop = .storeEditedGeno(pop, edit, simParam)

    # Reset population
    PHENO = pop@pheno
    EBV = pop@ebv
    pop = resetPop(pop=pop, simParam=simParam, nThreads=nThreads)
    pop@pheno = PHENO
    pop@ebv = EBV
  }

  # Return results
  if(returnPos){
    return(list(pop,data.frame(individual=IND,chromosome=CHR,haplotype=HAP,site=SITE)))
  }else{
    return(pop)
  }
}
)

#' @rdname mutate
#' @export
setMethod("mutate",
          signature(pop = "ANY"),
          function(pop, ...){
            # Not a population, so this call was meant for whatever else
            # provides mutate. Hand it to the next one on the search path,
            # skipping this package so that the search cannot come back
            # here and recurse.
            here = "package:AlphaSimR"
            for(where in search()){
              if(identical(where, here)){
                next
              }
              env = as.environment(where)
              if(exists("mutate", envir=env, inherits=FALSE)){
                nextMutate = get("mutate", envir=env, inherits=FALSE)
                if(is.function(nextMutate)){
                  return(nextMutate(pop, ...))
                }
              }
            }
            stop("mutate() expects a Pop, and was given a ",
                 paste(class(pop), collapse="/"),
                 ". No other mutate() is attached to pass it to.")
          }
)

#' @title Lose individuals at random
#'
#' @description
#' Samples individuals at random to remove from the population.
#' The user supplies a probability for the individuals to be
#' removed from the population.
#'
#' @param pop an object of \code{\link{Pop-class}}
#' @param p the expected proportion of individuals that will
#' be lost to attrition.
#'
#' @return an object of \code{\link{Pop-class}}
#'
#' @examples
#' #Create founder haplotypes
#' founderPop = quickHaplo(nInd=100, nChr=1, segSites=10)
#'
#' #Set simulation parameters
#' SP = SimParam$new(founderPop)
#' \dontshow{SP$nThreads = 1L}
#'
#' #Create population
#' pop = newPop(founderPop, simParam=SP)
#'
#' #Lose an expected 5% of individuals
#' pop = attrition(pop, p=0.05)
#'
#' @export
attrition = function(pop, p){
  .checkPopClass(pop)
  take = as.logical(rbinom(pop@nInd, size=1, prob=1-p))
  return(pop[take])
}


#' Sample normal deviates using a seed
#' 
#' This function is designed for future expansion. The intent is to use it 
#' to develop a GxE model based on compound symmetry. In this model, the 
#' p-value used in the current GxE model will serve as a seed for sampling 
#' environmental effects.
#'
#' @param n number of deviates to sample
#' @param u seed
#'
#' @keywords internal
rnormWithSeed = function(n, u){
  glbEnv = globalenv()
  origSeed = glbEnv$.Random.seed
  on.exit({
    if(is.null(origSeed)){
      rm(list =".Random.seed", envir=glbEnv)
    }else{
      assign(".Random.seed", value=origSeed,
             envir=glbEnv)
    }
  })
  set.seed(as.integer((u-0.5)*2*2147483647))
  rnorm(n)
}


#' @title Population variance
#' 
#' @description
#' Calculates the population variance matrix as 
#' opposed to the sample variance matrix calculated 
#' by \code{\link{var}}. i.e. divides by n instead 
#' of n-1
#' 
#' @param X an n by m matrix
#' 
#' @return an m by m variance-covariance matrix
#' 
#' @export
popVar = function(X){
  return(popVarCpp(as.matrix(X)))
}

# Takes the individuals i of a population's genotypes, where i is any index
# that R accepts for a vector, such as negative numbers or logical values
.subsetGeno = function(geno, i){
  i = seq_len(dim(geno[[1]])[3])[i]
  if(anyNA(i)){
    stop("Trying to select invalid individuals")
  }
  # Keeps any attributes of the list
  geno[] = subsetGeno(geno, i)
  return(geno)
}

# Records kept in blocks --------------------------------------------------------
#
# A SimParam keeps a record of every individual, such as its row of the
# pedigree, and adds to it each time a population is made. Adding to one long
# matrix or list copies all of it, which made every cross slower the longer a
# simulation had run. The records are instead kept as a list of blocks, in
# order, each more than twice as long as the next. New records join the
# blocks at the end that are at most twice as long as they are, so there are
# never more blocks than about the base two logarithm of the number of
# records, and the long blocks are seldom copied. There is always at least
# one block, which can be empty. A block is a matrix, with a row for each
# record, or a list or vector.

.blockLength = function(block){
  if(is.matrix(block)) nrow(block) else length(block)
}

# Adds records to the end
.appendBlock = function(blocks, x){
  nBlock = length(blocks)
  len = .blockLength(x)
  keep = nBlock
  while(keep>0L && .blockLength(blocks[[keep]])<=2*len){
    len = len + .blockLength(blocks[[keep]])
    keep = keep - 1L
  }
  return(c(blocks[seq_len(keep)],
           .joinBlocks(c(blocks[keep + seq_len(nBlock-keep)], list(x)))))
}

# Joins all the blocks into one
.joinBlocks = function(blocks){
  if(length(blocks)==1L){
    return(blocks)
  }
  return(list(do.call(if(is.matrix(blocks[[1L]])) rbind else c, blocks)))
}

# Number of records
.countRecords = function(blocks){
  sum(vapply(blocks, .blockLength, integer(1)))
}

# The records at positions i, all of which must exist, of blocks that are
# lists or vectors. It does not join the blocks, because this is done for
# every cross when genotypes are stored by founder haplotype.
.getRecords = function(blocks, i){
  if(length(blocks)==1L){
    return(blocks[[1L]][i])
  }
  last = cumsum(lengths(blocks))
  inBlock = findInterval(i, last, left.open=TRUE) + 1L
  output = vector(typeof(blocks[[1L]]), length(i))
  for(k in unique(inBlock)){
    take = which(inBlock==k)
    output[take] = blocks[[k]][i[take] - (last[k]-length(blocks[[k]]))]
  }
  return(output)
}
