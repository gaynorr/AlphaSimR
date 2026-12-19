#' @title Hybrid crossing
#'
#' @description
#' A convenient function for hybrid plant breeding simulations. Allows for
#' easy specification of a test cross scheme and/or creation of an object
#' of \code{\link{HybridPop-class}}. Note that the \code{\link{HybridPop-class}}
#' should only be used if the parents were created using the \code{\link{makeDH}}
#' function or \code{\link{newPop}} using inbred founders. When a
#' \code{\link{Pop-class}} is returned, new individuals are given ids from
#' the \code{\link{SimParam}}'s counter in the same way as any other cross.
#' When a \code{\link{HybridPop-class}} or \code{\link{NamedMapPop-class}}
#' is returned, the id for new individuals is [mother_id]_[father_id].
#'
#' @param females female population, an object of \code{\link{Pop-class}},
#' \code{\link{MapPop-class}} or \code{\link{NamedMapPop-class}}. A map
#' population is taken to mean that no simulation has been set up yet: see
#' details.
#' @param males male population, of the same kind as females
#' @param crossPlan either "testcross" for all possible combinations
#' or a matrix with two columns for designed crosses
#' @param returnHybridPop should results be returned as
#' \code{\link{HybridPop-class}}. If false returns results as
#' \code{\link{Pop-class}}. Population must be fully inbred if TRUE.
#' Must be FALSE when females and males are map populations, because they
#' have no traits.
#' @param simParam an object of class \code{\link{SimParam}}. If
#' \code{NULL}, the function uses the object named \code{SP} from the
#' global environment. Ignored, with a warning, when females and males are
#' map populations.
#' @param nThreads number of threads to use if OpenMP is available.
#' If \code{NULL}, the number is obtained from \code{simParam$nThreads}.
#' @param ... the recombination settings \code{v}, \code{p} and
#' \code{quadProb}, used only when females and males are map populations.
#' Any that are not given keep the \code{\link{SimParam}} defaults. Passing
#' them with a \code{\link{Pop-class}} is an error, because that simulation
#' already defines them.
#'
#' @return a \code{\link{Pop-class}} or \code{\link{HybridPop-class}}. When
#' females and males are map populations, a \code{\link{NamedMapPop-class}}
#' if both are a \code{\link{NamedMapPop-class}} and otherwise a
#' \code{\link{MapPop-class}}.
#'
#' @details
#' Passing a \code{\link{MapPop-class}} or \code{\link{NamedMapPop-class}}
#' for both females and males means no simulation has been set up yet. This
#' is intended for making hybrids to use as the founder population of a
#' hybrid breeding program. No \code{\link{SimParam}} is looked for and none
#' is created for the user: the function makes a temporary one of its own,
#' uses it to make the crosses, and discards it. The recombination settings
#' it uses can be given as \code{v}, \code{p} and \code{quadProb} through
#' \code{...}. Both populations must share the same genetic map, and the
#' result carries that map, so it can be passed to \code{SimParam$new()}.
#'
#' When both populations are a \code{\link{NamedMapPop-class}}, the result
#' is a \code{\link{NamedMapPop-class}} whose id is [mother_id]_[father_id]
#' and whose mother and father are the parents' ids. A crossPlan that makes
#' the same cross more than once would repeat an id, so every copy of a
#' repeated id is given a further underscore and letters to tell the copies
#' apart, as in "A_B_a", "A_B_b" and so on, with "aa" following "z". When
#' either population is a plain \code{\link{MapPop-class}} its parents have
#' no ids to name the hybrids after, so the result is a
#' \code{\link{MapPop-class}}.
#'
#' @family mating functions
#'
#' @examples
#' #Create founder haplotypes
#' founderPop = quickHaplo(nInd=2, nChr=1, segSites=10)
#'
#' #Set simulation parameters
#' SP = SimParam$new(founderPop)
#' \dontshow{SP$nThreads = 1L}
#'
#' #Create population
#' pop = newPop(founderPop, simParam=SP)
#'
#' #Make crosses for full diallele
#' pop2 = hybridCross(pop, pop, simParam=SP)
#'
#' #Make hybrid founders before a simulation is set up, using inbred
#' #haplotypes as the parents
#' inbreds = quickHaplo(nInd=4, nChr=1, segSites=10, inbred=TRUE)
#' hybridFounders = hybridCross(inbreds[1:2], inbreds[3:4], nThreads=1L)
#' SP = SimParam$new(hybridFounders)
#' \dontshow{SP$nThreads = 1L}
#' pop3 = newPop(hybridFounders, simParam=SP)
#'
#' @export
hybridCross = function(females, males,
                       crossPlan="testcross",
                       returnHybridPop=FALSE,
                       simParam=NULL,nThreads=NULL,...){
  dots = checkRecombArgs(list(...))

  # A map population is what the user has before a simulation exists, so a
  # pair of them is taken to mean that there is no SimParam to find. The
  # global environment is not consulted and nothing is left behind for the
  # user.
  mapInput = is(females,"MapPop")
  if(mapInput != is(males,"MapPop")){
    stop("females and males must both be map populations or both be populations")
  }

  if(mapInput){
    if(!is.null(simParam)){
      warning("simParam is ignored when females and males are map populations, because a temporary SimParam is used")
    }
    if(returnHybridPop){
      stop("returnHybridPop=TRUE needs traits, which map populations do not have")
    }
    # One temporary SimParam serves both populations, so they have to share
    # its genetic map. newPop only checks the number of loci.
    if(females@nChr!=males@nChr){
      stop("nChr does not match between females and males")
    }
    if(females@ploidy!=males@ploidy){
      stop("ploidy does not match between females and males")
    }
    if(!all(females@nLoci==males@nLoci)){
      stop("nLoci does not match between females and males")
    }
    if(!isTRUE(all.equal(females@genMap, males@genMap)) |
       !isTRUE(all.equal(females@centromere, males@centromere)) |
       !isTRUE(all.equal(.getGenLen(females), .getGenLen(males)))){
      stop("genMap does not match between females and males")
    }
    namedInput = is(females,"NamedMapPop") & is(males,"NamedMapPop")
    mapPop = females

    # Private to this call; see mapSimParam
    simParam = mapSimParam(mapPop, dots=dots, nThreads=nThreads)
    nThreads = simParam$nThreads

    females = newPop(females, simParam=simParam, nThreads=nThreads)
    males = newPop(males, simParam=simParam, nThreads=nThreads)
  }else{
    # A SimParam is an R6 object, so setting these would change the user's
    # own simulation for good rather than just for this call
    if(length(dots)>0L){
      stop(paste("v, p and quadProb can only be set when females and males",
                 "are map populations. Set them on the SimParam instead"))
    }
    simParam = getSimParam(simParam)
    nThreads = .getNThreads(nThreads, simParam)
  }
  if((females@ploidy%%2L != 0L) |
     (males@ploidy%%2L != 0L)){
    stop("You can not cross individuals with odd ploidy levels")
  }
  #crossPlan for test cross
  if(length(crossPlan)==1){
    if(crossPlan=="testcross"){
      crossPlan = cbind(rep(1:females@nInd,each=males@nInd),
                        rep(1:males@nInd,females@nInd))
    }else{
      stop(paste0("crossPlan=",crossPlan," is not a valid option"))
    }
  }
  if(is.matrix(crossPlan)){
    crossPlan = .matchCrossPlan(crossPlan, females@id, males@id)
  }
  # makeCross2 checks crossPlan as well, but returnHybridPop=TRUE does not
  # go through it, and the C++ code indexes the genotypes with crossPlan
  # directly
  if(!is.matrix(crossPlan) || !is.numeric(crossPlan) ||
     (ncol(crossPlan)!=2L) ||
     any(is.na(crossPlan)) ||
     any(crossPlan<1) ||
     any(crossPlan[,1]>nInd(females)) ||
     any(crossPlan[,2]>nInd(males))){
    stop("Invalid crossPlan")
  }

  #Set id
  femaleParents = females@id[crossPlan[,1]]
  maleParents = males@id[crossPlan[,2]]
  id = paste(femaleParents, maleParents, sep="_")

  #Return Pop-class
  if(!returnHybridPop){
    output = makeCross2(females=females,
                        males=males,
                        crossPlan=crossPlan,
                        simParam=simParam,
                        nThreads=nThreads)
    if(!mapInput){
      return(output)
    }

    # Give back what the user can start a simulation from: their genetic
    # map and the hybrids' genotypes. The temporary SimParam does not escape
    # with it. Crossing breaks inbreeding, and the flag describes how the
    # haplotypes were built rather than what they now are.
    if(namedInput){
      return(new("NamedMapPop",
                 id=uniqueHybridId(id),
                 mother=femaleParents,
                 father=maleParents,
                 nInd=output@nInd,
                 nChr=output@nChr,
                 ploidy=output@ploidy,
                 nLoci=output@nLoci,
                 geno=output@geno,
                 genMap=mapPop@genMap,
                 centromere=mapPop@centromere,
                 inbred=FALSE,
                 genLen=.getGenLen(mapPop)))
    }
    # The parents' ids came from the temporary SimParam and mean nothing
    # outside this call, so no ids are returned
    return(new("MapPop",
               nInd=output@nInd,
               nChr=output@nChr,
               ploidy=output@ploidy,
               nLoci=output@nLoci,
               geno=output@geno,
               genMap=mapPop@genMap,
               centromere=mapPop@centromere,
               inbred=FALSE,
               genLen=.getGenLen(mapPop)))
  }

  #Return HybridPop-class
  gv = matrix(NA_real_,
              nrow=length(id),
              ncol=simParam$nTraits)
  gxe = vector("list",simParam$nTraits)
  # The parents' QTL are decoded first if they are stored by founder
  # haplotype. Both are decoded at the same loci, so the traits renumbered
  # for one serve for the other, but only if both are decoded: the traits
  # renumbered for a decoded parent would read the wrong loci of a parent
  # holding its own genotypes.
  if(.isGenomeKeys(females@geno)!=.isGenomeKeys(males@geno)){
    stop("populations stored by founder haplotype cannot be crossed with ",
         "populations that hold their own genotypes")
  }
  # A HybridPop's genetic values are computed from the parents' dosages
  # added together, which is the hybrid's genotype only when both parents
  # are fully inbred. A heterozygous parent gives values that no cross of
  # it has, so the user is told. Only the QTL matter, and only the parents
  # used.
  if(!.isInbredAtQtl(females, unique(crossPlan[,1]), simParam, nThreads) ||
     !.isInbredAtQtl(males, unique(crossPlan[,2]), simParam, nThreads)){
    warning("returnHybridPop=TRUE needs fully inbred parents, but some ",
            "parents are heterozygous at QTL, so the hybrids' genetic ",
            "values are wrong; use returnHybridPop=FALSE for such parents")
  }
  femaleRead = .decodedPop(females, simParam$traits, simParam, nThreads)
  maleRead = .decodedPop(males, simParam$traits, simParam, nThreads)
  i = 0L
  for(trait in femaleRead$maps){
    i = i+1L
    tmp = getHybridGv(trait=trait,
                      females=femaleRead$pop,
                      femaleParents=crossPlan[,1],
                      males=maleRead$pop,
                      maleParents=crossPlan[,2],
                      nThreads=nThreads)
    gv[,i] = tmp[[1]]
    if(length(tmp)==2){
      gxe[[i]] = tmp[[2]]
    }
  }
  if(simParam$nTraits>0){
    pheno = addError(gv, simParam$varE,
                     reps=rep(1, simParam$nTraits))
  }else{
    pheno = gv
  }
  output = new("HybridPop",
               nInd=length(id),
               id=id,
               mother=femaleParents,
               father=maleParents,
               nTraits=simParam$nTraits,
               gv=gv,
               pheno=pheno,
               gxe=gxe)
  return(output)
}

# Make hybrid ids unique
#
# id, the [mother_id]_[father_id] ids, which repeat when a crossPlan makes
#   the same cross more than once
#
# Returns id with every copy of a repeated id given an underscore and a
# letter code, as in "A_B_a" and "A_B_b". An id that is not repeated is left
# alone. A code whose result is already an id, such as "A_B_a" when a
# female "A" was crossed to a male "B_a", is skipped, so the result is
# always unique.
uniqueHybridId = function(id){
  repeated = unique(id[duplicated(id)])
  if(length(repeated)==0L){
    return(id)
  }
  taken = unique(id)
  for(base in repeated){
    k = 0L
    for(j in which(id==base)){
      repeat{
        k = k + 1L
        candidate = paste(base, letterCode(k), sep="_")
        if(!(candidate %in% taken)){
          break
        }
      }
      id[j] = candidate
      taken = c(taken, candidate)
    }
  }
  return(id)
}

# Letter code for a positive integer, counting a to z and then aa, ab and so
# on, in the manner of spreadsheet columns
#
# k, a positive integer
#
# Returns the code as a single string
letterCode = function(k){
  code = character(0)
  while(k>0L){
    r = (k - 1L) %% 26L
    code = c(letters[r + 1L], code)
    k = (k - 1L) %/% 26L
  }
  return(paste(code, collapse=""))
}

#' @title Calculate GCA
#'
#' @description
#' Calculate general combining ability of test crosses. Intended for
#' output from hybridCross using the "testcross" option, but will work
#' for any population. Each trait is estimated from the individuals with
#' a value for it, so a missing value in one trait does not change the
#' estimates of the others. A parent or cross with no values for a trait
#' gets a missing value.
#'
#' @param pop an object of \code{\link{Pop-class}} or
#' \code{\link{HybridPop-class}}
#' @param use tabulate either genetic values "gv", estimated
#' breeding values "ebv", or phenotypes "pheno"
#'
#' @return A list of three data.frames, GCAf, GCAm and SCA, for the
#' females, the males and the crosses. Each has a column id, naming the
#' parent, or the cross as mother and father joined by an underscore,
#' and a column for each trait. The values are on the scale of the
#' records, not deviations from their mean. A GCA is the mean of the
#' parent's crosses when the design is balanced, and its least squares
#' mean, with the other parent's effects summing to zero, when it is not.
#' An SCA is the mean of the records of that cross, so it includes both
#' parents' GCA. Rows are in the order the parents and crosses first
#' appear in \code{pop}.
#'
#' @seealso \code{\link{gca}} and \code{\link{sca}}, which calculate the true
#' GCA and SCA from the trait's effects, without making crosses
#'
#' @examples
#' #Create founder haplotypes
#' founderPop = quickHaplo(nInd=10, nChr=1, segSites=10, inbred=TRUE)
#'
#' #Set simulation parameters
#' SP = SimParam$new(founderPop)
#' \dontshow{SP$nThreads = 1L}
#' SP$addTraitA(10)
#'
#' #Create population
#' pop = newPop(founderPop, simParam=SP)
#'
#' #Make crosses for full diallele
#' pop2 = hybridCross(pop, pop, simParam=SP)
#' GCA = calcGCA(pop2, use="gv")
#'
#' @export
calcGCA = function(pop,use="pheno"){
  .checkPopClass(pop, hybridPop=TRUE)
  if(use=="pheno"){
    y = pop@pheno
  }else if(use=="gv"){
    y = pop@gv
  }else if(use=="ebv"){
    y = pop@ebv
  }else{
    stop(paste0("use=",use," is not a valid option"))
  }
  if(ncol(y)==0){
    stop(paste("No values for",use))
  }
  if(!anyNA(y)){
    res = .gcaTables(y, pop@mother, pop@father)
  }else{
    # Each trait is estimated from its own records. Dropping a cross from
    # every trait when one trait is missing would change the estimates of
    # the others, and the balance of the design can differ between traits.
    sca = paste(pop@mother, pop@father, sep="_")
    levs = list(GCAf=unique(pop@mother), GCAm=unique(pop@father),
                SCA=unique(sca))
    res = lapply(levs, function(x){
      matrix(NA_real_, nrow=length(x), ncol=ncol(y),
             dimnames=list(x, NULL))
    })
    for(j in seq_len(ncol(y))){
      take = !is.na(y[,j])
      if(any(take)){
        tmp = .gcaTables(y[take,j,drop=FALSE], pop@mother[take],
                         pop@father[take])
        for(k in names(res)){
          res[[k]][rownames(tmp[[k]]),j] = tmp[[k]][,1]
        }
      }
    }
  }
  traitNames = paste0("Trait",1:pop@nTraits)
  out = lapply(res, function(x){
    x = data.frame(rownames(x), unname(x), stringsAsFactors=FALSE)
    names(x) = c("id",traitNames)
    rownames(x) = NULL
    return(x)
  })
  return(out[c("GCAf","GCAm","SCA")])
}

# Least squares means of the levels of the factor a, from a model with an
# effect for every level of a and of b and no intercept, with the effects
# of b constrained to sum to zero. These are the coefficients of a in
# lm(y ~ a + b - 1, contrasts=list(b="contr.sum")), with one column per
# column of y. Fitting that model to its design matrix, with a row per
# record and a column per parent, costs the number of records times the
# square of the number of parents, which is slow with a few hundred
# parents. The normal equations are instead built from the table of
# counts of each pair of levels and the sums of the records within each
# level, so the work on the records is a single pass and the system solved
# has one row per parent. Where the design leaves the means not estimable,
# the solve gives the same minimum norm solution as the design matrix
# would, because the pseudoinverse of X'X times X' is that of X.
.lsMeans = function(y, a, b){
  na = nlevels(a)
  nb = nlevels(b)
  N = matrix(as.numeric(table(a, b)), nrow=na, ncol=nb)
  # Effects of b written through the sum to zero contrasts
  C = contr.sum(nb)
  NC = N %*% C
  XtX = rbind(cbind(diag(rowSums(N), nrow=na), NC),
              cbind(t(NC), crossprod(C, colSums(N)*C)))
  # rowsum orders the sums by the levels of the factor
  Xty = rbind(rowsum(y, a, reorder=TRUE),
              crossprod(C, rowsum(y, b, reorder=TRUE)))
  dimnames(Xty) = NULL
  return(calcCoef(XtX, Xty)[seq_len(na),,drop=FALSE])
}

# Female and male GCA and SCA of the records y, a matrix with no missing
# values, whose parents are mother and father. Returns a list of matrices
# GCAf, GCAm and SCA, with a row for each female, male and cross, named
# after them, in the order they first appear.
.gcaTables = function(y, mother, father){
  female = factor(mother,
                  levels=unique(mother))
  male = factor(father,
                levels=unique(father))
  #Check for balance
  if(nlevels(female)==1 | nlevels(male)==1){
    balanced = TRUE
  }else{
    tmp = table(female,male)
    if(all(tmp==tmp[1])){
      balanced = TRUE
    }else{
      balanced = FALSE
    }
  }
  sca = paste(as.character(female),as.character(male),sep="_")
  sca = factor(sca,levels=unique(sca))
  # Female GCA
  if(nlevels(female)==1){
    GCAf = matrix(colMeans(y),nrow=1)
  }else{
    if(nlevels(male)==1 & nlevels(female)==nrow(y)){
      #One record per female, already in level order
      GCAf = y
    }else{
      if(balanced){
        #Calculate simple means
        tmp = aggregate(y~female,FUN=mean)
        GCAf = unname(as.matrix(tmp[,-1,drop=F]))
      }else{
        #Calculate population marginal means
        GCAf = .lsMeans(y, female, male)
      }
    }
  }
  # Male GCA
  if(nlevels(male)==1){
    GCAm = matrix(colMeans(y),nrow=1)
  }else{
    if(nlevels(female)==1 & nlevels(male)==nrow(y)){
      #One record per male, already in level order
      GCAm = y
    }else{
      if(balanced){
        #Calculate simple means
        tmp = aggregate(y~male,FUN=mean)
        GCAm = unname(as.matrix(tmp[,-1,drop=F]))
      }else{
        #Calculate population marginal means
        GCAm = .lsMeans(y, male, female)
      }
    }
  }
  # SCA
  if(nlevels(sca)==nrow(y)){
    SCA = y
  }else{
    #Calculate simple means
    tmp = aggregate(y~sca,FUN=mean)
    SCA = unname(as.matrix(tmp[,-1,drop=F]))
  }
  GCAf = as.matrix(GCAf)
  GCAm = as.matrix(GCAm)
  SCA = as.matrix(SCA)
  dimnames(GCAf) = list(levels(female), NULL)
  dimnames(GCAm) = list(levels(male), NULL)
  dimnames(SCA) = list(levels(sca), NULL)
  return(list(GCAf=GCAf,
              GCAm=GCAm,
              SCA=SCA))
}

# Mean of each column of the matrix y within each level of the factor group,
# as a matrix with a row per level in level order. Each column's missing
# values are left out of its own means only, and a level with no values gets
# a missing value, so no level is dropped. This is what aggregate() gives on
# complete data, where it is used for a single trait, but aggregate() drops
# a whole row when any column is missing and leaves out empty levels.
.groupMeans = function(y, group){
  out = matrix(NA_real_, nrow=nlevels(group), ncol=ncol(y))
  for(j in seq_len(ncol(y))){
    out[,j] = tapply(y[,j], group, mean, na.rm=TRUE)
  }
  out[is.nan(out)] = NA_real_
  return(out)
}

# Whether the individuals ind of pop are homozygous at the QTL of every
# trait in simParam
.isInbredAtQtl = function(pop, ind, simParam, nThreads){
  if(simParam$nTraits==0L || length(ind)==0L){
    return(TRUE)
  }
  pop = pop[ind]
  for(i in seq_len(simParam$nTraits)){
    geno = pullQtlGeno(pop, trait=i, simParam=simParam, nThreads=nThreads)
    if(any(geno!=0L & geno!=pop@ploidy)){
      return(FALSE)
    }
  }
  return(TRUE)
}

#' @title Set GCA as phenotype
#'
#' @description
#' Calculates mean testcross performance against a set of testers and
#' returns these values as phenotypes for the population.
#'
#' @param pop an object of \code{\link{Pop-class}}
#' @param testers an object of \code{\link{Pop-class}}
#' @param use true genetic value (\code{gv}) or phenotypes (\code{pheno}, default)
#' @param h2 a vector of desired narrow-sense heritabilities for
#' each trait. See details in \code{\link{setPheno}}.
#' @param H2 a vector of desired broad-sense heritabilities for
#' each trait. See details in \code{\link{setPheno}}.
#' @param varE error (co)variances for traits.
#' See details in \code{\link{setPheno}}.
#' @param corE an optional matrix for correlations between errors.
#' See details in \code{\link{setPheno}}.
#' @param reps number of replications for phenotype.
#' See details in \code{\link{setPheno}}.
#' @param fixEff fixed effect to assign to the population. Used
#' by genomic selection models only.
#' @param p the p-value for the environmental covariate
#' used by GxE traits. If NULL, a value is
#' sampled at random.
#' @param inbred are both pop and testers fully inbred. They are only
#' fully inbred if created by \code{\link{newPop}} using inbred founders
#' or by the \code{\link{makeDH}} function
#' @param onlyPheno should only the phenotype be returned, see return
#' @param simParam an object of class \code{\link{SimParam}}. If
#' \code{NULL}, the function uses the object named \code{SP} from the
#' global environment.
#' @param nThreads number of threads to use if OpenMP is available.
#' If \code{NULL}, the number is obtained from \code{simParam$nThreads}.
#' @param ... additional arguments passed to the \code{finalizePheno}
#' function in simParam
#'
#' @return Returns an object of \code{\link{Pop-class}} or
#' a matrix if onlyPheno=TRUE
#'
#' @family mating functions
#'
#' @examples
#' #Create founder haplotypes
#' founderPop = quickHaplo(nInd=10, nChr=1, segSites=10, inbred=TRUE)
#'
#' #Set simulation parameters
#' SP = SimParam$new(founderPop)
#' \dontshow{SP$nThreads = 1L}
#' SP$addTraitA(10)
#'
#' #Create population
#' pop = newPop(founderPop, simParam=SP)
#'
#' #Set phenotype to mean testcross performance
#' pop2 = setPhenoGCA(pop, pop, use="gv", inbred=TRUE, simParam=SP)
#'
#' @export
setPhenoGCA = function(pop, testers, use="pheno", h2=NULL, H2=NULL,
                       varE=NULL, corE=NULL, reps=1, fixEff=1L, p=NULL,
                       inbred=FALSE, onlyPheno=FALSE, simParam=NULL,
                       nThreads=NULL, ...){
  simParam = getSimParam(simParam)
  nThreads = .getNThreads(nThreads, simParam)
  if(is(pop,"MultiPop")){
    stopifnot("testers must be a Pop"=class(testers)=="Pop",
              "onlyPheno must be FALSE for a MultiPop"=!onlyPheno)
    pop@pops = lapply(pop@pops, setPhenoGCA, testers=testers,
                      use=use, h2=h2, H2=H2, varE=varE, corE=corE,
                      reps=reps, fixEff=fixEff, p=p, inbred=inbred,
                      onlyPheno=FALSE, simParam=simParam,
                      nThreads=nThreads, ...)
    return(pop)
  }
  if(any(duplicated(pop@id))){
    stop("This function does not work with duplicate IDs")
  }
  stopifnot("pop must be a Pop"=class(pop)=="Pop",
            "testers must be a Pop"=class(testers)=="Pop")
  use = tolower(use)
  #Make hybrids
  tmp = hybridCross(females=pop, males=testers, crossPlan="testcross",
                    returnHybridPop=inbred, simParam=simParam,
                    nThreads=nThreads)
  y = .testCrossResponse(tmp, use=use, h2=h2, H2=H2, varE=varE, corE=corE,
                         reps=reps, p=p, simParam=simParam, ...)
  female = factor(tmp@mother,levels=unique(tmp@mother))
  if(nlevels(female)==1){
    GCAf = matrix(colMeans(y,na.rm=TRUE),nrow=1)
    GCAf[is.nan(GCAf)] = NA_real_
  }else{
    if(testers@nInd==1){
      GCAf = unname(y)
    }else{
        #Calculate simple means
        GCAf = .groupMeans(y, female)
    }
  }
  return(.setTestCrossPheno(pop, GCAf, fixEff, onlyPheno))
}

#' @title Set progeny test as phenotype
#'
#' @description
#' Models a progeny test of individuals in 'pop'. Returns 'pop' with a phenotype
#' representing the average performance of their progeny. The phenotype is generated
#' by mating individuals in 'pop' to randomly chosen individuals in testPop a
#' number of times equal to 'nMatePerInd'.
#'
#' @param pop an object of \code{\link{Pop-class}}
#' @param testPop an object of \code{\link{Pop-class}}
#' @param nMatePerInd number of times an individual in 'pop' is mated to an
#' individual in testPop
#' @param use true genetic value (\code{gv}) or phenotypes (\code{pheno}, default)
#' @param h2 a vector of desired narrow-sense heritabilities for
#' each trait. See details in \code{\link{setPheno}}.
#' @param H2 a vector of desired broad-sense heritabilities for
#' each trait. See details in \code{\link{setPheno}}.
#' @param varE error (co)variances for traits.
#' See details in \code{\link{setPheno}}.
#' @param corE an optional matrix for correlations between errors.
#' See details in \code{\link{setPheno}}.
#' @param reps number of replications for phenotype.
#' See details in \code{\link{setPheno}}.
#' @param fixEff fixed effect to assign to the population. Used
#' by genomic selection models only.
#' @param p the p-value for the environmental covariate
#' used by GxE traits. If NULL, a value is
#' sampled at random.
#' @param onlyPheno should only the phenotype be returned, see return
#' @param simParam an object of class \code{\link{SimParam}}. If
#' \code{NULL}, the function uses the object named \code{SP} from the
#' global environment.
#' @param nThreads number of threads to use if OpenMP is available.
#' If \code{NULL}, the number is obtained from \code{simParam$nThreads}.
#' @param ... additional arguments passed to the \code{finalizePheno}
#' function in simParam
#'
#' @details
#' The reps parameter is for convenient representation of replicated data.
#' It was intended for representation of replicated yield trials in plant
#' breeding programs. In this case, varE is set to the plot error and
#' reps is set to the number of plots per entry. The resulting phenotype
#' would reflect the mean of all replications.
#'
#' @return Returns an object of \code{\link{Pop-class}} or
#' a matrix if onlyPheno=TRUE
#'
#' @family mating functions
#'
#' @examples
#' #Create founder haplotypes
#' founderPop = quickHaplo(nInd=10, nChr=1, segSites=10, inbred=TRUE)
#'
#' #Set simulation parameters
#' SP = SimParam$new(founderPop)
#' \dontshow{SP$nThreads = 1L}
#' SP$addTraitA(10)
#'
#' #Create two populations of 5 individuals
#' pop1 = newPop(founderPop[1:5], simParam=SP)
#' pop2 = newPop(founderPop[6:10], simParam=SP)
#'
#' #Set phenotype according to a progeny test
#' pop3 = setPhenoProgTest(pop1, pop2, use="gv", simParam=SP)
#'
#' @export
setPhenoProgTest = function(pop, testPop, nMatePerInd=1L, use="pheno",
                            h2=NULL, H2=NULL, varE=NULL, corE=NULL,
                            reps=1, fixEff=1L, p=NULL, onlyPheno=FALSE,
                            simParam=NULL,nThreads=NULL, ...){
  simParam = getSimParam(simParam)
  nThreads = .getNThreads(nThreads, simParam)
  if(is(pop,"MultiPop")){
    stopifnot("testPop must be a Pop"=class(testPop)=="Pop",
              "onlyPheno must be FALSE for a MultiPop"=!onlyPheno)
    pop@pops = lapply(pop@pops, setPhenoProgTest, testPop=testPop,
                      nMatePerInd=nMatePerInd, use=use, h2=h2, H2=H2,
                      varE=varE, corE=corE, reps=reps, fixEff=fixEff,
                      p=p, onlyPheno=FALSE, simParam=simParam,
                      nThreads=nThreads, ...)
    return(pop)
  }
  if(any(duplicated(pop@id))){
    stop("This function does not work with duplicate IDs")
  }
  stopifnot("pop must be a Pop"=class(pop)=="Pop",
            "testPop must be a Pop"=class(testPop)=="Pop")
  use = tolower(use)
  #Make hybrids
  tmp = randCross2(females=pop, males=testPop, nCrosses=nInd(pop)*nMatePerInd,
                   balance=TRUE, simParam=simParam, nThreads=nThreads)
  y = .testCrossResponse(tmp, use=use, h2=h2, H2=H2, varE=varE, corE=corE,
                         reps=reps, p=p, simParam=simParam, ...)
  female = factor(tmp@mother, levels=pop@id)
  #Calculate simple means
  GCAf = .groupMeans(y, female)
  return(.setTestCrossPheno(pop, GCAf, fixEff, onlyPheno))
}

# The response of the test crosses made by setPhenoGCA and
# setPhenoProgTest: their phenotypes or their genetic values
.testCrossResponse = function(tmp, use, h2, H2, varE, corE, reps, p,
                              simParam, ...){
  if(use=="pheno"){
    y = setPheno(tmp, h2=h2, H2=H2, varE=varE, corE=corE,
                 reps=reps, p=p, onlyPheno=TRUE, simParam=simParam, ...)
  }else if(use=="gv"){
    y = tmp@gv
  }else{
    stop(paste0("use=",use," is not a valid option"))
  }
  if(ncol(y)==0){
    stop(paste("No values for",use))
  }
  return(y)
}

# Stores the test cross means as the phenotypes of pop, or returns them
# alone when onlyPheno is TRUE
.setTestCrossPheno = function(pop, GCAf, fixEff, onlyPheno){
  colnames(GCAf) = colnames(pop@gv)
  if(onlyPheno){
    return(GCAf)
  }
  pop@pheno = GCAf
  pop@fixEff = rep(as.integer(fixEff),pop@nInd)
  return(pop)
}

#' @title General combining ability with a population of mates
#'
#' @description
#' Returns the general combining ability (GCA) of individuals for crosses to a
#' given population of mates, calculated from the trait's effects rather than
#' estimated from crosses as in \code{\link{calcGCA}}. It is what an
#' individual's progeny are expected to deviate from the mean of all progeny
#' by. GCA depends on the mates when there is dominance or epistasis, and on
#' whether the individual is the mother or the father when there is
#' imprinting.
#'
#' @param pop an object of \code{\link{Pop-class}}, the candidate parents
#' @param mates an object of \code{\link{Pop-class}} supplying the mates of
#' the candidates in \code{pop}. If \code{NULL}, \code{pop} itself supplies
#' the mates.
#'
#' With \code{role="female"}, \code{"male"} or \code{"average"}, every
#' individual in \code{mates} is used equally, whatever its recorded sex. An
#' individual present in both populations, recognized by its \code{id}, is
#' also crossed to itself unless \code{selfing=FALSE}.
#'
#' With \code{role="sex"}, only mates of the opposite sex are used, as
#' described below.
#' @param role how the candidates in \code{pop} are used as parents:
#' \itemize{
#'   \item \code{"sex"}: each candidate is used according to its sex. This is
#'     the default. Candidates with sex \code{"F"} are mothers and use only
#'     mates with sex \code{"M"}, and candidates with sex \code{"M"} are
#'     fathers and use only mates with sex \code{"F"}. Mates with other sexes
#'     are ignored, and an error is raised if a candidate has no mates of the
#'     opposite sex. When every candidate has sex \code{"H"}, as when
#'     \code{simParam} does not assign sexes, the candidates are hermaphrodites
#'     and \code{"sex"} gives the same values as \code{"average"}. A mix of
#'     \code{"H"} with \code{"F"} or \code{"M"} is an error.
#'   \item \code{"female"}: each candidate is the mother, and the mates are
#'     fathers.
#'   \item \code{"male"}: each candidate is the father, and the mates are
#'     mothers.
#'   \item \code{"average"}: the mean of each candidate's values as a mother
#'     and as a father, with the same mates for both.
#' }
#'
#' The last three assign parental roles regardless of recorded sex, so they
#' also suit hermaphrodites: the same individual can be evaluated as a
#' mother, as a father, or equally in both roles.
#'
#' For the same candidates and mates, the values as a mother and as a father
#' can differ because of imprinting, or because of epistasis when females and
#' males have different genetic maps. \code{"sex"} can also change the values
#' by restricting the mates and, when \code{center=TRUE}, by centering the
#' GCAs separately within each sex.
#' @param center if \code{TRUE}, the returned values are deviations from the
#' mean of all progeny, which are GCAs. If \code{FALSE}, they are the expected
#' genetic values of each individual's progeny.
#' @param selfing if \code{TRUE}, an individual present in both \code{pop}
#' and \code{mates} is also crossed to itself, as when a population mates at
#' random with selfing. If \code{FALSE}, it is crossed only to the other
#' mates, as in \code{\link{randCross}}. It has no effect with
#' \code{role="sex"} for females and males, which never mate with themselves.
#' @param simParam an object of class \code{\link{SimParam}}. If
#' \code{NULL}, the function uses the object named \code{SP} from the
#' global environment.
#' @param nThreads number of threads to use if OpenMP is available.
#' If \code{NULL}, the number is obtained from \code{simParam$nThreads}.
#'
#' @details
#' This function calculates the exact expectation of the genetic value of
#' progeny over meiosis in both parents and over the mates, each of which is
#' used equally often. No crosses are simulated, and no random numbers are
#' used. For polyploids
#' with quadrivalents part of the expectation is calculated numerically; see
#' the section below.
#'
#' For a diploid locus with additive effect \eqn{a}, dominance effect \eqn{d}
#' and imprinting effect \eqn{i}, the GCA of an individual with dosage
#' \eqn{x} is
#' \deqn{(x/2 - p)(a + d(1 - 2p_m) \mp i),}{(x/2 - p)(a + d(1 - 2p_m) -/+ i),}
#' where \eqn{p} and \eqn{p_m} are the allele frequencies of \code{pop} and
#' \code{mates} and the sign of \eqn{i} is negative for mothers and positive
#' for fathers. Without epistasis these sum over loci, and linkage
#' disequilibrium does not matter.
#'
#' With epistasis, progeny also depend on which alleles at the two loci of an
#' epistatic pair are passed on together. This is worked out from each
#' individual's haplotypes and the probability that the two loci recombine,
#' given the genetic map of the parent's sex and the settings \code{v} and
#' \code{p} of \code{simParam}. Linkage disequilibrium among the mates changes
#' the progeny of every candidate equally, so it is part of the means given by
#' \code{center=FALSE} but not of the GCAs.
#'
#' The mean of the values with \code{center=FALSE} is the expected mean of the
#' next generation when \code{pop} is crossed at random to \code{mates}, so it
#' can be used to compare groups of parents. When both are the same population
#' it includes selfing by default, which \code{\link{randCross}} does not do.
#' With dominance and few individuals the difference can be large, and
#' \code{selfing=FALSE} gives the expectation without it. With
#' \code{role="sex"} females and males are separate groups of candidates, and
#' the GCAs of each have a mean of zero.
#'
#' Genotype-by-environment effects are not included, because genetic values
#' are for the target environment. In principle the same calculation could
#' give GCAs for other environments, but it is not implemented.
#'
#' @section Breeding values:
#' For diploid traits without epistasis, twice the GCA is the breeding value
#' that \insertCite{lopezcarbonell2026Breeding;textual}{AlphaSimR} define for
#' given mates and a given parental role. They define it as a regression of
#' the expected values of an individual's progeny on the individual's allele
#' dosage, which differs from \code{\link{bv}}, a regression of individuals'
#' own genetic values on their dosage. With \code{pop} as its own mates,
#' Hardy-Weinberg genotype frequencies and the same allele frequency in both
#' sexes, these are also the breeding values for each sex of
#' \insertCite{spencer2002Correlation;textual}{AlphaSimR}. With epistasis, or with dominance
#' in polyploids, expected progeny values are not linear in dosage, and the GCA
#' includes what such a regression leaves out.
#'
#' Without epistasis, imprinting effects cancel in the mean of the values as a
#' female and as a male, which \code{role="average"} gives. This suits
#' breeding programs that do not select the sexes separately but need to allow
#' for differences in allele frequency between groups of parents.
#'
#' \code{\link{bv}} instead returns the additive part of individuals' own
#' genetic values. For diploid traits without epistasis, and with \code{pop}
#' as its own mates:
#' \itemize{
#'   \item \code{2*gca(pop, role="average")} equals
#'     \code{gca(pop, role="female") + gca(pop, role="male")}, by definition.
#'   \item \code{gca(pop, role="female")} equals
#'     \code{gca(pop, role="male")} when the trait has no imprinting effects.
#'   \item \code{bv(pop)} equals \code{2*gca(pop, role="average")} for
#'     traits with only additive effects, and otherwise when \code{pop} has
#'     Hardy-Weinberg genotype frequencies with the two heterozygotes equally
#'     frequent.
#' }
#' The last can fail outside Hardy-Weinberg proportions when there is
#' dominance, even without imprinting, because \code{bv} uses the observed
#' genotype frequencies and \code{gca} the expected progeny of random
#' mating.
#'
#' @section Quadrivalents:
#' When \code{simParam$quadProb} is above zero, polyploids form quadrivalents
#' in meiosis. A gamete can then receive two copies of the same part of one
#' haplotype, which is double reduction, and two linked loci are inherited
#' together differently than in a bivalent. Both change the expected progeny
#' of traits with dominance or epistasis, and the values include them, under
#' the model of meiosis that crosses are simulated with: its crossover
#' interference, set by \code{simParam$v} and \code{simParam$p}, and the
#' position of each chromosome's centromere, where there is no double
#' reduction. Quadrivalents do not change the values of other traits.
#'
#' Double reduction and the joint inheritance of two loci in a quadrivalent
#' have no closed form and are calculated numerically, which typically takes
#' a fraction of a second for each chromosome. The probabilities involved are
#' accurate to about 0.001 or better, which is far below the sampling error of
#' crosses of practical size. Leaving them out would overstate the expected
#' progeny means of traits with positive dominance, because double reduction
#' makes progeny less heterozygous.
#'
#' @section Estimating combining ability:
#' \code{\link{calcGCA}} estimates general and specific combining abilities
#' from the phenotypes, genetic values or estimated breeding values of crosses
#' that were made, and \code{\link{setPhenoGCA}} simulates a testcross.
#' \code{gca} gives the true GCA that such trials estimate when the
#' testers are the \code{mates}. \code{calcGCA} returns the means of
#' crosses, which correspond to \code{center=FALSE}.
#'
#' @return An nInd by nTraits matrix.
#'
#' @references
#' \insertAllCited{}
#'
#' @seealso \code{\link{sca}}, \code{\link{calcGCA}}, \code{\link{bv}},
#' \code{\link{genParam}}
#'
#' @examples
#' #Create founder haplotypes
#' founderPop = quickHaplo(nInd=20, nChr=1, segSites=10)
#'
#' #Set simulation parameters
#' SP = SimParam$new(founderPop)
#' \dontshow{SP$nThreads = 1L}
#' SP$setSexes("yes_sys")
#' SP$addTraitADI(10, meanDD=0.5, meanID=0.5)
#'
#' #Create population
#' pop = newPop(founderPop, simParam=SP)
#'
#' #Each individual as a parent of its own sex
#' gca(pop, role="sex", simParam=SP)
#'
#' #Select females for crosses to a chosen set of males
#' males = selectInd(pop, nInd=3, sex="M", use="gv", simParam=SP)
#' females = selectInd(pop, nInd=5, sex="F", simParam=SP,
#'                     use=function(pop, trait, ...){
#'                       gca(pop, mates=males, role="female",
#'                           simParam=SP)[,trait,drop=FALSE]
#'                     })
#'
#' #Expected mean of the progeny of these crosses
#' colMeans(gca(females, mates=males, center=FALSE, simParam=SP))
#'
#' @export
gca = function(pop, mates=NULL, role=c("sex","female","male","average"),
               center=TRUE, selfing=TRUE, simParam=NULL, nThreads=NULL){
  .checkPopClass(pop)
  .checkNotEmpty(pop)
  if(!is.null(mates)){
    .checkPopClass(mates)
    .checkNotEmpty(mates)
  }
  role = match.arg(role)
  if(!is.logical(selfing) || length(selfing)!=1L || is.na(selfing)){
    stop("selfing must be TRUE or FALSE")
  }
  simParam = getSimParam(simParam)
  nThreads = .getNThreads(nThreads, simParam)

  output = matrix(NA_real_, nrow=pop@nInd, ncol=simParam$nTraits)
  colnames(output) = simParam$traitNames

  # Hermaphrodites have no sex to be used as, so they are used equally as
  # mothers and fathers
  if(role=="sex" && all(pop@sex=="H")){
    role = "average"
  }
  if(role=="sex"){
    if(!all(pop@sex%in%c("F","M"))){
      stop("role=\"sex\" needs every individual in pop to be \"F\" or \"M\", or every one to be \"H\"; use another role for a mix")
    }
    if(is.null(mates)){
      mates = pop
    }
    for(s in unique(pop@sex)){
      other = mates@sex==if(s=="F") "M" else "F"
      if(!any(other)){
        stop("there are no mates of the opposite sex for individuals with sex \"",
             s,"\"")
      }
      take = pop@sex==s
      output[take,] = gca(pop[take], mates=mates[other],
                          role=if(s=="F") "female" else "male",
                          center=center, selfing=selfing,
                          simParam=simParam, nThreads=nThreads)
    }
    return(output)
  }

  if(is.null(mates)){
    mates = pop
  }

  popRead = .decodedPop(pop, simParam$traits, simParam, nThreads)
  mateRead = .decodedPop(mates, simParam$traits, simParam, nThreads)
  if(role=="average"){
    output[] = (.expectedProgeny(popRead, mateRead, TRUE, simParam,
                                 nThreads) +
                  .expectedProgeny(popRead, mateRead, FALSE, simParam,
                                   nThreads))/2
  }else{
    output[] = .expectedProgeny(popRead, mateRead, role=="female", simParam,
                                nThreads)
  }
  if(!selfing){
    # Each value is the mean over all mates, so the crosses of a candidate
    # to itself are taken out of that mean. Selfing gives the same value
    # whichever role the candidate has, because it is both parents.
    nSelf = as.vector(table(factor(mates@id, levels=unique(pop@id)))[pop@id])
    take = which(nSelf>0L)
    if(length(take)>0L){
      if(any(nSelf[take]==mates@nInd)){
        stop("selfing=FALSE leaves no mates for an individual whose only mate is itself")
      }
      self = .crossValues(popRead, mateRead, take,
                          match(pop@id[take], mates@id), simParam, nThreads)
      output[take,] = (mates@nInd*output[take,,drop=FALSE]-nSelf[take]*self)/
        (mates@nInd-nSelf[take])
    }
  }
  if(center){
    output = sweep(output, 2, colMeans(output))
  }
  return(output)
}

# Expected genetic values of the progeny of each individual of a population
# crossed to every individual of mates, each mate used equally often.
#
# popRead, mateRead: what .decodedPop returns for the candidates and for the
#   mates with simParam$traits as the maps, that is the populations with
#   their genotypes decoded and each trait's loci numbered within them
# isMother: TRUE if the candidates are the mothers of the progeny and FALSE
#   if they are the fathers
# simParam, nThreads: as for gca
# terms: what .meiosisTerms returns for the same populations and isMother,
#   or NULL to work it out here. A caller with several sets of mates of one
#   ploidy can work it out once.
#
# Returns an nInd by nTraits matrix, nInd being the number of candidates.
.expectedProgeny = function(popRead, mateRead, isMother, simParam, nThreads,
                            terms=NULL){
  if(popRead$pop@ploidy%%2L!=0L || mateRead$pop@ploidy%%2L!=0L){
    stop("You can not cross individuals with odd ploidy levels")
  }
  if(is.null(terms)){
    terms = .meiosisTerms(popRead, mateRead, isMother, simParam)
  }
  output = matrix(NA_real_, nrow=popRead$pop@nInd, ncol=simParam$nTraits)
  for(t in seq_len(simParam$nTraits)){
    rec = terms[[t]]$rec
    quad = terms[[t]]$quad
    output[,t] = progenyMean(popRead$maps[[t]], popRead$pop,
                             mateRead$maps[[t]], mateRead$pop,
                             rec[[1]], rec[[2]], quad[[1]]$Dr, quad[[2]]$Dr,
                             quad[[1]]$Dq, quad[[2]]$Dq, isMother, nThreads)
  }
  return(output)
}

# Expected genetic values of the progeny of chosen crosses, the same values
# .expectedProgeny gives a mother with the father as her only mate. Only the
# crosses asked for are calculated.
#
# femaleRead, maleRead: what .decodedPop returns for the mothers and for the
#   fathers, as for .expectedProgeny. They can be the same population, and
#   a cross of an individual with itself is selfing.
# female, male: for each cross, the index of the mother in femaleRead and of
#   the father in maleRead, both already checked
# simParam, nThreads: as for gca
# terms: what .meiosisTerms returns for femaleRead and maleRead with
#   isMother TRUE, or NULL to work it out here
#
# Returns a matrix with a row for each cross and a column for each trait.
.crossValues = function(femaleRead, maleRead, female, male, simParam,
                        nThreads, terms=NULL){
  if(is.null(terms)){
    terms = .meiosisTerms(femaleRead, maleRead, TRUE, simParam)
  }
  output = matrix(NA_real_, nrow=length(female), ncol=simParam$nTraits)
  if(length(female)==0L){
    return(output)
  }
  for(t in seq_len(simParam$nTraits)){
    rec = terms[[t]]$rec
    quad = terms[[t]]$quad
    output[,t] = crossMean(femaleRead$maps[[t]], femaleRead$pop,
                           maleRead$maps[[t]], maleRead$pop,
                           as.integer(female)-1L, as.integer(male)-1L,
                           rec[[1]], rec[[2]], quad[[1]]$Dr, quad[[2]]$Dr,
                           quad[[1]]$Dq, quad[[2]]$Dq, nThreads)
  }
  return(output)
}

# What progenyMean needs to know about the meiosis of the parents and of the
# mates for each trait: the recombination probability of each epistatic pair
# in a bivalent, and what .quadTerms gives for quadrivalents. The first of
# each pair of values is for the population and the second for the mates.
.meiosisTerms = function(popRead, mateRead, isMother, simParam){
  if(popRead$pop@ploidy%%2L!=0L || mateRead$pop@ploidy%%2L!=0L){
    stop("You can not cross individuals with odd ploidy levels")
  }
  .checkRecombSettings(simParam)
  # The genetic map, chromosome lengths and centromeres of each parent's
  # meiosis, the population's first and the mates' second
  maps = list(simParam$femaleMap, simParam$maleMap)
  genLen = list(.simGenLen(simParam, female=TRUE),
                .simGenLen(simParam, female=FALSE))
  centromere = list(simParam$femaleCentromere, simParam$maleCentromere)
  if(!isMother){
    maps = rev(maps)
    genLen = rev(genLen)
    centromere = rev(centromere)
  }
  ploidy = c(popRead$pop@ploidy, mateRead$pop@ploidy)
  terms = vector("list", simParam$nTraits)
  for(t in seq_len(simParam$nTraits)){
    trait = simParam$traits[[t]]
    if(.hasSlot(trait,"addEffMale")){
      stop("gca and sca do not work for traits with separate effects for each parent, which genomic selection models estimate")
    }
    # The recombination probability of each epistatic pair in a bivalent
    rec = list(numeric(), numeric())
    if(.hasSlot(trait,"epiEff")){
      rec = lapply(maps, .pairRecomb, trait=trait, v=simParam$v,
                   p=simParam$p)
    }
    quad = lapply(1:2, function(k){
      .quadTerms(maps[[k]], genLen[[k]], centromere[[k]], trait, ploidy[k],
                 rec[[k]], simParam)
    })
    terms[[t]] = list(rec=rec, quad=quad)
  }
  return(terms)
}

# What quadrivalents change in the gametes of parents of one ploidy, as the
# two inputs of progenyMean that describe them. In a quadrivalent a gamete
# receives two of four homologs, and on either side of an exchange point it
# can receive two copies of one homolog's segment, which is double
# reduction. Dr gives, for each locus, the expected number of pairs of a
# gamete's copies that double reduction makes copies of the same homolog,
# which is q times its probability in one quadrivalent, where q is the
# expected number of quadrivalents. Dq gives, for each epistatic pair, how
# much quadrivalents change Q, the expected number of ordered pairs of a
# gamete's copies that carry both loci from the same homolog, over a
# bivalent's 2(1-r). Each set of four homologs forms a quadrivalent with
# probability quadProb, and meiosis forms a set only where at least three
# homologs remain, so q is quadProb times ploidy%/%4.
# quadGameteTerms in src/quadrivalent.cpp calculates the probability of
# double reduction and Q for one quadrivalent. Dr is only needed for loci
# with dominance and Dq only for pairs on one chromosome, and both are empty
# when there are no quadrivalents.
.quadTerms = function(genMap, genLen, centromere, trait, ploidy, rec,
                      simParam){
  q = simParam$quadProb*(ploidy%/%4L)
  hasD = .hasSlot(trait,"domEff")
  hasE = .hasSlot(trait,"epiEff")
  if(q==0 || !(hasD || hasE)){
    return(list(Dr=numeric(), Dq=numeric()))
  }
  chr = rep(seq_along(trait@lociPerChr), trait@lociPerChr)
  pos = numeric(length(chr))
  for(i in unique(chr)){
    pos[chr==i] = genMap[[i]][trait@lociLoc[chr==i]]
  }
  Dr = numeric()
  single = integer()
  if(hasD){
    Dr = numeric(length(chr))
    single = which(trait@domEff!=0)
  }
  Dq = numeric()
  l1 = l2 = pair = integer()
  if(hasE){
    l1 = trait@epiEff[,1]
    l2 = trait@epiEff[,2]
    Dq = numeric(length(l1))
    pair = which(chr[l1]==chr[l2])
  }
  if(length(single)==0L && length(pair)==0L){
    return(list(Dr=Dr, Dq=Dq))
  }
  quad = quadGameteTerms(chr[single], pos[single], chr[l1[pair]],
                         pos[l1[pair]], pos[l2[pair]], genLen, centromere,
                         simParam$v, simParam$p)
  Dr[single] = q*quad$alpha
  Dq[pair] = q*(quad$Q-2*(1-rec[pair]))
  return(list(Dr=Dr, Dq=Dq))
}

#' @title Specific combining ability of crosses
#'
#' @description
#' Returns the specific combining ability (SCA) of crosses between females and
#' males, calculated from the trait's effects rather than estimated from
#' crosses as in \code{\link{calcGCA}}. It is what the progeny of a cross are
#' expected to deviate from the sum of the overall mean and the two parents'
#' general combining abilities.
#'
#' @param females an object of \code{\link{Pop-class}}, the mothers
#' @param males an object of \code{\link{Pop-class}}, the fathers
#' @param crossPlan either \code{"testcross"} for every combination of a
#' female and a male, or a matrix with two columns of females and males, given
#' as positions in their populations or as IDs
#' @param center if \code{TRUE}, the values are SCAs. If \code{FALSE}, they
#' are the expected genetic values of the progeny of each cross.
#' @param simParam an object of class \code{\link{SimParam}}. If
#' \code{NULL}, the function uses the object named \code{SP} from the
#' global environment.
#' @param nThreads number of threads to use if OpenMP is available.
#' If \code{NULL}, the number is obtained from \code{simParam$nThreads}.
#'
#' @details
#' The expected genetic value of the progeny of female \eqn{j} and male
#' \eqn{k} is
#' \deqn{E(G_{jk}) = \mu + GCA_j + GCA_k + SCA_{jk},}{E(G_jk) = mu + GCA_j + GCA_k + SCA_jk,}
#' where \eqn{\mu} is the mean of all crosses between \code{females} and
#' \code{males}, \eqn{GCA_j} is the GCA of the female with all the males as
#' mates, as \code{\link{gca}} returns it, and \eqn{GCA_k} that of the male
#' with all the females. The SCA is a property of a cross, and the SCAs of
#' the crosses of any one female, or of any one male, have a mean of zero
#' \insertCite{sprague1942General}{AlphaSimR}.
#' This holds for every cross whatever \code{crossPlan} is: the GCAs and the
#' mean always refer to all combinations of \code{females} and \code{males}.
#' SCAs therefore need the expected values of every combination, even when
#' \code{crossPlan} asks for few crosses, and the time they take grows with
#' the number of females times the number of males. With
#' \code{center=FALSE} only the crosses in \code{crossPlan} are calculated.
#'
#' Expected values are calculated exactly, in the same way as by
#' \code{\link{gca}}, over meiosis in both parents, and include dominance,
#' imprinting, and epistasis with linkage, and for polyploids with
#' quadrivalents also double reduction. The conditions described there apply
#' here too. Without dominance and epistasis every SCA is zero.
#'
#' An individual can be in both \code{females} and \code{males}, in which
#' case its cross with itself is a self.
#'
#' @return An nCross by nTraits matrix, with one row for each cross, named
#' by the IDs of the mother and the father joined by an underscore, as in
#' \code{\link{calcGCA}}. With \code{crossPlan="testcross"} the crosses are
#' ordered as in \code{\link{hybridCross}}, with the males varying fastest.
#'
#' @references
#' \insertAllCited{}
#'
#' @seealso \code{\link{gca}}, and \code{\link{calcGCA}}, which estimates
#' GCA and SCA from crosses that were made
#'
#' @examples
#' #Create founder haplotypes
#' founderPop = quickHaplo(nInd=10, nChr=1, segSites=10)
#'
#' #Set simulation parameters
#' SP = SimParam$new(founderPop)
#' \dontshow{SP$nThreads = 1L}
#' SP$addTraitAD(10, meanDD=0.5)
#'
#' #Create population
#' pop = newPop(founderPop, simParam=SP)
#' females = pop[1:5]
#' males = pop[6:10]
#'
#' #SCA of every cross
#' sca(females, males, simParam=SP)
#'
#' #Expected values of the progeny of chosen crosses
#' sca(females, males, crossPlan=cbind(1:3, c(2, 2, 5)), center=FALSE,
#'     simParam=SP)
#'
#' @export
sca = function(females, males, crossPlan="testcross", center=TRUE,
               simParam=NULL, nThreads=NULL){
  .checkPopClass(females)
  .checkPopClass(males)
  .checkNotEmpty(females)
  .checkNotEmpty(males)
  simParam = getSimParam(simParam)
  nThreads = .getNThreads(nThreads, simParam)
  nF = females@nInd
  nM = males@nInd
  if(is.character(crossPlan) && length(crossPlan)==1L){
    if(crossPlan!="testcross"){
      stop("crossPlan must be \"testcross\" or a matrix with two columns")
    }
    crossPlan = cbind(rep(seq_len(nF), each=nM), rep(seq_len(nM), nF))
  }
  if(!is.matrix(crossPlan) || ncol(crossPlan)!=2L){
    stop("crossPlan must be \"testcross\" or a matrix with two columns")
  }
  crossPlan = .matchCrossPlan(crossPlan, females@id, males@id)
  if(any(is.na(crossPlan)) || any(crossPlan<1L) ||
     any(crossPlan[,1]>nF) || any(crossPlan[,2]>nM)){
    stop("Invalid crossPlan")
  }

  femaleRead = .decodedPop(females, simParam$traits, simParam, nThreads)
  maleRead = .decodedPop(males, simParam$traits, simParam, nThreads)
  output = matrix(NA_real_, nrow=nrow(crossPlan), ncol=simParam$nTraits)
  colnames(output) = simParam$traitNames
  rownames(output) = paste(females@id[crossPlan[,1]],
                           males@id[crossPlan[,2]], sep="_")
  if(!center){
    # Only the crosses asked for
    output[] = .crossValues(femaleRead, maleRead, crossPlan[,1],
                            crossPlan[,2], simParam, nThreads)
    return(output)
  }

  # SCAs need the expected value of every cross, worked out one male at a
  # time as the females' expected progeny with that male as their only mate
  cross = array(NA_real_, dim=c(nF, nM, simParam$nTraits))
  # The same for every male, because all have the males' ploidy
  terms = .meiosisTerms(femaleRead, maleRead, TRUE, simParam)
  for(k in seq_len(nM)){
    oneMale = list(pop=maleRead$pop[k], maps=maleRead$maps)
    cross[,k,] = .expectedProgeny(femaleRead, oneMale, TRUE, simParam,
                                  nThreads, terms)
  }
  for(t in seq_len(simParam$nTraits)){
    m = matrix(cross[,,t], nrow=nF, ncol=nM)
    # Removing the row and column means leaves what the two GCAs and the
    # overall mean do not explain
    m = m-outer(rowMeans(m), colMeans(m), "+")+mean(m)
    output[,t] = m[crossPlan]
  }
  return(output)
}

# Probability that the two loci of each of a trait's epistatic pairs recombine
# in a bivalent. genMap is the genetic map of the parent.
.pairRecomb = function(genMap, trait, v, p){
  chr = rep(seq_along(trait@lociPerChr), trait@lociPerChr)
  pos = numeric(length(chr))
  for(i in unique(chr)){
    pos[chr==i] = genMap[[i]][trait@lociLoc[chr==i]]
  }
  l1 = trait@epiEff[,1]
  l2 = trait@epiEff[,2]
  r = recombFrac(abs(pos[l1]-pos[l2]), v=v, p=p)
  r[chr[l1]!=chr[l2]] = 0.5
  return(r)
}

#' @title Recombination fraction under the crossover model
#'
#' @description
#' Calculates the probability that two loci recombine in a bivalent from the
#' genetic distance between them, under the gamma sprinkling model used to
#' simulate meiosis.
#'
#' @param d genetic distances in Morgans
#' @param v the crossover interference parameter
#' @param p the proportion of crossovers from the non-interfering pathway
#'
#' @details
#' A gamete takes part in each chiasma with probability one half, so with at
#' least one chiasma between two loci it is equally likely to be recombinant
#' or not. The recombination fraction is therefore half the probability of at
#' least one chiasma between the loci. Chiasmata of the interfering pathway
#' are a stationary renewal process with gamma distributed gaps, for which the
#' probability of none in an interval is the mean part of a gap that exceeds
#' the interval's length, divided by the mean gap. Those of the other pathway
#' are a Poisson process.
#'
#' @returns a vector of recombination fractions
#'
#' @keywords internal
recombFrac = function(d, v, p){
  # The same limits as in meiosis, where p this close to zero or one switches
  # to a single pathway
  if((1-p)<1e-6){
    return((1-exp(-2*d))/2)
  }
  if(p<1e-6){
    p = 0
  }
  rate = 2*v*(1-p)
  none = pgamma(d, v+1, rate, lower.tail=FALSE)-
    d*rate/v*pgamma(d, v, rate, lower.tail=FALSE)
  return((1-pmax(none, 0)*exp(-2*p*d))/2)
}
