#' @title Create individuals with reduced ploidy
#' 
#' @description Creates new individuals from gametes. This function 
#' was created to model the creation of diploid potatoes from 
#' tetraploid potatoes. It can be used on any population with an 
#' even ploidy level. The newly created individuals will have half 
#' the ploidy level of the originals. The reduction can occur with 
#' or without genetic recombination.
#' 
#' @details
#' All haplotypes of a created individual come from the same parent. For
#' traits with imprinting, the first half of them are still treated as
#' maternal and the second half as paternal, which is arbitrary, so the
#' genetic values of created individuals with a ploidy level of two or more
#' include arbitrary imprinting. Imprinting has no effect in haploids.
#' 
#' @param pop an object of 'Pop' superclass
#' @param nProgeny total number of progeny per individual. May be a
#' single value for all individuals or a vector with values for each
#' individual. A value of zero produces no progeny for that individual,
#' and if no individual produces any the function returns an empty
#' population.
#' @param useFemale should female recombination rates be used. 
#' @param keepParents should previous parents be used for mother and 
#' father. 
#' @param simRecomb should genetic recombination be modeled.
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
#' 
#' #Create population
#' pop = newPop(founderPop, simParam=SP)
#' 
#' #Create individuals with reduced ploidy
#' pop2 = reduceGenome(pop, simParam=SP)
#' 
#' @export
reduceGenome = function(pop,nProgeny=1,useFemale=TRUE,keepParents=TRUE,
                        simRecomb=TRUE,simParam=NULL,nThreads=NULL){
  .checkPopClass(pop)
  simParam = getSimParam(simParam)
  nThreads = .getNThreads(nThreads, simParam)
  
  if(pop@ploidy%%2L){
    stop("You cannot reduce odd ploidy levels")
  }
  
  # Handle nProgeny. It is expanded to one value per individual here so
  # that everything below can treat the single value and the vector alike.
  if(length(nProgeny)==1){
    nProgeny = rep(nProgeny, pop@nInd)
  }else if(length(nProgeny)!=pop@nInd){
    stop("Length of nProgeny must equal 1 or nInd(pop)")
  }
  nProgeny = as.integer(nProgeny)
  if(anyNA(nProgeny) || any(nProgeny<0L)){
    stop("nProgeny must be a non-negative integer")
  }
  
  if(sum(nProgeny)==0L){
    return(newEmptyPop(ploidy=as.integer(pop@ploidy/2), simParam=simParam))
  }
  
  # The centromeres must come from the same map as the genetic positions,
  # because they are interpreted as positions on that map
  if(simRecomb){
    if(useFemale){
      map = simParam$femaleMap
      centromere = simParam$femaleCentromere
      genLen = .simGenLen(simParam, female=TRUE)
    }else{
      map = simParam$maleMap
      centromere = simParam$maleCentromere
      genLen = .simGenLen(simParam, female=FALSE)
    }
  }else{
    # Create dummy map with zero genetic distance and zero genetic length,
    # so no crossovers are sampled
    map = vector("list",pop@nChr)
    for(i in seq_len(pop@nChr)){
      map[[i]] = rep(0,pop@nLoci[i])
    }
    map = as.matrix(map)
    centromere = rep(0,pop@nChr)
    genLen = rep(0,pop@nChr)
  }
  
  tmp = .reducedMeiosis(pop, nProgeny, map, genLen, centromere,
                        simParam, nThreads)

  rPop = .buildPop("RawPop",
             nInd=as.integer(sum(nProgeny)),
             nChr=pop@nChr,
             ploidy=as.integer(pop@ploidy/2),
             nLoci=pop@nLoci,
             geno=tmp$geno)
  
  hist = tmp$recHist

  if(keepParents){
    return(newPop(rawPop=rPop,
                  mother=rep(pop@mother,times=nProgeny),
                  father=rep(pop@father,times=nProgeny),
                  simParam=simParam,
                  nThreads=nThreads,
                  iMother=rep(pop@iid,times=nProgeny),
                  iFather=rep(pop@iid,times=nProgeny),
                  femaleParentPop=pop,
                  maleParentPop=pop,
                  hist=hist
    ))
  }else{
    return(newPop(rawPop=rPop,
                  mother=rep(pop@id,times=nProgeny),
                  father=rep(pop@id,times=nProgeny),
                  simParam=simParam,
                  nThreads=nThreads,
                  iMother=rep(pop@iid,times=nProgeny),
                  iFather=rep(pop@iid,times=nProgeny),
                  femaleParentPop=pop,
                  maleParentPop=pop,
                  hist=hist
    ))
  }
}

#' @title Double the ploidy of individuals
#' 
#' @description Creates new individuals with twice the ploidy. 
#' This function was created to model the formation of tetraploid 
#' potatoes from diploid potatoes. This function will work on any 
#' population.
#' 
#' @param pop an object of 'Pop' superclass
#' @param keepParents should previous parents be used for mother and 
#' father. 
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
#' 
#' #Create population
#' pop = newPop(founderPop, simParam=SP)
#' 
#' #Create individuals with doubled ploidy
#' pop2 = doubleGenome(pop, simParam=SP)
#' 
#' @export
doubleGenome = function(pop, keepParents=TRUE,
                        simParam=NULL,nThreads=NULL){
  .checkPopClass(pop)
  simParam = getSimParam(simParam)
  nThreads = .getNThreads(nThreads, simParam)
  
  # The history is also how genomes stored by founder haplotype are built,
  # so it is made whenever either needs it
  isFounderMode = .isFounderStorage(simParam)
  if(simParam$isTrackRec || isFounderMode){
    # Match haplotypes according to original ploidy
    hist = vector("list", pop@ploidy)
    for(i in seq_len(pop@ploidy)){
      hist[[i]] = cbind(i, 1L)
    }
    
    # Double ploidy
    hist = rep(hist, each=2)
    
    # Rep for chromosomes and individuals
    hist = rep(list(hist), pop@nChr)
    hist = rep(list(hist), pop@nInd)
  }else{
    hist = NULL
  }
  
  if(isFounderMode){
    hist = packHist(hist)
    parent = seq_len(pop@nInd)
    geno = .composeProgeny(hist, pop, parent, pop, parent, simParam,
                           nThreads)
  }else{
    geno = pop@geno
    for(i in seq_len(pop@nChr)){
      geno[[i]] = geno[[i]][,rep(1:pop@ploidy,each=2),,drop=FALSE]
    }
  }
  if(!simParam$isTrackRec){
    hist = NULL
  }
  
  rPop = .buildPop("RawPop",
             nInd=as.integer(pop@nInd),
             nChr=pop@nChr,
             ploidy=2L*pop@ploidy,
             nLoci=pop@nLoci,
             geno=geno)

  if(keepParents){
    return(newPop(rawPop=rPop,
                  mother=pop@mother,
                  father=pop@father,
                  simParam=simParam,
                  nThreads=nThreads,
                  iMother=pop@iid,
                  iFather=pop@iid,
                  femaleParentPop=pop,
                  maleParentPop=pop,
                  hist=hist
    ))
  }else{
    return(newPop(rawPop=rPop,
                  mother=pop@id,
                  father=pop@id,
                  simParam=simParam,
                  nThreads=nThreads,
                  iMother=pop@iid,
                  iFather=pop@iid,
                  femaleParentPop=pop,
                  maleParentPop=pop,
                  hist=hist
    ))
  }
}

#' @title Combine genomes of individuals
#'
#' @description
#' This function is designed to model the pairing of gametes. The male
#' and female individuals are treated as gametes, so the ploidy of newly 
#' created individuals will be the sum of its parents.
#'
#' @param females an object of \code{\link{Pop-class}} for female parents.
#' @param males an object of \code{\link{Pop-class}} for male parents.
#' @param crossPlan a matrix with two columns representing
#' female and male parents. Either integers for the position in
#' population or character strings for the IDs.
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
#' founderPop = quickHaplo(nInd=10, nChr=1, segSites=10)
#'
#' #Set simulation parameters
#' SP = SimParam$new(founderPop)
#' \dontshow{SP$nThreads = 1L}
#'
#' #Create population
#' pop = newPop(founderPop, simParam=SP)
#'
#' #Cross individual 1 with individual 10
#' crossPlan = matrix(c(1,10), nrow=1, ncol=2)
#' pop2 = mergeGenome(pop, pop, crossPlan, simParam=SP)
#'
#' @export
mergeGenome = function(females,males,crossPlan,simParam=NULL,nThreads=NULL){
  simParam = getSimParam(simParam)
  nThreads = .getNThreads(nThreads, simParam)
  
  crossPlan = .matchCrossPlan(crossPlan, females@id, males@id)
  
  # any() rather than max() and min(), which warn on an empty cross plan
  if(any(crossPlan[,1]>nInd(females) | crossPlan[,2]>nInd(males) |
         crossPlan<1L)){
    stop("Invalid crossPlan")
  }
  
  # The history is also how genomes stored by founder haplotype are built,
  # so it is made whenever either needs it
  isFounderMode = .isFounderStorage(simParam)
  
  if(isFounderMode){
    geno = NULL # Built from the history below
  }else{
    # Merge genotype data
    geno = vector("list", females@nChr)
    for(i in seq_len(females@nChr)){
      geno[[i]] = array(as.raw(0), 
                        dim = c(dim(females@geno[[i]])[1],
                                females@ploidy+males@ploidy,
                                nrow(crossPlan)))
      for(j in seq_len(nrow(crossPlan))){
        # Add female gametes
        geno[[i]][,1:females@ploidy,j] = 
          females@geno[[i]][,,crossPlan[j,1]]
        
        # Add male gametes
        geno[[i]][,(females@ploidy+1):(females@ploidy+males@ploidy),j] = 
          males@geno[[i]][,,crossPlan[j,2]]
      }
    }
  }
  
  nNew = as.integer(nrow(crossPlan))
  newPloidy = females@ploidy+males@ploidy
  
  if(simParam$isTrackRec || isFounderMode){
    # Create history for haplotypes
    hist = vector("list", newPloidy)

    # Add female contribution
    for(i in seq_len(females@ploidy)){
      hist[[i]] = cbind(i, 1L)
    }
    
    # Add male contribution
    for(i in seq_len(males@ploidy)){
      hist[[i+females@ploidy]] = cbind(i, 1L)
    }
    
    # Rep for chromosomes and individuals
    hist = rep(list(hist), females@nChr)
    hist = rep(list(hist), nNew)
  }else{
    hist = NULL
  }
  
  if(isFounderMode){
    hist = packHist(hist)
    geno = .composeProgeny(hist, females, crossPlan[,1], males, crossPlan[,2],
                           simParam, nThreads)
  }
  if(!simParam$isTrackRec){
    hist = NULL
  }
  
  rPop = .buildPop("RawPop",
             nInd=nNew,
             nChr=females@nChr,
             ploidy=newPloidy,
             nLoci=females@nLoci,
             geno=geno)
  
  return(newPop(rawPop=rPop,
                mother=females@id[crossPlan[,1]],
                father=males@id[crossPlan[,2]],
                simParam=simParam,
                nThreads=nThreads,
                iMother=females@iid[crossPlan[,1]],
                iFather=males@iid[crossPlan[,2]],
                femaleParentPop=females,
                maleParentPop=males,
                hist=hist
  ))
}
