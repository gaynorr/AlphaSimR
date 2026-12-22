# Reading genotypes -------------------------------------------------------------
#
# A population stored by founder haplotype (genoStorage = "founder") holds
# genome keys rather than genotypes, see .genomeKeys. Code that reads
# genotypes gets them through .decodedPop or .decodedGeno, which return
# what the code would have read from a population that held its own: a
# population whose geno slot holds packed genotypes. For a population that
# does hold its own, they return it untouched, so the dense mode pays
# nothing for this.
#
# Most reads need only some loci, the QTL of the traits or the SNPs of a
# chip, and decoding a whole chromosome at sequence scale would cost as much
# memory as storing it densely. So the caller names the loci it needs, as
# locus maps, and only the bytes of packed genotypes that hold them are
# decoded. The decoded population then has only those bytes, in order, and
# the maps come back renumbered to match. A locus keeps its bit within its
# byte and shares the byte with the same loci as before, because the C++
# code works out genetic values, frequencies and the like in groups of loci
# that share a byte: packing the loci any other way would change the order
# of its sums, and so the last bits of its results, which would then differ
# between the two ways of storing genotypes. Renumbering also keeps the
# loci in order, so code that relies on their order, or on two maps sharing
# loci, works unchanged.
#
# The decoded population is for reading only. It has fewer loci than the
# genetic map, so it must never be returned to the user or passed to
# anything that would store it.

# Does simParam store genotypes by founder haplotype? A SimParam saved by an
# earlier version of AlphaSimR and read back keeps the bindings it was saved
# with, so it has no genoStorage field at all, and its populations hold
# their own genotypes.
.isFounderStorage = function(simParam){
  identical(simParam$genoStorage, "founder")
}

# The number of loci per chromosome and the loci of a locus map, given
# either as a LociMap or as a list with elements lociPerChr and lociLoc
.mapLociPerChr = function(map){
  if(isS4(map)) map@lociPerChr else map$lociPerChr
}
.mapLociLoc = function(map){
  if(isS4(map)) map@lociLoc else map$lociLoc
}

# The bytes of each chromosome's packed genotypes that hold the loci of any
# of a list of locus maps, counted from one, sorted and without repeats
.mapBytes = function(maps, nChr){
  sites = rep(list(integer()), nChr)
  for(map in maps){
    lociPerChr = as.integer(.mapLociPerChr(map))
    if(length(lociPerChr)!=nChr){
      stop("a locus map does not have one entry per chromosome")
    }
    byChr = split(as.integer(.mapLociLoc(map)),
                  factor(rep.int(seq_len(nChr), lociPerChr),
                         levels=seq_len(nChr)))
    for(chr in seq_len(nChr)){
      sites[[chr]] = c(sites[[chr]], byChr[[chr]])
    }
  }
  lapply(sites, function(x) sort(unique((x-1L)%/%8L+1L)))
}

# Renumbers a locus map's loci to their positions in the decoded bytes. A
# locus in the k-th decoded byte of its chromosome, at bit b of the byte,
# becomes locus 8*(k-1)+b+1.
.remapLoci = function(map, bytes){
  lociPerChr = as.integer(.mapLociPerChr(map))
  lociLoc = as.integer(.mapLociLoc(map))
  chrOf = rep.int(seq_along(bytes), lociPerChr)
  newLoc = integer(length(lociLoc))
  for(chr in seq_along(bytes)){
    take = which(chrOf==chr)
    loc = lociLoc[take]-1L
    newLoc[take] = 8L*(match(loc%/%8L+1L, bytes[[chr]])-1L) + loc%%8L + 1L
  }
  if(isS4(map)){
    # Without the check, so that a trait whose class was defined only by an
    # earlier version of the package can still be used
    slot(map, "lociLoc", check=FALSE) = newLoc
  }else{
    map$lociLoc = newLoc
  }
  return(map)
}

# Returns a list holding pop, with its genotypes decoded if it is stored by
# founder haplotype, and maps, the locus maps renumbered to match. With no
# maps, every locus is decoded. pop is any population class with a geno
# slot; only a Pop can be stored by founder haplotype.
.decodedPop = function(pop, maps=list(), simParam, nThreads=NULL){
  if(!.isGenomeKeys(pop@geno)){
    return(list(pop=pop, maps=maps))
  }
  if(is.null(nThreads)){
    nThreads = simParam$nThreads
  }
  if(length(maps)==0L){
    pop@geno = simParam$decodeGeno(pop@geno, pop@ploidy, nThreads)
    return(list(pop=pop, maps=maps))
  }
  bytes = .mapBytes(maps, pop@nChr)
  pop@geno = simParam$decodeGeno(pop@geno, pop@ploidy, nThreads, bytes)
  pop@nLoci = 8L*lengths(bytes)
  return(list(pop=pop, maps=lapply(maps, .remapLoci, bytes=bytes)))
}

# The genotypes of pop at the loci given by lociPerChr and lociLoc, for the
# functions that take a geno list. Returns a list holding geno, lociPerChr
# and lociLoc, ready to be passed on.
.decodedGeno = function(pop, lociPerChr, lociLoc, simParam, nThreads=NULL){
  tmp = .decodedPop(pop, list(list(lociPerChr=lociPerChr, lociLoc=lociLoc)),
                    simParam, nThreads)
  return(list(geno=tmp$pop@geno,
              lociPerChr=lociPerChr,
              lociLoc=.mapLociLoc(tmp$maps[[1]])))
}

# calcGenParam for a trait in a population that may be stored by founder
# haplotype
.calcGenParam = function(trait, pop, simParam, nThreads){
  read = .decodedPop(pop, list(trait), simParam, nThreads)
  return(calcGenParam(read$maps[[1]], read$pop, nThreads))
}

# getGv for a trait in a population that may be stored by founder haplotype
.getGv = function(trait, pop, simParam, nThreads){
  read = .decodedPop(pop, list(trait), simParam, nThreads)
  return(getGv(read$maps[[1]], read$pop, nThreads))
}

# calcGenoFreq for loci of a population that may be stored by founder
# haplotype
.calcGenoFreq = function(pop, lociPerChr, lociLoc, simParam, nThreads){
  read = .decodedGeno(pop, lociPerChr, lociLoc, simParam, nThreads)
  return(calcGenoFreq(read$geno, read$lociPerChr, read$lociLoc, nThreads))
}

# The population and loci to pass to a model fitted to markers. The
# solution the model returns is built from the caller's own lociLoc, which
# must stay as it is, so these are kept apart from it.
.fitLoci = function(pop, lociPerChr, lociLoc, simParam, nThreads){
  read = .decodedPop(pop, list(list(lociPerChr=lociPerChr, lociLoc=lociLoc)),
                     simParam, nThreads)
  return(list(pop=read$pop, lociLoc=.mapLociLoc(read$maps[[1]])))
}

# Editing genotypes --------------------------------------------------------------
#
# editGenome, mutate and setMarkerHaplo change genotypes in place. They do
# so on genotypes in the dense layout, through .editableGeno and
# .storeEditedGeno, whichever way the population stores them. For a
# population that holds its own genotypes, the genotypes edited are its
# own. For one stored by founder haplotype, they are the decoded genotypes
# of the individuals to be edited, and storing the result gives each
# edited genome a new key, see SimParam$addEditedGenomes. The edits, and
# any random draws that choose them, are the same either way.

# Returns a list holding geno, genotypes in the dense layout that are safe
# to edit, and pos, which gives for each individual of pop its index in
# geno, or 0 for an individual not decoded. ind names the individuals that
# may be edited; every individual of a population holding its own
# genotypes may be.
#
# The list also holds touched, a logical matrix with a column for each
# chromosome and a row for each chromosome copy, ordered by individual of
# geno and then by copy. Whoever edits geno must set it to TRUE for every
# copy written to. An edit to a copy not marked is silently lost when the
# population is stored by founder haplotype.
.editableGeno = function(pop, ind, simParam, nThreads){
  if(!.isGenomeKeys(pop@geno)){
    return(list(geno=pop@geno, pos=seq_len(pop@nInd),
                touched=matrix(FALSE, pop@nInd*pop@ploidy, pop@nChr)))
  }
  ind = sort(unique(as.integer(ind)))
  geno = simParam$decodeGeno(.genomeKeys(pop@geno$key[ind],
                                         pop@geno$tag[ind]),
                             pop@ploidy, nThreads)
  pos = integer(pop@nInd)
  pos[ind] = seq_along(ind)
  return(list(geno=geno, pos=pos, ind=ind, before=geno,
              touched=matrix(FALSE, length(ind)*pop@ploidy, pop@nChr)))
}

# Returns pop holding the genotypes of edit, as returned by .editableGeno
# with its geno element edited and the copies edited marked in touched
.storeEditedGeno = function(pop, edit, simParam){
  if(!.isGenomeKeys(pop@geno)){
    pop@geno = edit$geno
    return(pop)
  }
  ind = edit$ind
  keys = simParam$addEditedGenomes(pop@geno$key[ind], pop@geno$tag[ind],
                                   edit$before, edit$geno, edit$touched)
  key = pop@geno$key
  tag = pop@geno$tag
  key[ind] = keys$key
  tag[ind] = keys$tag
  pop@geno = .genomeKeys(key, tag)
  return(pop)
}

# Making genotypes dense ---------------------------------------------------------

#' @title Give a population its own genotypes
#'
#' @description
#' Returns a population that holds its own genotypes. A population made
#' with \code{genoStorage = "founder"} (see \code{\link{SimParam}}) holds
#' only keys to genotypes kept by the SimParam that created it, so it can
#' only be used with that SimParam, and only until
#' \code{\link[=SimParam-pruneGenomes]{pruneGenomes()}} removes its
#' genotypes. The population returned here holds its genotypes itself, as
#' every population does with the default \code{genoStorage = "dense"}.
#'
#' Use it for a population that has to stand on its own: one saved by
#' itself, one combined with populations from another worker or replicate,
#' or one passed to code that reads the genotypes in its \code{geno} slot.
#' The result cannot be crossed or merged with the populations of a
#' simulation that stores genotypes by founder haplotype, which hold keys.
#' A population that already holds its own genotypes is returned
#' unchanged.
#'
#' See the \href{https://gaynorr.github.io/AlphaSimR/articles/GenotypeStorage.html}{Genotype Storage article}
#' for how the two kinds of storage differ.
#'
#' @param pop an object of \code{\link{Pop-class}} or
#' \code{\link{MultiPop-class}}
#' @param simParam an object of class \code{\link{SimParam}}. If
#' \code{NULL}, the function uses the object named \code{SP} from the
#' global environment.
#' @param nThreads number of threads to use if OpenMP is available.
#' If \code{NULL}, the number is obtained from \code{simParam$nThreads}.
#'
#' @return Returns an object of the same class as \code{pop}
#'
#' @examples
#' #Create founder haplotypes
#' founderPop = quickHaplo(nInd=10, nChr=1, segSites=10)
#'
#' #Set simulation parameters, storing genotypes by founder haplotype
#' SP = SimParam$new(founderPop, genoStorage="founder")
#' \dontshow{SP$nThreads = 1L}
#' SP$addTraitA(10)
#'
#' #Create a population and give it its own genotypes
#' pop = newPop(founderPop, simParam=SP)
#' pop2 = densifyPop(pop, simParam=SP)
#'
#' #The two hold the same genotypes
#' identical(pullSegSiteGeno(pop, simParam=SP),
#'           pullSegSiteGeno(pop2, simParam=SP))
#'
#' @export
densifyPop = function(pop, simParam=NULL, nThreads=NULL){
  if(isMultiPop(pop)){
    pop@pops = lapply(pop@pops, densifyPop, simParam=simParam,
                      nThreads=nThreads)
    return(pop)
  }
  if(!isPop(pop)){
    stop("pop must be a Pop or a MultiPop")
  }
  if(!.isGenomeKeys(pop@geno)){
    return(pop)
  }
  simParam = getSimParam(simParam)
  nThreads = .getNThreads(nThreads, simParam)
  # Every locus is decoded, so the population keeps the loci of the genetic
  # map and is a valid population in its own right
  pop@geno = .decodedPop(pop, list(), simParam, nThreads)$pop@geno
  validObject(pop)
  return(pop)
}
