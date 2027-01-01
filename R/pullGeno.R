#' Find loci on specific chromosomes
#' 
#' This function alters the lociPerChr and lociLoc vectors to reflect 
#' only loci on specific chromosomes.
#'
#' @param chr chromosomes to select, by number or by name
#' @param inLociPerChr original lociPerChr vector
#' @param inLociLoc original lociLoc vector
#' @param chrNames the names of the chromosomes, used when chr is a
#' character vector
#' 
#' @return a list with lociPerChr and lociLoc
#'
#' @keywords internal
selectLoci = function(chr, inLociPerChr, inLociLoc, chrNames=NULL){
  if(is.null(chr)){
    return(list(lociPerChr=inLociPerChr,
                lociLoc=inLociLoc))
  }
  nChr = length(inLociPerChr)
  # getGenMap reports chromosomes by name, as a character column, so a
  # chromosome taken from it is matched by name
  if(is.character(chr) || is.factor(chr)){
    chr = as.character(chr)
    if(is.null(chrNames)){
      stop("chr must be chromosome numbers here")
    }
    take = match(chr, chrNames)
    if(anyNA(take)){
      stop("chr does not name a chromosome: ",
           paste(chr[is.na(take)], collapse=", "))
    }
    chr = take
  }
  if(!any(chr%in%(1:nChr))){
    stop("chr does not name any chromosome in the population")
  }
  if(max(chr)>nChr){
    stop("chr exceeds the number of chromosomes in the population")
  }
  outLociPerChr = numeric(nChr)
  outLociPerChr[chr] = inLociPerChr[chr]
  outLociLoc = numeric(sum(outLociPerChr))
  inStart = outStart = inEnd = outEnd = 0L
  for(i in seq_len(nChr)){
    inStart = inStart + 1L
    inEnd = inEnd + inLociPerChr[i]
    if(outLociPerChr[i]>0){
      outStart = outStart + 1L
      outEnd = outEnd + inLociPerChr[i]
      outLociLoc[outStart:outEnd] = inLociLoc[inStart:inEnd]
      outStart = outEnd
    }
    inStart = inEnd
  }
  return(list(lociPerChr=outLociPerChr,
              lociLoc=outLociLoc))
}

#' Check a haplotype selector
#'
#' Checks the haplo argument of the pull*Haplo functions. A single
#' haplotype is read through a raw pointer in C++, so a value outside
#' 1 to ploidy would read memory outside the genotypes.
#'
#' @param haplo either "all" or a single haplotype number
#' @param ploidy ploidy level of the population
#'
#' @return "all", or haplo as an integer
#'
#' @keywords internal
checkHaplo = function(haplo, ploidy){
  if(identical(haplo, "all")){
    return(haplo)
  }
  # The range is checked before the whole number test so that a very large
  # value never reaches as.integer, which would turn it into NA
  if((length(haplo)!=1L) || !is.numeric(haplo) || is.na(haplo) ||
     (haplo<1) || (haplo>ploidy) || (haplo!=round(haplo))){
    stop(paste0("haplo must be \"all\" or a whole number from 1 to ",
                ploidy))
  }
  return(haplo)
}

#' Sample individuals for the pull*Af functions
#'
#' Checks the sample argument of the pull*Af functions and draws that
#' many individuals from the population at random. Each population in a
#' MultiPop is checked on its own, so the error names the shortfall in
#' the population that is too small.
#'
#' @param pop an object of \code{\link{RawPop-class}}
#' @param sample either NULL for all individuals or a single whole number
#' from 1 to nInd(pop)
#'
#' @return pop, or a random subset of sample individuals from it
#'
#' @keywords internal
samplePop = function(pop, sample){
  if(is.null(sample)){
    return(pop)
  }
  if((length(sample)!=1L) || !is.numeric(sample) || !is.finite(sample) ||
     (sample!=trunc(sample)) || (sample<1)){
    stop("`sample` must be a positive non-NA integer value.")
  }
  if(sample>nInd(pop)){
    stop(sprintf("`pop` has fewer individuals than `sample` (%d < %d)",
                 nInd(pop), sample))
  }
  # sample() is still found as a function here, because R skips the
  # numeric argument of the same name when it looks up a call
  return(pop[sample(seq_len(nInd(pop)), size=sample)])
}

#' Retrieves marker names from genMap
#'
#' @param lociPerChr number of loci per chromosome
#' @param lociLoc index of loci within each chromosome's segregating sites
#' @param genMap internal AlphaSimR genetic map with names
#'
#' @keywords internal
getLociNames = function(lociPerChr, lociLoc, genMap){
  lociNames = character(length(lociLoc))
  start = end = 0L
  for(chr in seq_len(length(lociPerChr))){
    if(lociPerChr[chr]>0){
      start = end + 1L
      end = end + lociPerChr[chr]
      take = lociLoc[start:end]
      lociNames[start:end] = names(genMap[[chr]])[take]
    }
  }
  return(lociNames)
}

#' Finds positions of loci by marker name
#' 
#' @description Used to generate lociPerChr and lociLoc 
#' objects for a set of markers. These objects can be passed to 
#' other functions for pulling genotypes or haplotypes.
#' 
#' @param markers a vector of marker names
#' @param genMap a genetic map in AlphaSimR's internal 
#' genetic map format
#'
#' @return A list containing lociPerChr and lociLoc 
#' 
#' @keywords internal
mapLoci = function(markers, genMap){
  # Check that the markers are present on the map
  genMapMarkerNames = unlist(lapply(genMap, names))
  if(!all(markers%in%genMapMarkerNames)){
    stop("markers contains names that are not in the genetic map")
  }
  
  # Create lociPerChr and lociLoc
  lociPerChr = integer(length(genMap))
  lociLoc = vector("list", length(genMap))
  
  # Loop through chromosomes
  for(i in seq_len(length(genMap))){
    
    # Initialize lociLoc
    lociLoc[[i]] = integer()
    
    # Find matches if they exist
    take = match(names(genMap[[i]]), markers)
    lociPerChr[i] = length(na.omit(take))
    if(lociPerChr[i]>0L){
      lociLoc[[i]] = which(!is.na(take))
    }
  }
  lociLoc = unlist(lociLoc)
  
  return(list(lociPerChr=lociPerChr,
              lociLoc=lociLoc))
}

#' @title Get genetic map
#' 
#' @description Retrieves the genetic map for all loci.
#' 
#' @param object where to retrieve the genetic map. 
#' Can be an object of \code{\link{SimParam}} or 
#' \code{\link{MapPop-class}}. If NULL, the function will 
#' look for a SimParam object called "SP" in your 
#' global environment.
#' @param sex determines which sex specific map 
#' is returned. Options are "A" for average map, "F" 
#' for female map, and "M" for male map. All options are 
#' equivalent if not using sex specific maps or using 
#' pulling from a MapPop.
#'
#' @return Returns a data.frame with:
#' \describe{
#'   \item{id}{Unique identifier for locus}
#'   \item{chr}{Chromosome containing the locus}
#'   \item{pos}{Genetic map position}
#' }
#' 
#' @examples 
#' #Create founder haplotypes
#' founderPop = quickHaplo(nInd=10, nChr=1, segSites=10)
#' 
#' #Set simulation parameters
#' getGenMap(founderPop)
#' 
#' @export
getGenMap = function(object=NULL, sex="A"){
  
  if(is.null(object)){
    object = get("SP",envir=.GlobalEnv)
  }
  
  if(is(object, "SimParam")){
    # Extract the sex specific map
    if(sex=="A"){
      genMap = object$genMap
    }else if(sex=="F"){
      genMap = object$femaleMap
    }else if(sex=="M"){
      genMap = object$maleMap
    }else{
      stop(paste("sex =",sex,"is not a valid option"))
    }
  }else if(is(object, "MapPop")){
    # No sex specific maps
    genMap = object@genMap
  }else{
    stop("object is class ",
         class(object), 
         ", which is not a valid source for the genetic map")
  }
  
  # Loci names
  id = unlist(unname(lapply(genMap, names)))
  
  # Chromosome names
  nLoci = sapply(genMap, length)
  chr = rep(names(genMap), nLoci)
  
  # Map positions
  pos = unname(do.call("c", genMap))
  
  # Output data.frame
  return(data.frame(id=id, chr=chr, pos=pos))
}

#' @title Get SNP genetic map
#' 
#' @description Retrieves the genetic map for a 
#' given SNP chip.
#' 
#' @param snpChip an integer. Indicates which SNP
#' chip's map to retrieve.
#' @param sex determines which sex specific map 
#' is returned. Options are "A" for average map, "F" 
#' for female map, and "M" for male map. All options are 
#' equivalent if not using sex specific maps.
#' @param simParam an object of class \code{\link{SimParam}}. If
#' \code{NULL}, the function uses the object named \code{SP} from the
#' global environment.
#'
#' @return Returns a data.frame with:
#' \describe{
#'   \item{id}{Unique identifier for the SNP}
#'   \item{chr}{Chromosome containing the SNP}
#'   \item{site}{Segregating site on the chromosome}
#'   \item{pos}{Genetic map position}
#' }
#' 
#' @examples 
#' #Create founder haplotypes
#' founderPop = quickHaplo(nInd=10, nChr=1, segSites=10)
#' 
#' #Set simulation parameters
#' SP = SimParam$new(founderPop)
#' \dontshow{SP$nThreads = 1L}
#' SP$addSnpChip(5)
#' 
#' #Pull SNP map
#' getSnpMap(snpChip=1, simParam=SP)
#' 
#' @export
getSnpMap = function(snpChip=1, sex="A", simParam=NULL){
  
  simParam = getSimParam(simParam)
  
  #Extract genetic map and SNP positions
  if(sex=="A"){
    genMap = simParam$genMap
  }else if(sex=="F"){
    genMap = simParam$femaleMap
  }else if(sex=="M"){
    genMap = simParam$maleMap
  }else{
    stop(paste("sex =",sex,"is not a valid option"))
  }
  
  if(is.character(snpChip)){
    # Suspect snpChip is a name
    chipNames = simParam$snpChipNames
    take = match(snpChip, chipNames)
    if(is.na(take)){
      stop("'",snpChip,"' did not match any SNP chip names")
    }
    snpChip = take
  }
  
  snp = simParam$snpChips[[snpChip]] #SNP positions
  
  #Create a list of SNP positions on the genetic map
  #Each list element corresponds to a chromosome
  snpMap = lapply(1:simParam$nChr, function(x){
    if(snp@lociPerChr[x]==0){
      #No SNPs on chromosome
      return(NULL)
    }else{
      if(x==1){
        #First chromosome, start at position 1
        take = 1:snp@lociPerChr[x]
      }else{
        #All other chromosomes
        take = (sum(snp@lociPerChr[1:(x-1)])+1):sum(snp@lociPerChr[1:x])
      }
      return(genMap[[x]][snp@lociLoc[take]])
    }
  })
  
  #Create a data.frame with SNP positions on genetic map
  output = data.frame(id=getLociNames(snp@lociPerChr, snp@lociLoc, genMap),
                      chr=rep(names(genMap),snp@lociPerChr),
                      site=snp@lociLoc,
                      pos=do.call("c",snpMap))
  return(output)
}

#' @title Get QTL genetic map
#' 
#' @description Retrieves the genetic map for the 
#' QTL of a given trait.
#' 
#' @param trait an integer or a trait name indicating which trait's QTL
#' to return
#' @param sex determines which sex specific map 
#' is returned. Options are "A" for average map, "F" 
#' for female map, and "M" for male map. All options are 
#' equivalent if not using sex specific maps.
#' @param simParam an object of class \code{\link{SimParam}}. If
#' \code{NULL}, the function uses the object named \code{SP} from the
#' global environment.
#'
#' @return Returns a data.frame with:
#' \describe{
#'   \item{id}{Unique identifier for the QTL}
#'   \item{chr}{Chromosome containing the QTL}
#'   \item{site}{Segregating site on the chromosome}
#'   \item{pos}{Genetic map position}
#' }
#' 
#' @examples 
#' #Create founder haplotypes
#' founderPop = quickHaplo(nInd=10, nChr=1, segSites=10)
#' 
#' #Set simulation parameters
#' SP = SimParam$new(founderPop)
#' \dontshow{SP$nThreads = 1L}
#' SP$addTrait(5)
#' 
#' #Pull SNP map
#' getQtlMap(trait=1, simParam=SP)
#' 
#' @export
getQtlMap = function(trait=1, sex="A", simParam=NULL){
  
  simParam = getSimParam(simParam)
  
  if(is.character(trait)){
    # Suspect trait is a name
    traitNames = simParam$traitNames
    take = match(trait, traitNames)
    if(is.na(take)){
      stop("'",trait,"' did not match any trait names")
    }
    trait = take
  }
  
  #Extract genetic map and SNP positions
  if(sex=="A"){
    genMap = simParam$genMap
  }else if(sex=="F"){
    genMap = simParam$femaleMap
  }else if(sex=="M"){
    genMap = simParam$maleMap
  }else{
    stop(paste("sex =",sex,"is not a valid option"))
  }
  qtl = simParam$traits[[trait]] #QTL positions
  
  #Create a list of QTL positions on the genetic map
  #Each list element corresponds to a chromosome
  qtlMap = lapply(1:simParam$nChr, function(x){
    if(qtl@lociPerChr[x]==0){
      #No QTL on chromosome
      return(NULL)
    }else{
      if(x==1){
        #First chromosome, start at position 1
        take = 1:qtl@lociPerChr[x]
      }else{
        #All other chromosomes
        take = (sum(qtl@lociPerChr[1:(x-1)])+1):sum(qtl@lociPerChr[1:x])
      }
      return(genMap[[x]][qtl@lociLoc[take]])
    }
  })
  
  #Create a data.frame with QTL positions on genetic map
  output = data.frame(id=getLociNames(qtl@lociPerChr, qtl@lociLoc, genMap),
                      chr=rep(names(genMap),qtl@lociPerChr),
                      site=qtl@lociLoc,
                      pos=do.call("c",qtlMap))
  return(output)
}

#' @name pullGeno
#' @rdname pullGeno
#'
#' @title Pull genotypes
#'
#' @description
#' Retrieves genotype data from:    \cr
#' - all segregating sites (\code{\link{pullSegSiteGeno}})    \cr
#' - quantitative trait loci (QTL) for a trait (\code{\link{pullQtlGeno}})    \cr
#' - SNP chip markers (\code{\link{pullSnpGeno}})    \cr
#' - a user-defined set of markers by name (\code{\link{pullMarkerGeno}})    \cr
#'
#' Supports \code{\link{Pop-class}} and \code{\link{MultiPop-class}} inputs.
#' For \code{MultiPop} objects, output can optionally be simplified to a
#' chosen nesting level.
#'
#' \code{\link{MapPop-class}} objects are supported by
#' \code{\link{pullSegSiteGeno}} and \code{\link{pullMarkerGeno}}.
#'
#' @param pop An object of \code{\link{Pop-class}} or
#'   \code{\link{MultiPop-class}}. \code{\link{MapPop-class}} objects are
#'   only supported by \code{\link{pullSegSiteGeno}} and 
#'   \code{\link{pullMarkerGeno}}.
#' @param chr chromosomes to retrieve, as numbers or as names like those
#'   in the chr column of \code{\link{getGenMap}}. If \code{NULL},
#'   all chromosomes are retrieved.
#' @param trait An integer or a trait name. Indicates which trait's
#'   QTL genotypes to retrieve.
#' @param snpChip SNP chip whose genotypes are retrieved. Either an integer
#'   index or a SNP chip name.
#' @param markers Character vector of marker names to retrieve.
#' @param asRaw Logical; if \code{TRUE}, returns genotypes in raw (byte) format.
#' @param simParam An object of class \code{\link{SimParam}} for non-
#'   \code{\link{MapPop-class}} inputs. If \code{NULL}, the object named
#'   \code{SP} in the global environment is used. Ignored when \code{pop} is a
#'   \code{\link{MapPop-class}}.
#' @param nThreads Number of threads to use if OpenMP is available. If
#'   \code{NULL}, uses \code{\link{getNumThreads}} for
#'   \code{\link{MapPop-class}} objects and \code{simParam$nThreads} otherwise.
#' @param simplify Logical. Used only when \code{pop} is a
#'   \code{\link{MultiPop-class}}. If \code{TRUE}, flattens \code{pop} to
#'   \code{level} with \code{\link{flattenMultiPop}}, combines terminal results
#'   with \code{\link{rbind}}, and attaches a \code{"source"} attribute
#'   indicating row origins.
#' @param level Integer scalar \eqn{\ge 1}. Used only when \code{pop} is a
#'   \code{\link{MultiPop-class}} and \code{simplify=TRUE}. Number of
#'   \code{MultiPop} levels to preserve. Passed to
#'   \code{\link{flattenMultiPop}}. Ignored when \code{simplify=FALSE}.
#'
#' @details
#' With \code{simplify=FALSE}, \code{MultiPop} structure is preserved and output
#' follows the same nesting as \code{pop}.
#'
#' With \code{simplify=TRUE}, output is simplified to the requested
#' \code{level}. If \code{level} exceeds the nesting depth of \code{pop}, the
#' original structure is returned unchanged.
#'
#' Simplified output includes a \code{"source"} attribute: a data frame with
#' columns \code{level1}, \code{level2}, etc., giving the source population
#' name (or index) for each row at each retained level.
#' 
#' @seealso \code{\link{pullHaplo}}, \code{\link{pullAf}}
#'
#' @return
#' For a non-\code{MultiPop} input, a genotype matrix of allele dosages, 
#' (\emph{\eqn{0=} homozygous ancestral genotype, rows = individuals, columns =
#' loci}) with row names set to individual IDs when available.
#'
#' For a \code{\link{MultiPop-class}} input:    \cr
#' - if \code{simplify=FALSE}, a nested list matching the \code{MultiPop}
#'   structure, with one genotype matrix per terminal population.    \cr
#' - if \code{simplify=TRUE}, a simplified object where terminal genotype
#'   matrices are combined (within each retained branch) using
#'   \code{\link{rbind}}. A \code{"source"} attribute records row origins.
#'   When \code{level=1}, the result is a single genotype matrix.
#'
#' @examples
#' # Create founder haplotypes
#' founderPop = quickHaplo(nInd=10, nChr=1, segSites=15)
#'
#' # Retrieve genotypes from all segregating loci in founder haplotypes
#' pullSegSiteGeno(founderPop)
#'
#' # Retrieve genotypes from a specific set of markers in founder haplotypes
#' pullMarkerGeno(founderPop, markers=c("1_1","1_2"))
#'
#' # Set simulation parameters
#' SP = SimParam$new(founderPop)
#' \dontshow{SP$nThreads=1L}
#'
#' # Add an additive trait with 10 QTL
#' SP$addTrait(10, name="Trait1")
#'
#' # Add a SNP chip
#' SP$addSnpChip(nSnpPerChr=5, name="5SNPchip")
#'
#' # Create population
#' pop = newPop(founderPop, simParam=SP)
#'
#' # Retrieve genotypes from all segregating loci
#' pullSegSiteGeno(pop, simParam=SP)
#'
#' # Retrieve genotypes from QTL for a specific trait
#' pullQtlGeno(pop, trait="Trait1", simParam=SP)
#'
#' # Retrieve genotypes from a SNP chip
#' pullSnpGeno(pop, snpChip="5SNPchip", simParam=SP)
#'
#' # Retrieve genotypes from a specific set of markers
#' pullMarkerGeno(pop, markers=c("1_1","1_2"), simParam=SP)
#'
#' # Create a nested MultiPop
#' pop2 = randCross(pop, nCrosses=3, nProgeny=4, simParam=SP)
#' mp1 = splitPop(
#'   pop2,
#'   by = list(
#'     function(x) rep(LETTERS[1:2], length.out=length(x)),
#'     function(x) paste(x@mother, x@father, sep="_")
#'   )
#' )
#'
#' # Retrieve QTL genotypes at different simplification levels
#' pullQtlGeno(mp1, simplify=FALSE, simParam=SP)
#' pullQtlGeno(mp1, simplify=TRUE, level=2, simParam=SP)
#' pullQtlGeno(mp1, simplify=TRUE, level=1, simParam=SP)
NULL

#' @rdname pullGeno
#' @export
pullSegSiteGeno = function(
  pop,
  chr = NULL,
  asRaw = FALSE,
  simParam = NULL,
  nThreads = NULL,
  simplify = FALSE,
  level = 1L
) {
  .checkPopClass(pop, multiPop=TRUE)
  calcPopValue(
    x = pop,
    FUN = function(
      pop,
      chr = NULL,
      asRaw = FALSE,
      simParam = NULL,
      nThreads = NULL
    ) {
      if (is(pop, "MapPop")) {
        allLoci = unlist(c(sapply(pop@nLoci, function(x) seq_len(x))))
        lociTot = pop@nLoci
        if (is.null(nThreads)) {
          nThreads = getNumThreads()
        } else {
          nThreads = as.integer(nThreads)
        }
        map = pop@genMap
      } else {
        simParam = getSimParam(simParam)

        allLoci = unlist(c(sapply(simParam$segSites, function(x) seq_len(x))))
        lociTot = simParam$segSites
        nThreads = .getNThreads(nThreads, simParam)
        map = simParam$genMap
      }

      tmp = selectLoci(chr, lociTot, allLoci, names(map))

      genoRead = .decodedGeno(pop, tmp$lociPerChr, tmp$lociLoc,
                              simParam, nThreads)
      output = getGeno(genoRead$geno, genoRead$lociPerChr,
                       genoRead$lociLoc, nThreads)

      if (!asRaw) {
        output = convToImat(output)
      }

      if (is(pop, "Pop") | is(pop, "NamedMapPop")) {
        rownames(output) = pop@id
      } else {
        rownames(output) = as.character(1:pop@nInd)
      }

      colnames(output) = getLociNames(tmp$lociPerChr, tmp$lociLoc, map)

      return(output)
    },
    chr = chr,
    asRaw = asRaw,
    simParam = simParam,
    nThreads = nThreads,
    simplify = simplify,
    level = level
  )
}

#' @rdname pullGeno
#' @export
pullQtlGeno = function(
  pop,
  trait = 1,
  chr = NULL,
  asRaw = FALSE,
  simParam = NULL,
  nThreads = NULL,
  simplify = FALSE,
  level = 1L
) {
  .checkPopClass(pop, multiPop=TRUE)
  simParam = getSimParam(simParam)
  nThreads = .getNThreads(nThreads, simParam)
  if (is.character(trait)) {
    # Suspect trait is a name
    traitNames = simParam$traitNames
    take = match(trait, traitNames)
    if (is.na(take)) {
      stop("'", trait, "' did not match any trait names")
    }
    trait = take
  }

  calcPopValue(
    x = pop,
    FUN = function(
      pop,
      trait = 1,
      chr = NULL,
      asRaw = FALSE,
      simParam = NULL,
      nThreads = NULL
    ) {
      tmp = selectLoci(
        chr,
        simParam$traits[[trait]]@lociPerChr,
        simParam$traits[[trait]]@lociLoc,
        names(simParam$genMap)
      )

      genoRead = .decodedGeno(pop, tmp$lociPerChr, tmp$lociLoc,
                              simParam, nThreads)
      output = getGeno(genoRead$geno, genoRead$lociPerChr,
                       genoRead$lociLoc, nThreads)

      if (!asRaw) {
        output = convToImat(output)
      }

      if (is(pop, "Pop")) {
        rownames(output) = pop@id
      } else {
        rownames(output) = as.character(1:pop@nInd)
      }

      colnames(output) = getLociNames(
        tmp$lociPerChr,
        tmp$lociLoc,
        simParam$genMap
      )

      return(output)
    },
    trait = trait,
    chr = chr,
    asRaw = asRaw,
    simParam = simParam,
    nThreads = nThreads,
    simplify = simplify,
    level = level
  )
}

#' @rdname pullGeno
#' @export
pullSnpGeno = function(
  pop,
  snpChip = 1,
  chr = NULL,
  asRaw = FALSE,
  simParam = NULL,
  nThreads = NULL,
  simplify = FALSE,
  level = 1L
) {
  .checkPopClass(pop, multiPop=TRUE)
  simParam = getSimParam(simParam)
  nThreads = .getNThreads(nThreads, simParam)
  if (is.character(snpChip)) {
    # Suspect snpChip is a name
    chipNames = simParam$snpChipNames
    take = match(snpChip, chipNames)
    if (is.na(take)) {
      stop("'", snpChip, "' did not match any SNP chip names")
    }
    snpChip = take
  }

  calcPopValue(
    x = pop,
    FUN = function(
      pop,
      snpChip = 1,
      chr = NULL,
      asRaw = FALSE,
      simParam = NULL,
      nThreads = NULL
    ) {
      tmp = selectLoci(
        chr,
        simParam$snpChips[[snpChip]]@lociPerChr,
        simParam$snpChips[[snpChip]]@lociLoc,
        names(simParam$genMap)
      )

      genoRead = .decodedGeno(pop, tmp$lociPerChr, tmp$lociLoc,
                              simParam, nThreads)
      output = getGeno(genoRead$geno, genoRead$lociPerChr,
                       genoRead$lociLoc, nThreads)

      if (!asRaw) {
        output = convToImat(output)
      }

      if (is(pop, "Pop")) {
        rownames(output) = pop@id
      } else {
        rownames(output) = as.character(1:pop@nInd)
      }

      colnames(output) = getLociNames(
        tmp$lociPerChr,
        tmp$lociLoc,
        simParam$genMap
      )

      return(output)
    },
    snpChip = snpChip,
    chr = chr,
    asRaw = asRaw,
    simParam = simParam,
    nThreads = nThreads,
    simplify = simplify,
    level = level
  )
}

#' @rdname pullGeno
#' @export
pullMarkerGeno = function(
  pop,
  markers,
  asRaw = FALSE,
  simParam = NULL,
  nThreads = NULL,
  simplify = FALSE,
  level = 1L
) {
  calcPopValue(
    x = pop,
    FUN = function(
      pop,
      markers,
      asRaw = FALSE,
      simParam = NULL,
      nThreads = NULL
    ) {
      # Get genetic map and nThreads
      if (is(pop, "MapPop")) {
        if (is.null(nThreads)) {
          nThreads = getNumThreads()
        } else {
          nThreads = as.integer(nThreads)
        }
        genMap = pop@genMap
      } else {
        simParam = getSimParam(simParam)
        nThreads = .getNThreads(nThreads, simParam)
        genMap = simParam$genMap
      }

      # Map markers to genetic map
      lociMap = mapLoci(markers, genMap)

      # Get genotypes
      genoRead = .decodedGeno(pop, lociMap$lociPerChr, lociMap$lociLoc,
                              simParam, nThreads)
      output = getGeno(genoRead$geno, genoRead$lociPerChr,
                       genoRead$lociLoc, nThreads)

      if (!asRaw) {
        output = convToImat(output)
      }

      if (is(pop, "Pop") | is(pop, "NamedMapPop")) {
        rownames(output) = pop@id
      } else {
        rownames(output) = as.character(1:pop@nInd)
      }

      colnames(output) = getLociNames(
        lociMap$lociPerChr,
        lociMap$lociLoc,
        genMap
      )

      output = output[, match(markers, colnames(output)), drop = FALSE]

      return(output)
    },
    markers = markers,
    asRaw = asRaw,
    simParam = simParam,
    nThreads = nThreads,
    simplify = simplify,
    level = level
  )
}

#' @name pullHaplo
#' @rdname pullHaplo
#'
#' @title Pull haplotypes
#'
#' @description
#' Retrieve haplotype data from:    \cr
#' - all segregating sites (\code{\link{pullSegSiteHaplo}})    \cr
#' - quantitative trait loci (QTL) for a trait (\code{\link{pullQtlHaplo}})    \cr
#' - SNP chip markers (\code{\link{pullSnpHaplo}})    \cr
#' - a user-defined set of markers by name (\code{\link{pullMarkerHaplo}})    \cr
#' - identity-by-descent (IBD) recombination tracking
#'   (\code{\link{pullIbdHaplo}})
#'
#' Supports \code{\link{Pop-class}} and \code{\link{MultiPop-class}} inputs.
#' For \code{MultiPop} objects, output can optionally be simplified to a
#' chosen nesting level.
#'
#' \code{\link{MapPop-class}} objects are supported by
#' \code{\link{pullSegSiteHaplo}} and \code{\link{pullMarkerHaplo}}.
#'
#' @param pop An object of \code{\link{Pop-class}} or
#'   \code{\link{MultiPop-class}}. \code{\link{MapPop-class}} objects are
#'   only supported by \code{\link{pullSegSiteHaplo}} and
#'   \code{\link{pullMarkerHaplo}}.
#' @param chr chromosomes to retrieve, as numbers or as names like those
#'   in the chr column of \code{\link{getGenMap}}. If \code{NULL},
#'   all chromosomes are retrieved.
#' @param trait An integer or a trait name. Indicates which trait's
#'   QTL haplotypes to retrieve.
#' @param snpChip SNP chip whose haplotypes are retrieved. Either an integer
#'   index or a SNP chip name.
#' @param markers Character vector of marker names to retrieve.
#' @param haplo Either \code{"all"} for all haplotypes, or an integer selecting
#'   one haplotype set. In diploids, use \code{haplo=1} for female-derived
#'   haplotypes and \code{haplo=2} for male-derived haplotypes.
#' @param asRaw Logical; if \code{TRUE}, returns haplotypes in raw (byte) format.
#' @param simParam An object of class \code{\link{SimParam}} for non-
#'   \code{\link{MapPop-class}} inputs. If \code{NULL}, the object named
#'   \code{SP} in the global environment is used. Ignored when \code{pop} is a
#'   \code{\link{MapPop-class}}.
#' @param nThreads Number of threads to use if OpenMP is available. If
#'   \code{NULL}, uses \code{\link{getNumThreads}} for
#'   \code{\link{MapPop-class}} objects and \code{simParam$nThreads} otherwise.
#' @param simplify Logical. Used only when \code{pop} is a
#'   \code{\link{MultiPop-class}}. If \code{TRUE}, flattens \code{pop} to
#'   \code{level} with \code{\link{flattenMultiPop}}, combines terminal results
#'   with \code{\link{rbind}}, and attaches a \code{"source"} attribute
#'   indicating row origins.
#' @param level Integer scalar \eqn{\ge 1}. Used only when \code{pop} is a
#'   \code{\link{MultiPop-class}} and \code{simplify=TRUE}. Number of
#'   \code{MultiPop} levels to preserve. Passed to
#'   \code{\link{flattenMultiPop}}. Ignored when \code{simplify=FALSE}.
#'
#' @details
#' With \code{simplify=FALSE}, \code{MultiPop} structure is preserved and output
#' follows the same nesting as \code{pop}.
#'
#' With \code{simplify=TRUE}, output is simplified to the requested
#' \code{level}. If \code{level} exceeds the nesting depth of \code{pop}, the
#' original structure is returned unchanged.
#'
#' Simplified output includes a \code{"source"} attribute: a data frame with
#' columns \code{level1}, \code{level2}, etc., giving the source population
#' name (or index) for each row at each retained level.
#'
#' \code{\link{pullIbdHaplo}} requires activating recombination tracking with
#' \code{\link{SimParam}$setTrackRec()}.
#' 
#' @seealso \code{\link{pullGeno}}, \code{\link{pullAf}}
#'
#' @return
#' For a non-\code{MultiPop} input, a haplotype matrix
#' (\emph{\eqn{0}=ancestral allele and \eqn{1}=mutant allele;
#' rows = individuals, columns = loci}) with row names set to individual IDs
#' when available, using suffixes for each haplotype set. In diploids,
#' \code{"_1"} denotes the maternal haplotype and \code{"_2"} denotes the
#' paternal haplotype. \code{\link{pullIbdHaplo}} returns an integer matrix,
#' where each value represents a unique founder haplotype.
#'
#' For a \code{\link{MultiPop-class}} input:    \cr
#' - if \code{simplify=FALSE}, a nested list matching the \code{MultiPop}
#'   structure, with one haplotype matrix per terminal population.    \cr
#' - if \code{simplify=TRUE}, a simplified object where terminal haplotype
#'   matrices are combined (within each retained branch) using
#'   \code{\link{rbind}}. A \code{"source"} attribute records row origins.
#'   When \code{level=1}, the result is a single haplotype matrix.
#'
#' @examples
#' # Create founder haplotypes
#' founderPop = quickHaplo(nInd=10, nChr=1, segSites=15)
#'
#' # Retrieve haplotypes from all segregating loci in founder haplotypes
#' pullSegSiteHaplo(founderPop)
#'
#' # Retrieve haplotypes from a specific set of markers in founder haplotypes
#' pullMarkerHaplo(founderPop, markers=c("1_1","1_2"))
#'
#' # Set simulation parameters
#' SP = SimParam$new(founderPop)
#' \dontshow{SP$nThreads=1L}
#'
#' # Enable recombination tracking for `pullIbdHaplo()`
#' SP$setTrackRec(TRUE)
#'
#' # Add an additive trait with 10 QTL
#' SP$addTrait(10, name="Trait1")
#'
#' # Add a SNP chip
#' SP$addSnpChip(nSnpPerChr=5, name="5SNPchip")
#'
#' # Create population
#' pop = newPop(founderPop, simParam=SP)
#'
#' # Retrieve haplotypes from all segregating loci
#' pullSegSiteHaplo(pop, simParam=SP)
#'
#' # Retrieve haplotypes from QTL for a specific trait
#' pullQtlHaplo(pop, trait="Trait1", simParam=SP)
#'
#' # Retrieve haplotypes from a SNP chip
#' pullSnpHaplo(pop, snpChip="5SNPchip", simParam=SP)
#'
#' # Retrieve haplotypes from a specific set of markers
#' pullMarkerHaplo(pop, markers=c("1_1","1_2"), simParam=SP)
#'
#' # Retrieve IBD haplotype data for all segregating loci
#' pullIbdHaplo(pop, simParam=SP)
#' pop2 = randCross(pop, nCrosses=3, nProgeny=4, simParam=SP)
#' pullIbdHaplo(pop2, simParam=SP)
#' 
#' # Create a nested MultiPop
#' mp1 = splitPop(
#'   pop2,
#'   by = list(
#'     function(x) rep(LETTERS[1:2], length.out=length(x)),
#'     function(x) paste(x@mother, x@father, sep="_")
#'   )
#' )
#'
#' # Retrieve QTL haplotypes at different simplification levels
#' pullQtlHaplo(mp1, simplify=FALSE, simParam=SP)
#' pullQtlHaplo(mp1, simplify=TRUE, level=2, simParam=SP)
#' pullQtlHaplo(mp1, simplify=TRUE, level=1, simParam=SP)
NULL

#' @rdname pullHaplo
#' @export
pullSegSiteHaplo = function(
  pop,
  haplo = "all",
  chr = NULL,
  asRaw = FALSE,
  simParam = NULL,
  nThreads = NULL,
  simplify = FALSE,
  level = 1L
) {
  .checkPopClass(pop, multiPop=TRUE)
  calcPopValue(
    x = pop,
    FUN = function(
      pop,
      haplo = "all",
      chr = NULL,
      asRaw = FALSE,
      simParam = NULL,
      nThreads = NULL
    ) {
      if (is(pop, "MapPop")) {
        allLoci = unlist(c(sapply(pop@nLoci, function(x) seq_len(x))))
        lociTot = pop@nLoci
        if (is.null(nThreads)) {
          nThreads = getNumThreads()
        } else {
          nThreads = as.integer(nThreads)
        }
        map = pop@genMap
      } else {
        simParam = getSimParam(simParam)
        allLoci = unlist(c(sapply(simParam$segSites, function(x) seq_len(x))))
        lociTot = simParam$segSites
        nThreads = .getNThreads(nThreads, simParam)
        map = simParam$genMap
      }
      if (!is.null(chr)) {
        tmp = selectLoci(chr, lociTot, allLoci, names(map))
        lociTot = tmp$lociPerChr
        allLoci = tmp$lociLoc
      } else {
        chr = 1:pop@nChr
      }
      haplo = checkHaplo(haplo, pop@ploidy)
      if (haplo == "all") {
        genoRead = .decodedGeno(pop, lociTot, allLoci, simParam, nThreads)
        output = getHaplo(genoRead$geno, genoRead$lociPerChr,
                          genoRead$lociLoc, nThreads)
        if (!asRaw) {
          output = convToImat(output)
        }

        if (is(pop, "Pop") | is(pop, "NamedMapPop")) {
          rownames(output) = paste(
            rep(pop@id, each = pop@ploidy),
            rep(1:pop@ploidy, pop@nInd),
            sep = "_"
          )
        } else {
          rownames(output) = paste(
            rep(1:pop@nInd, each = pop@ploidy),
            rep(1:pop@ploidy, pop@nInd),
            sep = "_"
          )
        }
      } else {
        genoRead = .decodedGeno(pop, lociTot, allLoci, simParam, nThreads)
        output = getOneHaplo(genoRead$geno, genoRead$lociPerChr,
                             genoRead$lociLoc, haplo, nThreads)

        if (!asRaw) {
          output = convToImat(output)
        }

        if (is(pop, "Pop") | is(pop, "NamedMapPop")) {
          rownames(output) = paste(pop@id, rep(haplo, pop@nInd), sep = "_")
        } else {
          rownames(output) = paste(1:pop@nInd, rep(haplo, pop@nInd), sep = "_")
        }
      }

      colnames(output) = getLociNames(lociTot, allLoci, map)

      return(output)
    },
    haplo = haplo,
    chr = chr,
    asRaw = asRaw,
    simParam = simParam,
    nThreads = nThreads,
    simplify = simplify,
    level = level
  )
}

#' @rdname pullHaplo
#' @export
pullQtlHaplo = function(
  pop,
  trait = 1,
  haplo = "all",
  chr = NULL,
  asRaw = FALSE,
  simParam = NULL,
  nThreads = NULL,
  simplify = FALSE,
  level = 1L
) {
  .checkPopClass(pop, multiPop=TRUE)
  simParam = getSimParam(simParam)
  nThreads = .getNThreads(nThreads, simParam)
  if (is.character(trait)) {
    # Suspect trait is a name
    traitNames = simParam$traitNames
    take = match(trait, traitNames)
    if (is.na(take)) {
      stop("'", trait, "' did not match any trait names")
    }
    trait = take
  }

  calcPopValue(
    x = pop,
    FUN = function(
      pop,
      trait = 1,
      haplo = "all",
      chr = NULL,
      asRaw = FALSE,
      simParam = NULL,
      nThreads = NULL
    ) {
      tmp = selectLoci(
        chr,
        simParam$traits[[trait]]@lociPerChr,
        simParam$traits[[trait]]@lociLoc,
        names(simParam$genMap)
      )
      lociPerChr = tmp$lociPerChr
      lociLoc = tmp$lociLoc

      haplo = checkHaplo(haplo, pop@ploidy)
      if (haplo == "all") {
        genoRead = .decodedGeno(pop, lociPerChr, lociLoc, simParam, nThreads)
        output = getHaplo(genoRead$geno, genoRead$lociPerChr,
                          genoRead$lociLoc, nThreads)

        if (!asRaw) {
          output = convToImat(output)
        }

        if (is(pop, "Pop")) {
          rownames(output) = paste(
            rep(pop@id, each = pop@ploidy),
            rep(1:pop@ploidy, pop@nInd),
            sep = "_"
          )
        } else {
          rownames(output) = paste(
            rep(1:pop@nInd, each = pop@ploidy),
            rep(1:pop@ploidy, pop@nInd),
            sep = "_"
          )
        }
      } else {
        genoRead = .decodedGeno(pop, lociPerChr, lociLoc, simParam, nThreads)
        output = getOneHaplo(genoRead$geno, genoRead$lociPerChr,
                             genoRead$lociLoc, haplo, nThreads)

        if (!asRaw) {
          output = convToImat(output)
        }

        if (is(pop, "Pop")) {
          rownames(output) = paste(pop@id, rep(haplo, pop@nInd), sep = "_")
        } else {
          rownames(output) = paste(1:pop@nInd, rep(haplo, pop@nInd), sep = "_")
        }
      }

      colnames(output) = getLociNames(
        tmp$lociPerChr,
        tmp$lociLoc,
        simParam$genMap
      )

      return(output)
    },
    trait = trait,
    haplo = haplo,
    chr = chr,
    asRaw = asRaw,
    simParam = simParam,
    nThreads = nThreads,
    simplify = simplify,
    level = level
  )
}

#' @rdname pullHaplo
#' @export
pullSnpHaplo = function(
  pop,
  snpChip = 1,
  haplo = "all",
  chr = NULL,
  asRaw = FALSE,
  simParam = NULL,
  nThreads = NULL,
  simplify = FALSE,
  level = 1L
) {
  .checkPopClass(pop, multiPop=TRUE)
  simParam = getSimParam(simParam)
  nThreads = .getNThreads(nThreads, simParam)
  if (is.character(snpChip)) {
    # Suspect snpChip is a name
    chipNames = simParam$snpChipNames
    take = match(snpChip, chipNames)
    if (is.na(take)) {
      stop("'", snpChip, "' did not match any SNP chip names")
    }
    snpChip = take
  }

  calcPopValue(
    x = pop,
    FUN = function(
      pop,
      snpChip = 1,
      haplo = "all",
      chr = NULL,
      asRaw = FALSE,
      simParam = NULL,
      nThreads = NULL
    ) {
      tmp = selectLoci(
        chr,
        simParam$snpChips[[snpChip]]@lociPerChr,
        simParam$snpChips[[snpChip]]@lociLoc,
        names(simParam$genMap)
      )

      lociPerChr = tmp$lociPerChr
      lociLoc = tmp$lociLoc

      haplo = checkHaplo(haplo, pop@ploidy)
      if (haplo == "all") {
        genoRead = .decodedGeno(pop, lociPerChr, lociLoc, simParam, nThreads)
        output = getHaplo(genoRead$geno, genoRead$lociPerChr,
                          genoRead$lociLoc, nThreads)

        if (!asRaw) {
          output = convToImat(output)
        }

        if (is(pop, "Pop")) {
          rownames(output) = paste(
            rep(pop@id, each = pop@ploidy),
            rep(1:pop@ploidy, pop@nInd),
            sep = "_"
          )
        } else {
          rownames(output) = paste(
            rep(1:pop@nInd, each = pop@ploidy),
            rep(1:pop@ploidy, pop@nInd),
            sep = "_"
          )
        }
      } else {
        genoRead = .decodedGeno(pop, lociPerChr, lociLoc, simParam, nThreads)
        output = getOneHaplo(genoRead$geno, genoRead$lociPerChr,
                             genoRead$lociLoc, haplo, nThreads)

        if (!asRaw) {
          output = convToImat(output)
        }

        if (is(pop, "Pop")) {
          rownames(output) = paste(pop@id, rep(haplo, pop@nInd), sep = "_")
        } else {
          rownames(output) = paste(1:pop@nInd, rep(haplo, pop@nInd), sep = "_")
        }
      }

      colnames(output) = getLociNames(
        tmp$lociPerChr,
        tmp$lociLoc,
        simParam$genMap
      )

      return(output)
    },
    snpChip = snpChip,
    haplo = haplo,
    chr = chr,
    asRaw = asRaw,
    simParam = simParam,
    nThreads = nThreads,
    simplify = simplify,
    level = level
  )
}

#' @rdname pullHaplo
#' @export
pullMarkerHaplo = function(
  pop,
  markers,
  haplo = "all",
  asRaw = FALSE,
  simParam = NULL,
  nThreads = NULL,
  simplify = FALSE,
  level = 1L
) {
  calcPopValue(
    x = pop,
    FUN = function(
      pop,
      markers,
      haplo = "all",
      asRaw = FALSE,
      simParam = NULL,
      nThreads = NULL
    ) {
      # Get genetic map and nThreads
      if (is(pop, "MapPop")) {
        if (is.null(nThreads)) {
          nThreads = getNumThreads()
        } else {
          nThreads = as.integer(nThreads)
        }
        genMap = pop@genMap
      } else {
        simParam = getSimParam(simParam)
        nThreads = .getNThreads(nThreads, simParam)
        genMap = simParam$genMap
      }

      # Map markers to genetic map
      lociMap = mapLoci(markers, genMap)

      haplo = checkHaplo(haplo, pop@ploidy)
      if (haplo == "all") {
        genoRead = .decodedGeno(pop, lociMap$lociPerChr, lociMap$lociLoc,
                                simParam, nThreads)
        output = getHaplo(
          genoRead$geno,
          genoRead$lociPerChr,
          genoRead$lociLoc,
          nThreads
        )

        if (!asRaw) {
          output = convToImat(output)
        }

        if (is(pop, "Pop")) {
          rownames(output) = paste(
            rep(pop@id, each = pop@ploidy),
            rep(1:pop@ploidy, pop@nInd),
            sep = "_"
          )
        } else {
          rownames(output) = paste(
            rep(1:pop@nInd, each = pop@ploidy),
            rep(1:pop@ploidy, pop@nInd),
            sep = "_"
          )
        }
      } else {
        genoRead = .decodedGeno(pop, lociMap$lociPerChr, lociMap$lociLoc,
                                simParam, nThreads)
        output = getOneHaplo(
          genoRead$geno,
          genoRead$lociPerChr,
          genoRead$lociLoc,
          haplo,
          nThreads
        )

        if (!asRaw) {
          output = convToImat(output)
        }

        if (is(pop, "Pop")) {
          rownames(output) = paste(pop@id, rep(haplo, pop@nInd), sep = "_")
        } else {
          rownames(output) = paste(1:pop@nInd, rep(haplo, pop@nInd), sep = "_")
        }
      }

      colnames(output) = getLociNames(
        lociMap$lociPerChr,
        lociMap$lociLoc,
        genMap
      )

      output = output[, match(markers, colnames(output)), drop = FALSE]

      return(output)
    },
    markers = markers,
    haplo = haplo,
    asRaw = asRaw,
    simParam = simParam,
    nThreads = nThreads,
    simplify = simplify,
    level = level
  )
}

#' @rdname pullHaplo
#' @export
pullIbdHaplo = function(
  pop,
  chr = NULL,
  snpChip = NULL,
  simParam = NULL,
  nThreads = NULL,
  simplify = FALSE,
  level = 1L
) {
  simParam = getSimParam(simParam)
  nThreads = .getNThreads(nThreads, simParam)

  calcPopValue(
    x = pop,
    FUN = function(
      pop,
      chr = NULL,
      snpChip = NULL,
      simParam = NULL,
      nThreads = NULL
    ) {
      if (is.character(snpChip)) {
        # Suspect snpChip is a name
        chipNames = simParam$snpChipNames
        take = match(snpChip, chipNames)
        if (is.na(take)) {
          stop("'", snpChip, "' did not match any SNP chip names")
        }
        snpChip = take
      }

      if (!simParam$isTrackRec) {
        stop(
          "pullIbdHaplo can only be used with the trackRec option, see trackRec in ?SimParam"
        )
      }

      if (is.null(chr)) {
        chr = 1:pop@nChr
      } else {
        # Chromosomes can be given by name, as getGenMap reports them, but
        # createIbdMat takes their positions, as unsigned integers, so a
        # position outside the population is refused here
        if (is.character(chr) || is.factor(chr)) {
          chr = as.character(chr)
          take = match(chr, names(simParam$genMap))
          if (anyNA(take)) {
            stop("chr does not name a chromosome: ",
                 paste(chr[is.na(take)], collapse = ", "))
          }
          chr = take
        }
        if (anyNA(chr) || any(chr < 1 | chr > pop@nChr | chr != round(chr))) {
          stop("chr must be chromosome numbers from 1 to ", pop@nChr)
        }
      }

      # Retrieve IBD data
      ibd = simParam$ibdHaplo(pop@iid)

      # Fill in output matrix
      output = createIbdMat(
        ibd = ibd,
        chr = chr,
        nLoci = pop@nLoci,
        ploidy = pop@ploidy,
        nThreads = nThreads
      )

      rownames(output) = paste(
        rep(pop@id, each = pop@ploidy),
        rep(1:pop@ploidy, pop@nInd),
        sep = "_"
      )

      colnames(output) = unlist(lapply(simParam$genMap[chr], names))

      if (!is.null(snpChip)) {
        nLoci = pop@nLoci[chr]
        tmp = getSnpMap(snpChip = snpChip, simParam = simParam)
        # getSnpMap reports chromosomes by name while chr is an index, so the
        # names are looked up before the two are matched. Comparing an index
        # to a name silently returned no markers for any named genetic map.
        chrNames = names(simParam$genMap)[chr]
        tmp = tmp[tmp$chr %in% chrNames, ]
        if (length(chr) > 1) {
          for (i in 2:length(chr)) {
            j = chrNames[i]
            tmp[tmp$chr == j, "site"] =
              tmp[tmp$chr == j, "site"] + sum(nLoci[1:(i - 1)])
          }
        }
        output = output[, tmp$site, drop = FALSE]
      }

      return(output)
    },
    chr = chr,
    snpChip = snpChip,
    simParam = simParam,
    nThreads = nThreads,
    simplify = simplify,
    level = level
  )
}

#' @name pullAf
#' @rdname pullAf
#'
#' @title Pull allele frequencies
#'
#' @description
#' Calculate and retrieve allele frequencies from:    \cr
#' - all segregating sites (\code{\link{pullSegSiteAf}})    \cr
#' - quantitative trait loci (QTL) for a trait (\code{\link{pullQtlAf}})    \cr
#' - SNP chip markers (\code{\link{pullSnpAf}})    \cr
#' - a user-defined set of markers by name (\code{\link{pullMarkerAf}})
#'
#' Supports \code{\link{Pop-class}} and \code{\link{MultiPop-class}} inputs.
#' For \code{MultiPop} objects, output can optionally be simplified to a
#' chosen nesting level.
#'
#' \code{\link{MapPop-class}} objects are supported by
#' \code{\link{pullSegSiteAf}} and \code{\link{pullMarkerAf}}.
#'
#' @param pop An object of \code{\link{Pop-class}} or
#'   \code{\link{MultiPop-class}}. \code{\link{MapPop-class}} objects are
#'   only supported by \code{\link{pullSegSiteAf}} and
#'   \code{\link{pullMarkerAf}}.
#' @param chr chromosomes to retrieve, as numbers or as names like those
#'   in the chr column of \code{\link{getGenMap}}. If \code{NULL},
#'   all chromosomes are retrieved.
#' @param trait An integer or a trait name. Indicates which trait's
#'   QTL allele frequencies to retrieve.
#' @param snpChip SNP chip whose allele frequencies are calculated and 
#'   retrieved. Either an integer index or a SNP chip name.
#' @param markers Character vector of marker names to calculate and retrieve.
#' @param sample A positive integer giving the number of individuals to
#'   sample from \code{pop} at random for allele frequency calculation. Passed
#'   to \code{\link{sample}} as \code{sample(seq_len(nInd(pop)), size=sample)}.
#'   If \code{NULL}, no sampling is done and all individuals in \code{pop}
#'   are used.
#' @param simParam An object of class \code{\link{SimParam}} for non-
#'   \code{\link{MapPop-class}} inputs. If \code{NULL}, the object named
#'   \code{SP} in the global environment is used. Ignored when \code{pop} is a
#'   \code{\link{MapPop-class}}.
#' @param nThreads Number of threads to use if OpenMP is available. If
#'   \code{NULL}, uses \code{\link{getNumThreads}} for
#'   \code{\link{MapPop-class}} objects and \code{simParam$nThreads} otherwise.
#' @param simplify Logical. Used only when \code{pop} is a
#'   \code{\link{MultiPop-class}}. If \code{TRUE}, flattens \code{pop} to
#'   \code{level} with \code{\link{flattenMultiPop}}, combines terminal results
#'   with \code{\link{rbind}}, and attaches a \code{"source"} attribute
#'   indicating row origins.
#' @param level Integer scalar \eqn{\ge 1}. Used only when \code{pop} is a
#'   \code{\link{MultiPop-class}} and \code{simplify=TRUE}. Number of
#'   \code{MultiPop} levels to preserve. Passed to
#'   \code{\link{flattenMultiPop}}. Ignored when \code{simplify=FALSE}.
#'
#' @details
#' With \code{simplify=FALSE}, \code{MultiPop} structure is preserved and output
#' follows the same nesting as \code{pop}.
#'
#' With \code{simplify=TRUE}, output is simplified to the requested
#' \code{level}. If \code{level} exceeds the nesting depth of \code{pop}, the
#' original structure is returned unchanged.
#'
#' Simplified output includes a \code{"source"} attribute: a data frame with
#' columns \code{level1}, \code{level2}, etc., giving the source population
#' name (or index) for each row at each retained level.
#'
#' @seealso \code{\link{pullHaplo}}, \code{\link{pullGeno}}
#'
#' @return
#' For \code{\link{Pop-class}} or \code{\link{MapPop-class}} input, a
#' one-row matrix of allele frequencies (\emph{\eqn{0}=all (sampled)
#' individuals carry the ancestral allele and \eqn{1}=all (sampled)
#' individuals carry the mutant allele}).
#'
#' For a \code{\link{MultiPop-class}} input:    \cr
#' - if \code{simplify=FALSE}, a nested list matching the \code{MultiPop}
#'   structure, with a one-row matrix of allele-frequencies per terminal
#'   population.    \cr
#' - if \code{simplify=TRUE}, a simplified object where terminal
#'   allele-frequency matrices are combined (within each retained branch) using
#'   \code{\link{rbind}}. A \code{"source"} attribute records row origins.
#'   When \code{level=1}, the result is a single allele-frequency matrix.
#'
#' @examples
#' # Create founder haplotypes
#' founderPop = quickHaplo(nInd=10, nChr=1, segSites=15)
#'
#' # Retrieve allele frequencies from all segregating
#' # loci in founder haplotypes
#' pullSegSiteAf(founderPop)
#'
#' # Retrieve allele frequencies from a specific
#' # set of markers in founder haplotypes
#' pullMarkerAf(founderPop, markers=c("1_1","1_2"))
#'
#' # Set simulation parameters
#' SP = SimParam$new(founderPop)
#' \dontshow{SP$nThreads=1L}
#'
#' # Add an additive trait with 10 QTL
#' SP$addTrait(10, name="Trait1")
#'
#' # Add a SNP chip
#' SP$addSnpChip(nSnpPerChr=5, name="5SNPchip")
#'
#' # Create population
#' pop = newPop(founderPop, simParam=SP)
#'
#' # Retrieve allele frequencies from all segregating loci
#' pullSegSiteAf(pop, simParam=SP)
#'
#' # Retrieve allele frequencies from QTL for a specific trait
#' pullQtlAf(pop, trait="Trait1", simParam=SP)
#'
#' # Retrieve allele frequencies from a SNP chip
#' pullSnpAf(pop, snpChip="5SNPchip", simParam=SP)
#'
#' # Retrieve allele frequencies from a specific set of markers
#' pullMarkerAf(pop, markers=c("1_1","1_2"), simParam=SP)
#'
#' # Create a nested MultiPop
#' pop2 = randCross(pop, nCrosses=3, nProgeny=4, simParam=SP)
#' mp1 = splitPop(
#'   pop2,
#'   by = list(
#'     function(x) rep(LETTERS[1:2], length.out=length(x)),
#'     function(x) paste(x@mother, x@father, sep="_")
#'   )
#' )
#'
#' # Retrieve QTL allele frequencies at different simplification levels
#' pullQtlAf(mp1, simplify=FALSE, simParam=SP)
#' pullQtlAf(mp1, simplify=TRUE, level=2, simParam=SP)
#' pullQtlAf(mp1, simplify=TRUE, level=1, simParam=SP)
NULL

#' @rdname pullAf
#' @export
pullSegSiteAf = function(
  pop,
  chr = NULL,
  sample = NULL,
  simParam = NULL,
  nThreads = NULL,
  simplify = FALSE,
  level = 1L
) {
  .checkPopClass(pop, multiPop=TRUE)
  calcPopValue(
    x = pop,
    FUN = function(
      pop,
      chr = NULL,
      sample = NULL,
      simParam = NULL,
      nThreads = NULL
    ) {
      pop = samplePop(pop, sample)

      if (is(pop, "MapPop")) {
        allLoci = unlist(c(sapply(pop@nLoci, function(x) seq_len(x))))
        lociTot = pop@nLoci
        if (is.null(nThreads)) {
          nThreads = getNumThreads()
        } else {
          nThreads = as.integer(nThreads)
        }
        map = pop@genMap
      } else {
        simParam = getSimParam(simParam)
        allLoci = unlist(c(sapply(simParam$segSites, function(x) seq_len(x))))
        lociTot = simParam$segSites
        nThreads = .getNThreads(nThreads, simParam)
        map = simParam$genMap
      }

      lociMap = selectLoci(chr, lociTot, allLoci, names(map))
      genoRead = .decodedGeno(pop, lociMap$lociPerChr, lociMap$lociLoc,
                              simParam, nThreads)
      output = calcGenoFreq(
        genoRead$geno,
        genoRead$lociPerChr,
        genoRead$lociLoc,
        nThreads
      )
      colnames(output) = getLociNames(lociMap$lociPerChr, lociMap$lociLoc, map)
      return(output)
    },
    chr = chr,
    sample = sample,
    simParam = simParam,
    nThreads = nThreads,
    simplify = simplify,
    level = level
  )
}

#' @rdname pullAf
#' @export
pullQtlAf = function(
  pop,
  trait = 1,
  chr = NULL,
  sample = NULL,
  simParam = NULL,
  nThreads = NULL,
  simplify = FALSE,
  level = 1L
) {
  .checkPopClass(pop, multiPop=TRUE)
  simParam = getSimParam(simParam)
  nThreads = .getNThreads(nThreads, simParam)

  calcPopValue(
    x = pop,
    FUN = function(
      pop,
      trait = 1,
      chr = NULL,
      sample = NULL,
      simParam = NULL,
      nThreads = NULL
    ) {
      pop = samplePop(pop, sample)

      if (is.character(trait)) {
        # Suspect trait is a name
        traitNames = simParam$traitNames
        take = match(trait, traitNames)
        if (is.na(take)) {
          stop("'", trait, "' did not match any trait names")
        }
        trait = take
      }

      lociMap = selectLoci(
        chr,
        simParam$traits[[trait]]@lociPerChr,
        simParam$traits[[trait]]@lociLoc,
        names(simParam$genMap)
      )
      map = simParam$genMap

      genoRead = .decodedGeno(pop, lociMap$lociPerChr, lociMap$lociLoc,
                              simParam, nThreads)
      output = calcGenoFreq(
        genoRead$geno,
        genoRead$lociPerChr,
        genoRead$lociLoc,
        nThreads
      )
      colnames(output) = getLociNames(lociMap$lociPerChr, lociMap$lociLoc, map)
      return(output)
    },
    trait = trait,
    chr = chr,
    sample = sample,
    simParam = simParam,
    nThreads = nThreads,
    simplify = simplify,
    level = level
  )
}

#' @rdname pullAf
#' @export
pullSnpAf = function(
  pop,
  snpChip = 1,
  chr = NULL,
  sample = NULL,
  simParam = NULL,
  nThreads = NULL,
  simplify = FALSE,
  level = 1L
) {
  .checkPopClass(pop, multiPop=TRUE)
  simParam = getSimParam(simParam)
  nThreads = .getNThreads(nThreads, simParam)

  calcPopValue(
    x = pop,
    FUN = function(
      pop,
      snpChip = 1,
      chr = NULL,
      sample = NULL,
      simParam = NULL,
      nThreads = NULL
    ) {
      pop = samplePop(pop, sample)

      if (is.character(snpChip)) {
        # Suspect snpChip is a name
        chipNames = simParam$snpChipNames
        take = match(snpChip, chipNames)
        if (is.na(take)) {
          stop("'", snpChip, "' did not match any SNP chip names")
        }
        snpChip = take
      }

      lociMap = selectLoci(
        chr,
        simParam$snpChips[[snpChip]]@lociPerChr,
        simParam$snpChips[[snpChip]]@lociLoc,
        names(simParam$genMap)
      )
      map = simParam$genMap

      genoRead = .decodedGeno(pop, lociMap$lociPerChr, lociMap$lociLoc,
                              simParam, nThreads)
      output = calcGenoFreq(
        genoRead$geno,
        genoRead$lociPerChr,
        genoRead$lociLoc,
        nThreads
      )
      colnames(output) = getLociNames(lociMap$lociPerChr, lociMap$lociLoc, map)
      return(output)
    },
    snpChip = snpChip,
    chr = chr,
    sample = sample,
    simParam = simParam,
    nThreads = nThreads,
    simplify = simplify,
    level = level
  )
}

#' @rdname pullAf
#' @export
pullMarkerAf = function(
  pop,
  markers,
  sample = NULL,
  simParam = NULL,
  nThreads = NULL,
  simplify = FALSE,
  level = 1L
) {
  calcPopValue(
    x = pop,
    FUN = function(
      pop,
      markers,
      sample = NULL,
      simParam = NULL,
      nThreads = NULL
    ) {
      pop = samplePop(pop, sample)

      if (is(pop, "MapPop")) {
        allLoci = unlist(c(sapply(pop@nLoci, function(x) seq_len(x))))
        lociTot = pop@nLoci
        if (is.null(nThreads)) {
          nThreads = getNumThreads()
        } else {
          nThreads = as.integer(nThreads)
        }
        map = pop@genMap
      } else {
        simParam = getSimParam(simParam)
        allLoci = unlist(c(sapply(simParam$segSites, function(x) seq_len(x))))
        lociTot = simParam$segSites
        nThreads = .getNThreads(nThreads, simParam)
        map = simParam$genMap
      }

      # Map markers to genetic map
      lociMap = mapLoci(markers, map)

      genoRead = .decodedGeno(pop, lociMap$lociPerChr, lociMap$lociLoc,
                              simParam, nThreads)
      output = calcGenoFreq(
        genoRead$geno,
        genoRead$lociPerChr,
        genoRead$lociLoc,
        nThreads
      )
      colnames(output) = getLociNames(lociMap$lociPerChr, lociMap$lociLoc, map)

      # Return markers in the requested order
      output = output[, match(markers, colnames(output)), drop = FALSE]
      return(output)
    },
    markers = markers,
    sample = sample,
    simParam = simParam,
    nThreads = nThreads,
    simplify = simplify,
    level = level
  )
}

#' @title Set marker haplotypes 
#'
#' @description Manually sets the haplotypes in a population 
#' for all individuals at one or more loci.
#'
#' @param pop an object of \code{\link{RawPop-class}} or
#' \code{\link{MapPop-class}}
#' @param haplo a matrix of haplotypes, see details
#' @param simParam an object of class \code{\link{SimParam}} for non-
#' \code{\link{MapPop-class}} inputs. If \code{NULL}, the function uses the
#' object named \code{SP} from the global environment. Ignored when
#' \code{pop} is a \code{\link{MapPop-class}}.
#' @param nThreads number of threads to use if OpenMP is available.
#' If \code{NULL}, the number is obtained from
#' \code{getNumThreads()} for \code{\link{MapPop-class}} objects and
#' \code{simParam$nThreads} for \code{\link{RawPop-class}}.
#' 
#' @details The format of the haplotype matrix should match 
#' the format of the output from \code{\link{pullMarkerHaplo}}
#' with the option haplo="all". Thus, it is recommended that this 
#' function is first used to extract the haplotypes and that any 
#' desired changes be made to the output of pullMarkerHaplo before 
#' passing the matrix to setMarkerHaplo. Any changes made to QTL 
#' may potentially result in changes to an individual's genetic 
#' value. These changes will be reflected in the gv and/or gxe slot. 
#' All other slots will remain unchanged, so the ebv and pheno slots 
#' will not reflect the new genotypes.
#'
#' @return an object of the same class as the "pop" input
#'
#' @examples 
#' # Create founder haplotypes
#' founderPop = quickHaplo(nInd=10, nChr=1, segSites=15)
#' 
#' # Extract haplotypes for marker "1_1"
#' H = pullMarkerHaplo(founderPop, markers="1_1", nThreads=1L)
#' H[1,1]
#' 
#' # Set the first haplotype to 1
#' H[1,1] = 1L
#' 
#' # Set marker haplotypes
#' founderPop = setMarkerHaplo(founderPop, haplo=H, nThreads=1L)
#' pullMarkerHaplo(founderPop, markers="1_1", nThreads=1L)[1,1]
#' 
#' @export
setMarkerHaplo = function(pop, haplo, simParam=NULL, nThreads=NULL){
  # Check validity of rows
  if(nrow(haplo)!=(pop@nInd*pop@ploidy)){
    stop("nrow(haplo) must equal nInd(pop)*ploidy")
  }
  
  # Get genetic map
  if(is(pop,"MapPop")){
    genMap = pop@genMap
    if(is.null(nThreads)){
      nThreads = getNumThreads()
    }else{
      nThreads = as.integer(nThreads)
    }
  }else{
    simParam = getSimParam(simParam)
    genMap = simParam$genMap
    nThreads = .getNThreads(nThreads, simParam)
  }
  
  # Map markers to the genetic map
  markers = colnames(haplo)
  lociMap = mapLoci(markers, genMap)
  
  # Order haplotype data
  orderedMapNames = getLociNames(lociMap$lociPerChr, 
                                 lociMap$lociLoc, 
                                 genMap)
  # The columns have to be put into the order setHaplo expects, which
  # means indexing haplo by where each ordered map name sits in markers.
  # Matching the other way round produces the inverse permutation.
  haplo = haplo[,match(orderedMapNames, markers), drop=FALSE]
  
  # Set haplotypes, on genotypes decoded first if pop is stored by founder
  # haplotype
  edit = .editableGeno(pop, seq_len(pop@nInd), simParam, nThreads)
  geno = setHaplo(edit$geno, haplo, lociMap$lociPerChr, 
                  lociMap$lociLoc, nThreads)
  dim(geno) = NULL # Account for matrix bug in RcppArmadillo
  edit$geno = geno
  edit$touched[, lociMap$lociPerChr>0L] = TRUE
  pop = .storeEditedGeno(pop, edit, simParam)

  if(is(pop, "Pop")){
    PHENO = pop@pheno
    EBV = pop@ebv
    pop = resetPop(pop=pop, simParam=simParam, nThreads=nThreads)
    pop@pheno = PHENO
    pop@ebv = EBV
  }
  
  return(pop)
}
