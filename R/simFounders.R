#' @title Describe a demographic history and genome
#'
#' @description
#' Describes the history of a population and the genome of its species, for
#' use as the \code{model} argument of \code{\link{simFounders}}.
#'
#' @param Ne present effective population size
#' @param histNe historical effective population sizes. Each size applies
#' backward in time from the corresponding value of \code{histGen} until the
#' next one, or indefinitely for the oldest size. NULL means a constant
#' population size.
#' @param histGen generations ago at which the sizes in \code{histNe} begin,
#' looking backward in time, in increasing order
#' @param bp physical length of each chromosome in base pairs
#' @param genLen genetic length of each chromosome in Morgans
#' @param mutRate mutation rate per base pair per generation
#' @param selfing selfing rate during the history, as the share of offspring
#' that came from self-fertilization, from 0 to less than 1. It is one minus
#' the outcrossing rate. See details.
#' @param recMap how recombination varies along a chromosome. NULL makes it
#' uniform. Otherwise a data frame with columns \code{phys} and \code{gen},
#' the physical and genetic positions of points along the chromosome. Both are
#' relative positions that rise from 0 at the start of the chromosome to 1 at
#' its end, whatever its length. A list of data frames gives each chromosome a
#' map of its own. See details.
#' @param centromere physical position of the centromere, relative to the
#' length of the chromosome. It is a single point, with 0 for the start of the
#' chromosome, 0.5 for its middle and 1 for its end.
#'
#' @details
#' The arguments \code{bp}, \code{genLen} and \code{centromere} take either
#' one value or one for each chromosome. Together with \code{recMap} they set
#' the number of chromosomes the model describes, which is the number
#' \code{\link{simFounders}} simulates by default.
#'
#' The lengths of a chromosome are given by \code{bp} and \code{genLen}, which
#' can have any size, and \code{recMap} only describes how the genetic length
#' is divided along the physical length. On a chromosome of 200 million base
#' pairs and 1.5 Morgans, a row with \code{phys=0.2} and \code{gen=0.4} means
#' that the first 40 million base pairs have 0.6 Morgans. Recombination is
#' uniform between one row and the next.
#'
#' Population sizes count individuals, whatever their ploidy.
#'
#' Recombination between identical chromosome copies has no effect, so a
#' history of selfing leaves longer stretches of linkage disequilibrium. A
#' population with selfing rate \eqn{s} approaches an inbreeding coefficient of
#' \eqn{F=s/(2-s)}, and the \code{selfing} argument multiplies recombination
#' during the history by \eqn{1-F}
#' \insertCite{nordborg2000Linkage}{AlphaSimR}. If only \eqn{F} is known, the
#' rate is \eqn{2F/(1+F)}. Inbreeding that comes from a small population
#' rather than from selfing is already part of the population sizes. The
#' argument does not change the genetic
#' map of the founders, nor does it make them inbred, which is what the
#' \code{inbred} argument of \code{\link{simFounders}} is for. Selfing also
#' reduces the effective population size. That is not done for you, so give
#' sizes that already account for it, as sizes estimated from genetic
#' diversity do.
#'
#' @return a list of class \code{founderModel}
#'
#' @references
#' \insertAllCited{}
#'
#' @seealso \code{\link{simFounders}}, and \code{\link{founderPreset}} for
#' models of some species
#'
#' @examples
#' # A population of 1,000 that shrank to 100 in the last 50 generations, with
#' # two chromosomes of different lengths
#' model = founderModel(Ne=100, histNe=1000, histGen=50,
#'                      bp=c(1e6, 5e5), genLen=c(0.01, 0.005))
#'
#' # Most recombination near the ends of the chromosomes
#' recMap = data.frame(phys=c(0, 0.2, 0.8, 1), gen=c(0, 0.45, 0.55, 1))
#' model = founderModel(Ne=100, histNe=1000, histGen=50,
#'                      bp=1e6, genLen=0.01, recMap=recMap)
#'
#' @export
founderModel = function(Ne, histNe=NULL, histGen=NULL, bp=1e8, genLen=1,
                        mutRate=1e-8, selfing=0, recMap=NULL, centromere=0.5){
  isPositive = function(x) .isFinite(x) && all(x>0)
  isNotNegative = function(x) .isFinite(x) && all(x>=0)
  if(!isPositive(Ne) || length(Ne)!=1L){
    stop("Ne must be a single positive number")
  }
  if(!isPositive(mutRate) || length(mutRate)!=1L){
    stop("mutRate must be a single positive number")
  }
  if(length(histNe)!=length(histGen)){
    stop("histNe and histGen must have the same length")
  }
  if(length(histNe)>0L && !(isPositive(histNe) && isNotNegative(histGen) &&
                            !is.unsorted(histGen, strictly=TRUE))){
    stop("histNe must be positive numbers, and histGen increasing numbers of zero or more")
  }
  if(!isPositive(bp)){
    stop("bp must be positive")
  }
  if(!isNotNegative(genLen)){
    stop("genLen must be zero or more")
  }
  if(!isNotNegative(selfing) || length(selfing)!=1L || selfing>=1){
    stop("selfing must be a single number from 0 to less than 1")
  }
  if(!isNotNegative(centromere) || any(centromere>1)){
    stop("centromere must be between 0 and 1")
  }
  if(!is.null(recMap)){
    if(is.data.frame(recMap)){
      recMap = list(recMap)
    }
    isMap = function(x){
      is.data.frame(x) && all(c("phys","gen")%in%names(x)) &&
        .isFinite(x$phys) && .isFinite(x$gen) &&
        !is.unsorted(x$phys, strictly=TRUE) && !is.unsorted(x$gen) &&
        all(range(x$phys)==c(0,1)) && all(range(x$gen)==c(0,1))
    }
    if(!is.list(recMap) || length(recMap)==0L ||
       !all(vapply(recMap, isMap, TRUE))){
      stop("recMap must be a data frame with columns phys and gen, or a list of them. ",
           "Both columns are relative positions, which rise from 0 to 1 whatever the chromosome's length")
    }
  }
  n = c(length(bp), length(genLen), length(centromere), length(recMap))
  if(length(unique(n[n>1L]))>1L){
    stop("bp, genLen, centromere and recMap must have one value or one per chromosome")
  }
  structure(list(Ne=as.numeric(Ne), histNe=as.numeric(histNe),
                 histGen=as.numeric(histGen), bp=as.numeric(bp),
                 genLen=as.numeric(genLen), mutRate=as.numeric(mutRate),
                 selfing=as.numeric(selfing), recMap=recMap,
                 centromere=as.numeric(centromere)),
            class="founderModel")
}

#' @title Check for finite numbers
#'
#' @description
#' Tests an argument of \code{\link{founderModel}} or \code{\link{simFounders}}.
#'
#' @param x the object to test
#'
#' @return TRUE if \code{x} is numeric, has at least one value and has no missing or
#' infinite values, and FALSE otherwise
#'
#' @keywords internal
.isFinite = function(x){
  is.numeric(x) && length(x)>0L && all(is.finite(x))
}

#' @title Recombination left by selfing
#'
#' @description
#' Calculates the share of recombination that remains effective in a population
#' with a given selfing rate. It is one minus the inbreeding coefficient
#' \eqn{s/(2-s)} that a selfing rate of \eqn{s} leads to.
#'
#' @param selfing selfing rate, from 0 to less than 1
#'
#' @return the share, from 1 without selfing toward 0
#'
#' @keywords internal
.selfingRec = function(selfing){
  2*(1-selfing)/(2-selfing)
}

#' @title Check for positive whole numbers
#'
#' @description
#' Tests an argument of \code{\link{simFounders}}, such as a number of individuals.
#'
#' @param x the object to test
#'
#' @return TRUE if \code{x} has at least one value and all of them are whole numbers
#' from 1 to the largest integer, and FALSE otherwise
#'
#' @keywords internal
.isWhole = function(x){
  .isFinite(x) && all(x>=1 & x==round(x) & x<=.Machine$integer.max)
}

#' @title Simulate founder haplotypes
#'
#' @description
#' Simulates founder haplotypes from a model of a population's demographic
#' history, using the coalescent with recombination. It serves the same
#' purpose as \code{\link{runMacs}}, is faster for all but small numbers of
#' founders, and can simulate recombination rates that vary along the genome.
#'
#' @param nInd number of individuals to simulate
#' @param nChr number of chromosomes to simulate. If the model describes one
#' chromosome, as the named presets do, all of them have its length. NULL uses
#' the number of chromosomes the model describes.
#' @param segSites number of segregating sites to keep per chromosome, as one
#' value or one per chromosome. NULL keeps every site. Requesting more sites
#' than were simulated raises an error.
#' @param inbred should founder individuals be fully inbred. Each is then
#' given copies of a single simulated haplotype.
#' @param model the demographic history and genome to simulate, as the name
#' of a preset (see details) or the output of \code{\link{founderModel}} or
#' \code{\link{founderPreset}}
#' @param split number of generations ago that the population split in two.
#' The first half of the individuals, rounded up, come from the first
#' population and the rest from the second. NULL uses the split in the model,
#' if it has one. The recent history of the elite presets is counted in
#' breeding cycles, so a split within it is too. See details.
#' @param ploidy number of copies of each chromosome per individual. The
#' effective population sizes are multiplied by \code{ploidy/2}, as in
#' \code{\link{runMacs2}} \insertCite{arnold2012Extending}{AlphaSimR}.
#' @param mapWeight how the sites to keep are chosen when \code{segSites}
#' limits them and recombination varies along the chromosome. Sites are
#' sampled with weights equal to the local recombination rate to this power.
#' The default of 1 spreads them evenly over the genetic map, and 0 spreads
#' them evenly over the physical map. See details.
#' @param nThreads if OpenMP is available, this will allow for simulating
#' chromosomes in parallel. If the value is NULL, the number of threads is
#' automatically detected.
#'
#' @details
#' The names of the presets, which are not case sensitive, are generic, cattle,
#' maizeLandrace, maizeElite, wheatLandraceAB, wheatLandraceD, wheatEliteAB,
#' wheatEliteD, soybeanLandrace, soybeanElite, riceIndica, riceJaponica,
#' barleyLandrace, barleyElite, oat, rapeseedA, rapeseedC, cottonLandraceA,
#' cottonLandraceD, cottonEliteA, cottonEliteD, potato, pig, sheep,
#' chickenBroiler and chickenLayer. The help page of \code{\link{founderPreset}}
#' describes them and gives their sources. The generic model is GENERIC of
#' \code{\link{runMacs}}, and cattle has the history of its CATTLE model. The
#' others are approximations that combine published estimates with assumptions.
#' The WHEAT and MAIZE models of \code{\link{runMacs}} do not represent those
#' species well and are not available here.
#'
#' Each preset describes one chromosome of average length for the species, and
#' \code{nChr} sets how many of them to simulate. Use
#' \code{\link{founderPreset}} to simulate the actual chromosomes, with their
#' different lengths and centromeres.
#'
#' The subgenomes of wheat, rapeseed and cotton have presets of their own, so a
#' whole genome takes two calls, joined with \code{\link{cChr}}. See the examples.
#'
#' Breeding cycles take the place of generations in the recent history of the
#' elite presets. These are the last nine units of time in maizeElite, eight in
#' soybeanElite and ten in the elite presets of wheat and barley. Earlier ones
#' are generations, as is all of the time in the other presets. The split
#' in maizeElite is six cycles ago. Another value of \code{split} moves it, and
#' the two groups keep their own sizes for the last six cycles.
#'
#' Traits and SNP chips can only use the sites that are kept. With
#' \code{mapWeight=0} in a species such as wheat, most kept sites lie in the
#' large regions around the centromeres that hardly recombine, so most of the
#' QTL and markers do too. The default spreads them over the genetic map
#' instead. It changes neither the simulated history nor how many sites
#' mutate, only which of them are kept. Regions that hardly recombine have as
#' many segregating sites per base pair as other regions, because the
#' simulation has no selection. In real populations selection removes much of
#' the diversity in such regions.
#'
#' The last 1,000 generations are simulated with the exact coalescent
#' \insertCite{hudson1983Properties}{AlphaSimR}, using the algorithm that
#' \insertCite{kelleher2016Efficient;textual}{AlphaSimR} published for their
#' simulator msprime, and earlier generations with the approximation SMC'
#' \insertCite{marjoram2006Fast}{AlphaSimR}. Changing between the two at some
#' point in the past was described by
#' \insertCite{nelson2020Accounting;textual}{AlphaSimR}. No part of the history
#' is left out. SMC' simplifies which ancestral chromosomes can share an
#' ancestor, which matters most in recent generations.
#'
#' To save time, crossovers are not placed between every two base pairs when
#' \code{segSites} is given or recombination varies along the chromosome. The
#' chromosome is divided into blocks instead, and crossovers happen only at the
#' boundaries between them. A chromosome with uniform recombination has at least
#' 20,000 blocks of equal length. If recombination varies, it has at least
#' 100,000, which are physically shorter where recombination is more frequent.
#' Sites in the same block are never separated by a crossover, so linkage
#' disequilibrium between them is stronger than it would be if crossovers could
#' happen anywhere. With 20,000 blocks this affects sites less than about 5,000
#' base pairs apart on a chromosome of 100 million base pairs. Every site is
#' still simulated, and has a position of its own within its block.
#'
#' Run times grow with the genetic length of the chromosomes and with
#' historical population sizes, and little with the number of founders. The
#' maize presets are the slowest, followed by cotton landraces, potato,
#' chickenBroiler and pig. With 100 inbred lines and four threads, all
#' ten chromosomes took about half a minute with maizeElite and two minutes
#' with maizeLandrace, while the wheat genomes took about a second. The 38
#' chromosomes of chickenBroiler took more than a minute.
#'
#' Results from a seed do not depend on the number of threads. As with
#' \code{\link{runMacs}}, they can differ between platforms, so save the
#' founders if they must be identical across machines.
#'
#' @return an object of \code{\link{MapPop-class}}
#'
#' @references
#' \insertAllCited{}
#'
#' @seealso \code{\link{founderModel}} to describe other populations and
#' \code{\link{founderPreset}} for actual chromosomes
#'
#' @examples
#' # Creates a population of 10 outbred individuals
#' # Their genome consists of 1 chromosome and retains 100 segregating sites
#' model = founderModel(Ne=100, histNe=1000, histGen=50, bp=1e7, genLen=0.1)
#' founderPop = simFounders(nInd=10, segSites=100, model=model, nThreads=1L)
#'
#' \dontrun{
#' # Two heterotic groups of 50 maize inbred lines each, with 10 chromosomes
#' founderPop = simFounders(nInd=100, nChr=10, segSites=1000, inbred=TRUE,
#'                          model="maizeElite")
#'
#' # Hexaploid wheat, with 14 chromosomes from the A and B genomes and 7 from
#' # the D genome
#' founderPop = cChr(simFounders(nInd=100, nChr=14, segSites=1000,
#'                               inbred=TRUE, model="wheatEliteAB"),
#'                   simFounders(nInd=100, nChr=7, segSites=1000,
#'                               inbred=TRUE, model="wheatEliteD"))
#' }
#' @export
simFounders = function(nInd, nChr=NULL, segSites=NULL, inbred=FALSE,
                       model="generic", split=NULL, ploidy=2L, mapWeight=1,
                       nThreads=NULL){
  if(!.isWhole(nInd) || length(nInd)!=1L){
    stop("nInd must be a whole number of at least 1")
  }
  if(!is.null(nChr) && (!.isWhole(nChr) || length(nChr)!=1L)){
    stop("nChr must be NULL or a whole number of at least 1")
  }
  if(!.isWhole(ploidy) || length(ploidy)!=1L){
    stop("ploidy must be a whole number of at least 1")
  }
  if(!is.logical(inbred) || length(inbred)!=1L || is.na(inbred)){
    stop("inbred must be TRUE or FALSE")
  }
  if(!.isFinite(mapWeight) || length(mapWeight)!=1L || mapWeight<0){
    stop("mapWeight must be a single number of zero or more")
  }
  if(is.null(nThreads)){
    nThreads = getNumThreads()
  }else if(!.isWhole(nThreads) || length(nThreads)!=1L){
    stop("nThreads must be NULL or a whole number of at least 1")
  }

  if(is.character(model)){
    model = .getFounderPreset(model, wholeGenome=FALSE)
  }else if(!inherits(model, "founderModel")){
    stop("model must be the name of a preset or the output of founderModel or founderPreset")
  }else{
    model = .checkFounderModel(model)
  }
  modelChr = max(length(model$bp), length(model$genLen),
                 length(model$centromere), length(model$recMap))
  if(!is.null(model$ploidy) && ploidy!=model$ploidy){
    stop("this model needs ploidy=", model$ploidy)
  }
  if(is.null(nChr)){
    nChr = modelChr
  }else if(modelChr>1L && nChr!=modelChr){
    stop("nChr is ", nChr, " but the model describes ", modelChr,
         " chromosomes")
  }

  if(!is.null(segSites) &&
     (!.isWhole(segSites) || !length(segSites)%in%c(1L,nChr))){
    stop("segSites must be NULL or whole numbers of at least 1, as one number or one per chromosome")
  }

  # Haplotypes simulated for each individual, and how often each is copied
  indHap = if(inbred) 1 else ploidy
  nCopies = if(inbred) ploidy else 1
  if(nInd*ploidy>.Machine$integer.max){
    stop("nInd*ploidy is too large")
  }
  if(nInd*indHap<2){
    stop("at least two haplotypes are needed, and with inbred=TRUE each individual has only one. ",
         "Simulate two or more individuals and keep one, for example simFounders(2, inbred=TRUE)[1]")
  }

  if(!is.null(split)){
    if(!.isFinite(split) || length(split)!=1L || split<0){
      stop("split must be a single number of zero or more")
    }
    model$split = split
  }
  nSecond = 0
  if(!is.null(model$split)){
    if(nInd<2){
      stop("a split needs at least two individuals")
    }
    # The populations divide individuals, not haplotypes, so that no
    # individual has haplotypes from both
    nSecond = (nInd%/%2)*indHap
  }

  # One set of chromosome settings can serve several identical chromosomes
  nSets = if(modelChr==1L && length(unique(segSites))<=1L) 1L else nChr
  sets = lapply(seq_len(nSets), function(i){
    pick = function(x) if(length(x)>1L) x[[i]] else x[[1L]]
    .founderBlocks(bp=pick(model$bp), genLen=pick(model$genLen),
                   mutRate=model$mutRate, selfing=model$selfing,
                   recMap=if(!is.null(model$recMap)) pick(model$recMap),
                   centromere=pick(model$centromere),
                   segSites=if(!is.null(segSites)) pick(segSites),
                   mapWeight=mapWeight)
  })
  sets = rep_len(sets, nChr)

  histNe = c(model$Ne, model$histNe)*ploidy/2
  secondNe = if(is.null(model$secondNe)) histNe else model$secondNe*ploidy/2
  histRec = if(is.null(model$histRec)) rep(1,length(histNe)) else model$histRec
  output = simCoalescent(chromosomes=lapply(sets, `[[`, "settings"),
                         nHap=nInd*indHap, nSecond=nSecond, nCopies=nCopies,
                         ploidy=ploidy, epochStart=c(0,model$histGen),
                         epochSize=histNe, epochSecondSize=secondNe,
                         epochRec=histRec,
                         splitTime=if(is.null(model$split)) -1 else model$split,
                         switchTime=1000, nThreads=min(nChr,nThreads))

  nLoci = lengths(output$position)
  if(!is.null(segSites)){
    if(any(nLoci<segSites)){
      i = which(nLoci<segSites)[1L]
      stop("only ", output$nMutations[i], " segregating sites were simulated on chromosome ", i,
           ", and segSites asks for ", rep_len(segSites,nChr)[i],
           ". Reduce segSites, or use segSites=NULL to keep every site")
    }
    # The kept sites were sampled independently of each other, which matches
    # a weighted sample of the sites that mutated only if there are enough of
    # them where the weights are largest
    if(any(segSites*output$maxWeight>output$nMutations)){
      stop("too few segregating sites were simulated where recombination is most frequent. ",
           "Reduce segSites or mapWeight")
    }
  }

  genMap = lapply(seq_len(nChr), function(i){
    x = sets[[i]]$toGenetic(output$position[[i]])
    names(x) = if(nLoci[i]>0L) paste(i, seq_len(nLoci[i]), sep="_") else character()
    x
  })
  names(genMap) = as.character(seq_len(nChr))
  new("MapPop",
      nInd=as.integer(nInd),
      nChr=as.integer(nChr),
      ploidy=as.integer(ploidy),
      nLoci=as.integer(nLoci),
      geno=output$geno,
      genMap=genMap,
      centromere=vapply(sets, `[[`, 0, "centromere"),
      inbred=inbred,
      genLen=vapply(sets, `[[`, 0, "genLen"))
}

#' @title Divide a chromosome into blocks
#'
#' @description
#' Prepares one chromosome for \code{simCoalescent}, which places crossovers only
#' at the boundaries between blocks. See the details of
#' \code{\link{simFounders}}.
#'
#' @param bp physical length in base pairs
#' @param genLen genetic length in Morgans
#' @param mutRate mutation rate per base pair per generation
#' @param selfing selfing rate during the history
#' @param recMap data frame with the relative physical and genetic positions of
#' points along the chromosome, or NULL for uniform recombination
#' @param centromere relative physical position of the centromere, from 0 to 1
#' @param segSites number of sites to keep, or NULL to keep every site
#' @param mapWeight power of the local recombination rate that weights the sites to keep
#'
#' @return a list with
#' \describe{
#'   \item{settings}{the list of settings \code{simCoalescent} takes for a
#'     chromosome, in which lengths and rates are per block}
#'   \item{genLen}{genetic length in Morgans}
#'   \item{centromere}{genetic position of the centromere in Morgans}
#'   \item{toGenetic}{a function that converts positions from
#'     \code{simCoalescent} to Morgans}
#' }
#'
#' @keywords internal
.founderBlocks = function(bp, genLen, mutRate, selfing, recMap, centromere,
                          segSites, mapWeight){
  # Resolving single base pairs is much slower when ancient population sizes
  # are large, and is not needed when few sites are kept. Linkage
  # disequilibrium within a block is stronger than if crossovers could fall
  # between any two base pairs. With 20,000 blocks on a uniform map, or
  # 100,000 with a recombination map, mean r2 was close to that with ten or
  # four times as many at distances over about 5 kb. A map needs more because
  # blocks where recombination is frequent have more of it.
  # At least four blocks per site keep sites from sharing a block too often.
  nBlocks = max(1, min(round(bp), .Machine$integer.max))
  if(!is.null(recMap)){
    nBlocks = min(nBlocks, max(1e5, 4*segSites))
  }else if(!is.null(segSites)){
    nBlocks = min(nBlocks, max(2e4, 4*segSites))
  }
  recRate = genLen*.selfingRec(selfing)
  settings = list(nBlocks=nBlocks, recRate=recRate/nBlocks,
                  mutRate=mutRate*bp/nBlocks,
                  maxSites=if(is.null(segSites)) 0 else segSites,
                  recWeight=numeric(), length=numeric(), siteWeight=numeric())
  if(is.null(recMap)){
    return(list(settings=settings, genLen=genLen, centromere=genLen*centromere,
                toGenetic=function(x) genLen*x))
  }

  # Blocks are evenly spaced on the average of the physical and genetic
  # scales. Even spacing on either alone would leave the other coarse, in the
  # long regions without recombination or in the short ones with most of it.
  # The average is linear between the points of the map, so interpolating
  # between them is exact.
  scale = (recMap$phys+recMap$gen)/2
  edge = approx(scale, recMap$phys, seq(0,1,length.out=nBlocks+1))$y
  edge[c(1L,nBlocks+1L)] = c(0,1)
  toGen = approxfun(recMap$phys, recMap$gen, rule=2)
  # Crossovers fall on block boundaries, so each boundary takes the
  # recombination between the middles of the blocks on either side. The sums
  # are rounded rather than the single values, because the errors would add up
  # over millions of blocks.
  middle = (edge[-1L]+edge[-length(edge)])/2
  recWeight = round(toGen(middle)*1e9)
  settings$recWeight = c(recWeight, recWeight[nBlocks])-recWeight[1L]
  settings$recRate = recRate/1e9
  settings$length = edge*nBlocks
  if(mapWeight>0 && !is.null(segSites)){
    width = diff(edge)
    # Relative to the highest rate, so that a large power cannot overflow
    rate = diff(toGen(edge))/width
    weight = (rate/max(rate))^mapWeight
    settings$siteWeight = cumsum(c(0, weight*width))
  }
  list(settings=settings, genLen=genLen, centromere=genLen*toGen(centromere),
       toGenetic=function(x){
         genLen*toGen(approx(seq(0,1,length.out=nBlocks+1), edge, x)$y)
       })
}

#' @title Check a founder model
#'
#' @description
#' Repeats the checks of \code{\link{founderModel}}, because a user can change
#' the elements of a model after it was made. It also checks the elements that only
#' presets have, which \code{\link{founderPreset}} describes.
#'
#' @param model a list of class \code{founderModel}
#'
#' @return the model, or an error if any of its elements is not valid
#'
#' @keywords internal
.checkFounderModel = function(model){
  fields = names(formals(founderModel))
  # A misspelled element would otherwise be ignored
  unknown = setdiff(names(model), c(fields,"histRec","secondNe","split","ploidy"))
  if(length(unknown)>0L){
    stop("the model has unknown elements: ", paste(unknown, collapse=", "))
  }
  output = do.call(founderModel, unclass(model)[intersect(fields, names(model))])
  nPeriods = length(output$histNe)+1L
  for(i in c("histRec","secondNe")){
    x = model[[i]]
    if(!is.null(x) && (!.isFinite(x) || length(x)!=nPeriods || any(x<0) ||
                       (i=="secondNe" && any(x==0)))){
      stop("the model's ", i, " must have a positive number for Ne and for each value of histNe")
    }
    output[[i]] = x
  }
  if(!is.null(model$split) && (!.isFinite(model$split) ||
                               length(model$split)!=1L || model$split<0)){
    stop("the model's split must be a single number of zero or more")
  }
  output$split = model$split
  output$ploidy = model$ploidy
  output
}
