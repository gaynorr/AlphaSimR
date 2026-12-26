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
#' the physical and genetic positions of points along the chromosome as shares
#' of its length. Both must rise from 0 to 1. A list of data frames gives each
#' chromosome a map of its own.
#' @param centromere physical position of the centromere as a share of the
#' chromosome's length
#'
#' @details
#' The arguments \code{bp}, \code{genLen} and \code{centromere} take either
#' one value or one for each chromosome. Together with \code{recMap} they set
#' the number of chromosomes the model describes, which is the number
#' \code{\link{simFounders}} simulates by default.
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
      stop("recMap must be a data frame with columns phys and gen that both rise from 0 to 1, or a list of them")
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

#' @title Preset model with actual chromosomes
#'
#' @description
#' Returns one of the preset models of \code{\link{simFounders}} with the
#' actual chromosomes of the species, rather than copies of an average one.
#'
#' @param name name of a preset, as listed in the details of
#' \code{\link{simFounders}}
#'
#' @details
#' The maize and wheat presets describe every chromosome of the genome, each
#' with its own physical length and centromere. Genetic lengths are in
#' proportion to the physical lengths, so all chromosomes have the same average
#' recombination rate. The GENERIC and CATTLE presets have no table of
#' chromosomes and still describe one.
#'
#' Chromosomes of different lengths usually call for different numbers of
#' sites. A single value of \code{segSites} puts as many on the shortest
#' chromosome as on the longest, so sites, and the QTL and markers sampled from
#' them, are denser on the short ones. The examples show how to divide a total
#' in proportion to length. The numbers of QTL and SNP per chromosome in
#' \code{\link{SimParam}} can be divided in the same way.
#'
#' The model can be changed before it is used, by assigning to the elements
#' that are named after the arguments of \code{\link{founderModel}}. Presets
#' for elite germplasm have further elements. \code{histRec} is the
#' recombination in each period of the history, relative to the rate that
#' \code{selfing} leaves. \code{split} is the time at which the population split
#' in two, and \code{secondNe} gives the sizes of the second population in each
#' period. \code{histRec} and \code{secondNe} need one value for \code{Ne} and
#' one for each value of \code{histNe}.
#'
#' @return a list of class \code{founderModel}
#'
#' @seealso \code{\link{simFounders}}, \code{\link{founderModel}}
#'
#' @examples
#' model = founderPreset("maizeElite")
#' model$genLen
#'
#' # Divide 10,000 segregating sites in proportion to length
#' nSites = round(10000*model$genLen/sum(model$genLen))
#'
#' \dontrun{
#' founderPop = simFounders(nInd=100, segSites=nSites, inbred=TRUE,
#'                          model=model)
#' }
#'
#' @export
founderPreset = function(name){
  .getFounderPreset(name, wholeGenome=TRUE)
}

.isFinite = function(x){
  is.numeric(x) && length(x)>0L && all(is.finite(x))
}

# Share of recombination that is left with a given selfing rate. It is one
# minus the inbreeding coefficient s/(2-s) that the rate leads to.
.selfingRec = function(selfing){
  2*(1-selfing)/(2-selfing)
}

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
#' them evenly over base pairs. See details.
#' @param nThreads if OpenMP is available, this will allow for simulating
#' chromosomes in parallel. If the value is NULL, the number of threads is
#' automatically detected.
#'
#' @details
#' The presets below are available as the \code{model}. Their names are not
#' case sensitive. Each describes one chromosome of average length for the
#' species, and \code{nChr} sets how many of them to simulate. Use
#' \code{\link{founderPreset}} to simulate the actual chromosomes of maize or
#' wheat, with their different lengths and centromeres.
#'
#' \describe{
#'   \item{GENERIC}{The same model as in \code{\link{runMacs}}, for when no
#'     particular species is wanted.}
#'   \item{CATTLE}{The same model as in \code{\link{runMacs}}, from
#'     \insertCite{macleod2013Inferring;textual}{AlphaSimR}.}
#'   \item{maizeLandrace}{A domestication bottleneck followed by exponential
#'     growth, as estimated by
#'     \insertCite{beissinger2016Recent;textual}{AlphaSimR}.}
#'   \item{maizeElite}{The landraces followed by breeding of inbred lines, with
#'     a shared phase of three cycles and then two heterotic groups bred apart
#'     for six. The first group resembles Stiff Stalk and the second non-Stiff
#'     Stalk, in that they lose 27 and 7 percent of their diversity while apart
#'     \insertCite{vanheerwaarden2012Historical}{AlphaSimR}.}
#'   \item{wheatLandraceAB, wheatLandraceD}{Bread wheat landraces. The A and B
#'     genomes descend from domesticated emmer, with the effective sizes of
#'     \insertCite{thuillet2005Estimation;textual}{AlphaSimR}. The D genome
#'     passes through a severe bottleneck when bread wheat formed, chosen to
#'     give its present low diversity.}
#'   \item{wheatEliteAB, wheatEliteD}{The landraces followed by ten breeding
#'     cycles of inbred lines, which lose 29 percent of their diversity, as in
#'     cultivars from the United States
#'     \insertCite{niu2023Whole}{AlphaSimR}.}
#' }
#'
#' The maize and wheat presets are approximations that combine published
#' estimates with assumptions, among them the number of breeding cycles.
#' Recombination in them is concentrated toward the ends of the chromosomes,
#' following \insertCite{saintenac2009Detailed;textual}{AlphaSimR} in wheat and
#' \insertCite{rodgersmelnick2015Recombination;textual}{AlphaSimR} in maize,
#' where the exact shares are assumed. Centromere positions are from
#' \insertCite{schneider2016Inbreeding;textual}{AlphaSimR} and
#' \insertCite{zhao2023Centromere;textual}{AlphaSimR}, and are used by
#' \code{\link{founderPreset}}. The average chromosome has its centromere in
#' the middle. The A and B genomes of the wheat landraces are about 13 percent
#' more diverse than \insertCite{cheng2019Frequent;textual}{AlphaSimR} found.
#' These presets differ
#' from the WHEAT and MAIZE models of \code{\link{runMacs}}, which do not
#' represent those species well and are not available here.
#'
#' The subgenomes of wheat have different histories, so a whole genome takes
#' two calls, joined with \code{\link{cChr}}. See the examples.
#'
#' Breeding cycles take the place of generations in the recent history of the
#' elite presets. These are the last nine units of time in maizeElite and the
#' last ten in the wheat presets, and earlier ones are generations. The split
#' in maizeElite is six cycles ago. Another value of \code{split} moves it, and
#' the two groups keep their own sizes for the last six cycles.
#'
#' Traits and SNP chips can only use the sites that are kept. With
#' \code{mapWeight=0} in a species such as wheat, most kept sites lie in the
#' large regions around the centromeres that hardly recombine, so most of the
#' QTL and markers do too. The default spreads them over the genetic map
#' instead. It changes neither the simulated history nor how many sites
#' mutate, only which of them are kept.
#'
#' The last 1,000 generations are simulated with the exact coalescent
#' \insertCite{hudson1983Properties,kelleher2016Efficient}{AlphaSimR} and
#' earlier ones with the approximation SMC'
#' \insertCite{marjoram2006Fast}{AlphaSimR}, an approach described by
#' \insertCite{nelson2020Accounting;textual}{AlphaSimR}. When \code{segSites}
#' is given, or recombination varies along the chromosome, crossovers happen
#' only at the boundaries of blocks. A chromosome with uniform recombination
#' has at least 20,000 blocks of equal length. If recombination varies, it has
#' at least 100,000, which are physically shorter where recombination is more
#' frequent. Linkage
#' disequilibrium is too strong between sites closer together than a block,
#' which is about 5,000 base pairs on a chromosome of 100 million base pairs.
#'
#' Run times grow with the genetic length of the chromosomes and with
#' historical population sizes, and little with the number of founders. The
#' maize presets are the slowest. With 100 inbred lines and four threads, all
#' ten chromosomes took about half a minute with maizeElite and two minutes
#' with maizeLandrace, while the wheat genomes took about a second.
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
                       model="GENERIC", split=NULL, ploidy=2L, mapWeight=1,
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
    stop("at least two haplotypes are needed, and with inbred=TRUE each individual is only one. ",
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
    maxWeight = vapply(sets, `[[`, 0, "maxWeight")
    if(any(segSites*maxWeight>output$nMutations)){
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

# Divides a chromosome into blocks for simCoalescent.
#
# Returns a list with the settings simCoalescent takes, the chromosome's
# genetic length and centromere in Morgans, a function that converts positions
# in blocks to Morgans, and how much more likely than average the most
# weighted block is to have a site that is kept.
.founderBlocks = function(bp, genLen, mutRate, selfing, recMap, centromere,
                          segSites, mapWeight){
  # Resolving single base pairs is much slower when ancient population sizes
  # are large, and is not needed when few sites are kept. Linkage
  # disequilibrium is too strong within a block. With 20,000 blocks on a
  # uniform map, or 100,000 with a recombination map, mean r2 was close to
  # that with ten or four times as many at distances over about 5 kb. A map
  # needs more because blocks where recombination is frequent have more of it.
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
                toGenetic=function(x) genLen*x, maxWeight=1))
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
  maxWeight = 1
  if(mapWeight>0 && !is.null(segSites)){
    width = diff(edge)
    # Relative to the highest rate, so that a large power cannot overflow
    rate = diff(toGen(edge))/width
    weight = (rate/max(rate))^mapWeight
    settings$siteWeight = cumsum(c(0, weight*width))
    maxWeight = 1/sum(weight*width)
  }
  list(settings=settings, genLen=genLen, centromere=genLen*toGen(centromere),
       toGenetic=function(x){
         genLen*toGen(approx(seq(0,1,length.out=nBlocks+1), edge, x)$y)
       },
       maxWeight=maxWeight)
}

# Finds a preset by name and returns it as a founderModel. With wholeGenome,
# presets that have a table of chromosomes describe all of them, and otherwise
# one average chromosome.
.getFounderPreset = function(name, wholeGenome){
  presets = .founderPresets
  i = NA_integer_
  if(length(name)==1L && !is.na(name)){
    # Someone used to runMacs will try these, and the presets that replace
    # them are different enough that they should choose them knowingly
    if(toupper(name)=="WHEAT"){
      stop("there is no model called ", name, ". Use \"wheatEliteAB\" and \"wheatEliteD\" for elite wheat, ",
           "or runMacs(species=\"WHEAT\") for the older model")
    }
    if(toupper(name)=="MAIZE"){
      stop("there is no model called ", name, ". Use \"maizeElite\" for elite maize, ",
           "or runMacs(species=\"MAIZE\") for the older model")
    }
    i = match(tolower(name), tolower(names(presets)))
  }
  if(is.na(i)){
    stop("unknown model, the presets are ", paste(names(presets), collapse=", "))
  }
  model = presets[[i]]
  zones = model$zones
  chromosomes = model$chromosomes
  model$zones = NULL
  model$chromosomes = NULL
  if(wholeGenome && !is.null(chromosomes)){
    # Every chromosome has the genome's average of Morgans per base pair
    model$genLen = model$genLen*chromosomes$bp/model$bp
    model$bp = chromosomes$bp
    model$centromere = chromosomes$centromere
  }
  if(!is.null(zones)){
    model$recMap = lapply(model$centromere, function(x){
      do.call(.zoneMap, c(as.list(zones), centromere=x))
    })
  }
  model
}

# Checks a model that may have been changed since it was made
.checkFounderModel = function(model){
  fields = names(formals(founderModel))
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
  output
}

# Makes a recombination map with an outer and a middle zone on each arm, and a
# central zone around the centromere where recombination is rare. The
# arguments are the shares of the physical and genetic lengths that the two
# outer zones and the central zone have. The zones of an arm are as long as
# the arm is, so the rate within each zone is the same on both.
.zoneMap = function(outerPhys, centralPhys, outerGen, centralGen, centromere){
  zones = function(outer, central){
    arm = c(outer, 1-outer-central)
    c(arm*centromere, central, rev(arm)*(1-centromere))
  }
  phys = zones(outerPhys, centralPhys)
  gen = zones(outerGen, centralGen)
  # An arm has no zones when the centromere is at the end
  hasLength = phys>0
  output = data.frame(phys=cumsum(c(0,phys[hasLength])),
                      gen=cumsum(c(0,gen[hasLength])))
  # Rounding can leave the last sums just off one
  output[nrow(output),] = 1
  output
}

# Adds breeding of inbred lines to the front of a history. Time in it is
# counted in breeding cycles. Each cycle begins with a cross between inbred
# lines, and selfing back to homozygosity recombines at about twice the rate
# of a single meiosis. The size is the one that loses the given share of
# diversity over the cycles. The history before it keeps its own
# recombination, which selfing reduces.
.addBreeding = function(model, cycles, loss){
  histRec = model$histRec
  if(is.null(histRec)){
    histRec = rep(1, length(model$histNe)+1L)
  }
  model$histRec = c(2/.selfingRec(model$selfing), histRec)
  model$histNe = c(model$Ne, model$histNe)
  model$histGen = c(cycles, model$histGen)
  model$Ne = -cycles/(2*log(1-loss))
  model
}

# The preset models of simFounders, which are made when the package is
# installed. Besides the fields of a founderModel they can have
#  split and secondNe, the time of a split and the sizes of the second
#   population, for each period of the history
#  histRec, recombination in each period relative to the rate selfing leaves
#  zones, the first four arguments of .zoneMap
#  chromosomes, the length and centromere of every chromosome
# The bp of a preset with a table of chromosomes is their average length.
.founderPresets = local({
  presets = list()

  presets$GENERIC = founderModel(
    Ne=100,
    histNe=c(500, 1500, 6000, 12000, 100000),
    histGen=c(100, 1000, 10000, 100000, 1000000))

  # MacLeod et al. (2013), as in runMacs
  presets$CATTLE = founderModel(
    Ne=90,
    histNe=c(120, 250, 350, 1000, 1500, 2000, 2500, 3500, 7000, 10000, 17000,
             62000),
    histGen=c(3, 6, 12, 18, 24, 154, 454, 654, 1754, 2354, 3354, 33154),
    bp=round(2.8e9/30), genLen=9.26e-9*round(2.8e9/30), mutRate=9.4e-9)

  # Maize. Beissinger et al. (2016) estimated an ancestral size of 123,000
  # that fell to 5 percent of that at domestication, 15,000 generations ago,
  # and then grew exponentially to 370,000. Growth is in steps of 250
  # generations, each with the size at its middle.
  step = 250
  middle = seq(0, 15000-step, by=step)+step/2
  size = 370000*exp(-log(370000/6150)*middle/15000)
  maize = founderModel(Ne=size[1L], histNe=c(size[-1L],123000),
                       histGen=seq(step, 15000, by=step),
                       genLen=2, mutRate=3e-8)
  # Recombination is suppressed over about the middle half of a chromosome
  # and most frequent near its ends (Rodgers-Melnick et al. 2015). The shares
  # of crossovers are assumed.
  maize$zones = c(0.3, 0.5, 0.6, 0.05)
  # Lengths of the B73 reference and the centers of its functional centromeres
  # in megabases (Schneider et al. 2016, Table S2), on RefGen_v2 for
  # chromosomes 1 to 9 and RefGen_v3 for chromosome 10
  maizeBp = c(301354135, 237068873, 232140174, 241473504, 217872852,
              169174353, 176764762, 175793759, 156750706, 149627545)
  maizeCentromere = c(134.95, 93.75, 86.15, 105.55, 102.9, 49.95, 55.3, 50.1,
                      52.05, 50.95)
  maize$chromosomes = data.frame(bp=maizeBp,
                                 centromere=1e6*maizeCentromere/maizeBp)
  maize$bp = round(mean(maizeBp))
  presets$maizeLandrace = maize

  # Breeding starts with three cycles in a shared pool, which lose 5 percent
  # of diversity. Both numbers are assumed. The heterotic groups are then bred
  # apart for six cycles, from the late 1950s to the 1990s, and lose as much as
  # van Heerwaarden et al. (2012) found in Stiff Stalk and non-Stiff Stalk.
  # The size of the shared phase is the one that loses 5 percent over three
  # cycles, but its start is counted from the present.
  maize = .addBreeding(maize, cycles=9, loss=1-0.95^(9/3))
  maize = .addBreeding(maize, cycles=6, loss=0.27)
  maize$split = 6
  maize$secondNe = c(-6/(2*log(1-0.07)), maize$histNe)
  presets$maizeElite = maize

  # Wheat, with one generation a year, and selfing at the rate that gives an
  # inbreeding coefficient of 0.98. The ancestral size gives the diversity
  # of wild emmer, 0.00308 (Cheng et al. 2019), at the mutation rate used here.
  # The sizes of domesticated emmer and of landraces are from Thuillet et al.
  # (2005). They leave the A and B genomes of landraces with a diversity of
  # 0.00152, while Cheng et al. found 0.00126 in A and 0.00143 in B.
  mutRate = 6.5e-9
  wildNe = round(0.00308/(4*mutRate))
  selfing = 2*0.98/(1+0.98)
  wheatAB = founderModel(Ne=6000, histNe=c(12000,wildNe),
                         histGen=c(8400,10000), genLen=1.5,
                         mutRate=mutRate, selfing=selfing)
  # Bread wheat formed from few plants. A size of 19.788 for 100 generations
  # leaves the D genome with a diversity of 0.000201, the value for common
  # wheat in Niu et al. (2023).
  wheatD = founderModel(Ne=6000, histNe=c(19.788,wildNe),
                        histGen=c(8400,8500), genLen=1.5,
                        mutRate=mutRate, selfing=selfing)
  # On chromosome 3B, 90 percent of crossovers are in the outer 40 percent and
  # 0.4 percent in the middle 27 percent (Saintenac et al. 2009)
  wheatAB$zones = c(0.4, 0.27, 0.9, 0.004)
  wheatD$zones = wheatAB$zones
  # Lengths of the Chinese Spring reference, IWGSC RefSeq v1.0, and its
  # centromeres in megabases (Zhao et al. 2023, Supplemental Table 8). The
  # rows are the homoeologous groups and the columns the A, B and D genomes.
  wheatBp = matrix(c(594102056, 689851870, 495453186,
                     780798557, 801256715, 651852609,
                     750843639, 830829764, 615552423,
                     744588157, 673617499, 509857067,
                     709773743, 713149757, 566080677,
                     618079260, 720988478, 473592718,
                     736706236, 750620385, 638686055),
                   ncol=3L, byrow=TRUE)
  wheatCentromere = matrix(c(213.05, 241.1, 170.3,
                             340.75, 349.25, 268.2,
                             318.7, 346.4, 240.25,
                             268.15, 318.95, 185.55,
                             253.45, 201.5, 187,
                             286.05, 325.25, 214.95,
                             362.1, 309.55, 339.2),
                           ncol=3L, byrow=TRUE)
  wheatShare = 1e6*wheatCentromere/wheatBp
  # In the order 1A, 1B, 2A, 2B and so on
  wheatAB$chromosomes = data.frame(bp=c(t(wheatBp[,1:2])),
                                   centromere=c(t(wheatShare[,1:2])))
  wheatD$chromosomes = data.frame(bp=wheatBp[,3L], centromere=wheatShare[,3L])
  wheatAB$bp = round(mean(wheatBp[,1:2]))
  wheatD$bp = round(mean(wheatBp[,3L]))
  presets$wheatLandraceAB = wheatAB
  presets$wheatLandraceD = wheatD

  # About a century of breeding, assumed to be ten cycles. Cultivars from the
  # United States have 29.1 percent less diversity than landraces (Niu et al.
  # 2023).
  presets$wheatEliteAB = .addBreeding(wheatAB, cycles=10, loss=0.291)
  presets$wheatEliteD = .addBreeding(wheatD, cycles=10, loss=0.291)
  presets
})
