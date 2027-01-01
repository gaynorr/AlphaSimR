#' @title Preset demographic models of species
#'
#' @description
#' Returns one of the preset models of \code{\link{simFounders}} with the
#' actual chromosomes of the species, rather than copies of an average one.
#' This page also describes the presets and where they come from.
#'
#' @param name name of a preset, which is not case sensitive
#'
#' @details
#' A preset given to \code{\link{simFounders}} by name describes one
#' chromosome with the average length for the species. \code{founderPreset}
#' returns the same history with every chromosome of the genome, each with its
#' own length and centromere. For cattle, sheep and chicken these are the
#' autosomes. The generic model has no chromosomes of its own and stays the same.
#'
#' \describe{
#'   \item{generic}{The same model as GENERIC in \code{\link{runMacs}}, for when
#'     no particular species is wanted.}
#'   \item{cattle}{The history and mutation rate that
#'     \insertCite{macleod2013Inferring;textual}{AlphaSimR} estimated in
#'     Holsteins, as in CATTLE of \code{\link{runMacs}}. The chromosomes differ
#'     from that model: their lengths are those of the genome assembly, and their
#'     recombination follows
#'     \insertCite{brekke2023Variation;textual}{AlphaSimR}.}
#'   \item{maizeLandrace}{A domestication bottleneck followed by exponential
#'     growth, as estimated by
#'     \insertCite{beissinger2016Recent;textual}{AlphaSimR}. It gives a higher
#'     diversity than they observed, see below.}
#'   \item{maizeElite}{The landraces followed by breeding of inbred lines, with
#'     a shared phase of three cycles and then two heterotic groups bred apart
#'     for six. The first group resembles Stiff Stalk and the second non-Stiff
#'     Stalk, in that they lose 27 and 7 percent of the diversity they had when
#'     they were separated
#'     \insertCite{vanheerwaarden2012Historical}{AlphaSimR}.}
#'   \item{wheatLandraceAB, wheatLandraceD}{Bread wheat landraces. The A and B
#'     genomes descend from domesticated emmer, with the effective sizes that
#'     \insertCite{thuillet2005Estimation;textual}{AlphaSimR} estimated in durum
#'     wheat and its ancestors. The D genome descends from \emph{Aegilops
#'     tauschii}, with the diversity found by
#'     \insertCite{cheng2019Frequent;textual}{AlphaSimR}, and passes through a
#'     severe bottleneck when bread wheat formed, chosen to give its present low
#'     diversity.}
#'   \item{wheatEliteAB, wheatEliteD}{The landraces followed by ten breeding
#'     cycles of inbred lines, which end with 29 percent less diversity than the
#'     landraces, as in cultivars from the United States
#'     \insertCite{niu2023Whole}{AlphaSimR}.}
#'   \item{soybeanLandrace, soybeanElite}{The history and diversity are from
#'     \insertCite{kim2021Patterns;textual}{AlphaSimR}. Elite soybean goes
#'     through eight breeding cycles and ends with 28 percent less diversity than
#'     the landraces, as in North American cultivars
#'     \insertCite{hyten2006Impacts,wen2015Genomic}{AlphaSimR}. This
#'     is a simplification, because most of the loss is thought to come from the
#'     few landraces that were introduced to North America. Panels of cultivars
#'     from around the world have lost less.}
#'   \item{riceIndica, riceJaponica}{Domestication as described by
#'     \insertCite{gutaker2020Genomic;textual}{AlphaSimR}, with the diversity
#'     that \insertCite{wang2018Genomic;textual}{AlphaSimR} found within groups of
#'     cultivated rice and \insertCite{tao2026Pan;textual}{AlphaSimR} in its wild
#'     ancestor, and the genetic lengths of
#'     \insertCite{fragoso2017Genetic;textual}{AlphaSimR}. Japonica is tropical
#'     japonica.}
#'   \item{barleyLandrace, barleyElite}{Domestication as described by
#'     \insertCite{guo2025Haplotype;textual}{AlphaSimR}, with the diversity
#'     found by \insertCite{morrell2007Genetic;textual}{AlphaSimR} and
#'     \insertCite{russell2016Exome;textual}{AlphaSimR}. Elite barley goes
#'     through ten breeding cycles and ends with 4 percent less diversity than
#'     the landraces. This loss was chosen to make linkage disequilibrium about
#'     1.2 times as extensive as in the landraces, as
#'     \insertCite{chen2022Evolutionary;textual}{AlphaSimR} found in the exomes
#'     of 815 accessions. It describes cultivars as a whole, and a single
#'     breeding program is likely to have lost more.
#'     \insertCite{morrell2014Resequencing;textual}{AlphaSimR} found a loss of 27
#'     percent, but at only 7 loci.}
#'   \item{oat}{Hexaploid oat with the diversity found by
#'     \insertCite{nan2023Genome;textual}{AlphaSimR} and the linkage
#'     disequilibrium found by
#'     \insertCite{peng2022Reference;textual}{AlphaSimR}. The three subgenomes
#'     share one history, so 21 chromosomes make a whole genome.}
#'   \item{rapeseedA, rapeseedC}{Oilseed rape, one preset for each subgenome. The
#'     diversity is the one \insertCite{wang2023Interploidy;textual}{AlphaSimR}
#'     found across the species. The shape of the history is from
#'     \insertCite{lu2019Whole;textual}{AlphaSimR} and has a bottleneck when the
#'     species formed. The genetic lengths are those of
#'     \insertCite{cai2014Complex;textual}{AlphaSimR}.}
#'   \item{cottonLandraceA, cottonLandraceD, cottonEliteA, cottonEliteD}{Upland
#'     cotton, with the diversity and the date of domestication from
#'     \insertCite{ning2026Genomic;textual}{AlphaSimR} and the genetic lengths of
#'     \insertCite{yu2012High;textual}{AlphaSimR}. The subgenomes share a
#'     history but have chromosomes of different sizes. Elite cotton has 65
#'     percent less diversity than the landraces, as in cultivars from the United
#'     States and other countries \insertCite{li2021Cotton}{AlphaSimR}. It is
#'     lost in a bottleneck 450 to 1,700 years ago and in 150 years of breeding,
#'     with the times read from the history estimated by
#'     \insertCite{xu2026Genomic;textual}{AlphaSimR}.}
#'   \item{potato}{Cultivated tetraploid potato, which needs
#'     \code{ploidy=4}, with the diversity found by
#'     \insertCite{sun2025Phased;textual}{AlphaSimR} in ten European cultivars,
#'     the linkage disequilibrium found by
#'     \insertCite{vos2017Evaluation;textual}{AlphaSimR}
#'     and the genetic lengths of
#'     \insertCite{marand2017Meiotic;textual}{AlphaSimR}.}
#'   \item{pig}{A commercial line of European origin, with the history of
#'     \insertCite{groenen2012Analyses;textual}{AlphaSimR}, a diversity of
#'     0.0022 from \insertCite{noskova2021Characterization;textual}{AlphaSimR}
#'     and the genetic lengths of \insertCite{tortereau2012High;textual}{AlphaSimR}.}
#'   \item{sheep}{A European breed, with the linkage disequilibrium found by
#'     \insertCite{li2020Whole;textual}{AlphaSimR} and the recombination of
#'     \insertCite{johnston2020Variants;textual}{AlphaSimR}. The diversity of
#'     0.002 is within the range that
#'     \insertCite{lv2022Whole;textual}{AlphaSimR} found in breeds.}
#'   \item{chickenBroiler, chickenLayer}{Closed commercial lines with effective
#'     sizes of 100 and 30, chosen from the ranges in
#'     \insertCite{andreescu2007Linkage;textual}{AlphaSimR} and
#'     \insertCite{abasht2009Extent;textual}{AlphaSimR}. The diversity of
#'     broilers is that within lines in
#'     \insertCite{qanbari2019Genetics;textual}{AlphaSimR}, and that of layers is
#'     within the range they found. Recombination is from
#'     \insertCite{elferink2010Regional;textual}{AlphaSimR}.}
#' }
#'
#' Apart from generic and cattle, the presets are approximations that combine
#' published estimates with assumptions. They are plausible examples rather
#' than models fitted to data. In most of the species, one ancient size was
#' set to give a published diversity and one recent size was tuned by hand to
#' published linkage disequilibrium. Depths of bottlenecks and numbers of
#' breeding cycles are often assumed. Some presets miss a published value:
#' \itemize{
#'   \item Diversity in maizeLandrace is about 1.7 times what
#'     \insertCite{beissinger2016Recent;textual}{AlphaSimR} observed away from
#'     genes, 0.0119 against 0.0069, because the history they estimated is used
#'     unchanged. The diversity of maizeElite is too high as a result.
#'   \item Diversity in cattle is about 0.0009, against 0.0015 in Holsteins
#'     \insertCite{neumann2023Genomic}{AlphaSimR}, because the published history
#'     is used unchanged.
#'   \item The A and B genomes of the wheat landraces are about 13 percent more
#'     diverse than \insertCite{cheng2019Frequent;textual}{AlphaSimR} found.
#'   \item Linkage disequilibrium in the A and B genomes of the wheat landraces
#'     extends a little under half as far as published.
#'   \item Linkage disequilibrium in maizeElite extends too far.
#'   \item Linkage disequilibrium in soybeanLandrace falls to half within about
#'     50 kb in the chromosome arms and 330 kb around the centromeres, against 75
#'     and 900 kb in the landraces of
#'     \insertCite{song2015Fingerprinting;textual}{AlphaSimR}.
#'   \item Linkage disequilibrium in barleyLandrace extends more than twice as
#'     far as in wild barley, where 1.25 times was published.
#'   \item Linkage disequilibrium falls to half within about 260 kb in
#'     cottonEliteA and 170 kb in cottonEliteD, against 288 to 320 kb across the
#'     genome in the cultivars of
#'     \insertCite{li2021Genomic;textual}{AlphaSimR}.
#'   \item Linkage disequilibrium in rapeseedA falls to 0.1 within about 2 Mb,
#'     against 0.04 to 1.2 Mb in the panels of
#'     \insertCite{zhou2017Genome;textual}{AlphaSimR} and
#'     \insertCite{xu2016Genome;textual}{AlphaSimR}. In rapeseedC it takes about
#'     5 Mb, between the 1.5 and 7.8 Mb of the same panels.
#'   \item Linkage disequilibrium in oat is the same in all three subgenomes. In
#'     breeding lines from the southern United States it extends about five times
#'     as far in the C subgenome as in the other two
#'     \insertCite{acharya2026GWAS}{AlphaSimR}.
#' }
#' Some published values are themselves uncertain. The loss of diversity in elite
#' wheat is that of cultivars from the United States and may be smaller
#' elsewhere. Published diversities of rice differ widely.
#' \insertCite{huang2012Map;textual}{AlphaSimR} found a third to half as much as
#' the presets have, but sequenced each cultivated accession only about once. The
#' diversity of oat was measured in 22 hulled accessions.
#' \insertCite{liu2025Reference;textual}{AlphaSimR} found 0.0008 instead of 0.001
#' in a larger sample, but sequenced it less deeply. The diversity lost in the
#' domestication of oat is not known. Published diversities of rapeseed differ
#' threefold. The lowest are those of
#' \insertCite{lu2019Whole;textual}{AlphaSimR}, who left out variants with a
#' frequency below 5 percent. The diversity of potato comes from ten chosen
#' cultivars and counts small insertions and deletions as well as SNPs, and other
#' studies found less.
#'
#' Published linkage disequilibrium was measured in different ways, such as the
#' distance at which it falls to half of its maximum or to a fixed value, so
#' agreement with it is approximate.
#'
#' The diversity of potato comes partly from crosses with wild species. Gene
#' flow is not simulated, so a large ancient population stands in for it. Gene
#' flow is also left out of the other presets. Apart from the split in
#' maizeElite, each preset is a single population, without groups such as winter
#' and spring types. The presets for rice, oat and rapeseed do not
#' represent modern breeding lines.
#'
#' Mutation rates are from the sources of the history or diversity in maize,
#' soybean, barley, oat and rapeseed, and otherwise from
#' \insertCite{zhao2022Population;textual}{AlphaSimR} for wheat,
#' \insertCite{gaut1996Substitution;textual}{AlphaSimR} for rice,
#' \insertCite{delatorre2017Contrasting;textual}{AlphaSimR} for cotton,
#' \insertCite{rochus2025Estimating;textual}{AlphaSimR} for pig,
#' \insertCite{bergeron2023Evolution;textual}{AlphaSimR} for sheep, which is
#' the rate of goat, and
#' \insertCite{lopezcortegano2026Rate;textual}{AlphaSimR} for chicken. The
#' rates of pig, goat and chicken were measured in families. The rate for potato
#' is assumed, and those of the other crops mostly come from the divergence of
#' species, sometimes of related ones. Ancient population sizes were fitted to
#' diversity given these rates, so they should not be read as estimates.
#'
#' Every chromosome has a genetic length measured in the species, except for 11
#' small ones in chicken that are given 55 centimorgans. Chromosomes 1D and 4D of
#' wheat are probably too short, because their maps have few markers and leave out
#' about 27 and 36 Mb at one end. The sources not named
#' above are \insertCite{bauer2013Intraspecific;textual}{AlphaSimR}
#' for maize, \insertCite{shaltoukirizi2026Mapping;textual}{AlphaSimR} for
#' wheat, \insertCite{song2016Construction;textual}{AlphaSimR} for soybean,
#' \insertCite{munoz2011Improved;textual}{AlphaSimR} for barley and
#' \insertCite{wang2023Population;textual}{AlphaSimR} for oat.
#'
#' Recombination varies along the chromosomes, except in generic, where it is
#' uniform. Each chromosome has two outer zones, a central zone and the parts
#' between them, with a constant rate in each. This gives the average shape for
#' the species and not the peaks and valleys of a particular chromosome. How much
#' recombination the zones have comes from data in each species:
#' \itemize{
#'   \item In maize, wheat, soybean, rice, barley, oat, rapeseed, cotton and
#'     potato, the zones were fitted to where crossovers happened in the mapping
#'     populations of
#'     \insertCite{bauer2013Intraspecific;textual}{AlphaSimR},
#'     \insertCite{shaltoukirizi2026Mapping;textual}{AlphaSimR},
#'     \insertCite{song2016Construction;textual}{AlphaSimR},
#'     \insertCite{yu2011Gains;textual}{AlphaSimR},
#'     \insertCite{casale2022Genomic;textual}{AlphaSimR},
#'     \insertCite{tinker2022Genome;textual}{AlphaSimR},
#'     \insertCite{yan2023Dissecting;textual}{AlphaSimR},
#'     \insertCite{shen2017Genome;textual}{AlphaSimR} and
#'     \insertCite{jiang2023Genomic;textual}{AlphaSimR}. For barley, cotton and
#'     potato they were read from a figure.
#'   \item In cattle, pig, sheep and chromosomes 1 to 9 of chicken, the zones were
#'     fitted to the average of the published maps named above. Recombination is
#'     somewhat more frequent toward both ends than in the middle, wherever the
#'     centromere is. It is uniform on the smaller chromosomes of chicken.
#' }
#'
#' The genetic lengths of livestock are averages of the two sexes. To give the
#' sexes different rates, use \code{setRecombRatio} in \code{\link{SimParam}}.
#'
#' Lengths and centromeres of the actual chromosomes are from genome
#' assemblies. These are ARS-UCD1.2 for cattle, Sscrofa11.1 for pig,
#' Oar_rambouillet_v1.0 for sheep, RefGen_v2 of B73 for maize, except
#' RefGen_v3 for chromosome 10, RefSeq v1.0 of Chinese Spring for wheat, release 7
#' of Nipponbare for rice, MorexV3 for barley, OT3098 v2 for oat, ZS11 for
#' rapeseed, TM-1 for cotton, DM v6.1 for potato, and those of Williams 82 and
#' chicken in the references
#' \insertCite{schneider2016Inbreeding,zhao2023Centromere,garg2023Near,navratilova2022Prospects,kamal2022Mosaic,song2020Eight,hu2019Gossypium,pham2020Construction,huang2023Evolutionary}{AlphaSimR}.
#' Some centromeres are placed by assumption. Those of chromosomes 1 to 12 of
#' pig and 1 to 3 of sheep are put in the middle. Those of all cattle
#' chromosomes, 13 to 18 of pig, 4 to 26 of sheep, 2 of potato, and 10 and 12 to
#' 38 of chicken are put at the end. Chromosomes are in the order of their
#' numbers, and those of several subgenomes in the order 1A, 1B, 2A, 2B in wheat
#' and 1A, 1C, 1D, 2A in oat. The average chromosome always has its centromere
#' in the middle.
#'
#' Chromosomes of different lengths usually call for different numbers of
#' sites. A single value of \code{segSites} puts as many on the shortest
#' chromosome as on the longest, so sites, and the QTL and markers sampled from
#' them, are denser on the short ones. The examples show how to divide a total
#' in proportion to length. The numbers of QTL and SNP per chromosome in
#' \code{\link{SimParam}} can be divided in the same way.
#'
#' The model can be changed before it is used, by assigning to the elements
#' that are named after the arguments of \code{\link{founderModel}}. Some
#' presets have further elements. \code{histRec} is the
#' recombination in each period of the history, relative to the rate that
#' \code{selfing} leaves. \code{split} is the time at which the population split
#' in two, and \code{secondNe} gives the sizes of the second population in each
#' period. \code{histRec} and \code{secondNe} need one value for \code{Ne} and
#' one for each value of \code{histNe}. \code{ploidy} is the only ploidy the
#' model can be used with. To simulate only some of the chromosomes, take the
#' same elements of \code{bp}, \code{genLen}, \code{centromere} and
#' \code{recMap}, if the model has one.
#'
#' @return a list of class \code{founderModel}
#'
#' @references
#' \insertAllCited{}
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

#' @title Find a preset
#'
#' @description
#' Finds a preset of \code{\link{simFounders}} by name and turns it into a model
#' that \code{\link{simFounders}} can use.
#'
#' @param name name of the preset, which is not case sensitive
#' @param wholeGenome should the model describe every chromosome of the species. If
#' FALSE, or if the preset has no table of chromosomes, it describes one average
#' chromosome.
#'
#' @return a list of class \code{founderModel}. Its physical lengths are in base
#' pairs and its genetic lengths in Morgans, both per chromosome. Only the
#' positions in its recombination maps, and its centromeres, are relative to the
#' length of the chromosome.
#'
#' @keywords internal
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
  zoneChr = model$zoneChr
  moveZones = !isFALSE(model$moveZones)
  model[c("zones","chromosomes","zoneChr","moveZones")] = NULL
  if(wholeGenome && !is.null(chromosomes)){
    model$genLen = chromosomes$genLen
    model$bp = chromosomes$bp
    model$centromere = chromosomes$centromere
  }
  if(!is.null(zones)){
    model$recMap = lapply(model$centromere, function(x){
      do.call(.zoneMap, c(as.list(zones), centromere=if(moveZones) x else 0.5))
    })
    # The average chromosome always has the zones
    if(length(model$bp)>1L && !is.null(zoneChr)){
      model$recMap[-zoneChr] = list(data.frame(phys=c(0,1), gen=c(0,1)))
    }
  }
  model
}

#' @title Make a recombination map from zones
#'
#' @description
#' Makes a recombination map with an outer and a middle zone on each arm, and a
#' central zone around the centromere. The zones of an arm are in proportion to its
#' length, so the recombination rate of a zone is the same on both arms. The middle
#' zones have what the outer zones and the central zone leave.
#'
#' @param outerPhys share of the physical length in the two outer zones together
#' @param centralPhys share of the physical length in the central zone
#' @param outerGen share of the genetic length in the two outer zones together
#' @param centralGen share of the genetic length in the central zone
#' @param centromere relative physical position of the centromere, from 0 to 1
#'
#' @return a data frame for the \code{recMap} argument of \code{\link{founderModel}}
#'
#' @keywords internal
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

#' @title Add breeding cycles to a history
#'
#' @description
#' Adds breeding of inbred lines as the most recent period of a history. Time in
#' that period is counted in breeding cycles. Each cycle begins with a cross
#' between inbred lines, and selfing back to homozygosity recombines at about twice
#' the rate of a single meiosis. The history before it keeps its own recombination,
#' which selfing reduces.
#'
#' @param model a list of class \code{founderModel}
#' @param cycles number of breeding cycles
#' @param loss share of the diversity at the start of the breeding cycles that is lost
#' by their end, which sets the effective population size during them
#'
#' @return the model with the breeding cycles added
#'
#' @keywords internal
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

#' @title Make a model with exponential changes in size
#'
#' @description
#' Makes a \code{\link{founderModel}} from the sizes of a population at points in
#' time. Between two points the size changes exponentially, which is approximated
#' by steps of equal duration that each have the size at their middle.
#'
#' @param time generations ago, in increasing order and beginning with 0. A time given
#' twice makes the size change at once.
#' @param size effective population size at each time. The last one also applies to all
#' earlier generations.
#' @param ... further arguments of \code{\link{founderModel}}
#' @param steps number of steps between two points with different sizes
#'
#' @return a list of class \code{founderModel}
#'
#' @keywords internal
.knotModel = function(time, size, ..., steps=20){
  histNe = numeric()
  histGen = numeric()
  for(i in seq_len(length(time)-1L)){
    if(time[i+1L]==time[i]){
      next
    }
    n = if(size[i+1L]==size[i]) 1 else steps
    share = (seq_len(n)-0.5)/n
    histNe = c(histNe, exp(log(size[i])+share*log(size[i+1L]/size[i])))
    histGen = c(histGen, time[i]+(time[i+1L]-time[i])*seq_len(n)/n)
  }
  histNe = c(histNe, size[length(size)])
  founderModel(Ne=histNe[1L], histNe=histNe[-1L], histGen=histGen, ...)
}

#' @title Add the chromosomes of a species
#'
#' @description
#' Gives a model the actual chromosomes of a species, and makes the one chromosome
#' it describes their average.
#'
#' @param model a list of class \code{founderModel}
#' @param chromosomes data frame with a row for each chromosome and the columns
#' \code{bp}, its physical length in base pairs, \code{genLen}, its genetic length in
#' Morgans, and \code{centromere}, the relative physical position of its
#' centromere from 0 to 1
#'
#' @return the model with the table as its element \code{chromosomes}
#'
#' @keywords internal
.addChromosomes = function(model, chromosomes){
  model$bp = round(mean(chromosomes$bp))
  model$genLen = mean(chromosomes$genLen)
  model$chromosomes = chromosomes
  model
}

#' @title Selfing rate from inbreeding
#'
#' @description
#' Calculates the selfing rate that leads to an inbreeding coefficient.
#'
#' @param inbreeding inbreeding coefficient, from 0 to less than 1
#'
#' @return the selfing rate
#'
#' @keywords internal
.selfingRate = function(inbreeding){
  2*inbreeding/(1+inbreeding)
}

#' @title Change the selfing rate of older periods
#'
#' @description
#' Gives the older part of a history a selfing rate of its own. The rate changes
#' recombination during those periods and not the effective population sizes.
#'
#' @param model a list of class \code{founderModel}
#' @param time generations ago. The rate applies to periods that begin at this time
#' or earlier.
#' @param selfing selfing rate of those periods
#'
#' @return the model with relative recombination in its element \code{histRec}
#'
#' @keywords internal
.setOlderSelfing = function(model, time, selfing){
  older = c(0,model$histGen)>=time
  model$histRec = ifelse(older, .selfingRec(selfing)/.selfingRec(model$selfing), 1)
  model
}

# The preset models of simFounders, which are made when the package is
# installed. Besides the fields of a founderModel they can have
#  split and secondNe, the time of a split and the sizes of the second
#   population, for each period of the history
#  histRec, recombination in each period relative to the rate selfing leaves
#  zones, the first four arguments of .zoneMap
#  moveZones, FALSE if the zones do not follow the centromere
#  zoneChr, the chromosomes that have the zones, if the others are uniform
#  ploidy, the only ploidy the preset is for
#  chromosomes, the physical length, genetic length and centromere of every
#   chromosome
# The bp of a preset with a table of chromosomes is their average length. Sizes
# described as fitted give the diversity named beside them.
.founderPresets = local({
  presets = list()

  presets$generic = founderModel(
    Ne=100,
    histNe=c(500, 1500, 6000, 12000, 100000),
    histGen=c(100, 1000, 10000, 100000, 1000000))

  # Cattle, with the history and mutation rate of MacLeod et al. (2013), as in
  # runMacs. Linkage disequilibrium between sites 50 kb apart is 0.2, as
  # Bohmanova et al. (2010) found in North American Holsteins.
  cattle = founderModel(
    Ne=90,
    histNe=c(120, 250, 350, 1000, 1500, 2000, 2500, 3500, 7000, 10000, 17000,
             62000),
    histGen=c(3, 6, 12, 18, 24, 154, 454, 654, 1754, 2354, 3354, 33154),
    mutRate=9.4e-9)
  # The zones were fitted to the mean over the 29 autosomes, and over both
  # directions, of the sex-averaged map of Norwegian Red (Brekke et al. 2023),
  # with positions as shares of the length of a chromosome
  cattle$zones = c(0.37, 0.38, 0.42, 0.32)
  cattle$moveZones = FALSE
  # Lengths of the 29 autosomes in ARS-UCD1.2, and their sex-averaged genetic
  # lengths from the same map. All are acrocentric.
  presets$cattle = .addChromosomes(cattle, data.frame(
    bp=c(158534110, 136231102, 121005158, 120000601, 120089316, 117806340,
         110682743, 113319770, 105454467, 103308737, 106982474, 87216183,
         83472345, 82403003, 85007780, 81013979, 73167244, 65820629, 63449741,
         71974595, 69862954, 60773035, 52498615, 62317253, 42350435, 51992305,
         45612108, 45940150, 51098607),
    genLen=c(126.1, 112.9, 107.2, 106.3, 105.7, 101.9, 104.9, 99.1, 91.3, 98,
             95.9, 82.7, 87.2, 80.3, 82.3, 81, 72.9, 74.8, 80.5, 66.2, 71.2,
             69.5, 60.5, 61.5, 57.5, 56.9, 55.2, 54.9, 56.5)/100,
    centromere=0))

  # Maize. Beissinger et al. (2016) estimated an ancestral size of 123,000
  # that fell to 5 percent of that at domestication, 15,000 generations ago,
  # and then grew exponentially to 370,000. Growth is in steps of 250
  # generations, each with the size at its middle. The mutation rate is theirs
  # too. The history gives landraces a diversity of 0.0119, while they found
  # 0.0069 away from genes. It is kept as published.
  step = 250
  middle = seq(0, 15000-step, by=step)+step/2
  size = 370000*exp(-log(370000/6150)*middle/15000)
  maize = founderModel(Ne=size[1L], histNe=c(size[-1L],123000),
                       histGen=seq(step, 15000, by=step),
                       genLen=1.508, mutRate=3e-8)
  # Fitted to the mean of the 23 maps of Bauer et al. (2013, Table S3). The
  # genetic lengths are the means of their Table S2, which corrects for the
  # parts of chromosomes that some of the maps do not cover.
  maize$zones = c(0.13, 0.47, 0.5, 0.12)
  # Lengths of the B73 reference and the centers of its functional centromeres
  # in megabases (Schneider et al. 2016, Table S2), on RefGen_v2 for
  # chromosomes 1 to 9 and RefGen_v3 for chromosome 10
  maizeBp = c(301354135, 237068873, 232140174, 241473504, 217872852,
              169174353, 176764762, 175793759, 156750706, 149627545)
  maizeCentromere = c(134.95, 93.75, 86.15, 105.55, 102.9, 49.95, 55.3, 50.1,
                      52.05, 50.95)
  maize$chromosomes = data.frame(bp=maizeBp,
                                 genLen=c(2.17, 1.66, 1.57, 1.44, 1.61, 1.31,
                                          1.41, 1.41, 1.37, 1.13),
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
  # (2005), who studied durum wheat. The mutation rate and the times are those
  # of Zhao et al. (2022, bioRxiv 2022.04.07.487499). They
  # leave the A and B genomes of landraces with a diversity of
  # 0.00152, while Cheng et al. found 0.00126 in A and 0.00143 in B.
  mutRate = 6.5e-9
  wildNe = round(0.00308/(4*mutRate))
  selfing = 2*0.98/(1+0.98)
  wheatAB = founderModel(Ne=6000, histNe=c(12000,wildNe),
                         histGen=c(8400,10000),
                         mutRate=mutRate, selfing=selfing)
  # The D genome descends from Aegilops tauschii, with a diversity of 0.001043
  # (Cheng et al. 2019). Zhao et al. date its split to 11,700 years ago. They
  # explain the later date of the A and B genomes by gene flow, which was rare
  # in the D genome. Bread wheat formed from few plants. A size of 37.464 for 100
  # generations leaves the D genome with a diversity of 0.000201, the value for
  # common wheat in Niu et al. (2023).
  tauschiiNe = round(0.001043/(4*mutRate))
  wheatD = founderModel(Ne=6000, histNe=c(37.464,tauschiiNe),
                        histGen=c(11700,11800),
                        mutRate=mutRate, selfing=selfing)
  # Fitted to the map of all 21 chromosomes in Shaltouki-Rizi et al. (2026,
  # Supplementary File 1), which also gives the genetic lengths below
  wheatAB$zones = c(0.24, 0.39, 0.67, 0.07)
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
  wheatGenLen = matrix(c(145.3, 171.1, 133.3,
                         165.9, 201.4, 144.2,
                         200.0, 198.2, 195.7,
                         160.7, 122.1, 70.2,
                         226.3, 169.0, 216.0,
                         126.7, 123.9, 164.3,
                         204.8, 142.4, 224.8)/100,
                       ncol=3L, byrow=TRUE)
  # In the order 1A, 1B, 2A, 2B and so on
  wheatAB = .addChromosomes(wheatAB, data.frame(
    bp=c(t(wheatBp[,1:2])), genLen=c(t(wheatGenLen[,1:2])),
    centromere=c(t(wheatShare[,1:2]))))
  wheatD = .addChromosomes(wheatD, data.frame(
    bp=wheatBp[,3L], genLen=wheatGenLen[,3L], centromere=wheatShare[,3L]))
  presets$wheatLandraceAB = wheatAB
  presets$wheatLandraceD = wheatD

  # About a century of breeding, assumed to be ten cycles. Cultivars from the
  # United States have 29.1 percent less diversity than landraces (Niu et al.
  # 2023).
  presets$wheatEliteAB = .addBreeding(wheatAB, cycles=10, loss=0.291)
  presets$wheatEliteD = .addBreeding(wheatD, cycles=10, loss=0.291)

  # Soybean, with one generation a year. The history has the shape Kim et al.
  # (2021) estimated, a decline between 15,000 and 9,000 years ago and growth
  # over the last 5,000, with its sizes multiplied by 1.4232, which was fitted
  # to the diversity of 0.0012 they found in cultivated soybean. The ancestral
  # size gives the 0.0023 of wild soybean. The mutation rate is also theirs. The
  # present size was tuned to linkage disequilibrium. Inbreeding is 0.98 since domestication, and 0.85
  # before it because wild soybean outcrosses more.
  mutRate = 1.5e-8
  wildNe = 0.0023/(4*mutRate)
  soybean = .knotModel(c(0,5000,9000,15000,15000),
                       c(100000, 1.4232*c(3500,3500,9000), wildNe),
                       mutRate=mutRate, selfing=.selfingRate(0.98))
  soybean = .setOlderSelfing(soybean, 15000, .selfingRate(0.85))
  # Fitted to the two maps in Song et al. (2016, Additional file 1), with equal
  # weight and positions on the Wm82.a2 assembly
  soybean$zones = c(0.35, 0.48, 0.73, 0.1)
  # Lengths and centromeres of Williams 82, read off Figure 1 of Garg et al.
  # (2023) to about 0.3 Mb. A megabase is 14.76 units. Genetic lengths are the
  # mean of the two maps in Song et al. (2016).
  soybeanLength = c(880, 823, 738, 833, 668, 805, 705, 755, 770, 832, 615, 655,
                    693, 788, 828, 608, 655, 918, 805, 765)
  soybeanCentromere = c(232, 341, 207, 432, 321, 501, 358, 460, 361, 355, 398,
                        337, 83, 510, 614, 278, 414, 496, 386, 229)
  soybean = .addChromosomes(
    soybean,
    data.frame(bp=round(1e6*soybeanLength/14.76),
               genLen=c(114.7, 150.2, 120.9, 127.7, 124.5, 160.4, 141.2, 153,
                        133.1, 145, 122, 116.8, 142.4, 86.5, 121, 98.8, 122.3,
                        116.8, 117.3, 132.7)/100,
               centromere=soybeanCentromere/soybeanLength))
  presets$soybeanLandrace = soybean
  # North American cultivars have 72 percent of the diversity of landraces in
  # 102 genes (Hyten et al. 2006), and 1,062 improved lines had 70 percent at
  # about 36,000 SNPs (Wen et al. 2015). Panels of cultivars from around the world
  # have lost 10 to 25 percent, so this preset is for North America. Hyten et al.
  # attribute most of the loss to the few landraces that were introduced, so
  # giving all of it to breeding is a simplification. The number of cycles is
  # assumed.
  presets$soybeanElite = .addBreeding(soybean, cycles=8, loss=0.28)

  # Rice, with one generation a year and the mutation rate of Gaut et al. (1996)
  # for grasses. Wang et al. (2018) sequenced 3,010 cultivated accessions. Their
  # Extended Data Figure 3 shows a diversity of 0.0029 to 0.0037 in four groups
  # of indica, of which 0.0033 is the middle, and about 0.0017 in tropical
  # japonica. The wild ancestor has 0.0057 (Tao et al. 2026). Huang et al. (2012)
  # found a third to half as much, but at a depth of one to two reads,
  # where many variants are missed. The times are from Gutaker et al. (2020). The
  # sizes 9,894 and 72,369 were fitted to diversity. The size 4,000 was tuned to
  # linkage disequilibrium and 7,000 agrees with it, as it falls to half within
  # 80 to 180 kb. Mather et al. (2007) and Huang et al. (2012) found 75 and 123
  # kb in indica, and 150 in tropical and 167 in all japonica.
  mutRate = 6.5e-9
  wildNe = 0.0057/(4*mutRate)
  selfing = .selfingRate(0.98)
  # Lengths and centromeres in megabases from release 7 of the MSU Rice Genome
  # Annotation Project. Genetic lengths are the mean over the ten populations of
  # Fragoso et al. (2017, Supplementary Table 2).
  riceLength = c(43.27, 35.94, 36.41, 35.50, 29.96, 31.25, 29.70, 28.44, 23.01,
                 23.21, 29.02, 27.53)
  riceCentromere = c(16.7, 13.6, 19.4, 9.7, 12.4, 15.3, 12.1, 12.9, 2.8, 8.2,
                     12.0, 11.9)
  riceChromosomes = data.frame(bp=1e6*riceLength,
                               genLen=c(190, 158.4, 163.5, 122.7, 118.2, 121.5,
                                        113.1, 103.7, 79.8, 76.7, 97,
                                        86.3)/100,
                               centromere=riceCentromere/riceLength)
  # Fitted to the map of 1,619 bins in Yu et al. (2011, Table S2)
  riceZones = c(0.67, 0.17, 0.87, 0.03)
  presets$riceIndica = .addChromosomes(
    .knotModel(c(0,3500,3500,6000,6000), c(4000,4000,9894,9894,wildNe),
               mutRate=mutRate, selfing=selfing), riceChromosomes)
  presets$riceJaponica = .addChromosomes(
    .knotModel(c(0,2500,2500,4500,4500,9000,9000),
               c(7000,7000,72369/75,72369/75,72369,72369,wildNe),
               mutRate=mutRate, selfing=selfing), riceChromosomes)
  presets$riceIndica$zones = riceZones
  presets$riceJaponica$zones = riceZones

  # Barley, with one generation a year and the mutation rate used by Guo et al.
  # (2025). Wild barley has a diversity of 0.0058
  # (Morrell and Clegg 2007), of which landraces have lost 27 percent (Russell
  # et al. 2016). The decline from 25,000 to 10,000 years ago and the
  # bottleneck 8,000 years ago are from Guo et al. (2025). The size in the
  # bottleneck, 9,651, was fitted to diversity. The present size is assumed.
  # Elite barley loses 4 percent over ten cycles. No genome-wide estimate of the
  # loss was found, so it was chosen to make linkage disequilibrium about 1.2
  # times as extensive as in landraces, which Chen et al. (2022) found in the
  # exomes of 815 accessions. In simulations, losses of 3 and 5 percent gave 1.12
  # and 1.25 times. Morrell et al. (2014) found 27 percent less diversity in
  # western cultivars, but with only 7 loci and 13 cultivated lines, so it was
  # given no weight.
  mutRate = 6.13e-9
  barley = .knotModel(c(0,8000,8000,10000,25000),
                      c(100000,100000,9651,9651,0.0058/(4*mutRate)),
                      mutRate=mutRate, selfing=.selfingRate(0.98))
  # Fitted to the mean rates over 45 populations in Figure 3c of Casale et al.
  # (2022)
  barley$zones = c(0.19, 0.52, 0.73, 0.05)
  # The genetic lengths are from the consensus map of Munoz-Amatriain et al.
  # (2011, Table 2).
  # Lengths of MorexV3, with centromeres read off Figure 4 of Navratilova et
  # al. (2022) to about 3 Mb
  barleyBp = c(516505932, 665585731, 621516506, 610333535, 588218686, 561794515,
               632540561)
  barley = .addChromosomes(
    barley,
    data.frame(bp=barleyBp,
               genLen=c(143.2, 172.9, 180.1, 146.5, 189.9, 142.2, 162.5)/100,
               centromere=1e6*c(206, 301, 268, 276, 205, 257, 328)/barleyBp))
  presets$barleyLandrace = barley
  presets$barleyElite = .addBreeding(barley, cycles=10, loss=0.04)

  # Hexaploid oat, with one generation a year and one history for its three
  # subgenomes. The mutation rate is the one used by Nan et al. (2023). The size since domestication, 12,657, was fitted to the
  # diversity of 0.00103 that Nan et al. (2023) found in 22 hulled oats. Liu et
  # al. (2025) found 0.00082 in a larger sample, but at 7 instead of 13 reads per
  # site and mapped to another species, Avena fatua. The ancestral size assumes that
  # domestication lost 11 percent, which was tuned to linkage disequilibrium
  # along with the size of 5,000 in the last 100 generations.
  mutRate = 6.5e-9
  oat = .knotModel(c(0,100,100,4000,4000),
                   c(5000,5000,12657,12657,0.00103/0.89/(4*mutRate)),
                   mutRate=mutRate, selfing=.selfingRate(0.98))
  # The zones were fitted to the crossovers in the imputed genotypes of the five
  # populations of Tinker et al. (2022, Supplementary Data 4), without runs of
  # fewer than three markers, which are likely to be errors. The genetic lengths
  # are those of the consensus map in Wang et al. (2023, Frontiers in Plant
  # Science 14:1131751, Table 1). Its linkage groups, such as Mrg18, were matched
  # to chromosomes with Extended Data Figure 1b of Kamal et al. (2022).
  oat$zones = c(0.14, 0.5, 0.54, 0.07)
  # Lengths of OT3098 v2, in the order 1A, 1C, 1D, 2A and so on. Centromeres
  # were read off Extended Data Figure 1b of Kamal et al. (2022), to about 2
  # percent of a chromosome. They are those of another cultivar, Sang.
  presets$oat = .addChromosomes(oat, data.frame(
    bp=c(540897063, 462796039, 484215583, 449127287, 589118817, 532103454,
         425675180, 638425132, 480949782, 463192880, 716105986, 455353809,
         485323027, 613160974, 499214392, 448461343, 626220839, 298028472,
         493511962, 551718542, 528225653),
    genLen=c(90, 95.6, 143.3, 124.8, 119.2, 186.4, 101.9, 88.2, 78.5, 251.1,
             108.6, 212.1, 95.3, 167.8, 146.8, 154.5, 114.5, 61.1, 107.9, 129,
             111.7)/100,
    centromere=c(0.266, 0.572, 0.311, 0.328, 0.418, 0.711, 0.553, 0.626, 0.424,
                 0.291, 0.539, 0.302, 0.459, 0.423, 0.387, 0.306, 0.604, 0.330,
                 0.661, 0.566, 0.475)))

  # Rapeseed, with a history for each subgenome. The diversities are from Wang et
  # al. (2023): 0.00217 and 0.00298 in the species of the two ancestors, and
  # 0.00155 and 0.00137 in the A and C genomes of 283 accessions. Zou et al.
  # (2019, Plant Biotechnology Journal 17:1998) found 0.00178 and 0.00125 in
  # European rapeseed, and assembled genomes differ at 2.2 to 5.2 SNPs per kb
  # (Song et al. 2020). Lu et al. (2019) found only 0.00054 and 0.000497, but at 5
  # reads per site and without variants below a frequency of 5 percent, so their
  # diversities are not used. The mutation rate is that of both Wang et al. and
  # Lu et al. The shape of the history is read off Supplementary Figure 10a of Lu
  # et al.: a size of 2,700 from 7,500 to 1,800 years ago and of 20,000 after it.
  # Both were multiplied by a number fitted to diversity, 6.356 in A and 2.477 in
  # C. The ancestors outcross and rapeseed has an inbreeding
  # coefficient of 0.54, from about 70 percent selfing. The sizes for the last
  # 60 generations were tuned to linkage disequilibrium in several panels, where
  # it extends from 0.04 to 1.2 Mb in A and from 1.5 to 7.8 Mb in C before r2
  # falls to 0.1 (Zhou et al. 2017, Xu et al. 2016). That they differ between subgenomes stands in for crosses with
  # Brassica rapa, which the model does not have.
  mutRate = 1.5e-8
  rapeseed = function(recent, scale, ancestral, chromosomes){
    model = founderModel(Ne=recent,
                         histNe=c(scale*c(20000,2700), ancestral/(4*mutRate)),
                         histGen=c(60,1800,7500), mutRate=mutRate,
                         selfing=.selfingRate(0.54))
    .addChromosomes(.setOlderSelfing(model, 7500, 0), chromosomes)
  }
  # Lengths and centromeres of ZS11 (Song et al. 2020) and genetic lengths from
  # Cai et al. (2014)
  rapeseedABp = c(38004428, 35943954, 44868710, 25679024, 45991561, 48704706,
                  32302721, 28329074, 65862748, 26592803)
  rapeseedCBp = c(57880920, 65293782, 79061710, 71179181, 59550008, 52512057,
                  60986212, 53660391, 68416614)
  presets$rapeseedA = rapeseed(110, 6.356, 0.00217, data.frame(
    bp=rapeseedABp,
    genLen=c(105.1, 144.8, 233.2, 69.5, 83.5, 87.4, 155.9, 79.9, 143.9,
             90.3)/100,
    centromere=1e6*c(19.79, 21.61, 37.97, 8.84, 26.84, 16.27, 8.21, 9.50, 40.53,
                     9.79)/rapeseedABp))
  presets$rapeseedC = rapeseed(70, 2.477, 0.00298, data.frame(
    bp=rapeseedCBp,
    genLen=c(190.1, 127.1, 110.4, 200.2, 186.9, 100.7, 93.7, 172.3, 102.5)/100,
    centromere=1e6*c(31.35, 41.71, 49.14, 25.61, 32.83, 2.08, 15.37, 16.06,
                     35.69)/rapeseedCBp))
  # Fitted to the crossovers in Yan et al. (2023, Table S3), without those less
  # than 3 Mb from another in the same line, which are likely to be errors
  presets$rapeseedA$zones = c(0.48, 0.3, 0.76, 0.07)
  presets$rapeseedC$zones = c(0.27, 0.4, 0.51, 0.15)

  # Upland cotton, with one generation a year, one history for both subgenomes
  # and the mutation rate of De La Torre et al. (2017), as reported by Grover et
  # al. (2017). From Ning et al. (2026) are the diversities of 0.00215 in wild
  # cotton and 0.00209 in landraces, to which the size of 52,917 was fitted,
  # domestication 5,500 years ago, and inbreeding coefficients of 0.47 in wild
  # and about 0.75 in domesticated cotton.
  mutRate = 4.56e-9
  cotton = founderModel(Ne=52917, histNe=0.00215/(4*mutRate), histGen=5500,
                        mutRate=mutRate, selfing=.selfingRate(0.75))
  cotton = .setOlderSelfing(cotton, 5500, .selfingRate(0.47))
  # Lengths and centromeres of TM-1 in megabases (Hu et al. 2019), and genetic
  # lengths in centimorgans from Yu et al. (2012, Table 2)
  cottonTable = function(length, centromere, genLen){
    data.frame(bp=1e6*length, genLen=genLen/100, centromere=centromere/length)
  }
  cottonA = .addChromosomes(cotton, cottonTable(
    c(118.0, 108.9, 112.3, 88.3, 109.8, 126.9, 96.6, 125.5, 83.8, 116.1, 122.5,
      108.1, 111.7),
    c(66.8, 70.61, 40.42, 34.52, 55.74, 55.93, 60.3, 52.15, 20.09, 47.74, 71.39,
      35.09, 34.81),
    c(144.4, 118.4, 116.4, 101.6, 199.2, 131, 128.9, 140, 139.4, 109, 166.5,
      122.8, 109.3)))
  cottonD = .addChromosomes(cotton, cottonTable(
    c(65.5, 71.1, 54.0, 58.2, 65.6, 66.0, 59.4, 69.8, 53.1, 67.9, 72.2, 62.5,
      64.7),
    c(35.9, 33.44, 27.94, 27.01, 41.24, 35.35, 41.12, 26.97, 20.18, 38.82,
      43.81, 19.29, 29.97),
    c(118, 114.6, 126.4, 77.9, 227.2, 126.9, 124.4, 118.8, 146, 119, 136.8,
      112.3, 104.8)))
  # The zones were fitted to the maps in Figure 2 of Shen et al. (2017), without
  # chromosomes A07, A09, D07 and D10, whose maps change direction
  cottonA$zones = c(0.15, 0.52, 0.62, 0.11)
  cottonD$zones = c(0.2, 0.39, 0.63, 0.07)
  # Cultivars have 65 percent less diversity than landraces, 0.000374 against
  # 0.00107 in 438 cultivars from the United States and other countries and 256
  # landraces (Li et al. 2021, Genome Biology 22:119). The loss was 69 percent in
  # 929 Chinese cultivars. Ning et al. (2026) found 50 percent, but in 10
  # cultivars and 20 landraces. Only the loss is taken from Li et al., because
  # their diversities are about half those of Ning et al. in the landraces too.
  # The times are read off Fig. S2 of Xu et al. (2026): cultivars
  # separated 150 years ago and have had a size of about 250 since, and there
  # was a bottleneck from 1,700 to 450 years ago. Its size of 814 was fitted
  # to diversity. Theirs is far smaller, as is the one they estimated for the
  # time since domestication, but such sizes would leave the landraces with much
  # less diversity than they have.
  addLoss = function(model){
    model$histNe = c(model$Ne, 814, model$Ne, model$histNe)
    model$histGen = c(150, 450, 1700, model$histGen)
    model$histRec = c(1, 1, 1, model$histRec)
    model$Ne = 250
    model
  }
  presets$cottonLandraceA = cottonA
  presets$cottonLandraceD = cottonD
  presets$cottonEliteA = addLoss(cottonA)
  presets$cottonEliteD = addLoss(cottonD)

  # Potato, an autotetraploid, with one generation a year. The ancestral size
  # of 280,740 plants was fitted to the diversity of 0.018 between the 40
  # haplotypes of ten cultivars (Sun et al. 2025), which counts small insertions
  # and deletions too. The mutation rate and a halving of the size at
  # domestication 8,000 years ago are assumed. The base of 35 plants for 30
  # generations was tuned to linkage disequilibrium and to haplotype sharing. The
  # 90th percentile of r2 between allele dosages halves within 1.2 to 1.5 Mb in
  # the chromosome arms, where most markers are. Vos et al. (2017) found 0.6 to
  # 1.5 Mb and Sharma et al. (2024, Theoretical and Applied Genetics 137:180) 1.1
  # Mb. There are about 8 distinct haplotypes in 10 kb, and 20 percent of pairs are
  # alike, where Sun et al. found 9 and 21.5 percent. A shorter and smaller base
  # can give the same sharing, but its linkage disequilibrium extends too far.
  potato = .knotModel(c(0,30,30,8000,8000),
                      c(35,35,280740/2,280740/2,280740), mutRate=1e-8)
  potato$ploidy = 4L
  # Fitted to the crossovers of the Upotato 1 population in Figure 2 of Jiang et
  # al. (2023). They show hardly any in the central zone, for which 0.5 percent
  # is assumed.
  potato$zones = c(0.44, 0.33, 0.9, 0.005)
  # Lengths and centromeres of DM v6.1 (Pham et al. 2020), where the centromere
  # of chromosome 2 is not known. It is put at the start, because that is where
  # Jiang et al. found no crossovers. The mean of the two
  # maps of Marand et al. (2017), 822 cM, is divided in proportion to the
  # numbers of crossovers in the larger one (their Table S4).
  potatoBp = c(88591686, 46102915, 60707570, 69236331, 55599697, 59091578,
               57639317, 59226000, 67600300, 61044151, 46777387, 59670755)
  potatoCentromere = 1e6*c(33.15, 0, 12.05, 27.0, 27.25, 16.15, 17.15, 18.65,
                           19.3, 24.8, 21.8, 18.9)/potatoBp
  presets$potato = .addChromosomes(potato, data.frame(
    bp=potatoBp,
    genLen=c(96.5, 61.4, 62.3, 76.3, 55.3, 70.2, 71.1, 76.3, 71.9, 57, 50,
             73.7)/100,
    centromere=potatoCentromere))

  # Pig, a commercial line of European origin, with three years a generation
  # and the mutation rate Rochus et al. (2025) measured in 38 trios of
  # two commercial lines. The ancestral size of 152,335 was fitted to a diversity
  # of 0.0022, the lower of the two values Noskova et al. (2021) give for Swiss
  # Large White. The higher one is 0.0028, and Bosse et al. (2012) found 0.00165
  # in European commercial pigs with older data. A bottleneck in the last ice
  # age and domestication follow Groenen et al. (2012), with assumed depths.
  # Breeds formed 150 generations ago with a size of 250, which was tuned to linkage
  # disequilibrium, and lines closed 40 generations ago with a size of 75.
  size = 152335
  pig = .knotModel(c(0,40,40,150,150,3300,3300,6700,6700,7700,7700),
                   c(75,75,250,250,size/4,size/4,size/2,size/2,size/10,size/10,
                     size), mutRate=6.3e-9)
  # Recombination is most frequent near the ends of the chromosomes, wherever
  # the centromere is. The zones were fitted to the mean rates over four
  # pedigrees in Additional file 1 of Tortereau et al. (2012).
  pig$zones = c(0.33, 0.37, 0.56, 0.18)
  pig$moveZones = FALSE
  # Lengths of the 18 autosomes in Sscrofa11.1, and the mean of the four maps in
  # Tortereau et al. (2012). Chromosomes 13 to 18 are acrocentric. The
  # centromeres of the others are put in the middle.
  presets$pig = .addChromosomes(pig, data.frame(
    bp=c(274330532, 151935994, 132848913, 130910915, 104526007, 170843587,
         121844099, 138966237, 139512083, 69359453, 79169978, 61602749,
         208334590, 141755446, 140412725, 79944280, 63494081, 55982971),
    genLen=c(139.75, 120.5, 115.25, 120, 109.75, 142.25, 128, 114, 122.75,
             103.25, 82.75, 94.5, 112.25, 120.75, 109.5, 82.25, 76, 60.5)/100,
    centromere=rep(c(0.5,0), c(12,6))))

  # Sheep, a European breed, with three years a generation. The mutation rate is
  # the one measured in goat (Bergeron et al. 2023). The ancestral size of
  # 156,680 was fitted to a diversity of 0.002. Lv et al. (2022) found 0.0017 to
  # 0.0031 in breeds, and most of the earlier estimates they list are from 0.0016
  # to 0.0028. Li et al. (2020) found 0.00105 in European breeds, from sites with
  # few missing genotypes. The size of 155 in the last 50 generations was tuned to
  # the linkage disequilibrium in Li et al. (2020), who estimated recent sizes of
  # 74 to 199. Domestication was about
  # 3,370 generations ago. The depths of the bottlenecks are assumed.
  size = 156680
  sheep = .knotModel(c(0,50,50,200,200,3370,3370,3670,3670,6700,6700,13300,13300),
                     c(155,155,300,300,size/2,size/2,size/10,size/10,size/2,
                       size/2,size/4,size/4,size), mutRate=5.26e-9)
  # Fitted to the sex-averaged map of Soay sheep (Johnston et al. 2020) in the
  # same way as in cattle
  sheep$zones = c(0.44, 0.23, 0.53, 0.17)
  sheep$moveZones = FALSE
  # Lengths of the 26 autosomes in Oar_rambouillet_v1.0, and sex-averaged
  # genetic lengths in Soay sheep (Johnston et al. 2020). The first three are
  # metacentric and the others acrocentric.
  presets$sheep = .addChromosomes(sheep, data.frame(
    bp=c(301310028, 265688840, 241140967, 130071916, 117625568, 129788820,
         107697089, 98768167, 104713370, 97206448, 60977283, 84520005, 87256641,
         71110528, 90320817, 78351213, 82584647, 70857294, 62707585, 55937558,
         52946817, 55669323, 68305172, 43079387, 47656618, 49387814),
    genLen=c(318.5, 284.6, 269.8, 148.4, 143.9, 140.2, 136.3, 114.1, 117.5,
             107.7, 102.1, 110.7, 116.1, 104.0, 103.7, 94.1, 101.6, 99.9, 90.2,
             82.7, 75.2, 76.5, 87.1, 75.1, 71.0, 66.6)/100,
    centromere=rep(c(0.5,0), c(3,23))))

  # Chicken, with one generation a year and the mutation rate Lopez-Cortegano et
  # al. (2026) measured in 194 trios of a broiler line. Domestication was 9,500
  # years ago (Wang et al. 2020). The ancestral size of 367,401 was fitted to the
  # diversity of 0.0032 to 0.0034 within broiler lines (Qanbari et al. 2019). In
  # layers it gives 0.0016, and they found 0.0015 to 0.0020. The size halves at
  # domestication, which is assumed. Breeds formed 150 generations ago with a
  # size of 350, which was tuned to linkage disequilibrium in Andreescu et al.
  # (2007). Lines closed 60 generations ago with a size of 100 in broilers
  # (Andreescu et al. 2007) and 30 in layers (Abasht et al. 2009).
  chicken = function(size){
    model = .knotModel(c(0,60,60,150,150,9500,9500),
                       c(size,size,350,350,367401/2,367401/2,367401),
                       mutRate=3.49e-9)
    # Lengths of the 38 autosomes and centromeres in megabases (Huang et al.
    # 2023). Centromeres of chromosomes 1 to 9 and 11 were read off figures,
    # and the others are put at the end.
    length = c(200.044509, 152.127819, 112.377238, 91.364047, 59.473047,
               36.158469, 36.439816, 29.594148, 23.966833, 21.606253, 19.822308,
               20.591337, 19.253982, 16.259740, 13.529386, 4.857269, 11.322113,
               12.199395, 11.295715, 15.361164, 7.106554, 5.772503, 6.970121,
               8.591846, 4.096356, 6.534586, 6.322964, 5.942585, 6.729691,
               3.608281, 5.465193, 3.259494, 4.181167, 3.990469, 2.985734,
               3.355600, 2.448051, 3.669724)
    centromere = c(76.7, 52.2, 2.75, 18.8, 3.3, 0.25, 7.4, 10.7, 0.15, 0, 2.9,
                   rep(0,27))
    # Genetic lengths of chromosomes 1 to 15 and 17 to 28 are from Elferink et
    # al. (2010). The others are given 55 cM, as is typical of the small
    # chromosomes.
    genLen = rep(55, 38)
    genLen[c(1:15,17:28)] = c(413.5, 281.3, 236.9, 195.2, 154.4, 93.8, 103.1,
                              96.6, 88.1, 80.6, 64, 69.1, 62.7, 67.4, 53.6,
                              50.9, 51.7, 52.3, 55.1, 56.9, 56.4, 52.3, 53.2,
                              57.1, 52.3, 51, 53.6)
    model = .addChromosomes(model, data.frame(bp=1e6*length, genLen=genLen/100,
                                              centromere=centromere/length))
    # Fitted to chromosomes 1 to 9 of the sex-averaged map in Elferink et al.
    # (2010) in the same way as in cattle. The smaller chromosomes have no such
    # pattern. The average chromosome is about as long as chromosome 9.
    model$zones = c(0.33, 0.25, 0.43, 0.16)
    model$moveZones = FALSE
    model$zoneChr = 1:9
    model
  }
  presets$chickenBroiler = chicken(100)
  presets$chickenLayer = chicken(30)
  presets
})
