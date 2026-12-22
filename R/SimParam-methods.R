# Help pages for the methods of SimParam, one page per method.
#
# roxygen2 would otherwise put every method of an R6 class on the class's
# own page, which made that page very long and could only link to its
# methods by anchors within the page, which not every help viewer
# follows. DESCRIPTION therefore sets "Roxygen: list(r6 = FALSE)", and
# each method is documented here as a topic of its own. The methods
# themselves are in R/Class-SimParam.R, and their usage is generated from
# their formals by .simParamUsage, so it cannot drift from the code. The
# test in tests/testthat/test-SimParamDocs.R checks that every method a
# user can call has a page whose arguments match its formals.
#
# The pages have no \usage or \arguments sections. A call such as
# SP$addTraitA() is not one R CMD check can match to a function in the
# package, and pkgdown cannot read it from a \usage section at all: it
# fails on any usage whose function is itself a call, such as SP$addTraitA,
# even inside \special, which stops the whole site build. And R CMD check
# in R 4.7 reports \arguments without \usage, because it cannot compare
# them with the code. So the usage and the arguments are each a section of
# their own, named Usage and Arguments, which neither tool parses as code,
# at the cost of appearing after the details. The arguments are written as
# a \describe list under @section Arguments, the layout roxygen2 itself
# uses for the methods of an R6 class.

# Returns the roxygen lines of the Usage section of a SimParam method, for
# @eval. It is a roxygen section rather than raw Rd so that it comes
# before the Arguments section that follows it in each block.
.simParamUsage = function(method, call=paste0("SP$", method)){
  args = formals(SimParam$public_methods[[method]])
  txt = vapply(names(args), function(n){
    d = deparse(args[[n]])
    if(!nzchar(d[1L])) n else paste0(n, " = ", paste(d, collapse=" "))
  }, character(1))
  # Escape the characters that are special in Rd
  txt = gsub("([%{}\\\\])", "\\\\\\1", txt)
  if(length(txt)==0L){
    usage = paste0(call, "()")
  }else{
    usage = paste0(call, "(\n  ", paste(txt, collapse=",\n  "), "\n)")
  }
  c("@section Usage:", paste0("\\preformatted{", usage, "}"))
}

#' Set how sexes are assigned
#'
#' @description Changes how sexes are determined in the simulation.
#' The default value is "no", indicating all individuals are hermaphrodites.
#' To add sexes to the simulation, run this function with "yes_sys" or
#' "yes_rand". The value "yes_sys" will systematically assign
#' sexes to newly created individuals as first male and then female.
#' Populations with an odd number of individuals will have one more male than
#' female. The value "yes_rand" will randomly assign a sex to each
#' individual.
#'
#' @eval .simParamUsage("setSexes")
#'
#' @section Arguments:
#' \describe{
#'   \item{\code{sexes}}{acceptable values are "no", "yes_sys", or
#'     "yes_rand"}
#'   \item{\code{force}}{should the check for a running simulation be
#'     ignored. Only set to TRUE if you know what you are doing.}
#' }
#'
#' @examples
#' #Create founder haplotypes
#' founderPop = quickHaplo(nInd=10, nChr=1, segSites=10)
#'
#' #Set simulation parameters
#' SP = SimParam$new(founderPop)
#' \dontshow{SP$nThreads = 1L}
#' SP$setSexes("yes_sys")
#'
#' @seealso \code{\link{SimParam}}, which lists every method
#'
#' @name SimParam-setSexes
#' @aliases SimParam$setSexes
NULL

#' Turn pedigree tracking on or off
#'
#' @description Sets pedigree tracking for the simulation.
#' By default pedigree tracking is turned off. When turned on,
#' the pedigree of all individuals created will be tracked,
#' except those created by \code{\link{hybridCross}}. Turning
#' off pedigree tracking will turn off recombination tracking
#' if it is turned on.
#'
#' @eval .simParamUsage("setTrackPed")
#'
#' @section Arguments:
#' \describe{
#'   \item{\code{isTrackPed}}{should pedigree tracking be on.}
#'   \item{\code{force}}{should the check for a running simulation be
#'     ignored. Only set to TRUE if you know what you are doing.}
#' }
#'
#' @examples
#' #Create founder haplotypes
#' founderPop = quickHaplo(nInd=10, nChr=1, segSites=10)
#'
#' #Set simulation parameters
#' SP = SimParam$new(founderPop)
#' \dontshow{SP$nThreads = 1L}
#' SP$setTrackPed(TRUE)
#'
#' @seealso \code{\link{SimParam}}, which lists every method
#'
#' @name SimParam-setTrackPed
#' @aliases SimParam$setTrackPed
NULL

#' Turn recombination tracking on or off
#'
#' @description Sets recombination tracking for the simulation.
#' By default recombination tracking is turned off. When turned
#' on recombination tracking will also turn on pedigree tracking.
#' Recombination tracking keeps records of all individuals created,
#' except those created by \code{\link{hybridCross}}, because their
#' pedigree is not tracked.
#'
#' @eval .simParamUsage("setTrackRec")
#'
#' @section Arguments:
#' \describe{
#'   \item{\code{isTrackRec}}{should recombination tracking be on.}
#'   \item{\code{force}}{should the check for a running simulation be
#'     ignored. Only set to TRUE if you know what you are doing.}
#' }
#'
#' @examples
#' #Create founder haplotypes
#' founderPop = quickHaplo(nInd=10, nChr=1, segSites=10)
#'
#' #Set simulation parameters
#' SP = SimParam$new(founderPop)
#' \dontshow{SP$nThreads = 1L}
#' SP$setTrackRec(TRUE)
#'
#' @seealso \code{\link{SimParam}}, which lists every method
#'
#' @name SimParam-setTrackRec
#' @aliases SimParam$setTrackRec
NULL

#' Reset the pedigree
#'
#' @description Resets the internal lastId, the pedigree
#' and recombination tracking (if in use) to the
#' supplied lastId. Be careful using this function because
#' it may introduce a bug if you use individuals from
#' the deleted portion of the pedigree.
#'
#' @eval .simParamUsage("resetPed")
#'
#' @section Arguments:
#' \describe{
#'   \item{\code{lastId}}{last ID to include in pedigree, a whole number
#'     from 0 to the current \code{SP$lastId}}
#' }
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
#' pop@id # 1:10
#'
#' #Create another population after reseting pedigree
#' SP$resetPed()
#' pop2 = newPop(founderPop, simParam=SP)
#' pop2@id # 1:10
#'
#' @seealso \code{\link{SimParam}}, which lists every method
#'
#' @name SimParam-resetPed
#' @aliases SimParam$resetPed
NULL

#' Free genotypes no longer needed
#'
#' @description Experimental. When \code{genoStorage} is \code{"founder"}
#' (see \code{\link{SimParam}}), the SimParam keeps the genotypes of every
#' individual the simulation has created, because it cannot tell which
#' populations are still held in R. This method keeps the genotypes of the
#' populations it is given and frees all others, along with any founder
#' haplotypes that only they used. A population not given here can no
#' longer be used afterward: reading its genotypes is an error. The
#' population in \code{founderPop}, if it has been replaced by one from
#' the simulation, is always kept.
#'
#' See the \href{https://gaynorr.github.io/AlphaSimR/articles/GenotypeStorage.html}{Genotype Storage article}
#' for when to use it.
#'
#' @eval .simParamUsage("pruneGenomes")
#'
#' @section Arguments:
#' \describe{
#'   \item{\code{...}}{the populations to keep: objects of
#'     \code{\link{Pop-class}} or \code{\link{MultiPop-class}}, or lists
#'     of them}
#' }
#'
#' @examples
#' #Create founder haplotypes
#' founderPop = quickHaplo(nInd=10, nChr=1, segSites=10)
#'
#' #Set simulation parameters
#' SP = SimParam$new(founderPop, genoStorage="founder")
#' \dontshow{SP$nThreads = 1L}
#'
#' #Create populations
#' pop = newPop(founderPop, simParam=SP)
#' pop2 = newPop(founderPop, simParam=SP)
#'
#' #Keep only pop
#' SP$pruneGenomes(pop)
#'
#' @seealso \code{\link{SimParam}}, which lists every method
#'
#' @name SimParam-pruneGenomes
#' @aliases SimParam$pruneGenomes
NULL

#' Add additive traits
#'
#' @description
#' Randomly assigns eligible QTLs for one or more additive traits.
#' If simulating more than one trait, all traits will be pleiotropic
#' with correlated additive genotypic effects.
#'
#' @eval .simParamUsage("addTraitA")
#'
#' @section Arguments:
#' \describe{
#'   \item{\code{nQtlPerChr}}{number of QTLs per chromosome. Can be a single value or nChr values.}
#'   \item{\code{mean}}{a vector of requested founder means (mean genetic values) for one or more traits}
#'   \item{\code{var}}{a vector of desired genetic variances in the founder
#'     population for one or more traits}
#'   \item{\code{corA}}{a matrix of correlations between additive genotypic effects}
#'   \item{\code{gamma}}{should a gamma distribution be used instead of normal}
#'   \item{\code{shape}}{the shape parameter for the gamma distribution
#'     (the rate/scale parameter of the gamma distribution is accounted
#'     for via the desired level of genetic variance, the var argument)}
#'   \item{\code{force}}{should the check for a running simulation be
#'     ignored. Only set to TRUE if you know what you are doing.}
#'   \item{\code{name}}{optional name for trait(s)}
#'   \item{\code{nThreads}}{number of threads to use if OpenMP is available.
#'     If \code{NULL}, the number is obtained from \code{self$nThreads}.}
#' }
#'
#' @examples
#' #Create founder haplotypes
#' founderPop = quickHaplo(nInd=10, nChr=1, segSites=10)
#'
#' #Set simulation parameters
#' SP = SimParam$new(founderPop)
#' \dontshow{SP$nThreads = 1L}
#' SP$addTraitA(10)
#'
#' @seealso \code{\link{SimParam}}, which lists every method
#'
#' @name SimParam-addTraitA
#' @aliases SimParam$addTraitA
NULL

#' Add additive and dominance traits
#'
#' @description
#' Randomly assigns eligible QTLs for one or more traits with dominance.
#' If simulating more than one trait, all traits will be pleiotropic
#' with correlated effects.
#'
#' @eval .simParamUsage("addTraitAD")
#'
#' @section Arguments:
#' \describe{
#'   \item{\code{nQtlPerChr}}{number of QTLs per chromosome. Can be a single value or nChr values.}
#'   \item{\code{mean}}{a vector of requested founder means (mean genetic values) for one or more traits}
#'   \item{\code{var}}{a vector of desired additive or total genetic
#'     variances in the founder population for one or more traits, as
#'     \code{useVarA} chooses}
#'   \item{\code{meanDD}}{mean dominance degree}
#'   \item{\code{varDD}}{variance of dominance degree}
#'   \item{\code{corA}}{a matrix of correlations between additive genotypic effects}
#'   \item{\code{corDD}}{a matrix of correlations between dominance degrees}
#'   \item{\code{useVarA}}{if \code{TRUE}, scale genotypic effects to achieve
#'     the requested additive genetic variance (variance of breeding values)
#'     in the founder population.
#'     If \code{FALSE}, use total genetic variance (variance of genetic values).}
#'   \item{\code{gamma}}{should a gamma distribution be used instead of normal}
#'   \item{\code{shape}}{the shape parameter for the gamma distribution
#'     (the rate/scale parameter of the gamma distribution is accounted
#'     for via the desired level of genetic variance, the var argument)}
#'   \item{\code{force}}{should the check for a running simulation be
#'     ignored. Only set to TRUE if you know what you are doing.}
#'   \item{\code{name}}{optional name for trait(s)}
#'   \item{\code{nThreads}}{number of threads to use if OpenMP is available.
#'     If \code{NULL}, the number is obtained from \code{self$nThreads}.}
#' }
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
#' @seealso \code{\link{SimParam}}, which lists every method
#'
#' @name SimParam-addTraitAD
#' @aliases SimParam$addTraitAD
NULL

#' Add additive and epistatic traits
#'
#' @description
#' Randomly assigns eligible QTLs for one or more additive and epistasis
#' traits. If simulating more than one trait, all traits will be pleiotropic
#' with correlated additive genotypic effects.
#'
#' @eval .simParamUsage("addTraitAE")
#'
#' @section Arguments:
#' \describe{
#'   \item{\code{nQtlPerChr}}{number of QTLs per chromosome. Can be a single value or nChr values.}
#'   \item{\code{mean}}{a vector of requested founder means (mean genetic values) for one or more traits}
#'   \item{\code{var}}{a vector of desired additive or total genetic
#'     variances in the founder population for one or more traits, as
#'     \code{useVarA} chooses}
#'   \item{\code{relAA}}{ratio of additive-by-additive epistatic genetic variance
#'     to additive genetic variance used to sample epistatic genotypic effects,
#'     assuming a diploid population in Hardy-Weinberg and linkage equilibrium
#'     with allele frequencies of 0.5.
#'     The realized variance ratio in the founder population can differ.}
#'   \item{\code{corA}}{a matrix of correlations between additive genotypic effects}
#'   \item{\code{corAA}}{a matrix of correlations between additive-by-additive epistatic genotypic effects}
#'   \item{\code{useVarA}}{if \code{TRUE}, scale genotypic effects to achieve
#'     the requested additive genetic variance (variance of breeding values)
#'     in the founder population.
#'     If \code{FALSE}, use total genetic variance (variance of genetic values).}
#'   \item{\code{gamma}}{should a gamma distribution be used instead of normal}
#'   \item{\code{shape}}{the shape parameter for the gamma distribution
#'     (the rate/scale parameter of the gamma distribution is accounted
#'     for via the desired level of genetic variance, the var argument)}
#'   \item{\code{force}}{should the check for a running simulation be
#'     ignored. Only set to TRUE if you know what you are doing.}
#'   \item{\code{name}}{optional name for trait(s)}
#'   \item{\code{nThreads}}{number of threads to use if OpenMP is available.
#'     If \code{NULL}, the number is obtained from \code{self$nThreads}.}
#' }
#'
#' @examples
#' #Create founder haplotypes
#' founderPop = quickHaplo(nInd=10, nChr=1, segSites=10)
#'
#' #Set simulation parameters
#' SP = SimParam$new(founderPop)
#' \dontshow{SP$nThreads = 1L}
#' SP$addTraitAE(10, relAA=0.1)
#'
#' @seealso \code{\link{SimParam}}, which lists every method
#'
#' @name SimParam-addTraitAE
#' @aliases SimParam$addTraitAE
NULL

#' Add additive, dominance and epistatic traits
#'
#' @description
#' Randomly assigns eligible QTLs for one or more traits with dominance and
#' epistasis. If simulating more than one trait, all traits will be pleiotropic
#' with correlated effects.
#'
#' @eval .simParamUsage("addTraitADE")
#'
#' @section Arguments:
#' \describe{
#'   \item{\code{nQtlPerChr}}{number of QTLs per chromosome. Can be a single value or nChr values.}
#'   \item{\code{mean}}{a vector of requested founder means (mean genetic values) for one or more traits}
#'   \item{\code{var}}{a vector of desired additive or total genetic
#'     variances in the founder population for one or more traits, as
#'     \code{useVarA} chooses}
#'   \item{\code{meanDD}}{mean dominance degree}
#'   \item{\code{varDD}}{variance of dominance degree}
#'   \item{\code{relAA}}{ratio of additive-by-additive epistatic genetic variance
#'     to additive genetic variance used to sample epistatic genotypic effects,
#'     assuming a diploid population in Hardy-Weinberg and linkage equilibrium
#'     with allele frequencies of 0.5.
#'     The realized variance ratio in the founder population can differ.}
#'   \item{\code{corA}}{a matrix of correlations between additive genotypic effects}
#'   \item{\code{corDD}}{a matrix of correlations between dominance degrees}
#'   \item{\code{corAA}}{a matrix of correlations between additive-by-additive epistatic genotypic effects}
#'   \item{\code{useVarA}}{if \code{TRUE}, scale genotypic effects to achieve
#'     the requested additive genetic variance (variance of breeding values)
#'     in the founder population.
#'     If \code{FALSE}, use total genetic variance (variance of genetic values).}
#'   \item{\code{gamma}}{should a gamma distribution be used instead of normal}
#'   \item{\code{shape}}{the shape parameter for the gamma distribution
#'     (the rate/scale parameter of the gamma distribution is accounted
#'     for via the desired level of genetic variance, the var argument)}
#'   \item{\code{force}}{should the check for a running simulation be
#'     ignored. Only set to TRUE if you know what you are doing.}
#'   \item{\code{name}}{optional name for trait(s)}
#'   \item{\code{nThreads}}{number of threads to use if OpenMP is available.
#'     If \code{NULL}, the number is obtained from \code{self$nThreads}.}
#' }
#'
#' @examples
#' #Create founder haplotypes
#' founderPop = quickHaplo(nInd=10, nChr=1, segSites=10)
#'
#' #Set simulation parameters
#' SP = SimParam$new(founderPop)
#' \dontshow{SP$nThreads = 1L}
#' SP$addTraitADE(10)
#'
#' @seealso \code{\link{SimParam}}, which lists every method
#'
#' @name SimParam-addTraitADE
#' @aliases SimParam$addTraitADE
NULL

#' Add additive traits with GxE
#'
#' @description
#' Randomly assigns eligible QTLs for one or more additive GxE traits.
#' If simulating more than one trait, all traits will be pleiotropic
#' with correlated effects.
#'
#' @eval .simParamUsage("addTraitAG")
#'
#' @section Arguments:
#' \describe{
#'   \item{\code{nQtlPerChr}}{number of QTLs per chromosome. Can be a single value or nChr values.}
#'   \item{\code{mean}}{a vector of requested founder means (mean genetic values) for one or more traits}
#'   \item{\code{var}}{a vector of desired genetic variances in the founder
#'     population for one or more traits}
#'   \item{\code{varGxE}}{a vector of total genotype-by-environment variances for the traits}
#'   \item{\code{varEnv}}{a vector of environmental variances for one or more traits}
#'   \item{\code{corA}}{a matrix of correlations between additive genotypic effects}
#'   \item{\code{corGxE}}{a matrix of correlations between genotype-by-environment genotypic effects}
#'   \item{\code{gamma}}{should a gamma distribution be used instead of normal}
#'   \item{\code{shape}}{the shape parameter for the gamma distribution
#'     (the rate/scale parameter of the gamma distribution is accounted
#'     for via the desired level of genetic variance, the var argument)}
#'   \item{\code{force}}{should the check for a running simulation be
#'     ignored. Only set to TRUE if you know what you are doing.}
#'   \item{\code{name}}{optional name for trait(s)}
#'   \item{\code{nThreads}}{number of threads to use if OpenMP is available.
#'     If \code{NULL}, the number is obtained from \code{self$nThreads}.}
#' }
#'
#' @examples
#' #Create founder haplotypes
#' founderPop = quickHaplo(nInd=10, nChr=1, segSites=10)
#'
#' #Set simulation parameters
#' SP = SimParam$new(founderPop)
#' \dontshow{SP$nThreads = 1L}
#' SP$addTraitAG(10, varGxE=2)
#'
#' @seealso \code{\link{SimParam}}, which lists every method
#'
#' @name SimParam-addTraitAG
#' @aliases SimParam$addTraitAG
NULL

#' Add additive and dominance traits with GxE
#'
#' @description
#' Randomly assigns eligible QTLs for a trait with dominance and GxE.
#'
#' @eval .simParamUsage("addTraitADG")
#'
#' @section Arguments:
#' \describe{
#'   \item{\code{nQtlPerChr}}{number of QTLs per chromosome. Can be a single
#'     value or nChr values.}
#'   \item{\code{mean}}{a vector of requested founder means (mean genetic values) for one or more traits}
#'   \item{\code{var}}{a vector of desired additive or total genetic
#'     variances in the founder population for one or more traits, as
#'     \code{useVarA} chooses}
#'   \item{\code{varGxE}}{a vector of total genotype-by-environment variances for the traits}
#'   \item{\code{varEnv}}{a vector of environmental variances for one or more traits}
#'   \item{\code{meanDD}}{mean dominance degree}
#'   \item{\code{varDD}}{variance of dominance degree}
#'   \item{\code{corA}}{a matrix of correlations between additive genotypic effects}
#'   \item{\code{corDD}}{a matrix of correlations between dominance degrees}
#'   \item{\code{corGxE}}{a matrix of correlations between genotype-by-environment genotypic effects}
#'   \item{\code{useVarA}}{if \code{TRUE}, scale genotypic effects to achieve
#'     the requested additive genetic variance (variance of breeding values)
#'     in the founder population.
#'     If \code{FALSE}, use total genetic variance (variance of genetic values).}
#'   \item{\code{gamma}}{should a gamma distribution be used instead of normal}
#'   \item{\code{shape}}{the shape parameter for the gamma distribution
#'     (the rate/scale parameter of the gamma distribution is accounted
#'     for via the desired level of genetic variance, the var argument)}
#'   \item{\code{force}}{should the check for a running simulation be
#'     ignored. Only set to TRUE if you know what you are doing.}
#'   \item{\code{name}}{optional name for trait(s)}
#'   \item{\code{nThreads}}{number of threads to use if OpenMP is available.
#'     If \code{NULL}, the number is obtained from \code{self$nThreads}.}
#' }
#'
#' @examples
#' #Create founder haplotypes
#' founderPop = quickHaplo(nInd=10, nChr=1, segSites=10)
#'
#' #Set simulation parameters
#' SP = SimParam$new(founderPop)
#' \dontshow{SP$nThreads = 1L}
#' SP$addTraitADG(10, meanDD=0.5, varGxE=2)
#'
#' @seealso \code{\link{SimParam}}, which lists every method
#'
#' @name SimParam-addTraitADG
#' @aliases SimParam$addTraitADG
NULL

#' Add additive and epistatic traits with GxE
#'
#' @description
#' Randomly assigns eligible QTLs for one or more additive and epistasis
#' GxE traits. If simulating more than one trait, all traits will be pleiotropic
#' with correlated effects.
#'
#' @eval .simParamUsage("addTraitAEG")
#'
#' @section Arguments:
#' \describe{
#'   \item{\code{nQtlPerChr}}{number of QTLs per chromosome. Can be a single value or nChr values.}
#'   \item{\code{mean}}{a vector of requested founder means (mean genetic values) for one or more traits}
#'   \item{\code{var}}{a vector of desired additive or total genetic
#'     variances in the founder population for one or more traits, as
#'     \code{useVarA} chooses}
#'   \item{\code{relAA}}{ratio of additive-by-additive epistatic genetic variance
#'     to additive genetic variance used to sample epistatic genotypic effects,
#'     assuming a diploid population in Hardy-Weinberg and linkage equilibrium
#'     with allele frequencies of 0.5.
#'     The realized variance ratio in the founder population can differ.}
#'   \item{\code{varGxE}}{a vector of total genotype-by-environment variances for the traits}
#'   \item{\code{varEnv}}{a vector of environmental variances for one or more traits}
#'   \item{\code{corA}}{a matrix of correlations between additive genotypic effects}
#'   \item{\code{corAA}}{a matrix of correlations between additive-by-additive epistatic genotypic effects}
#'   \item{\code{corGxE}}{a matrix of correlations between genotype-by-environment genotypic effects}
#'   \item{\code{useVarA}}{if \code{TRUE}, scale genotypic effects to achieve
#'     the requested additive genetic variance (variance of breeding values)
#'     in the founder population.
#'     If \code{FALSE}, use total genetic variance (variance of genetic values).}
#'   \item{\code{gamma}}{should a gamma distribution be used instead of normal}
#'   \item{\code{shape}}{the shape parameter for the gamma distribution
#'     (the rate/scale parameter of the gamma distribution is accounted
#'     for via the desired level of genetic variance, the var argument)}
#'   \item{\code{force}}{should the check for a running simulation be
#'     ignored. Only set to TRUE if you know what you are doing.}
#'   \item{\code{name}}{optional name for trait(s)}
#'   \item{\code{nThreads}}{number of threads to use if OpenMP is available.
#'     If \code{NULL}, the number is obtained from \code{self$nThreads}.}
#' }
#'
#' @examples
#' #Create founder haplotypes
#' founderPop = quickHaplo(nInd=10, nChr=1, segSites=10)
#'
#' #Set simulation parameters
#' SP = SimParam$new(founderPop)
#' \dontshow{SP$nThreads = 1L}
#' SP$addTraitAEG(10, varGxE=2)
#'
#' @seealso \code{\link{SimParam}}, which lists every method
#'
#' @name SimParam-addTraitAEG
#' @aliases SimParam$addTraitAEG
NULL

#' Add additive, dominance and epistatic traits with GxE
#'
#' @description
#' Randomly assigns eligible QTLs for a trait with dominance,
#' epistasis and GxE.
#'
#' @eval .simParamUsage("addTraitADEG")
#'
#' @section Arguments:
#' \describe{
#'   \item{\code{nQtlPerChr}}{number of QTLs per chromosome. Can be a single
#'     value or nChr values.}
#'   \item{\code{mean}}{a vector of requested founder means (mean genetic values) for one or more traits}
#'   \item{\code{var}}{a vector of desired additive or total genetic
#'     variances in the founder population for one or more traits, as
#'     \code{useVarA} chooses}
#'   \item{\code{varGxE}}{a vector of total genotype-by-environment variances for the traits}
#'   \item{\code{varEnv}}{a vector of environmental variances for one or more traits}
#'   \item{\code{meanDD}}{mean dominance degree}
#'   \item{\code{varDD}}{variance of dominance degree}
#'   \item{\code{relAA}}{ratio of additive-by-additive epistatic genetic variance
#'     to additive genetic variance used to sample epistatic genotypic effects,
#'     assuming a diploid population in Hardy-Weinberg and linkage equilibrium
#'     with allele frequencies of 0.5.
#'     The realized variance ratio in the founder population can differ.}
#'   \item{\code{corA}}{a matrix of correlations between additive genotypic effects}
#'   \item{\code{corDD}}{a matrix of correlations between dominance degrees}
#'   \item{\code{corAA}}{a matrix of correlations between additive-by-additive epistatic genotypic effects}
#'   \item{\code{corGxE}}{a matrix of correlations between genotype-by-environment genotypic effects}
#'   \item{\code{useVarA}}{if \code{TRUE}, scale genotypic effects to achieve
#'     the requested additive genetic variance (variance of breeding values)
#'     in the founder population.
#'     If \code{FALSE}, use total genetic variance (variance of genetic values).}
#'   \item{\code{gamma}}{should a gamma distribution be used instead of normal}
#'   \item{\code{shape}}{the shape parameter for the gamma distribution
#'     (the rate/scale parameter of the gamma distribution is accounted
#'     for via the desired level of genetic variance, the var argument)}
#'   \item{\code{force}}{should the check for a running simulation be
#'     ignored. Only set to TRUE if you know what you are doing.}
#'   \item{\code{name}}{optional name for trait(s)}
#'   \item{\code{nThreads}}{number of threads to use if OpenMP is available.
#'     If \code{NULL}, the number is obtained from \code{self$nThreads}.}
#' }
#'
#' @examples
#' #Create founder haplotypes
#' founderPop = quickHaplo(nInd=10, nChr=1, segSites=10)
#'
#' #Set simulation parameters
#' SP = SimParam$new(founderPop)
#' \dontshow{SP$nThreads = 1L}
#' SP$addTraitADEG(10, meanDD=0.5, varGxE=2)
#'
#' @seealso \code{\link{SimParam}}, which lists every method
#'
#' @name SimParam-addTraitADEG
#' @aliases SimParam$addTraitADEG
NULL

#' Add additive traits with imprinting
#'
#' @description
#' Randomly assigns eligible QTLs for one or more traits with imprinting.
#' If simulating more than one trait, all traits will be pleiotropic
#' with correlated effects.
#'
#' @eval .simParamUsage("addTraitAI")
#'
#' @section Arguments:
#' \describe{
#'   \item{\code{nQtlPerChr}}{number of QTLs per chromosome. Can be a single value or nChr values.}
#'   \item{\code{mean}}{a vector of requested founder means (mean genetic values) for one or more traits}
#'   \item{\code{var}}{a vector of desired additive or total genetic
#'     variances in the founder population for one or more traits, as
#'     \code{useVarA} chooses}
#'   \item{\code{meanID}}{mean imprinting degree, the ratio of a locus's imprinting
#'     effect to its additive effect. With a degree of 1 only the paternal
#'     allele has an additive effect, with -1 only the maternal allele, and
#'     with 0 there is no imprinting. Degrees are drawn from a normal
#'     distribution. With a mean of 0 maternal and paternal alleles are
#'     favored equally often, with a positive mean the paternal allele has
#'     the larger effect on average, and with a negative mean the maternal
#'     allele.}
#'   \item{\code{varID}}{variance of imprinting degree. With \code{meanID}
#'     it sets how large the imprinting effects are, and with both 0
#'     there is no imprinting.}
#'   \item{\code{corA}}{a matrix of correlations between additive genotypic effects}
#'   \item{\code{corID}}{a matrix of correlations between imprinting degrees}
#'   \item{\code{useVarA}}{if \code{TRUE}, scale genotypic effects to achieve
#'     the requested additive genetic variance (variance of breeding values)
#'     in the founder population. Breeding values include imprinting
#'     only to the extent that maternal and paternal allele frequencies
#'     differ or, in polyploids, that maternal and paternal dosages differ
#'     in variance, which in founders depends on the arbitrary order of
#'     their haplotypes.
#'     If \code{FALSE}, use total genetic variance (variance of genetic values).}
#'   \item{\code{gamma}}{should a gamma distribution be used instead of normal}
#'   \item{\code{shape}}{the shape parameter for the gamma distribution
#'     (the rate/scale parameter of the gamma distribution is accounted
#'     for via the desired level of genetic variance, the var argument)}
#'   \item{\code{force}}{should the check for a running simulation be
#'     ignored. Only set to TRUE if you know what you are doing.}
#'   \item{\code{name}}{optional name for trait(s)}
#'   \item{\code{nThreads}}{number of threads to use if OpenMP is available.
#'     If \code{NULL}, the number is obtained from \code{self$nThreads}.}
#' }
#'
#' @details
#' With imprinting, the two heterozygotes of a diploid differ. For an
#' additive effect \eqn{a}, a dominance effect \eqn{d} and an imprinting effect
#' \eqn{i}, a heterozygote whose allele 1 came from its father has value
#' \eqn{d+i} and one whose allele 1 came from its mother has value \eqn{d-i}.
#' So a paternal allele has effect \eqn{a+i} and a maternal allele effect
#' \eqn{a-i}. For other ploidy levels the imprinting effect multiplies the
#' paternal less the maternal dosage, scaled by two over the ploidy level.
#'
#' The first half of an individual's haplotypes are maternal and the second
#' half paternal. In founders, which have no parents, the same order is used
#' although it is arbitrary. It is also arbitrary in individuals of ploidy two
#' or more made by \code{\link{reduceGenome}}, because all their haplotypes
#' come from one gamete. Inbred lines and doubled haploids have no
#' heterozygotes, so imprinting only shows in their crosses. The ploidy level
#' has to be even, and both parents of a cross need the same one. Imprinting
#' has no effect in haploids.
#'
#' See \code{\link{genParam}} for how imprinting enters the decomposition of
#' genetic values and variances.
#'
#' @examples
#' #Create founder haplotypes
#' founderPop = quickHaplo(nInd=10, nChr=1, segSites=10)
#'
#' #Set simulation parameters
#' SP = SimParam$new(founderPop)
#' \dontshow{SP$nThreads = 1L}
#' SP$addTraitAI(10, meanID=0.5)
#'
#' @seealso \code{\link{SimParam}}, which lists every method
#'
#' @name SimParam-addTraitAI
#' @aliases SimParam$addTraitAI
NULL

#' Add additive traits with dominance and imprinting
#'
#' @description
#' Randomly assigns eligible QTLs for one or more traits with dominance and imprinting.
#' If simulating more than one trait, all traits will be pleiotropic
#' with correlated effects.
#'
#' @eval .simParamUsage("addTraitADI")
#'
#' @section Arguments:
#' \describe{
#'   \item{\code{nQtlPerChr}}{number of QTLs per chromosome. Can be a single value or nChr values.}
#'   \item{\code{mean}}{a vector of requested founder means (mean genetic values) for one or more traits}
#'   \item{\code{var}}{a vector of desired additive or total genetic
#'     variances in the founder population for one or more traits, as
#'     \code{useVarA} chooses}
#'   \item{\code{meanDD}}{mean dominance degree}
#'   \item{\code{varDD}}{variance of dominance degree}
#'   \item{\code{meanID}}{mean imprinting degree, the ratio of a locus's imprinting
#'     effect to its additive effect. With a degree of 1 only the paternal
#'     allele has an additive effect, with -1 only the maternal allele, and
#'     with 0 there is no imprinting. Degrees are drawn from a normal
#'     distribution. With a mean of 0 maternal and paternal alleles are
#'     favored equally often, with a positive mean the paternal allele has
#'     the larger effect on average, and with a negative mean the maternal
#'     allele.}
#'   \item{\code{varID}}{variance of imprinting degree. With \code{meanID}
#'     it sets how large the imprinting effects are, and with both 0
#'     there is no imprinting.}
#'   \item{\code{corA}}{a matrix of correlations between additive genotypic effects}
#'   \item{\code{corDD}}{a matrix of correlations between dominance degrees}
#'   \item{\code{corID}}{a matrix of correlations between imprinting degrees}
#'   \item{\code{useVarA}}{if \code{TRUE}, scale genotypic effects to achieve
#'     the requested additive genetic variance (variance of breeding values)
#'     in the founder population. Breeding values include imprinting
#'     only to the extent that maternal and paternal allele frequencies
#'     differ or, in polyploids, that maternal and paternal dosages differ
#'     in variance, which in founders depends on the arbitrary order of
#'     their haplotypes.
#'     If \code{FALSE}, use total genetic variance (variance of genetic values).}
#'   \item{\code{gamma}}{should a gamma distribution be used instead of normal}
#'   \item{\code{shape}}{the shape parameter for the gamma distribution
#'     (the rate/scale parameter of the gamma distribution is accounted
#'     for via the desired level of genetic variance, the var argument)}
#'   \item{\code{force}}{should the check for a running simulation be
#'     ignored. Only set to TRUE if you know what you are doing.}
#'   \item{\code{name}}{optional name for trait(s)}
#'   \item{\code{nThreads}}{number of threads to use if OpenMP is available.
#'     If \code{NULL}, the number is obtained from \code{self$nThreads}.}
#' }
#'
#' @details
#' See \code{\link[=SimParam-addTraitAI]{addTraitAI}} for how imprinting is
#' modeled.
#'
#' @examples
#' #Create founder haplotypes
#' founderPop = quickHaplo(nInd=10, nChr=1, segSites=10)
#'
#' #Set simulation parameters
#' SP = SimParam$new(founderPop)
#' \dontshow{SP$nThreads = 1L}
#' SP$addTraitADI(10, meanDD=0.5, meanID=0.5)
#'
#' @seealso \code{\link{SimParam}}, which lists every method
#'
#' @name SimParam-addTraitADI
#' @aliases SimParam$addTraitADI
NULL

#' Add additive traits with epistasis and imprinting
#'
#' @description
#' Randomly assigns eligible QTLs for one or more traits with epistasis and imprinting.
#' If simulating more than one trait, all traits will be pleiotropic
#' with correlated effects.
#'
#' @eval .simParamUsage("addTraitAEI")
#'
#' @section Arguments:
#' \describe{
#'   \item{\code{nQtlPerChr}}{number of QTLs per chromosome. Can be a single value or nChr values.}
#'   \item{\code{mean}}{a vector of requested founder means (mean genetic values) for one or more traits}
#'   \item{\code{var}}{a vector of desired additive or total genetic
#'     variances in the founder population for one or more traits, as
#'     \code{useVarA} chooses}
#'   \item{\code{meanID}}{mean imprinting degree, the ratio of a locus's imprinting
#'     effect to its additive effect. With a degree of 1 only the paternal
#'     allele has an additive effect, with -1 only the maternal allele, and
#'     with 0 there is no imprinting. Degrees are drawn from a normal
#'     distribution. With a mean of 0 maternal and paternal alleles are
#'     favored equally often, with a positive mean the paternal allele has
#'     the larger effect on average, and with a negative mean the maternal
#'     allele.}
#'   \item{\code{varID}}{variance of imprinting degree. With \code{meanID}
#'     it sets how large the imprinting effects are, and with both 0
#'     there is no imprinting.}
#'   \item{\code{relAA}}{ratio of additive-by-additive epistatic genetic variance
#'     to additive genetic variance used to sample epistatic genotypic effects,
#'     assuming a diploid population in Hardy-Weinberg and linkage equilibrium
#'     with allele frequencies of 0.5.
#'     The realized variance ratio in the founder population can differ.}
#'   \item{\code{corA}}{a matrix of correlations between additive genotypic effects}
#'   \item{\code{corID}}{a matrix of correlations between imprinting degrees}
#'   \item{\code{corAA}}{a matrix of correlations between additive-by-additive epistatic genotypic effects}
#'   \item{\code{useVarA}}{if \code{TRUE}, scale genotypic effects to achieve
#'     the requested additive genetic variance (variance of breeding values)
#'     in the founder population. Breeding values include imprinting
#'     only to the extent that maternal and paternal allele frequencies
#'     differ or, in polyploids, that maternal and paternal dosages differ
#'     in variance, which in founders depends on the arbitrary order of
#'     their haplotypes.
#'     If \code{FALSE}, use total genetic variance (variance of genetic values).}
#'   \item{\code{gamma}}{should a gamma distribution be used instead of normal}
#'   \item{\code{shape}}{the shape parameter for the gamma distribution
#'     (the rate/scale parameter of the gamma distribution is accounted
#'     for via the desired level of genetic variance, the var argument)}
#'   \item{\code{force}}{should the check for a running simulation be
#'     ignored. Only set to TRUE if you know what you are doing.}
#'   \item{\code{name}}{optional name for trait(s)}
#'   \item{\code{nThreads}}{number of threads to use if OpenMP is available.
#'     If \code{NULL}, the number is obtained from \code{self$nThreads}.}
#' }
#'
#' @details
#' See \code{\link[=SimParam-addTraitAI]{addTraitAI}} for how imprinting is
#' modeled.
#'
#' @examples
#' #Create founder haplotypes
#' founderPop = quickHaplo(nInd=10, nChr=1, segSites=10)
#'
#' #Set simulation parameters
#' SP = SimParam$new(founderPop)
#' \dontshow{SP$nThreads = 1L}
#' SP$addTraitAEI(10, meanID=0.5, relAA=0.1)
#'
#' @seealso \code{\link{SimParam}}, which lists every method
#'
#' @name SimParam-addTraitAEI
#' @aliases SimParam$addTraitAEI
NULL

#' Add additive traits with dominance, epistasis and imprinting
#'
#' @description
#' Randomly assigns eligible QTLs for one or more traits with dominance, epistasis and imprinting.
#' If simulating more than one trait, all traits will be pleiotropic
#' with correlated effects.
#'
#' @eval .simParamUsage("addTraitADEI")
#'
#' @section Arguments:
#' \describe{
#'   \item{\code{nQtlPerChr}}{number of QTLs per chromosome. Can be a single value or nChr values.}
#'   \item{\code{mean}}{a vector of requested founder means (mean genetic values) for one or more traits}
#'   \item{\code{var}}{a vector of desired additive or total genetic
#'     variances in the founder population for one or more traits, as
#'     \code{useVarA} chooses}
#'   \item{\code{meanDD}}{mean dominance degree}
#'   \item{\code{varDD}}{variance of dominance degree}
#'   \item{\code{meanID}}{mean imprinting degree, the ratio of a locus's imprinting
#'     effect to its additive effect. With a degree of 1 only the paternal
#'     allele has an additive effect, with -1 only the maternal allele, and
#'     with 0 there is no imprinting. Degrees are drawn from a normal
#'     distribution. With a mean of 0 maternal and paternal alleles are
#'     favored equally often, with a positive mean the paternal allele has
#'     the larger effect on average, and with a negative mean the maternal
#'     allele.}
#'   \item{\code{varID}}{variance of imprinting degree. With \code{meanID}
#'     it sets how large the imprinting effects are, and with both 0
#'     there is no imprinting.}
#'   \item{\code{relAA}}{ratio of additive-by-additive epistatic genetic variance
#'     to additive genetic variance used to sample epistatic genotypic effects,
#'     assuming a diploid population in Hardy-Weinberg and linkage equilibrium
#'     with allele frequencies of 0.5.
#'     The realized variance ratio in the founder population can differ.}
#'   \item{\code{corA}}{a matrix of correlations between additive genotypic effects}
#'   \item{\code{corDD}}{a matrix of correlations between dominance degrees}
#'   \item{\code{corID}}{a matrix of correlations between imprinting degrees}
#'   \item{\code{corAA}}{a matrix of correlations between additive-by-additive epistatic genotypic effects}
#'   \item{\code{useVarA}}{if \code{TRUE}, scale genotypic effects to achieve
#'     the requested additive genetic variance (variance of breeding values)
#'     in the founder population. Breeding values include imprinting
#'     only to the extent that maternal and paternal allele frequencies
#'     differ or, in polyploids, that maternal and paternal dosages differ
#'     in variance, which in founders depends on the arbitrary order of
#'     their haplotypes.
#'     If \code{FALSE}, use total genetic variance (variance of genetic values).}
#'   \item{\code{gamma}}{should a gamma distribution be used instead of normal}
#'   \item{\code{shape}}{the shape parameter for the gamma distribution
#'     (the rate/scale parameter of the gamma distribution is accounted
#'     for via the desired level of genetic variance, the var argument)}
#'   \item{\code{force}}{should the check for a running simulation be
#'     ignored. Only set to TRUE if you know what you are doing.}
#'   \item{\code{name}}{optional name for trait(s)}
#'   \item{\code{nThreads}}{number of threads to use if OpenMP is available.
#'     If \code{NULL}, the number is obtained from \code{self$nThreads}.}
#' }
#'
#' @details
#' See \code{\link[=SimParam-addTraitAI]{addTraitAI}} for how imprinting is
#' modeled.
#'
#' @examples
#' #Create founder haplotypes
#' founderPop = quickHaplo(nInd=10, nChr=1, segSites=10)
#'
#' #Set simulation parameters
#' SP = SimParam$new(founderPop)
#' \dontshow{SP$nThreads = 1L}
#' SP$addTraitADEI(10, meanDD=0.5, meanID=0.5, relAA=0.1)
#'
#' @seealso \code{\link{SimParam}}, which lists every method
#'
#' @name SimParam-addTraitADEI
#' @aliases SimParam$addTraitADEI
NULL

#' Add an additive and dominance trait by an alternative method
#'
#' @description
#' An alternative method for adding a trait with additive and dominance genotypic effects
#' to an AlphaSimR simulation. The function attempts to create a trait matching
#' user defined values for number of QTL, inbreeding depression, additive genetic
#' variance and dominance genetic variance.
#'
#' @eval .simParamUsage("altAddTraitAD")
#'
#' @section Arguments:
#' \describe{
#'   \item{\code{nQtlPerChr}}{number of QTLs per chromosome.
#'     Can be a single value or nChr values.}
#'   \item{\code{mean}}{requested founder mean (mean genetic value) of the trait}
#'   \item{\code{varA}}{desired additive variance}
#'   \item{\code{varD}}{desired dominance variance}
#'   \item{\code{inbrDepr}}{desired inbreeding depression, see details}
#'   \item{\code{limMeanDD}}{limits for meanDD, see details}
#'   \item{\code{limVarDD}}{limits for varDD, see details}
#'   \item{\code{silent}}{should summary details be printed to the console}
#'   \item{\code{force}}{should the check for a running simulation be
#'     ignored. Only set to TRUE if you know what you are doing.}
#'   \item{\code{name}}{optional name for trait}
#'   \item{\code{nThreads}}{number of threads to use if OpenMP is available.
#'     If \code{NULL}, the number is obtained from \code{self$nThreads}.}
#' }
#'
#' @details
#' This function will always add a trait to 'SimParam', unless an error occurs
#' with picking QTLs. The resulting trait will always have the requested founder mean and
#' additive genetic variance. However, it may not have the desired values for
#' inbreeding depression and dominance variance. Thus, it is strongly recommended
#' to check the output printed to the console to determine how close the trait's
#' parameters came to these desired values.
#'
#' The mean and additive genetic variance will always be achieved exactly. The
#' function attempts to achieve the desired dominance variance and inbreeding
#' depression while staying within the user supplied constraints for the
#' acceptable range of dominance degree mean and variance. If the desired values
#' are not being achieved, the acceptable range needs to be increased and/or the
#' number of QTL may need to be increased. There are no limits to setting the
#' range for dominance degree mean and variance, but care should be taken
#' with regard to the biological feasibility of the limits that are supplied.
#' The default limits were somewhat arbitrarily set, so I make no claim as to
#' how reasonable these limits are for routine use.
#'
#' Inbreeding depression in this function is defined as the difference in mean
#' genetic value between a population with the same allele frequency as the
#' reference population (population used to initialize SimParam) in
#' Hardy-Weinberg equilibrium compared to a population with the same allele
#' frequency that is fully inbred. This is equivalent to the amount the mean of
#' a population increases when going from an inbreeding coefficient of 1 (fully
#' inbred) to a population with an inbreeding coefficient of 0 (Hardy-Weinberg
#' equilibrium). Note that the sign of the value should (usually) be positive.
#' This corresponds to a detrimental effect of inbreeding when higher values of
#' the trait are considered biologically beneficial.
#'
#' Summary information on this trait is printed to the console when silent=FALSE.
#' The summary information reports the inbreeding depression and dominance
#' variance for the population as well as the dominance degree mean and variance
#' applied to the trait.
#'
#' @examples
#' #Create founder haplotypes
#' founderPop = quickHaplo(nInd=100, nChr=1, segSites=100)
#'
#' #Set simulation parameters
#' SP = SimParam$new(founderPop)
#' \dontshow{SP$nThreads = 1L}
#' SP$altAddTraitAD(nQtlPerChr=10, mean=0, varA=1, varD=0.05, inbrDepr=0.2)
#'
#' @seealso \code{\link{SimParam}}, which lists every method
#'
#' @name SimParam-altAddTraitAD
#' @aliases SimParam$altAddTraitAD
NULL

#' Add a trait from a LociMap
#'
#' @description
#' Manually add a new trait to the simulation. Trait must
#' be formatted as a \code{\link{LociMap-class}}. If the
#' trait is not already formatted, consider using importTrait.
#'
#' @eval .simParamUsage("manAddTrait")
#'
#' @section Arguments:
#' \describe{
#'   \item{\code{lociMap}}{a new object descended from
#'     \code{\link{LociMap-class}}}
#'   \item{\code{varE}}{default error variance for phenotype, optional}
#'   \item{\code{force}}{should the check for a running simulation be
#'     ignored. Only set to TRUE if you know what you are doing}
#'   \item{\code{nThreads}}{number of threads to use if OpenMP is available.
#'     If \code{NULL}, the number is obtained from \code{self$nThreads}.}
#' }
#'
#' @seealso \code{\link{SimParam}}, which lists every method
#'
#' @name SimParam-manAddTrait
#' @aliases SimParam$manAddTrait
NULL

#' Import traits from QTL effects
#'
#' @description
#' Manually add a new trait(s) to the simulation. Unlike the
#' manAddTrait function, this function does not require
#' formatting the trait as a \code{\link{LociMap-class}}.
#' The formatting is performed automatically for the user,
#' with more user friendly data.frames or matrices taken as
#' inputs. This function works for A, AD, AE and ADE trait types, with or
#' without imprinting.
#'
#' @eval .simParamUsage("importTrait")
#'
#' @section Arguments:
#' \describe{
#'   \item{\code{markerNames}}{a vector of unique names for the QTL}
#'   \item{\code{addEff}}{a matrix of additive genotypic effects (nLoci x nTraits).
#'     Alternatively, a vector of length nLoci can be supplied for
#'     a single trait.}
#'   \item{\code{domEff}}{optional dominance genotypic effects for each locus
#'     (nLoci x nTraits, or a vector of length nLoci for a single trait)}
#'   \item{\code{intercept}}{optional trait intercepts in the genotypic parameterization}
#'   \item{\code{name}}{optional name(s) for the trait(s)}
#'   \item{\code{varE}}{default error variance for phenotype, optional}
#'   \item{\code{force}}{should the check for a running simulation be
#'     ignored. Only set to TRUE if you know what you are doing}
#'   \item{\code{nThreads}}{number of threads to use if OpenMP is available.
#'     If \code{NULL}, the number is obtained from \code{self$nThreads}.}
#'   \item{\code{epiPairs}}{optional two-column matrix or data.frame of marker
#'     names, with one row for each pair of loci that interact through
#'     additive-by-additive epistasis. Must be supplied with \code{epiEff}.}
#'   \item{\code{epiEff}}{optional additive-by-additive epistatic genotypic
#'     effects, a matrix with one row for each row of \code{epiPairs} and
#'     one column for each trait. Alternatively, a vector of length
#'     \code{nrow(epiPairs)} can be supplied for a single trait.}
#'   \item{\code{impEff}}{optional imprinting genotypic effects for each locus
#'     (nLoci x nTraits, or a vector of length nLoci for a single trait). See
#'     \code{\link[=SimParam-addTraitAI]{addTraitAI}} for what they mean.}
#' }
#'
#' @details See \code{vignette("traits", package = "AlphaSimR")} for the
#' implemented trait model and genotypic effects.
#'
#' Supplying \code{epiPairs} and \code{epiEff} creates an AE trait,
#' or an ADE trait when \code{domEff} is also supplied. The epistatic
#' model only allows interactions between pairs of loci, and every
#' marker in \code{markerNames} must appear in exactly one pair, so
#' \code{nrow(epiPairs)} is half of \code{length(markerNames)}. The two
#' markers in a pair may be on different chromosomes. All traits
#' imported in one call share the same pairs, with effects taken from
#' the corresponding column of \code{epiEff}. Markers do not need to be
#' given in map order; the pairs are matched to the loci by name after
#' the loci are put in map order.
#'
#' @examples
#' #Create founder haplotypes
#' founderPop = quickHaplo(nInd=10, nChr=2, segSites=10)
#'
#' #Set simulation parameters
#' SP = SimParam$new(founderPop)
#' \dontshow{SP$nThreads = 1L}
#'
#' #Import an AE trait, with one pair spanning both chromosomes
#' SP$importTrait(markerNames=c("1_1","1_5","2_3","2_8"),
#'                addEff=c(1,-1,0.5,0.5),
#'                epiPairs=rbind(c("1_1","1_5"),
#'                               c("2_3","2_8")),
#'                epiEff=c(0.2,-0.4),
#'                name="AE")
#'
#' #Import an ADE trait
#' SP$importTrait(markerNames=c("1_2","1_4","2_1","2_6"),
#'                addEff=c(1,-1,0.5,0.5),
#'                domEff=c(0.3,0.1,0,0.2),
#'                epiPairs=rbind(c("1_2","2_6"),
#'                               c("1_4","2_1")),
#'                epiEff=c(0.5,0.1),
#'                name="ADE")
#'
#' @seealso \code{\link{SimParam}}, which lists every method
#'
#' @name SimParam-importTrait
#' @aliases SimParam$importTrait
NULL

#' Set default error variances
#'
#' @description Defines default values for error
#' variances used in \code{\link{setPheno}}. These defaults
#' will be used to automatically generate phenotypes when new
#' populations are created. See the details section of \code{\link{setPheno}}
#' for more information about each argument and how they
#' should be used.
#'
#' @eval .simParamUsage("setVarE")
#'
#' @section Arguments:
#' \describe{
#'   \item{\code{h2}}{a vector of desired narrow-sense heritabilities}
#'   \item{\code{H2}}{a vector of desired broad-sense heritabilities}
#'   \item{\code{varE}}{a vector or matrix of error variances}
#'   \item{\code{corE}}{an optional matrix of error correlations}
#' }
#'
#' @examples
#' #Create founder haplotypes
#' founderPop = quickHaplo(nInd=10, nChr=1, segSites=10)
#'
#' #Set simulation parameters
#' SP = SimParam$new(founderPop)
#' \dontshow{SP$nThreads = 1L}
#' SP$addTraitA(10)
#' SP$setVarE(h2=0.5)
#'
#' @seealso \code{\link{SimParam}}, which lists every method
#'
#' @name SimParam-setVarE
#' @aliases SimParam$setVarE
NULL

#' Set default error correlations
#'
#' @description Defines a correlation structure for default
#' error variances. You must call \code{setVarE} first to define
#' the default error variances.
#'
#' @eval .simParamUsage("setCorE")
#'
#' @section Arguments:
#' \describe{
#'   \item{\code{corE}}{a correlation matrix for the error variances}
#' }
#'
#' @examples
#' #Create founder haplotypes
#' founderPop = quickHaplo(nInd=10, nChr=1, segSites=10)
#'
#' #Set simulation parameters
#' SP = SimParam$new(founderPop)
#' \dontshow{SP$nThreads = 1L}
#' SP$addTraitA(10, mean=c(0,0), var=c(1,1), corA=diag(2))
#' SP$setVarE(varE=c(1,1))
#' E = 0.5*diag(2)+0.5 #Positively correlated error
#' SP$setCorE(E)
#'
#' @seealso \code{\link{SimParam}}, which lists every method
#'
#' @name SimParam-setCorE
#' @aliases SimParam$setCorE
NULL

#' Restrict which segregating sites can be SNPs or QTL
#'
#' @description Sets restrictions on which segregating sites can
#' serve as a SNP and/or QTL. The default behavior of AlphaSimR is
#' to randomly sample QTL or SNP from all eligible sites and then
#' mark the sampled sites ineligible to be sampled as the other
#' type (e.g. if a site is sampled as a QTL it will be marked as
#' ineligible to be sampled as a SNP). This behavior is designed
#' to produce the most challenging scenario for genomic selection
#' when the markers used for prediction are not causal.
#'
#' Setting overlap=TRUE will prevent the addition of loci to the
#' ineligible list, but it won't remove sites already added to these
#' lists. Thus, timing of when restrSegSites is called matters. It
#' should be called before any addTrait or addSnpChip functions with
#' the overlap=TRUE argument to freely allow loci to overlap.
#'
#' The minQtlPerChr and minSnpPerChr arguments can be used with
#' overlap=FALSE to preallocate sites as QTL and SNP respectively. This
#' option is useful when simulating multiple traits and/or SNP chips,
#' because it can be used to guarantee that enough eligible sites are
#' available when running addTrait and or addSnpChip functions.
#'
#' @eval .simParamUsage("restrSegSites")
#'
#' @section Arguments:
#' \describe{
#'   \item{\code{minQtlPerChr}}{the minimum number of segregating sites for
#'     QTLs. Can be a single value or a vector of values for each chromosome.}
#'   \item{\code{minSnpPerChr}}{the minimum number of segregating sites for SNPs.
#'     Can be a single value or a vector of values for each chromosome.}
#'   \item{\code{excludeQtl}}{an optional vector of segregating site names to
#'     exclude from consideration as a viable QTL.}
#'   \item{\code{excludeSnp}}{an optional vector of segregating site names to
#'     exclude from consideration as a viable SNP.}
#'   \item{\code{overlap}}{should SNP and QTL sites be allowed to overlap.}
#'   \item{\code{minSnpFreq}}{minimum allowable frequency for SNP loci.
#'     No minimum SNP frequency is used if value is NULL.}
#' }
#'
#' @examples
#' #Create founder haplotypes
#' founderPop = quickHaplo(nInd=10, nChr=1, segSites=10)
#'
#' #Set simulation parameters
#' SP = SimParam$new(founderPop)
#' \dontshow{SP$nThreads = 1L}
#' SP$restrSegSites(minQtlPerChr=5, minSnpPerChr=5)
#'
#' @seealso \code{\link{SimParam}}, which lists every method
#'
#' @name SimParam-restrSegSites
#' @aliases SimParam$restrSegSites
NULL

#' Add a SNP chip
#'
#' @description
#' Randomly assigns eligible SNPs to a SNP chip
#'
#' @eval .simParamUsage("addSnpChip")
#'
#' @section Arguments:
#' \describe{
#'   \item{\code{nSnpPerChr}}{number of SNPs per chromosome.
#'     Can be a single value or nChr values.}
#'   \item{\code{minSnpFreq}}{minimum allowable frequency for SNP loci.
#'     If NULL, no minimum frequency is used.}
#'   \item{\code{refPop}}{reference population for calculating SNP
#'     frequency. If NULL, the founder population is used.}
#'   \item{\code{name}}{optional name for chip}
#' }
#'
#' @examples
#' #Create founder haplotypes
#' founderPop = quickHaplo(nInd=10, nChr=1, segSites=10)
#'
#' #Set simulation parameters
#' SP = SimParam$new(founderPop)
#' \dontshow{SP$nThreads = 1L}
#' SP$addSnpChip(10)
#'
#' @seealso \code{\link{SimParam}}, which lists every method
#'
#' @name SimParam-addSnpChip
#' @aliases SimParam$addSnpChip
NULL

#' Add a SNP chip by marker name
#'
#' @description
#' Assigns SNPs to a SNP chip by supplying marker names. This function does
#' check against excluded SNPs and will not add the SNPs to the list of
#' excluded QTL for the purpose of avoiding overlap between SNPs and QTL.
#' Excluding these SNPs from being used as QTL can be accomplished using
#' the excludeQtl argument in SimParam's restrSegSites function.
#'
#' @eval .simParamUsage("addSnpChipByName")
#'
#' @section Arguments:
#' \describe{
#'   \item{\code{markers}}{a vector of names for the markers}
#'   \item{\code{name}}{optional name for chip}
#' }
#'
#' @examples
#' #Create founder haplotypes
#' founderPop = quickHaplo(nInd=10, nChr=1, segSites=10)
#'
#' #Set simulation parameters
#' SP = SimParam$new(founderPop)
#' \dontshow{SP$nThreads = 1L}
#' SP$addSnpChipByName(c("1_1","1_3"))
#'
#' @seealso \code{\link{SimParam}}, which lists every method
#'
#' @name SimParam-addSnpChipByName
#' @aliases SimParam$addSnpChipByName
NULL

#' Add structured SNP chips
#'
#' @description
#' Randomly selects the number of snps in structure and then
#' assigns them to chips based on structure
#'
#' @eval .simParamUsage("addStructuredSnpChip")
#'
#' @section Arguments:
#' \describe{
#'   \item{\code{nSnpPerChr}}{number of SNPs per chromosome.
#'     Can be a single value or nChr values.}
#'   \item{\code{structure}}{a logical matrix, or a matrix of 0 and 1.
#'     Rows are SNP chips and columns are SNPs, \code{sum(nSnpPerChr)} of
#'     them. If a value is \code{TRUE} or 1, that SNP is on that chip.}
#'   \item{\code{force}}{should the check for a running simulation be
#'     ignored. Only set to TRUE if you know what you are doing.}
#' }
#'
#' @seealso \code{\link{SimParam}}, which lists every method
#'
#' @name SimParam-addStructuredSnpChip
#' @aliases SimParam$addStructuredSnpChip
NULL

#' Set founder haplotypes
#'
#' @description
#' Allows for the manual setting of founder haplotypes. This functionality
#' is not fully documented, because it is still experimental.
#'
#' It needs recombination tracking, and must be called after the founders
#' have been created, such as with \code{\link{newPop}}, and before any
#' other individuals are. The haplotypes replace the IBD haplotypes of
#' those founders.
#'
#' @eval .simParamUsage("setFounderHap")
#'
#' @section Arguments:
#' \describe{
#'   \item{\code{hapMap}}{a list of founder haplotypes, one per individual in
#'     the order of their internal IDs, or named by internal ID}
#' }
#'
#' @seealso \code{\link{SimParam}}, which lists every method
#'
#' @name SimParam-setFounderHap
#' @aliases SimParam$setFounderHap
NULL

#' Set the female to male recombination ratio
#'
#' @description Set the relative recombination rates between males
#' and females. This allows for sex-specific recombination rates,
#' under the assumption of equivalent recombination landscapes.
#'
#' @eval .simParamUsage("setRecombRatio")
#'
#' @section Arguments:
#' \describe{
#'   \item{\code{femaleRatio}}{relative ratio of recombination in females compared to
#'     males. A value of 2 indicates twice as much recombination in females. The
#'     value must be greater than 0. (default is 1)}
#' }
#'
#' @examples
#' #Create founder haplotypes
#' founderPop = quickHaplo(nInd=10, nChr=1, segSites=10)
#'
#' #Set simulation parameters
#' SP = SimParam$new(founderPop)
#' \dontshow{SP$nThreads = 1L}
#' SP$setRecombRatio(2) #Twice as much recombination in females
#'
#' @seealso \code{\link{SimParam}}, which lists every method
#'
#' @name SimParam-setRecombRatio
#' @aliases SimParam$setRecombRatio
NULL

#' Replace the genetic map
#'
#' @description
#' Replaces existing genetic map.
#'
#' @eval .simParamUsage("switchGenMap")
#'
#' @section Arguments:
#' \describe{
#'   \item{\code{genMap}}{a list of length nChr containing
#'     numeric vectors for the absolute position of each segregating
#'     site on a chromosome.}
#'   \item{\code{centromere}}{a numeric vector of centromere
#'     positions. If NULL, the centromeres are assumed to
#'     be metacentric, sitting at half of each chromosome's
#'     genetic length.}
#'   \item{\code{genLen}}{an optional vector of chromosome genetic
#'     lengths in Morgans, either one value or one per chromosome.
#'     Each must be at least the position of the chromosome's
#'     last locus. If NULL, each chromosome ends at its last locus.}
#' }
#'
#' @seealso \code{\link{SimParam}}, which lists every method
#'
#' @name SimParam-switchGenMap
#' @aliases SimParam$switchGenMap
NULL

#' Replace the female genetic map
#'
#' @description
#' Replaces existing female genetic map.
#'
#' @eval .simParamUsage("switchFemaleMap")
#'
#' @section Arguments:
#' \describe{
#'   \item{\code{genMap}}{a list of length nChr containing
#'     numeric vectors for the absolute position of each segregating
#'     site on a chromosome.}
#'   \item{\code{centromere}}{a numeric vector of centromere
#'     positions. If NULL, the centromeres are assumed to
#'     be metacentric, sitting at half of each chromosome's
#'     genetic length.}
#'   \item{\code{genLen}}{an optional vector of chromosome genetic
#'     lengths in Morgans, either one value or one per chromosome.
#'     Each must be at least the position of the chromosome's
#'     last locus. If NULL, each chromosome ends at its last locus.}
#' }
#'
#' @seealso \code{\link{SimParam}}, which lists every method
#'
#' @name SimParam-switchFemaleMap
#' @aliases SimParam$switchFemaleMap
NULL

#' Replace the male genetic map
#'
#' @description
#' Replaces existing male genetic map.
#'
#' @eval .simParamUsage("switchMaleMap")
#'
#' @section Arguments:
#' \describe{
#'   \item{\code{genMap}}{a list of length nChr containing
#'     numeric vectors for the absolute position of each segregating
#'     site on a chromosome.}
#'   \item{\code{centromere}}{a numeric vector of centromere
#'     positions. If NULL, the centromeres are assumed to
#'     be metacentric, sitting at half of each chromosome's
#'     genetic length.}
#'   \item{\code{genLen}}{an optional vector of chromosome genetic
#'     lengths in Morgans, either one value or one per chromosome.
#'     Each must be at least the position of the chromosome's
#'     last locus. If NULL, each chromosome ends at its last locus.}
#' }
#'
#' @seealso \code{\link{SimParam}}, which lists every method
#'
#' @name SimParam-switchMaleMap
#' @aliases SimParam$switchMaleMap
NULL

#' Replace a trait
#'
#' @description
#' Switch a trait in the simulation.
#'
#' @eval .simParamUsage("switchTrait")
#'
#' @section Arguments:
#' \describe{
#'   \item{\code{traitPos}}{an integer or a trait name indicating which trait
#'     to switch}
#'   \item{\code{lociMap}}{a new object descended from
#'     \code{\link{LociMap-class}}}
#'   \item{\code{varE}}{default error variance for phenotype, optional}
#'   \item{\code{force}}{should the check for a running simulation be
#'     ignored. Only set to TRUE if you know what you are doing}
#'   \item{\code{nThreads}}{number of threads to use if OpenMP is available.
#'     If \code{NULL}, the number is obtained from \code{self$nThreads}.}
#' }
#'
#' @seealso \code{\link{SimParam}}, which lists every method
#'
#' @name SimParam-switchTrait
#' @aliases SimParam$switchTrait
NULL

#' Remove a trait
#'
#' @description
#' Remove a trait from the simulation
#'
#' @eval .simParamUsage("removeTrait")
#'
#' @section Arguments:
#' \describe{
#'   \item{\code{traits}}{an integer vector or a character vector of trait
#'     names indicating which traits to remove}
#'   \item{\code{force}}{should the check for a running simulation be
#'     ignored. Only set to TRUE if you know what you are doing}
#' }
#'
#' @seealso \code{\link{SimParam}}, which lists every method
#'
#' @name SimParam-removeTrait
#' @aliases SimParam$removeTrait
NULL

#' Rescale traits
#'
#' @description
#' Linearly scales all traits to achieve desired
#' values of means and variances in the founder population.
#'
#' @eval .simParamUsage("rescaleTraits")
#'
#' @section Arguments:
#' \describe{
#'   \item{\code{mean}}{a vector of requested mean genetic values in the
#'     founder population, one per trait or a single value for every trait}
#'   \item{\code{var}}{a vector of requested genetic variances in the
#'     founder population, one per trait or a single value for every trait}
#'   \item{\code{varEnv}}{a vector of new environmental variances for traits
#'     with GxE. If \code{NULL}, 0 is used unless \code{varGxE} is also
#'     \code{NULL}.}
#'   \item{\code{varGxE}}{a vector of new GxE variances. If \code{NULL},
#'     1e-6 is used unless \code{varEnv} is also \code{NULL}. When both are
#'     \code{NULL}, the GxE effects are left as they are.}
#'   \item{\code{useVarA}}{if \code{TRUE}, scale genotypic effects to achieve
#'     the requested additive genetic variance (variance of breeding values)
#'     in the founder population.
#'     If \code{FALSE}, use total genetic variance (variance of genetic values).}
#'   \item{\code{nThreads}}{number of threads to use if OpenMP is available.
#'     If \code{NULL}, the number is obtained from \code{self$nThreads}.}
#' }
#'
#' @note
#' By default the founder population is the population used to
#' initialize the SimParam object. This population can be changed by
#' replacing the population in the founderPop slot. You must run
#' \code{\link{resetPop}} on any existing populations to obtain the
#' new trait values. The error variances are not rescaled, so set them
#' again with \code{\link[=SimParam-setVarE]{setVarE}} before generating
#' phenotypes.
#'
#' @examples
#' #Create founder haplotypes
#' founderPop = quickHaplo(nInd=10, nChr=1, segSites=10)
#'
#' #Set simulation parameters
#' SP = SimParam$new(founderPop)
#' \dontshow{SP$nThreads = 1L}
#' SP$addTraitA(10)
#'
#' #Create population
#' pop = newPop(founderPop, simParam=SP)
#' meanG(pop)
#'
#' #Change mean to 1
#' SP$rescaleTraits(mean=1)
#' #Run resetPop for change to take effect
#' pop = resetPop(pop, simParam=SP)
#' meanG(pop)
#'
#' @seealso \code{\link{SimParam}}, which lists every method
#'
#' @name SimParam-rescaleTraits
#' @aliases SimParam$rescaleTraits
NULL
