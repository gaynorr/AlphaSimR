# The LociMap superclass contains SNP/QTL locations
# Trait classes add QTL effects

#LociMap----
#' @title Loci metadata
#'
#' @description used for both SNPs and QTLs
#'
#' @slot nLoci total number of loci
#' @slot lociPerChr number of loci per chromosome
#' @slot lociLoc index of loci within each chromosome's segregating sites
#' @slot name optional name for LociMap object
#'
#' @export
setClass("LociMap",
         slots=c(nLoci="integer",
                 lociPerChr="integer",
                 lociLoc="integer",
                 name="character"),
         prototype=list(name=NA_character_))

setValidity("LociMap",function(object){
  errors = character()
  if(object@nLoci!=sum(object@lociPerChr)){
    errors = c(errors,"nLoci!=sum(lociPerChr)")
  }
  if(object@nLoci!=length(object@lociLoc)){
    errors = c(errors,"nLoci!=length(lociLoc)")
  }
  if(length(errors)==0){
    return(TRUE)
  }else{
    return(errors)
  }
})

# Whether a trait has effects of the type held in the slot name, such as
# "domEff". The slots of effects a trait does not have are empty. The slot is
# looked for before it is read, so that a trait saved by a version of the
# package in which it had no such slot can still be used.
.hasEffect = function(trait, name){
  .hasSlot(trait, name) && length(slot(trait, name))>0L
}

#TraitA----
#' @title Additive trait
#'
#' @description Extends \code{\link{LociMap-class}}
#' to model additive traits
#'
#' @details
#' Trait effects and intercept are parameters of the trait model described in
#' \code{vignette("traits", package = "AlphaSimR")}.
#' Multiplying effects by the corresponding scaled genotype dosages from a population
#' gives corresponding contributions to genetic values.
#'
#' @slot addEff additive genotypic effects
#' @slot intercept trait intercept in the genotypic parameterization of genetic values
#'   calibrated to obtain the requested founder mean
#'
#' @export
setClass("TraitA",
         slots=c(addEff="numeric",
                 intercept="numeric"),
         contains="LociMap")

setValidity("TraitA",function(object){
  errors = character()
  if(object@nLoci!=length(object@addEff)){
    errors = c(errors,"nLoci!=length(addEff)")
  }
  if(length(errors)==0){
    return(TRUE)
  }else{
    return(errors)
  }
})

#TraitA2----
#' @title Sex specific additive trait
#'
#' @description Extends \code{\link{TraitA-class}}
#' to model separate additive effects for parent of
#' origin. Used exclusively for genomic selection.
#'
#' @details
#' Trait effects and intercept are parameters of the trait model described in
#' \code{vignette("traits", package = "AlphaSimR")}.
#' Multiplying effects by the corresponding scaled genotype dosages from a population
#' gives corresponding contributions to genetic values.
#'
#' @slot addEffMale additive genotypic effects of paternally inherited alleles
#'
#' @export
setClass("TraitA2",
         slots=c(addEffMale="numeric"),
         contains="TraitA")

setValidity("TraitA2",function(object){
  errors = character()
  if(object@nLoci!=length(object@addEffMale)){
    errors = c(errors,"nLoci!=length(addEffMale)")
  }
  if(length(errors)==0){
    return(TRUE)
  }else{
    return(errors)
  }
})

#TraitAE----
#' @title Additive and epistatic trait
#'
#' @description Extends \code{\link{TraitA-class}}
#' to add epistasis
#'
#' @details
#' Trait effects and intercept are parameters of the trait model described in
#' \code{vignette("traits", package = "AlphaSimR")}.
#' Multiplying effects by the corresponding scaled genotype dosages from a population
#' gives corresponding contributions to genetic values.
#'
#' @slot epiEff additive-by-additive epistatic genotypic effects
#'
#' @export
setClass("TraitAE",
         slots=c(epiEff="matrix"),
         contains="TraitA")

# Validity checks of the epistatic effects shared by TraitAE and TraitADE
.checkEpiEff = function(object){
  errors = character()
  if(object@nLoci!=(2*nrow(object@epiEff))){
    errors = c(errors,"nLoci!=2*nrow(epiEff)")
  }
  if(ncol(object@epiEff)!=3){
    errors = c(errors,"ncol(epiEff)!=3")
  }else{
    # Every locus must belong to exactly one pair; pair and row order are arbitrary.
    loci = as.vector(object@epiEff[,1:2,drop=FALSE])
    if(!is.numeric(loci) || any(!is.finite(loci)) ||
       !identical(sort(as.numeric(loci)), as.numeric(seq_len(object@nLoci)))){
      errors = c(errors,"epiEff columns 1 and 2 must contain each locus index as numeric 1:nLoci exactly once")
    }
  }
  return(errors)
}

setValidity("TraitAE",function(object){
  errors = .checkEpiEff(object)
  if(length(errors)==0){
    return(TRUE)
  }else{
    return(errors)
  }
})

#TraitAD----
#' @title Additive and dominance trait
#'
#' @description Extends \code{\link{TraitA-class}}
#' to add dominance
#'
#' @details
#' Trait effects and intercept are parameters of the trait model described in
#' \code{vignette("traits", package = "AlphaSimR")}.
#' Multiplying effects by the corresponding scaled genotype dosages from a population
#' gives corresponding contributions to genetic values.
#'
#' @slot domEff dominance genotypic effects
#'
#' @export
setClass("TraitAD",
         slots=c(domEff="numeric"),
         contains="TraitA")

setValidity("TraitAD",function(object){
  errors = character()
  if(object@nLoci!=length(object@domEff)){
    errors = c(errors,"nLoci!=length(domEff)")
  }
  if(length(errors)==0){
    return(TRUE)
  }else{
    return(errors)
  }
})

#TraitA2D----
#' @title Sex specific additive and dominance trait
#'
#' @description Extends \code{\link{TraitA2-class}}
#' to add dominance
#'
#' @details
#' Trait effects and intercept are parameters of the trait model described in
#' \code{vignette("traits", package = "AlphaSimR")}.
#' Multiplying effects by the corresponding scaled genotype dosages from a population
#' gives corresponding contributions to genetic values.
#'
#' @slot domEff dominance genotypic effects
#'
#' @export
setClass("TraitA2D",
         slots=c(domEff="numeric"),
         contains="TraitA2")

setValidity("TraitA2D",function(object){
  errors = character()
  if(object@nLoci!=length(object@domEff)){
    errors = c(errors,"nLoci!=length(domEff)")
  }
  if(length(errors)==0){
    return(TRUE)
  }else{
    return(errors)
  }
})

#TraitADE----
#' @title Additive, dominance, and epistatic trait
#'
#' @description Extends \code{\link{TraitAD-class}}
#' to add epistasis
#'
#' @details
#' Trait effects and intercept are parameters of the trait model described in
#' \code{vignette("traits", package = "AlphaSimR")}.
#' Multiplying effects by the corresponding scaled genotype dosages from a population
#' gives corresponding contributions to genetic values.
#'
#' @slot epiEff additive-by-additive epistatic genotypic effects
#'
#' @export
setClass("TraitADE",
         slots=c(epiEff="matrix"),
         contains="TraitAD")

setValidity("TraitADE",function(object){
  errors = .checkEpiEff(object)
  if(length(errors)==0){
    return(TRUE)
  }else{
    return(errors)
  }
})

#Traits with imprinting----

# Validity check of the imprinting effects shared by the trait classes below
.checkImpEff = function(object){
  if(object@nLoci!=length(object@impEff)){
    return("nLoci!=length(impEff)")
  }
  return(TRUE)
}

#' @title Additive and imprinting trait
#'
#' @description Extends \code{\link{TraitA-class}}
#' to add imprinting
#'
#' @details
#' Trait effects and intercept are parameters of the trait model described in
#' \code{vignette("traits", package = "AlphaSimR")}.
#' Multiplying effects by the corresponding scaled genotype dosages from a population
#' gives corresponding contributions to genetic values.
#' Imprinting effects multiply the paternal less the maternal dosage, scaled
#' by two over the ploidy level.
#'
#' @slot impEff imprinting genotypic effects
#'
#' @export
setClass("TraitAI",
         slots=c(impEff="numeric"),
         contains="TraitA")

setValidity("TraitAI",.checkImpEff)

#' @title Additive, dominance, and imprinting trait
#'
#' @description Extends \code{\link{TraitAD-class}}
#' to add imprinting
#'
#' @details
#' Trait effects and intercept are parameters of the trait model described in
#' \code{vignette("traits", package = "AlphaSimR")}.
#' Multiplying effects by the corresponding scaled genotype dosages from a population
#' gives corresponding contributions to genetic values.
#' Imprinting effects multiply the paternal less the maternal dosage, scaled
#' by two over the ploidy level.
#'
#' @slot impEff imprinting genotypic effects
#'
#' @export
setClass("TraitADI",
         slots=c(impEff="numeric"),
         contains="TraitAD")

setValidity("TraitADI",.checkImpEff)

#' @title Additive, epistatic, and imprinting trait
#'
#' @description Extends \code{\link{TraitAE-class}}
#' to add imprinting
#'
#' @details
#' Trait effects and intercept are parameters of the trait model described in
#' \code{vignette("traits", package = "AlphaSimR")}.
#' Multiplying effects by the corresponding scaled genotype dosages from a population
#' gives corresponding contributions to genetic values.
#' Imprinting effects multiply the paternal less the maternal dosage, scaled
#' by two over the ploidy level.
#'
#' @slot impEff imprinting genotypic effects
#'
#' @export
setClass("TraitAEI",
         slots=c(impEff="numeric"),
         contains="TraitAE")

setValidity("TraitAEI",.checkImpEff)

#' @title Additive, dominance, epistatic, and imprinting trait
#'
#' @description Extends \code{\link{TraitADE-class}}
#' to add imprinting
#'
#' @details
#' Trait effects and intercept are parameters of the trait model described in
#' \code{vignette("traits", package = "AlphaSimR")}.
#' Multiplying effects by the corresponding scaled genotype dosages from a population
#' gives corresponding contributions to genetic values.
#' Imprinting effects multiply the paternal less the maternal dosage, scaled
#' by two over the ploidy level.
#'
#' @slot impEff imprinting genotypic effects
#'
#' @export
setClass("TraitADEI",
         slots=c(impEff="numeric"),
         contains="TraitADE")

setValidity("TraitADEI",.checkImpEff)

#TraitAG----
#' @title Additive and GxE trait
#'
#' @description Extends \code{\link{TraitA-class}}
#' to add GxE effects
#'
#' @details
#' Trait effects and intercept are parameters of the trait model described in
#' \code{vignette("traits", package = "AlphaSimR")}.
#' Multiplying effects by the corresponding scaled genotype dosages from a population
#' gives corresponding contributions to genetic values.
#'
#' @slot gxeEff genotype-by-environment genotypic effects
#' @slot gxeInt GxE intercept
#' @slot envVar Environmental variance
#'
#' @export
setClass("TraitAG",
         slots=c(gxeEff="numeric",
                 gxeInt="numeric",
                 envVar="numeric"),
         contains="TraitA")

setValidity("TraitAG",function(object){
  errors = character()
  if(object@nLoci!=length(object@gxeEff)){
    errors = c(errors,"nLoci!=length(gxeEff)")
  }
  if(length(errors)==0){
    return(TRUE)
  }else{
    return(errors)
  }
})

#TraitAEG----
#' @title Additive, epistasis and GxE trait
#'
#' @description Extends \code{\link{TraitAE-class}}
#' to add GxE effects
#'
#' @details
#' Trait effects and intercept are parameters of the trait model described in
#' \code{vignette("traits", package = "AlphaSimR")}.
#' Multiplying effects by the corresponding scaled genotype dosages from a population
#' gives corresponding contributions to genetic values.
#'
#' @slot gxeEff genotype-by-environment genotypic effects
#' @slot gxeInt GxE intercept
#' @slot envVar Environmental variance
#'
#' @export
setClass("TraitAEG",
         slots=c(gxeEff="numeric",
                 gxeInt="numeric",
                 envVar="numeric"),
         contains="TraitAE")

setValidity("TraitAEG",function(object){
  errors = character()
  if(object@nLoci!=length(object@gxeEff)){
    errors = c(errors,"nLoci!=length(gxeEff)")
  }
  if(length(errors)==0){
    return(TRUE)
  }else{
    return(errors)
  }
})

#TraitADG----
#' @title Additive, dominance and GxE trait
#'
#' @description Extends \code{\link{TraitAD-class}}
#' to add GxE effects
#'
#' @details
#' Trait effects and intercept are parameters of the trait model described in
#' \code{vignette("traits", package = "AlphaSimR")}.
#' Multiplying effects by the corresponding scaled genotype dosages from a population
#' gives corresponding contributions to genetic values.
#'
#' @slot gxeEff genotype-by-environment genotypic effects
#' @slot gxeInt GxE intercept
#' @slot envVar Environmental variance
#'
#' @export
setClass("TraitADG",
         slots=c(gxeEff="numeric",
                 gxeInt="numeric",
                 envVar="numeric"),
         contains="TraitAD")

setValidity("TraitADG",function(object){
  errors = character()
  if(object@nLoci!=length(object@gxeEff)){
    errors = c(errors,"nLoci!=length(gxeEff)")
  }
  if(length(errors)==0){
    return(TRUE)
  }else{
    return(errors)
  }
})

#TraitADEG----
#' @title Additive, dominance, epistasis, and GxE trait
#'
#' @description Extends \code{\link{TraitADE-class}}
#' to add GxE effects
#'
#' @details
#' Trait effects and intercept are parameters of the trait model described in
#' \code{vignette("traits", package = "AlphaSimR")}.
#' Multiplying effects by the corresponding scaled genotype dosages from a population
#' gives corresponding contributions to genetic values.
#'
#' @slot gxeEff genotype-by-environment genotypic effects
#' @slot gxeInt GxE intercept
#' @slot envVar Environmental variance
#'
#' @export
setClass("TraitADEG",
         slots=c(gxeEff="numeric",
                 gxeInt="numeric",
                 envVar="numeric"),
         contains="TraitADE")

setValidity("TraitADEG",function(object){
  errors = character()
  if(object@nLoci!=length(object@gxeEff)){
    errors = c(errors,"nLoci!=length(gxeEff)")
  }
  if(length(errors)==0){
    return(TRUE)
  }else{
    return(errors)
  }
})
