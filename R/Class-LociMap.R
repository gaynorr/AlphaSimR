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

#Trait----
#' @title Trait
#'
#' @description Extends \code{\link{LociMap-class}}
#' to hold the effects of a trait's QTL. Every trait has additive effects.
#' The slots of any other effects are empty in a trait that does not have
#' them.
#'
#' @details
#' Trait effects and intercept are parameters of the trait model described in
#' \code{vignette("traits", package = "AlphaSimR")}.
#' Multiplying effects by the corresponding scaled genotype dosages from a population
#' gives corresponding contributions to genetic values.
#' Imprinting effects multiply the paternal less the maternal dosage, scaled
#' by two over the ploidy level.
#'
#' Separate additive effects for each parent are used by genomic selection
#' models. A trait with them can also have dominance effects, but not
#' epistatic, imprinting or GxE effects. Imprinting effects can not be
#' combined with GxE effects.
#'
#' @slot addEff additive genotypic effects. If \code{addEffMale} is not
#'   empty, those of maternally inherited alleles.
#' @slot addEffMale additive genotypic effects of paternally inherited
#'   alleles, or empty if alleles from both parents have the effects in
#'   \code{addEff}
#' @slot domEff dominance genotypic effects, or empty for a trait without
#'   dominance
#' @slot epiEff additive-by-additive epistatic genotypic effects, or a matrix
#'   without rows for a trait without epistasis. Each row is a pair of loci,
#'   with the positions of the two loci among the trait's loci in the first
#'   two columns and the effect in the third. Every locus must be in exactly
#'   one pair.
#' @slot impEff imprinting genotypic effects, or empty for a trait without
#'   imprinting
#' @slot gxeEff genotype-by-environment genotypic effects, or empty for a
#'   trait without GxE
#' @slot gxeInt GxE intercept, or empty for a trait without GxE
#' @slot envVar environmental variance, or empty for a trait without GxE
#' @slot intercept trait intercept in the genotypic parameterization of genetic values
#'   calibrated to obtain the requested founder mean
#'
#' @export
setClass("Trait",
         slots=c(addEff="numeric",
                 addEffMale="numeric",
                 domEff="numeric",
                 epiEff="matrix",
                 impEff="numeric",
                 gxeEff="numeric",
                 gxeInt="numeric",
                 envVar="numeric",
                 intercept="numeric"),
         prototype=list(epiEff=matrix(numeric(), nrow=0L, ncol=3L)),
         contains="LociMap")

# Validity checks of a trait's epistatic effects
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

setValidity("Trait",function(object){
  errors = character()
  if(object@nLoci!=length(object@addEff)){
    errors = c(errors,"nLoci!=length(addEff)")
  }
  if(length(object@intercept)!=1L){
    errors = c(errors,"length(intercept)!=1")
  }
  # The remaining effects are empty in a trait that does not have them
  for(i in c("addEffMale","domEff","impEff","gxeEff")){
    if(.hasEffect(object,i) && object@nLoci!=length(slot(object,i))){
      errors = c(errors,paste0("nLoci!=length(",i,")"))
    }
  }
  if(.hasEffect(object,"epiEff")){
    errors = c(errors,.checkEpiEff(object))
  }
  # Without GxE effects the other two would be ignored without a warning
  nGxe = as.integer(.hasEffect(object,"gxeEff"))
  if(length(object@gxeInt)!=nGxe || length(object@envVar)!=nGxe){
    errors = c(errors,"gxeInt and envVar must have one value each with gxeEff and none without it")
  }
  # Combinations that the functions working out genetic values and
  # variances do not support
  if(.hasEffect(object,"addEffMale") &&
     (.hasEffect(object,"epiEff") || .hasEffect(object,"impEff") ||
      .hasEffect(object,"gxeEff"))){
    errors = c(errors,"addEffMale can not be combined with epiEff, impEff or gxeEff")
  }
  if(.hasEffect(object,"impEff") && .hasEffect(object,"gxeEff")){
    errors = c(errors,"impEff can not be combined with gxeEff")
  }
  if(length(errors)==0){
    return(TRUE)
  }else{
    return(errors)
  }
})
