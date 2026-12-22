# Names the type of a trait by the effects it has, in the letters of the ADEGI
# framework described in the traits vignette
traitType = function(trait) {
  has = function(name) AlphaSimR:::.hasEffect(trait, name)
  paste0("A",
         if (has("domEff")) "D",
         if (has("epiEff")) "E",
         if (has("gxeEff")) "G",
         if (has("impEff")) "I")
}
