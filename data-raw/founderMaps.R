# Makes R/sysdata.rda, the measured recombination maps used by the presets of
# simFounders. Run from the package's top directory.
#
# chickenMaps.csv was calculated from additional file 5 of Elferink et al.
# (2010, BMC Genetics 11:11, doi:10.1186/1471-2156-11-11), which is available
# under the Creative Commons Attribution license. The file has the
# recombination in bins of about 500 kb for two chicken populations. Both
# populations and both sexes were averaged and the rates were summed along
# each chromosome. Positions are shares of the chromosome's physical length
# (phys) and genetic length (gen). Five percent of each map was spread evenly
# along the chromosome, because no crossovers were seen in five percent of
# the genome and that means a low rate rather than none.
maps = read.csv("data-raw/chickenMaps.csv")
.founderMaps = list(
  chicken = lapply(split(maps[,c("phys","gen")], maps$chr), function(x){
    rownames(x) = NULL
    x
  }))
save(.founderMaps, file="R/sysdata.rda", version=2, compress="xz")
