# RawPop -----------------------------------------------------------------------

#' @title Raw Population
#'
#' @description
#' The raw population class contains only genotype data.
#'
#' @param object a \code{RawPop} object
#' @param x a \code{RawPop} object
#' @param i index of individuals
#' @param ... additional \code{RawPop} objects
#'
#' @slot nInd number of individuals
#' @slot nChr number of chromosomes
#' @slot ploidy level of ploidy
#' @slot nLoci number of loci per chromosome
#' @slot geno list of \code{nChr} length containing chromosome genotypes.
#' Each element is a three dimensional array of raw values.
#' The array dimensions are \code{nLoci} by \code{ploidy} by \code{nInd}.
#'
#' @export
setClass("RawPop",
         slots=c(nInd="integer",
                 nChr="integer",
                 ploidy="integer",
                 nLoci="integer",
                 geno="list"))

# Genome keys ------------------------------------------------------------------

# When a SimParam's genoStorage is "founder", a population's geno slot holds
# a GenomeKeys object in place of genotypes: for each individual, the key of
# its genome in the SimParam's store and the tag of the batch that made the
# key (see newGenomeTag in src/genomeStore.cpp). It is a list, so it fits
# the slot, but not a list of chromosomes, so code that expects genotypes
# fails on it rather than reading something else as genotypes. The class has
# to be registered with its parent for S4 to accept it in a slot of class
# "list".
setOldClass(c("GenomeKeys", "list"))

# Builds a GenomeKeys object
.genomeKeys = function(key, tag){
  structure(list(key=as.integer(key), tag=as.integer(tag)),
            class=c("GenomeKeys", "list"))
}

# Is a geno list a GenomeKeys object?
.isGenomeKeys = function(geno){
  inherits(geno, "GenomeKeys")
}

# Joins GenomeKeys objects in order
.mergeGenomeKeys = function(keyList){
  .genomeKeys(unlist(lapply(keyList, `[[`, "key"), use.names=FALSE),
              unlist(lapply(keyList, `[[`, "tag"), use.names=FALSE))
}

# Collects the genome keys of populations, given in a list that may also
# hold MultiPops, lists of populations and GenomeKeys objects, into one
# GenomeKeys object without repeats. Used by SimParam$pruneGenomes. A
# repeat is the same key with the same tag: the same key with another tag
# comes from another SimParam, and has to be kept for the SimParam's check
# to refuse it.
.collectGenomeKeys = function(x){
  keyList = list()
  addKeys = function(y){
    if(is.null(y)){
      # Nothing to add
    }else if(.isGenomeKeys(y)){
      keyList[[length(keyList)+1L]] <<- y
    }else if(is(y, "MultiPop")){
      lapply(y@pops, addKeys)
    }else if(is(y, "Pop")){
      if(!.isGenomeKeys(y@geno)){
        stop("a population holds its own genotypes, so it is not one ",
             "made with genoStorage = \"founder\"", call.=FALSE)
      }
      keyList[[length(keyList)+1L]] <<- y@geno
    }else if(is.list(y)){
      lapply(y, addKeys)
    }else{
      stop("expected populations, but got an object of class ",
           class(y)[1L], call.=FALSE)
    }
    invisible(NULL)
  }
  addKeys(x)
  keys = .mergeGenomeKeys(keyList)
  take = !duplicated(cbind(keys$key, keys$tag))
  .genomeKeys(keys$key[take], keys$tag[take])
}

validRawPop = function(object){
  errors = character()
  if(.isGenomeKeys(object@geno)){
    # Only a Pop holds genome keys. That cannot be checked here, because
    # validObject runs this method on the object coerced to a RawPop.
    if(object@nChr!=length(object@nLoci)){
      errors = c(errors,"nChr!=length(nLoci)")
    }
    if(length(object@geno$key)!=object@nInd ||
       length(object@geno$tag)!=object@nInd){
      errors = c(errors,"nInd does not match the number of genome keys")
    }
    if(length(errors)==0){
      return(TRUE)
    }else{
      return(errors)
    }
  }
  if(object@nChr!=length(object@geno)){
    errors = c(errors,"nChr!=length(geno)")
  }
  if(object@nChr!=length(object@nLoci)){
    errors = c(errors,"nChr!=length(nLoci)")
  }
  for(i in seq_len(object@nChr)){
    DIM1 = object@nLoci[i]%/%8L + (object@nLoci[i]%%8L > 0L)
    if(DIM1!=dim(object@geno[[i]])[1]){
      errors = c(errors,
                 paste0("nLoci[",i,
                        "]!=dim(geno[[",i,
                        "]][1]"))
    }
    if(object@ploidy!=dim(object@geno[[i]])[2]){
      errors = c(errors,
                 paste0("ploidy!=dim(geno[[",i,
                        "]][2]"))
    }
    if(object@nInd!=dim(object@geno[[i]])[3]){
      errors = c(errors,
                 paste0("nInd!=dim(geno[[",i,
                        "]][3]"))
    }
  }
  if(length(errors)==0){
    return(TRUE)
  }else{
    return(errors)
  }
}

setValidity("RawPop", validRawPop)

# Builds a RawPop or a Pop from its slots, as new() does and with the same
# checks, but much faster. new() spends most of its time in the machinery of
# validObject, finding the checks of each class and converting the object to
# each, rather than in the checks themselves. That took most of the time of
# making a few individuals, as code that loops over families does.
.buildPop = function(Class, ...){
  object = new(Class)
  slots = list(...)
  for(i in names(slots)){
    # Checks the class of the slot's value
    slot(object, i) = slots[[i]]
  }
  isValid = isTRUE(validRawPop(object)) &&
    (Class=="RawPop" || isTRUE(validPop(object)))
  if(!isValid){
    # Gives the error that new() would
    validObject(object)
  }
  return(object)
}

# The [ and [<- methods of the population classes carry an explicit alias
# in the short form, such as [,RawPop-method. Matrix defines [ methods over
# all four of its arguments, and once its namespace is loaded, as pkgload
# loads it for roxygen, new [ methods are stored with the full signature and
# roxygen names their aliases [,RawPop,ANY,ANY,ANY-method. An installed
# AlphaSimR does not load Matrix, so its methods keep the short signature,
# and R CMD check reports them as undocumented without the short alias.
#' @describeIn RawPop Extract RawPop by index
#' @aliases [,RawPop-method
setMethod("[",
          signature(x = "RawPop"),
          function(x, i){
            if(any(abs(i)>x@nInd)){
              stop("Trying to select invalid individuals")
            }
            x@geno = .subsetGeno(x@geno, i)
            x@nInd = dim(x@geno[[1]])[3]
            return(x)
          }
)


#' @describeIn RawPop Combine multiple RawPops
setMethod("c",
          signature(x = "RawPop"),
          function (x, ...){
            for(y in list(...)){
              if(is(y,"NULL")){
                # Do nothing
              }else{
                # Strict class equality, not inherits() or is(): a MapPop
                # extends RawPop, and combining one here would build a
                # RawPop and silently drop its genetic map. The class is
                # read into a variable so that the comparison is not a
                # class() == string test, which R CMD check rejects.
                # as.character drops the package attribute an S4 class
                # carries, which identical() would otherwise compare too.
                yClass = as.character(class(y))
                if(!identical(yClass,"RawPop")){
                  stop("All arguments must be a RawPop")
                }
                if(x@nChr!=y@nChr){
                  stop("nChr does not match")
                }
                if(x@ploidy!=y@ploidy){
                  stop("ploidy does not match")
                }
                if(!all(x@nLoci==y@nLoci)){
                  stop("nLoci does not match")
                }
                x@nInd = x@nInd+y@nInd
                geno = mergeGeno(x@geno,y@geno)
                dim(geno) = NULL # Account for matrix bug in RcppArmadillo
                x@geno = geno
              }
            }
            return(x)
          }
)

#' @describeIn RawPop Show population summary
setMethod("show",
          signature(object = "RawPop"),
          function (object){
            cat("An object of class",
                classLabel(class(object)), "\n")
            cat("Ploidy:", object@ploidy,"\n")
            cat("Individuals:", object@nInd,"\n")
            cat("Chromosomes:", object@nChr,"\n")
            cat("Loci:", sum(object@nLoci),"\n")
            invisible()
          }
)

#' @describeIn RawPop Test if object is of a RawPop class
#' @export
isRawPop = function(x) {
  ret = is(x, class2 = "RawPop")
  return(ret)
}

# MapPop -----------------------------------------------------------------------

#' @title Raw population with genetic map
#'
#' @description
#' Extends \code{\link{RawPop-class}} with a genetic map.
#' This is the first object created in a simulation. It is used
#' for creating initial populations and setting traits in the
#' \code{\link{SimParam}}.
#'
#' @param x a \code{MapPop} object
#' @param i index of individuals
#' @param ... additional \code{MapPop} objects
#'
#' @slot genMap list of chromosome genetic maps
#' @slot centromere vector of centromere positions
#' @slot inbred indicates whether the individuals are fully inbred
#' @slot genLen vector of chromosome genetic lengths in Morgans. A
#' chromosome runs from position 0 to its genetic length, which can lie
#' past its last locus. An empty vector means each chromosome ends at its
#' last locus.
#'
#' @export
setClass("MapPop",
         slots=c(genMap="list",
                 centromere="numeric",
                 inbred="logical",
                 genLen="numeric"),
         contains="RawPop")

setValidity("MapPop",function(object){
  errors = character()
  if(object@nChr!=length(object@genMap)){
    errors = c(errors,"nInd!=length(id)")
  }
  for(i in seq_len(object@nChr)){
    if(object@nLoci[i]!=length(object@genMap[[i]])){
      errors = c(errors,
                 paste0("nLoci[",i,"]!=length(genMap[[",i,"]]"))
    }
  }
  # A MapPop saved before genLen existed has no slot, and one built
  # directly with new() may leave it empty. Both mean that each chromosome
  # ends at its last locus, so neither is an error.
  if(.hasSlot(object,"genLen") && length(object@genLen)>0L){
    if(length(object@genLen)!=object@nChr){
      errors = c(errors,"length(genLen)!=nChr")
    }else{
      lastLocus = .lastLocus(object@genMap)
      if(any(!is.finite(object@genLen)) ||
         any(object@genLen<lastLocus)){
        errors = c(errors,
                   "genLen must be finite and at least the last locus position")
      }
    }
  }
  if(length(errors)==0){
    return(TRUE)
  }else{
    return(errors)
  }
})

#' @describeIn MapPop Extract MapPop by index
#' @aliases [,MapPop-method
setMethod("[",
          signature(x = "MapPop"),
          function(x, i){
            if(any(abs(i)>x@nInd)){
              stop("Trying to select invalid individuals")
            }
            x@geno = .subsetGeno(x@geno, i)
            x@nInd = dim(x@geno[[1]])[3]
            return(x)
          }
)

#' @describeIn MapPop Combine multiple MapPops
setMethod("c",
          signature(x = "MapPop"),
          function (x, ...){
            for(y in list(...)){
              if(is(y,"NULL")){
                # Do nothing
              }else{
                # See the note in the RawPop method above: strict class
                # equality is required here, and it is written this way to
                # avoid a class() == string comparison.
                yClass = as.character(class(y))
                if(!identical(yClass,"MapPop")){
                  stop("All arguments must be a MapPop")
                }
                if(x@nChr!=y@nChr){
                  stop("nChr does not match")
                }
                if(x@ploidy!=y@ploidy){
                  stop("ploidy does not match")
                }
                if(!all(x@nLoci==y@nLoci)){
                  stop("nLoci does not match")
                }
                if(!isTRUE(all.equal(x@genMap, y@genMap))){
                  stop("genMap does not match")
                }
                if(!isTRUE(all.equal(.getGenLen(x), .getGenLen(y)))){
                  stop("genLen does not match")
                }
                x@nInd = x@nInd+y@nInd
                geno = mergeGeno(x@geno,y@geno)
                dim(geno) = NULL # Account for matrix bug in RcppArmadillo
                x@geno = geno
                x@inbred = x@inbred & y@inbred
              }
            }
            return(x)
          }
)

# The position of each chromosome's last locus, or 0 for a chromosome with
# no loci
.lastLocus = function(genMap){
  return(vapply(genMap,
                function(x) if(length(x)>0L) max(x) else 0,
                numeric(1), USE.NAMES=FALSE))
}

# The genetic length of each chromosome of a MapPop. A MapPop saved before
# genLen existed has no slot, and one built directly with new() may leave it
# empty, so both fall back to the position of the last locus.
.getGenLen = function(mapPop){
  if(.hasSlot(mapPop,"genLen") && length(mapPop@genLen)>0L){
    return(unname(mapPop@genLen))
  }
  return(.lastLocus(mapPop@genMap))
}

#' @describeIn MapPop Test if object is of a MapPop class
#' @export
isMapPop = function(x) {
  ret = is(x, class2 = "MapPop")
  return(ret)
}

# NamedMapPop ------------------------------------------------------------------

#' @title Raw population with genetic map and id
#'
#' @description
#' Extends \code{\link{MapPop-class}} with id, mother and father.
#'
#' @param x a \code{NamedMapPop} object
#' @param i index of individuals
#' @param ... additional \code{NamedMapPop} objects
#'
#' @slot id an individual's identifier
#' @slot mother the identifier of the individual's mother
#' @slot father the identifier of the individual's father
#'
#' @export
setClass("NamedMapPop",
         slots=c(id="character",
                 mother="character",
                 father="character"),
         contains="MapPop")

setValidity("NamedMapPop",function(object){
  errors = character()
  # Read in a single pass, and separately only if that pass finds something
  if(any(grepl(" ",c(object@id,object@mother,object@father),fixed=TRUE))){
    if(any(grepl(" ",object@id,fixed=TRUE))){
      errors = c(errors,"id can not contain spaces")
    }
    if(any(grepl(" ",object@mother,fixed=TRUE))){
      errors = c(errors,"mother can not contain spaces")
    }
    if(any(grepl(" ",object@father,fixed=TRUE))){
      errors = c(errors,"father can not contain spaces")
    }
  }
  if(object@nInd!=length(object@id)){
    errors = c(errors,"nInd!=length(id)")
  }
  if(object@nInd!=length(object@mother)){
    errors = c(errors,"nInd!=length(mother)")
  }
  if(object@nInd!=length(object@father)){
    errors = c(errors,"nInd!=length(father)")
  }
  if(length(errors)==0){
    return(TRUE)
  }else{
    return(errors)
  }
})

#' @describeIn NamedMapPop Extract NamedMapPop by index or id
#' @aliases [,NamedMapPop-method
setMethod("[",
          signature(x = "NamedMapPop"),
          function(x, i){
            # A NamedMapPop carries IDs, so it is subset by ID in the same
            # way as a Pop. A MapPop has no IDs and stays index only.
            if(is.character(i)){
              i = match(i, x@id)
              if(any(is.na(i))){
                stop("Trying to select invalid individuals")
              }
            }else{
              if(any(abs(i)>x@nInd)){
                stop("Trying to select invalid individuals")
              }
            }
            x@geno = .subsetGeno(x@geno, i)
            x@nInd = dim(x@geno[[1]])[3]
            x@id = x@id[i]
            x@mother = x@mother[i]
            x@father = x@father[i]
            return(x)
          }
)

#' @describeIn NamedMapPop Combine multiple NamedMapPops
setMethod("c",
          signature(x = "NamedMapPop"),
          function (x, ...){
            for(y in list(...)){
              if(is(y,"NULL")){
                # Do nothing
              }else{
                if(!is(y,"NamedMapPop")){
                  stop("All arguments must be a NamedMapPop")
                }
                if(x@nChr!=y@nChr){
                  stop("nChr does not match")
                }
                if(x@ploidy!=y@ploidy){
                  stop("ploidy does not match")
                }
                if(!all(x@nLoci==y@nLoci)){
                  stop("nLoci does not match")
                }
                if(!isTRUE(all.equal(x@genMap, y@genMap))){
                  stop("genMap does not match")
                }
                if(!isTRUE(all.equal(.getGenLen(x), .getGenLen(y)))){
                  stop("genLen does not match")
                }
                x@nInd = x@nInd+y@nInd
                x@id = c(x@id, y@id)
                x@mother = c(x@mother, y@mother)
                x@father = c(x@father, y@father)
                geno = mergeGeno(x@geno,y@geno)
                dim(geno) = NULL # Account for matrix bug in RcppArmadillo
                x@geno = geno
                x@inbred = x@inbred & y@inbred
              }
            }
            return(x)
          }
)

#' @title Combine MapPop chromosomes
#'
#' @description
#' Merges the chromosomes of multiple \code{\link{MapPop-class}} or
#' \code{\link{NamedMapPop-class}} objects.
#' Each MapPop must have the same number of individuals and the same
#' ploidy. If two
#' chromosomes have the same name, the chromosomes are renamed with their
#' numbers in the result, and if two loci have the same name, every locus
#' is renamed with its chromosome's name and its position on it, as in
#' "2_15".
#'
#' @param ... \code{\link{MapPop-class}} or \code{\link{NamedMapPop-class}}
#' objects to be combined
#'
#' @return Returns an object of \code{\link{MapPop-class}}
#'
#' @examples
#' pop1 = quickHaplo(nInd=10, nChr=1, segSites=10)
#' pop2 = quickHaplo(nInd=10, nChr=1, segSites=10)
#'
#' combinedPop = cChr(pop1, pop2)
#'
#' @export
cChr = function(...){
  for(y in list(...)){
    if(is(y,"NULL")){
      #Do nothing
    }else{
      if(!is(y,"MapPop")) stop("All arguments must be a MapPop")
      if(!exists("x",inherits=FALSE)){
        x = y
      }else{
        if(x@nInd!=y@nInd){
          stop("nInd does not match")
        }
        if(x@ploidy!=y@ploidy){
          stop("ploidy does not match")
        }
        # Read before the maps are joined, because an empty genLen is
        # filled in from the maps
        genLen = c(.getGenLen(x),.getGenLen(y))
        x@nChr = x@nChr+y@nChr
        x@geno = c(x@geno,y@geno)
        x@genMap = c(x@genMap,y@genMap)
        x@genLen = genLen
        x@centromere = c(x@centromere,y@centromere)
        x@nLoci = c(x@nLoci,y@nLoci)
        x@inbred = x@inbred & y@inbred
      }
    }
  }
  # Chromosomes and loci are found by name, as in addSnpChipByName and
  # importTrait, so the names have to stay unique. Populations made apart,
  # such as two from quickHaplo, all start their numbering at 1.
  if(anyDuplicated(names(x@genMap))){
    names(x@genMap) = as.character(seq_len(x@nChr))
  }
  lociNames = unlist(lapply(x@genMap, names), use.names=FALSE)
  if(anyDuplicated(lociNames)){
    for(i in seq_len(x@nChr)){
      names(x@genMap[[i]]) = paste(names(x@genMap)[i],
                                   seq_along(x@genMap[[i]]), sep="_")
    }
  }
  return(x)
}

#' @describeIn NamedMapPop Test if object is a NamedMapPop class
#' @export
isNamedMapPop = function(x) {
  ret = is(x, class2 = "NamedMapPop")
  return(ret)
}

# Pop --------------------------------------------------------------------------

#' @title Population
#'
#' @description
#' Extends \code{\link{RawPop-class}} with sex, genetic values,
#' phenotypes, and pedigrees.
#'
#' @param object a \code{Pop} object
#' @param x a \code{Pop} object
#' @param i index of individuals
#' @param ... additional \code{Pop} objects
#'
#' @slot id an individual's identifier
#' @slot iid an individual's internal identifier
#' @slot mother the identifier of the individual's mother
#' @slot father the identifier of the individual's father
#' @slot sex sex of individuals: "M" for males, "F" for females,
#'   and "H" for hermaphrodites
#' @slot nTraits number of traits
#' @slot gv matrix of genetic values. When using GxE traits,
#'   gv reflects gv when p=0.5. Dimensions are nInd by nTraits.
#' @slot pheno matrix of phenotypic values. Dimensions are nInd by nTraits.
#' @slot ebv matrix of estimated breeding values. Dimensions are nInd rows and
#'   a variable number of columns. The variable number of columns enables storing
#'   estimates for different traits and/or for different kinds of values per
#'   individual (for example, estimated breeding values and estimated genetic
#'   values, etc.). Column names should be used to distinguish the estimates of
#'   traits and values when comparing them to true genetic values in \code{gv} slot.
#'   See also the \code{misc} slot.
#' @slot gxe list containing GxE slopes for GxE traits
#' @slot fixEff a fixed effect relating to the phenotype.
#'   Used by genomic selection models but otherwise ignored.
#' @slot misc a list whose elements correspond to additional miscellaneous
#'   nodes with the items for individuals in the population (see example in
#'   \code{\link{newPop}}) - we support vectors and matrices or objects that
#'   have a generic length and subset method.
#'   This list is normally empty and exists solely as an
#'   open slot available for users to store extra information about individuals.
#' @slot miscPop a list of additional miscellaneous data for the
#'   population (see example in \code{\link{newPop}}).
#'   This list is empty unless information is supplied by the user.
#'   Note that the list is emptied every time the population is subsetted or
#'   combined because the meta data for the old population might not be valid anymore.
#'
#' @seealso \code{\link{newPop}}, \code{\link{newEmptyPop}}, \code{\link{resetPop}}
#'
#' @export
setClass("Pop",
         slots=c(id="character",
                 iid="integer",
                 mother="character",
                 father="character",
                 sex="character",
                 nTraits="integer",
                 gv="matrix",
                 pheno="matrix",
                 ebv="matrix",
                 gxe="list",
                 fixEff="integer",
                 misc="list",
                 miscPop="list"),
         contains="RawPop")

# Checks the shape of a population: that the slots agree with each other on
# how many individuals and how many traits there are. None of these costs
# grow with the number of individuals, so they are cheap enough to run every
# time a population is built, by new() or .buildPop. The checks that do grow
# with the population are in validPopContent below.
validPop = function(object){
  errors = character()
  if(object@nInd!=length(object@sex)){
    errors = c(errors,"nInd!=length(sex)")
  }
  if(object@nInd!=length(object@id)){
    errors = c(errors,"nInd!=length(id)")
  }
  if(object@nInd!=length(object@iid)){
    errors = c(errors,"nInd!=length(iid)")
  }
  if(object@nInd!=length(object@mother)){
    errors = c(errors,"nInd!=length(mother)")
  }
  if(object@nInd!=length(object@father)){
    errors = c(errors,"nInd!=length(father)")
  }
  if(object@nInd!=nrow(object@gv)){
    errors = c(errors,"nInd!=nrow(gv)")
  }
  if(object@nInd!=nrow(object@pheno)){
    errors = c(errors,"nInd!=nrow(pheno)")
  }
  if(object@nInd!=nrow(object@ebv)){
    errors = c(errors,"nInd!=nrow(ebv)")
  }
  if(!is.numeric(object@gv)){
    errors = c(errors,"!is.numeric(gv)")
  }
  if(!is.numeric(object@pheno)){
    errors = c(errors,"!is.numeric(pheno)")
  }
  if(!is.numeric(object@ebv)){
    errors = c(errors,"!is.numeric(ebv)")
  }
  if(object@nTraits!=ncol(object@gv)){
    errors = c(errors,"nTraits!=ncol(gv)")
  }
  if(object@nTraits!=ncol(object@pheno)){
    errors = c(errors,"nTraits!=ncol(pheno)")
  }
  if(object@nTraits!=length(object@gxe)){
    errors = c(errors,"nTraits!=length(gxe)")
  }else if(any(vapply(object@gxe,
                      function(x) !is.null(x) && length(x)!=object@nInd,
                      logical(1)))){
    errors = c(errors,"nInd!=length(gxe[[i]]) for a GxE trait")
  }
  if(object@nInd!=length(object@fixEff)){
    errors = c(errors,"nInd!=length(fixEff)")
  }
  length2 = function(x){
    if(is.matrix(x)){
      ret = dim(x)[1]
    }else{
      ret = length(x)
    }
    return(ret)
  }
  if(any(object@nInd!=sapply(object@misc, length2))){
    errors = c(errors,"any(nInd!=sapply(misc, length(x) or dim(x)[1]))")
  }
  if(length(errors)==0){
    return(TRUE)
  }else{
    return(errors)
  }
}

setValidity("Pop", validPop)

# Checks the contents of a population rather than its shape, which at present
# means the identifiers. Reading every name costs time in proportion to the
# number of individuals, and only names that came from outside AlphaSimR can
# fail, because the names the package generates itself are built from
# integers. So this runs where a population enters AlphaSimR and not on every
# population that is built from one.
#
# The three name vectors are read in a single pass. They are only examined
# separately when that pass finds something, so that the error still says
# which of them is at fault.
validPopContent = function(object){
  if(any(grepl(" ",c(object@id,object@mother,object@father),fixed=TRUE))){
    errors = character()
    if(any(grepl(" ",object@id,fixed=TRUE))){
      errors = c(errors,"id can not contain spaces")
    }
    if(any(grepl(" ",object@mother,fixed=TRUE))){
      errors = c(errors,"mother can not contain spaces")
    }
    if(any(grepl(" ",object@father,fixed=TRUE))){
      errors = c(errors,"father can not contain spaces")
    }
    stop(paste(errors,collapse="\n"))
  }
  invisible(TRUE)
}

#' @describeIn Pop Extract Pop by index or id
#' @aliases [,Pop-method
setMethod("[",
          signature(x = "Pop"),
          function(x, i){
            if(is.character(i)){
              i = match(i, x@id)
              if(any(is.na(i))){
                stop("Trying to select invalid individuals")
              }
              if(any(is.null(i))){
                stop("Not valid ids")
              }
            }else{
              if(any(abs(i)>x@nInd)){
                stop("Trying to select invalid individuals")
              }
            }
            subset2 = function(z){
              if(is.matrix(z)){
                return(z[i,,drop=FALSE])
              }else{
                return(z[i])
              }
            }
            x@id = x@id[i]
            x@iid = x@iid[i]
            x@mother = x@mother[i]
            x@father = x@father[i]
            x@fixEff = x@fixEff[i]
            x@misc = lapply(x@misc, FUN = subset2)
            x@miscPop = list()
            x@gv = x@gv[i,,drop=FALSE]
            x@pheno = x@pheno[i,,drop=FALSE]
            x@ebv = x@ebv[i,,drop=FALSE]
            x@sex = x@sex[i]
            x@nInd = length(x@sex)
            if(x@nTraits>=1){
              for(trait in 1:x@nTraits){
                if(!is.null(x@gxe[[trait]])){
                  x@gxe[[trait]] = x@gxe[[trait]][i]
                }
              }
            }
            if(.isGenomeKeys(x@geno)){
              x@geno = .genomeKeys(x@geno$key[i], x@geno$tag[i])
            }else{
              x@geno = .subsetGeno(x@geno, i)
            }
            return(x)
          }
)

#' @describeIn Pop Combine multiple Pops
setMethod("c",
          signature(x = "Pop"),
          function (x, ...){
            args = list(...)
            if (any(sapply(args, isMultiPop))) {
              # Delegate to MultiPop's c method
              return(c(newMultiPop(x), ...))
            }
            # Use mergePops for increased speed
            x = mergePops(c(list(x),args))
            return(x)
          }
)

#' @describeIn Pop Show population summary
setMethod("show",
          signature(object = "Pop"),
          function (object){
            cat("An object of class",
                classLabel(class(object)), "\n")
            cat("Ploidy:", object@ploidy,"\n")
            cat("Individuals:", object@nInd,"\n")
            cat("Chromosomes:", object@nChr,"\n")
            cat("Loci:", sum(object@nLoci),"\n")
            cat("Traits:", object@nTraits,"\n")
            invisible()
          }
)

#' @describeIn Pop Number of individuals in Pop (the same as nInd())
setMethod("length",
          signature(x = "Pop"),
          function (x){
            return(x@nInd)
          }
)

#' @title Create new population
#'
#' @description
#' Creates an initial \code{\link{Pop-class}} from an object of
#' \code{\link{MapPop-class}} or \code{\link{NamedMapPop-class}}.
#' The function is intended for use with output from functions such
#' as \code{\link{runMacs}}, \code{\link{newMapPop}}, or
#' \code{\link{quickHaplo}}. It can also be used to create an
#' empty \code{\link{Pop-class}} object simply by specifying the desired 
#' \code{ploidy}.
#'
#' @param rawPop an object of \code{\link{MapPop-class}} or
#' \code{\link{NamedMapPop-class}}
#' @param ploidy optional, integer. Ploidy of the new empty population. 
#'   Used only if \code{rawPop} is missing.
#' @param simParam an object of class \code{\link{SimParam}}. If
#' \code{NULL}, the function uses the object named \code{SP} from the
#' global environment.
#' @param nThreads number of threads to use if OpenMP is available.
#' If \code{NULL}, the number is obtained from \code{simParam$nThreads}.
#' @param ... additional arguments used internally
#'
#' @return Returns an object of \code{\link{Pop-class}}
#'
#' @details Note that \code{newPop} takes genomes from the
#'   \code{rawPop} and uses them without recombination! Hence, if you
#'   call \code{newPop(rawPop = founderGenomes)} twice, you will get
#'   two sets of individuals with different id but the same genomes.
#'   To get genetically different sets of individuals you can subset the
#'   \code{rawPop} input, say first half for one set and the second half
#'   for the other set.
#' 
#'   When \code{rawPop} is missing, and \code{ploidy} is provided, an empty 
#'   population with the specified \code{ploidy} is returned by calling 
#'   \code{\link{newEmptyPop}} (useful for programmatic construction or tests).
#'   If \code{rawPop} is provided, \code{ploidy} is ignored.
#'
#' @examples
#' #Create founder haplotypes
#' founderPop = quickHaplo(nInd=2, nChr=1, segSites=10)
#'
#' #Set simulation parameters
#' SP = SimParam$new(founderPop)
#' \dontshow{SP$nThreads = 1L}
#' SP$addTraitA(10)
#'
#' #Create population
#' pop = newPop(founderPop, simParam=SP)
#' isPop(pop)
#'
#' #Misc
#' pop@misc$tmp1 = rnorm(n=2)
#' pop@misc$tmp2 = rnorm(n=2)
#'
#' #MiscPop
#' pop@miscPop$tmp1 = sum(pop@misc$tmp1)
#' pop@miscPop$tmp2 = sum(pop@misc$tmp2)
#' 
#' #Create empty population with ploidy 2
#' emptyPop = newPop(ploidy=2L, simParam=SP)
#' @export
newPop = function(rawPop,ploidy=NULL,simParam=NULL,nThreads=NULL,...){
  simParam = getSimParam(simParam)
  if(is.null(nThreads)){
    nThreads = simParam$nThreads
  }else{
    nThreads = as.integer(nThreads)
  }
  if(missing(rawPop) && !is.null(ploidy)){
    return(newEmptyPop(ploidy=ploidy, simParam=simParam))
  }
  pop = .newPop(rawPop=rawPop,simParam=simParam,nThreads=nThreads,...)
  # This is where names from outside AlphaSimR arrive, so this is where they
  # are read. Populations built by crossing inherit names that have already
  # been through here, and are not read again.
  validPopContent(pop)
  return(pop)
}

#' @title Create new population
#'
#' @description
#' Creates a new \code{\link{Pop-class}} from an object of
#' the Pop superclass.
#'
#' @param rawPop an object of the pop superclass
#' @param id optional id for new individuals
#' @param mother optional id for mothers
#' @param father optional id for fathers
#' @param iMother optional internal id for mothers
#' @param iFather optional internal id for fathers
#' @param isDH optional indicator for DH/inbred individuals
#' @param femaleParentPop optional population of female parents
#' @param maleParentPop optional population of male parents
#' @param hist optional recombination history
#' @param simParam an object of class \code{\link{SimParam}}. If
#' \code{NULL}, the function uses the object named \code{SP} from the
#' global environment.
#' @param nThreads number of threads to use if OpenMP is available.
#' If \code{NULL}, the number is obtained from \code{simParam$nThreads}.
#' @param ... additional arguments passed to the \code{finalizePop} or
#' \code{finalizePheno} function(s) in simParam
#'
#' @return Returns an object of \code{\link{Pop-class}}
#'
#' @keywords internal
.newPop = function(rawPop, id=NULL, mother=NULL, father=NULL,
                   iMother=NULL, iFather=NULL, isDH=NULL,
                   femaleParentPop=NULL, maleParentPop=NULL,
                   hist=NULL, simParam=NULL, nThreads=NULL,...){
  simParam = getSimParam(simParam)
  if(is.null(nThreads)){
    nThreads = simParam$nThreads
  }else{
    nThreads = as.integer(nThreads)
  }

  if(!all(lengths(simParam$genMap)==rawPop@nLoci)){
    stop("Number of loci in rawPop does not match the genetic map in simParam")
  }

  lastId = simParam$lastId
  iid = seq_len(rawPop@nInd) + lastId
  # Advance by the number of individuals rather than taking max(iid), which
  # is -Inf when there are none
  lastId = lastId + rawPop@nInd

  if(is.null(id)){
    if(is(rawPop, "NamedMapPop")){
      id = rawPop@id
    }else{
      id = as.character(iid)
    }
  }

  if(is.null(iMother)){
    iMother = rep(0L, rawPop@nInd)
  }

  if(is.null(iFather)){
    iFather = rep(0L, rawPop@nInd)
  }

  if(is.null(isDH)){
    if(is(rawPop, "MapPop")){
      isDH = rawPop@inbred
    }else{
      isDH = FALSE
    }
  }

  if(is.null(mother)){
    if(is(rawPop, "NamedMapPop")){
      mother = rawPop@mother
    }else{
      mother = rep("0", rawPop@nInd)
    }
  }

  if(is.null(father)){
    if(is(rawPop, "NamedMapPop")){
      father = rawPop@father
    }else{
      father = rep("0", rawPop@nInd)
    }
  }

  if(length(id)!=length(mother)){
    stop("length(id) does not match length(mother)")
  }
  if(length(id)!=length(father)){
    stop("length(id) does not match length(father)")
  }

  if(simParam$sexes=="no"){
    sex = rep("H", rawPop@nInd)
  }else if(simParam$sexes=="yes_rand"){
    sex = sample(c("M","F"), rawPop@nInd, replace=TRUE)
  }else if(simParam$sexes=="yes_sys"){
    sex = rep_len(c("M","F"), rawPop@nInd)
  }else{
    stop(paste("no rules for sex type", simParam$sexes))
  }

  gxe = vector("list", simParam$nTraits)

  gv = matrix(NA_real_,nrow=rawPop@nInd,
              ncol=simParam$nTraits)
  colnames(gv) = rep(NA_character_, simParam$nTraits)
  pheno = gv

  if(simParam$nTraits>=1){
    # Genetic values are read from the QTL, which are decoded first if the
    # new individuals are stored by founder haplotype. The traits are
    # renumbered along with the active QTL, because traits with separate
    # male and female effects read their own loci.
    gvRead = .decodedPop(rawPop, c(list(simParam$activeQtl), simParam$traits),
                         simParam, nThreads)
    tmp = getGvIndex(gvRead$pop, gvRead$maps[-1L], gvRead$maps[[1L]],
                     simParam$qtlIndex, simParam$nTraits, nThreads)

    gv = tmp[[1]]
    colnames(gv) = simParam$traitNames

    gxeTmp = tmp[[2]]
    dim(gxeTmp) = NULL # Account for matrix bug in RcppArmadillo

    # Move over gxeTmp for traits with GxE
    for(i in seq_len(simParam$nTraits)){
      if(.hasSlot(simParam$traits[[i]], "gxeEff")){
        gxe[[i]] = gxeTmp[[i]]
      }
    }
  }

  geno = rawPop@geno
  if(.isFounderStorage(simParam) && !.isGenomeKeys(geno)){
    # Genotypes given directly, as from a MapPop, are those of new
    # founders. They go to the SimParam's store, after the genetic values
    # have been read from them above, and the population keeps their keys.
    geno = simParam$addFounderGenomes(geno)
  }

  output = .buildPop("Pop",
               nInd=rawPop@nInd,
               nChr=rawPop@nChr,
               ploidy=rawPop@ploidy,
               nLoci=rawPop@nLoci,
               sex=sex,
               geno=geno,
               id=id,
               iid=iid,
               mother=mother,
               father=father,
               fixEff=rep(1L,rawPop@nInd),
               misc=list(),
               miscPop=list(),
               nTraits=simParam$nTraits,
               gv=gv,
               gxe=gxe,
               pheno=pheno,
               ebv=matrix(NA_real_,
                          nrow=rawPop@nInd,
                          ncol=0L,
                          dimnames = list(NULL, NULL))
               # No dimnames for EBV to make it user-flexible and
               # avoid rbind() adding them later in merging populations
               )
  if(simParam$nTraits>=1){
    output = setPheno(output, varE=NULL, reps=1,
                      fixEff=1L, p=NULL, onlyPheno=FALSE,
                      simParam=simParam, ...)
  }

  if(simParam$isTrackPed){
    if(simParam$isTrackRec){
      simParam$addToRec(lastId,id,iMother,iFather,isDH,hist,output@ploidy)
    }else{
      simParam$addToPed(lastId,id,iMother,iFather,isDH)
    }
  }else{
    simParam$updateLastId(lastId)
  }
  
  output = simParam$finalizePop(output, simParam=simParam, ...)

  return(output)
}

#' @title Reset population
#'
#' @description
#' Recalculates a population's genetic values and
#' resets phenotypes and EBVs.
#'
#' @param pop an object of \code{\link{Pop-class}}
#' @param simParam an object of class \code{\link{SimParam}}. If
#' \code{NULL}, the function uses the object named \code{SP} from the
#' global environment.
#' @param nThreads number of threads to use if OpenMP is available.
#' If \code{NULL}, the number is obtained from \code{simParam$nThreads}.
#'
#' @return an object of \code{\link{Pop-class}}
#'
#' @examples
#' #Create founder haplotypes
#' founderPop = quickHaplo(nInd=2, nChr=1, segSites=10)
#'
#' #Set simulation parameters
#' SP = SimParam$new(founderPop)
#' \dontshow{SP$nThreads = 1L}
#' SP$addTraitA(10)
#'
#' #Create population
#' pop = newPop(founderPop, simParam=SP)
#'
#' #Rescale to set mean to 1
#' SP$rescaleTraits(mean=1)
#' pop = resetPop(pop, simParam=SP)
#'
#' @export
resetPop = function(pop,simParam=NULL,nThreads=NULL){
  simParam = getSimParam(simParam)
  if(is.null(nThreads)){
    nThreads = simParam$nThreads
  }else{
    nThreads = as.integer(nThreads)
  }
  pop@nTraits = simParam$nTraits

  # The number of traits may have changed since this population was built,
  # so the names come from simParam rather than from the old matrix

  # Create empty slots for traits
  pop@pheno = matrix(NA_real_,
                     nrow=pop@nInd,
                     ncol=simParam$nTraits)
  pop@ebv = matrix(NA_real_,
                   nrow=pop@nInd,
                   ncol=0L,
                   dimnames = list(NULL, NULL))
  # No dimnames for EBV to make it user-flexible and
  # avoid rbind() adding them later in merging populations
  pop@gxe = vector("list",simParam$nTraits)
  pop@gv = matrix(NA_real_,nrow=pop@nInd,
                  ncol=simParam$nTraits)
  pop@fixEff = rep(1L,pop@nInd)

  # Calculate genetic values the same way .newPop does. Traits sharing loci
  # are worked out together there, and the method chosen for them can differ
  # in the last few bits from the one chosen for a trait on its own, so going
  # trait by trait through getGv would not reproduce the values newPop gives.
  if(simParam$nTraits>=1){
    # Decoded and renumbered as in .newPop
    gvRead = .decodedPop(pop, c(list(simParam$activeQtl), simParam$traits),
                         simParam, nThreads)
    tmp = getGvIndex(gvRead$pop, gvRead$maps[-1L], gvRead$maps[[1L]],
                     simParam$qtlIndex, simParam$nTraits, nThreads)
    pop@gv[] = tmp[[1]]
    gxeTmp = tmp[[2]]
    dim(gxeTmp) = NULL # Account for matrix bug in RcppArmadillo
    for(i in seq_len(simParam$nTraits)){
      if(.hasSlot(simParam$traits[[i]], "gxeEff")){
        pop@gxe[[i]] = gxeTmp[[i]]
      }
    }
  }

  # Add trait names
  colnames(pop@pheno) = colnames(pop@gv) = simParam$traitNames

  return(pop)
}


#' @title Test if object is of a Population class
#'
#' @description Utility function to test if object is of a Population class
#'
#' @param x \code{\link{Pop-class}}
#'
#' @examples
#' #Create founder haplotypes
#' founderPop = quickHaplo(nInd=2, nChr=1, segSites=10)
#'
#' #Set simulation parameters
#' SP = SimParam$new(founderPop)
#' \dontshow{SP$nThreads = 1L}
#' SP$addTraitA(10)
#'
#' #Create population
#' pop = newPop(founderPop, simParam=SP)
#' isPop(pop)
#' isPop(SP)
#'
#' @export
isPop = function(x) {
  ret = is(x, class2 = "Pop")
  return(ret)
}

#' @title Creates an empty population
#'
#' @description
#' Creates an empty \code{\link{Pop-class}} object with user
#' defined ploidy and other parameters taken from simParam.
#'
#' @param ploidy the ploidy of the population
#' @param simParam an object of class \code{\link{SimParam}}. If
#' \code{NULL}, the function uses the object named \code{SP} from the
#' global environment.
#'
#' @return Returns an object of \code{\link{Pop-class}} with
#' zero individuals
#'
#' @examples
#' #Create founder haplotypes
#' founderPop = quickHaplo(nInd=2, nChr=1, segSites=10)
#'
#' #Set simulation parameters
#' SP = SimParam$new(founderPop)
#' \dontshow{SP$nThreads = 1L}
#' SP$addTraitA(10)
#'
#' #Create empty population
#' pop = newEmptyPop(simParam=SP)
#' isPop(pop)
#'
#' @export
newEmptyPop = function(ploidy=2L, simParam=NULL){
  simParam = getSimParam(simParam)

  # Create 0 x nTrait matrix with trait names
  # For pheno and gv slots
  traitMat = matrix(NA_real_,
                    nrow = 0L,
                    ncol = simParam$nTraits)

  traitNames = character(simParam$nTraits)

  # Get trait names
  for(i in seq_len(simParam$nTraits)){
    traitNames[i] = simParam$traits[[i]]@name
  }

  colnames(traitMat) = traitNames

  # Create empty geno list
  nLoci = unname(sapply(simParam$genMap, length))
  if(.isFounderStorage(simParam)){
    geno = .genomeKeys(integer(), integer())
  }else{
    geno = vector("list", simParam$nChr)
    for(i in seq_len(simParam$nChr)){
      DIM1 = nLoci[i]%/%8L + (nLoci[i]%%8L > 0L)
      geno[[i]] = array(as.raw(0), dim=c(DIM1, ploidy, 0))
    }
  }

  output = new("Pop",
               nInd = 0L,
               nChr = simParam$nChr,
               ploidy = as.integer(ploidy),
               nLoci = nLoci,
               sex = character(),
               geno = geno,
               id = character(),
               iid = integer(),
               mother = character(),
               father = character(),
               fixEff = integer(),
               misc = list(),
               miscPop = list(),
               nTraits = simParam$nTraits,
               gv = traitMat,
               gxe = vector("list", simParam$nTraits),
               pheno = traitMat,
               ebv = matrix(NA_real_,
                            nrow=0L,
                            ncol=0L,
                            dimnames = list(NULL, NULL))
               # No dimnames for EBV to make it user-flexible and
               # avoid rbind() adding them later in merging populations
               )
  return(output)
}

# MultiPop ---------------------------------------------------------------------

#' @title Multi-Population
#'
#' @description
#' The multi-population holds multiple \code{\link{Pop-class}} and
#' \code{\link{MultiPop-class}} objects. It is designed to behave like a list
#' and can hence have a nested structure - see examples in \code{\link{newMultiPop}}.
#'
#' @param object a \code{MultiPop} object
#' @param x a \code{MultiPop} object
#' @param i index of \code{MultiPop} or \code{Pop} objects
#' @param name name used by `$` and `$<-` methods
#' @param value replacement value for `$<-`, `[[<-` or `names<-`
#' @param ... additional \code{MultiPop} or \code{Pop} objects
#'
#' @slot pops list of \code{\link{Pop-class}} or
#' \code{MultiPop-class} objects (the latter gives nested structure)
#'
#' @seealso \code{\link{newMultiPop}}, \code{\link{newEmptyMultiPop}},
#'   and \code{\link{mergeMultiPops}} on how to merge one or more \code{MultiPop}
#'   with control over the level of nesting.
#'
#' @export
setClass("MultiPop",
         slots=c(pops="list"))

setValidity("MultiPop",function(object){
  errors = character()
    # Check that all populations are valid. validObject() with test=FALSE
    # throws rather than returning FALSE, so the class has to be tested
    # first and validity asked for with test=TRUE.
    for(i in seq_len(length(object@pops))){
      if(!(is(object@pops[[i]], "Pop") |
           is(object@pops[[i]], "MultiPop"))){
        errors = c(errors,paste("object",i,"is not a Pop or a MultiPop"))
      }else{
        tmp = validObject(object@pops[[i]], test=TRUE)
        if(!isTRUE(tmp)){
          errors = c(errors,paste("object",i,"is not a valid pop:",
                                  paste(tmp,collapse="; ")))
        }
      }
    }
  if(length(errors)==0){
    return(TRUE)
  }else{
    return(errors)
  }
})

#' @describeIn MultiPop Show MultiPop object summary
setMethod("show",
          signature(object = "MultiPop"),
          function (object) {
            # Helper function to print nested structure recursively
            printMultiPop = function(obj, level, prefix, isLast, idx, nameLabel) {
              # Determine the branch characters
              if (isLast) {
                connector = paste0(prefix, "`-- ")
                childPrefix = paste0(prefix, "      ")
              } else {
                connector = paste0(prefix, "|-- ")
                childPrefix = paste0(prefix, "|     ")
              }
              
              # Print index
              indexLabel = paste0("[[", idx, "]] ")

              # Dont print name label if it's empty
              if (nameLabel %in% c(" \"NA\" - ", " \"\" - ")) {
                nameLabel = ""
              }
              
              if (isMultiPop(obj)) {
                # Print MultiPop header
                cat(connector, indexLabel, nameLabel, "An object of class \"MultiPop\" with ", 
                    length(obj@pops), " item(s)\n", sep = "")
                
                # Print level indicator for the nested MultiPop
                if (length(obj@pops) > 0) {
                  levelPrefix = paste0(childPrefix, "|   ")
                  cat(levelPrefix, "Level ", level + 1, ":\n", sep = "")
                }

                # Prepare name labels for child items
                if (!is.null(names(obj))) {
                  nameLabels = paste0(" \"", names(obj), "\" - ")
                } else {
                  nameLabels = rep("", length(obj@pops))
                }
                
                # Process each item in the MultiPop
                for (i in seq_along(obj@pops)) {
                  isLastItem = (i == length(obj@pops))
                  printMultiPop(obj@pops[[i]], level = level + 1, idx = i,
                                prefix = childPrefix, isLast = isLastItem, nameLabel = nameLabels[i])
                }
                
              } else if (isPop(obj)) {
                # Print Pop object
                indIds = if (length(obj@id) <= 3) {
                  paste(obj@id, collapse = ", ")
                } else {
                  paste(obj@id[1], obj@id[2], "...", obj@id[length(obj)], 
                        sep = ", ")
                }
                
                cat(connector, indexLabel, nameLabel, "An object of class \"Pop\" with ", 
                    obj@nInd, " individual(s): ", indIds, "\n", sep = "")
              }
            }
            
            # Print top-level header
            cat("An object of class \"MultiPop\" with ", length(object@pops), 
                " item(s)\n", sep = "")
            if (length(object@pops) > 0) {
              cat("    Level 1:\n")
            }

            # Prepare name labels for top-level items
            if (!is.null(names(object))) {
              nameLabels = paste0(" \"", names(object), "\" - ")
            } else {
              nameLabels = rep("", length(object))
            }
            
            # Print each top-level item
            for (i in seq_along(object@pops)) {
              isLastItem = (i == length(object@pops))
              printMultiPop(object@pops[[i]], level = 1, prefix = "", 
                            isLast = isLastItem, idx = i, nameLabel = nameLabels[i])
            }
            invisible()
          }
)

#' @describeIn MultiPop Subset MultiPop by index
#' @aliases [,MultiPop-method
setMethod("[",
          signature(x = "MultiPop"),
          function(x, i){
            x@pops = x@pops[i]
            return(x)
          }
)

#' @describeIn MultiPop Extract a population by index
setMethod("[[",
          signature(x = "MultiPop"),
          function (x, i){
            return(x@pops[[i]])
          }
)

#' @describeIn MultiPop Extract a population by name
setMethod("$", signature(x = "MultiPop"), function(x, name) {
  nm = as.character(name)
  if (length(nm) != 1L) {
    stop("$ requires a single name")
  }
  nms = names(x@pops)
  if (!is.null(nms) && nm %in% nms) {
    return(x@pops[[nm]])
  }
  return(NULL)
})

#' @describeIn MultiPop Access names of pops in MultiPop
setMethod("names", signature(x = "MultiPop"), function(x) {
  n = names(x@pops)
  return(n)
})

#' @describeIn MultiPop Replace contents of a subset of elements in MultiPop
#' @aliases [<-,MultiPop-method
setReplaceMethod("[", signature(x = "MultiPop"), function(x, i, value) {
  # Deletion
  if (is.null(value)) {
    x@pops[i] = NULL
    validObject(x)
    return(x)
  }

  # Coerce single Pop/MultiPop to list; require list of Pop/MultiPop otherwise
  if (isPop(value)) {
    value = list(value)
  } else if (isMultiPop(value)) {
    value = value@pops
  } else if (is.list(value)) {
    classes = sapply(value, function(x) isPop(x) || isMultiPop(x) || is.null(x))
    if (any(!classes)) {
      stop("All elements of list must be Pop, MultiPop, or NULL")
    }
  } else {
    stop("value must be a list or a Pop/MultiPop")
  }

  # List semantics handles numeric/character/logical indices, recycling, names, expansion
  x@pops[i] = value
  validObject(x)
  return(x)
})

#' @describeIn MultiPop Replace contents of a single element in MultiPop
setReplaceMethod("[[", signature(x = "MultiPop"), function(x, i, value) {
  if (missing(i)) stop("index required")

  # Require exactly one element
  if (is.logical(i)) {
    idx = which(i)
    if (length(idx) != 1L) {
      stop("logical index must select exactly one element")
    }
  } else if (is.character(i)) {
    if (length(i) != 1L) {
      stop("only single character index allowed")
    }
    nms = names(x@pops)
    nm = i
  } else if (is.numeric(i) || is.integer(i)) {
    idx = as.integer(i)
    if (length(idx) != 1L || idx < 1L) stop("invalid numeric index")
  } else {
    stop("index must be numeric, character, or logical")
  }

  # Deletion
  if (is.null(value)) {
    if (exists("nms", inherits = FALSE)) {
      if (!is.null(nms) && nm %in% nms) {
        x@pops = x@pops[nms != nm]
      }
    } else {
      x@pops[[idx]] = NULL
    }
    validObject(x)
    return(x)
  }

  # Validate replacement value
  if (!(isPop(value) || isMultiPop(value))) {
    stop("value must be a Pop or MultiPop")
  }

  # Assign / Append
  if (exists("nm", inherits = FALSE)) {
    if (!is.null(nms) && nm %in% nms) {
      x@pops[[nm]] = value
    } else {
      x@pops = c(x@pops, setNames(list(value), nm))
    }
  } else {
    x@pops[[idx]] = value
  }

  validObject(x)
  return(x)
})

#' @describeIn MultiPop Replace contents of a single element in MultiPop by name
setReplaceMethod("$", signature(x = "MultiPop"), function(x, name, value) {
  nms = names(x@pops)
  nm = as.character(name)
  if (length(nm) != 1L) {
    stop("$ requires a single name")
  }

  # Deletion
  if (is.null(value)) {
    if (!is.null(nms) && nm %in% nms) {
      x@pops = x@pops[nms != nm]
    }
    validObject(x)
    return(x)
  }

  # Validate replacement value
  if (!(isPop(value) || isMultiPop(value))) {
    stop("value must be a Pop or MultiPop")
  }

  # Assign / Append
  if (!is.null(nms) && nm %in% nms) {
    x@pops[[nm]] = value
  } else {
    x@pops = c(x@pops, setNames(list(value), nm))
  }

  validObject(x)
  return(x)
})

#' @describeIn MultiPop Replace names of pops in MultiPop
setReplaceMethod("names", signature(x = "MultiPop"), function(x, value) {
  names(x@pops) = value
  validObject(x)
  return(x)
})

#' @describeIn MultiPop Combine multiple MultiPops (without level control)
setMethod("c",
          signature(x = "MultiPop"),
          function (x, ...){
            for(y in list(...)){
              if(is(y,"NULL")){
                # Do nothing
              }else{
                if(is(y,"Pop")){
                  x@pops = c(x@pops, y)
                }else{
                  if(!is(y,"MultiPop")){
                    stop("All arguments must be a Pop or a MultiPop")
                  }
                  x@pops = c(x@pops, y@pops)
                }
              }
            }
            return(x)
          }
)

#' @describeIn MultiPop Number of pops in MultiPop
setMethod("length",
          signature(x = "MultiPop"),
          function (x){
            n = length(x@pops)
            return(n)
          }
)

#' @title Create new Multi Population
#'
#' @description
#' Creates a new \code{\link{MultiPop-class}} from one or more
#' \code{\link{Pop-class}} and/or \code{\link{MultiPop-class}}
#' objects.
#'
#' @param ... one or more \code{\link{Pop-class}} and/or
#' \code{\link{MultiPop-class}} objects.
#'
#' @return Returns an object of \code{\link{MultiPop-class}}
#'
#' @examples
#' #Create founder haplotypes
#' founderPop = quickHaplo(nInd=5, nChr=1, segSites=10)
#'
#' #Set simulation parameters
#' SP = SimParam$new(founderPop)
#' \dontshow{SP$nThreads = 1L}
#' SP$addTraitA(10)
#'
#' #Create a population and multi-population
#' pop = newPop(founderPop, simParam=SP)
#' multiPop = newMultiPop(pop)
#' isMultiPop(multiPop)
#' multiPop
#'
#' #Create a multi-population with two populations
#' newMultiPop(pop[1:2], pop[3:4])
#'
#' #Create a multi-population with nested structure
#' newMultiPop(pop[1:2],
#'             newMultiPop(pop[3:4], pop[5]))
#' @export
newMultiPop = function(...){
  input = list(...)
  class = sapply(input, "class")
  if(!all(class=="Pop" | class=="MultiPop")){
    stop("All arguments must be a Pop or a MultiPop")
  }
  output = new("MultiPop", pops=input)
  return(output)
}

#' @describeIn MultiPop Test if object is of a MultiPop class
#' @export
isMultiPop = function(x) {
  ret = is(x, class2 = "MultiPop")
  return(ret)
}

#' @title Creates an empty Multi Population
#'
#' @description
#' Creates an empty \code{\link{MultiPop-class}} object.
#'
#' @return Returns an object of \code{\link{MultiPop-class}} where the
#'   \code{multipop@pops} slot is an empty list.
#'
#' @examples
#' # Create an empty multi population
#' multipop = newEmptyMultiPop()
#' isMultiPop(multipop)
#' length(multipop)
#'
#' @export
newEmptyMultiPop = function(){
  new("MultiPop", pops=list())
}

#' @title Remove names from a MultiPop
#'
#' @description
#' Remove names from a \code{\link{MultiPop-class}} object at one or
#' more specified nesting levels.
#'
#' @param x A \code{\link{MultiPop-class}} object.
#' @param level A positive integer, a vector of positive integers, or
#'   \code{Inf}. If \code{level = Inf}, names are removed at every level.
#'   If \code{level = c(a, b)}, names are removed only at levels \code{a}
#'   and \code{b}. Levels must be >= 1; an error is raised if any
#'   requested level is deeper than the MultiPop's maximum depth.
#'   The top level is \code{1}.
#'
#' @return A \code{\link{MultiPop-class}} object with names removed at the
#'   requested levels.
#'
#' @details
#' - Top-level elements of a MultiPop have level 1; nested MultiPops increase
#'   the level by 1 per nesting.  \cr
#' - Passing a vector of positive integers removes names only at those exact
#'   levels.  \cr
#' - Using \code{Inf} removes names at every level.  \cr
#' - Mixing \code{Inf} with integer levels (e.g. \code{c(1, Inf)}) is not
#'   allowed and will raise an error.
#'
#' @examples
#' # Create founder haplotypes
#' founderPop = quickHaplo(nInd = 10, nChr = 1, segSites = 10)
#'
#' # Set simulation parameters
#' SP = SimParam$new(founderPop)
#'
#' # Create population
#' pop = newPop(founderPop, simParam = SP)
#'
#' # Create a multi-population with nested structure and names at each level
#' mp = newMultiPop(
#'   pop1 = pop[1:3],
#'   mpA = newMultiPop(
#'     pop2 = pop[4:6],
#'     mpB = newMultiPop(pop3 = pop[7:8], pop4 = pop[9:10])
#'   )
#' )
#' print(mp)
#'
#' # Remove only top-level names
#' unnameMultiPop(mp, level = 1)
#'
#' # Remove names exactly at levels 2 and 3
#' unnameMultiPop(mp, level = c(2L, 3L))
#'
#' # Remove all names at every level
#' unnameMultiPop(mp, level = Inf)
#'
#' @export
unnameMultiPop = function(x, level = Inf) {
  # Get max depth of nesting in MultiPop
  md = .depthMultiPop(x)

  # Validate level arg
  if (length(level) == 1L) {
    if (is.infinite(level)) {
      levels = Inf
    } else {
      if (
        !is.numeric(level) ||
          is.na(level) ||
          level < 1 ||
          level != trunc(level) ||
          abs(level) > .Machine$integer.max
      ) {
        stop("level must be a positive integer or Inf")
      }
      if (level > md) {
        stop(sprintf("requested level exceed max depth of x (%d)", md))
      }
      levels = trunc(level)
    }
  } else {
    if (!is.numeric(level) || any(is.na(level)) || any(level <= 0)) {
      stop("levels must be a numeric vector of positive integers (no NA)")
    }
    if (any(is.infinite(level))) {
      stop("cannot mix Inf with integer levels")
    }
    if (any(level != trunc(level))) {
      stop("levels must be a numeric vector of positive integers (no NA)")
    }
    if (any(level > md)) {
      stop(sprintf("requested level(s) exceed max depth of x (%d)", md))
    }
    levels = trunc(unique(level))
  }

  # Recursively unname pops at specified level(s)
  return(.unname(x, 1L, levels))
}

#' Helper function to recursively compute the maximum depth of a
#' MultiPop object, where the top level is considered to be 1.
#'
#' @param mp \code{\link{MultiPop-class}} object
#'
#' @keywords internal
.depthMultiPop = function(mp) {
  multi = which(vapply(mp@pops, isMultiPop, logical(1)))
  if (length(multi) == 0L) {
    return(1L)
  }
  depth = max(vapply(mp@pops[multi], .depthMultiPop, integer(1L)))
  return(1L + depth)
}

#' Helper function to recursively remove names from a MultiPop object at
#' specified levels, where the top level is considered to be 1.
#'
#' @param mp \code{\link{MultiPop-class}} object
#' @param level Current level in the MultiPop hierarchy
#' @param levels Set of levels at which to remove names
#'
#' @keywords internal
.unname = function(mp, level, levels) {
  if (any(is.infinite(levels)) || level %in% levels) {
    names(mp) = NULL
  }
  multi = which(vapply(mp@pops, isMultiPop, logical(1)))
  if (length(multi) > 0L) {
    mp@pops[multi] = lapply(mp@pops[multi], function(child) {
      .unname(child, level + 1L, levels)
    })
  }
  validObject(mp)
  return(mp)
}