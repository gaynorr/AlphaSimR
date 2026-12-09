#' @title Writes a Pop-class as PLINK files
#' 
#' @description
#' Writes a Pop-class to PLINK PED and MAP files. The arguments 
#' for this function were chosen for consistency with 
#' \code{\link{RRBLUP}}. The base pair coordinate will be the locus
#' position as stored in AlphaSimR and not an actual base pair 
#' position. This is because AlphaSimR doesn't track base pair 
#' positions, only relative positions for the loci used in the 
#' simulation. 
#'
#' @param pop an object of \code{\link{Pop-class}}
#' @param baseName basename for PED and MAP files.
#' @param traits an integer indicating the trait to write, a trait name, or a
#' function of the traits returning a single value.
#' @param use what to use for PLINK's phenotype field. Either phenotypes "pheno", 
#' genetic values "gv", estimated breeding values "ebv", breeding values "bv", 
#' or random values "rand".
#' @param snpChip an integer indicating which SNP chip genotype 
#' to use
#' @param useQtl should QTL genotypes be used instead of a SNP chip. 
#' If TRUE, snpChip specifies which trait's QTL to use, and thus these 
#' QTL may not match the QTL underlying the phenotype supplied in traits.
#' @param simParam an object of class \code{\link{SimParam}}. If
#' \code{NULL}, the function uses the object named \code{SP} from the
#' global environment.
#' @param nThreads number of threads to use if OpenMP is available.
#' If \code{NULL}, the number is obtained from \code{simParam$nThreads}.
#' @param ... additional arguments if using a function for 
#' traits
#' @param onMissing what to do when individuals have no value for the
#' trait. "error" stops, because a missing value usually means that
#' phenotypes were never set. "warning" writes PLINK's code for a missing
#' phenotype, -9, and warns, and "none" does so silently. If \code{NULL},
#' the value of \code{simParam$onMissing} is used, which is "error" unless
#' it has been changed. This argument occurs after ..., so the argument
#' name must be matched exactly.
#'
#' @details
#' The phenotype is written to the sixth column of the .ped file. PLINK
#' reads -9 there as missing, so a recorded value that would be written as
#' -9 is an error. PLINK treats the column as a quantitative trait when any
#' value is outside -9, 0, 1 and 2; otherwise it reads the column as
#' case/control, where 1 is unaffected, 2 is affected and 0 is also
#' missing.
#'
#' @examples 
#' #Create founder haplotypes
#' founderPop = quickHaplo(nInd=10, nChr=1, segSites=15)
#' 
#' #Set simulation parameters
#' SP = SimParam$new(founderPop)
#' \dontshow{SP$nThreads = 1L}
#' SP$setSexes(sex="yes_rand")
#' SP$addTraitA(nQtlPerChr=10)
#' SP$addSnpChip(nSnpPerChr=5)
#' SP$setVarE(h2=0.5)
#' 
#' #Create population
#' pop = newPop(rawPop = founderPop, simParam = SP)
#' 
#' # Write out PLINK files, here to a temporary directory
#' baseName = file.path(tempdir(), "test")
#' writePlink(pop, baseName=baseName, simParam=SP)
#' \dontshow{unlink(Sys.glob(paste0(baseName, ".*")))}
#' @export
writePlink = function(pop, baseName, traits=1, use="pheno", 
                      snpChip=1, useQtl=FALSE, simParam=NULL, 
                      nThreads=NULL, ..., onMissing=NULL){
  if(pop@ploidy!=2L){
    stop("writePlink() only supports ploidy=2")
  } 
  simParam = getSimParam(simParam)
  if(is.null(nThreads)){
    nThreads = simParam$nThreads
  }else{
    nThreads = as.integer(nThreads)
  }
  
  # Pull "phenotype" data indicated by traits
  y = getResponse(pop=pop, trait=traits, use=use,
                  simParam=simParam, nThreads=nThreads,
                  allowNA=TRUE, ...)
  # Individuals without a value stay in the files, coded as missing below,
  # unless onMissing makes a missing value an error
  onMissing = resolveOnMissing(onMissing, simParam)
  if(onMissing=="error"){
    dropMissing(y, seq_len(pop@nInd), onMissing)
  }else if(onMissing=="warning" && anyNA(y)){
    warning(sum(is.na(c(y))), " individuals have no value and are ",
            "written with the missing phenotype code -9")
  }
  
  # Pull QTL/SNP data indicated by snpChip and useQtl
  if(useQtl){
    H1 = pullQtlHaplo(pop=pop, trait=snpChip, 
                      haplo=1, asRaw=TRUE, 
                      simParam=simParam, nThreads=nThreads)
    
    H2 = pullQtlHaplo(pop=pop, trait=snpChip, 
                      haplo=2, asRaw=TRUE, 
                      simParam=simParam, nThreads=nThreads)
    
    map = getQtlMap(trait=snpChip, simParam=simParam)
  }else{
    H1 = pullSnpHaplo(pop=pop, snpChip=snpChip, 
                      haplo=1, asRaw=TRUE, 
                      simParam=simParam, nThreads=nThreads)
    
    H2 = pullSnpHaplo(pop=pop, snpChip=snpChip, 
                      haplo=2, asRaw=TRUE, 
                      simParam=simParam, nThreads=nThreads)
    
    map = getSnpMap(snpChip=snpChip, simParam=simParam)
  }
  
  ## Make .ped file
  
  # Format pop data for a .fam (first columns of .ped)
  # Format sex for PLINK
  sex = pop@sex
  sex[which(sex=="H")] = "0"
  sex[which(sex=="M")] = "1"
  sex[which(sex=="F")] = "2"
  
  # Determine within-family ID of father, "0" if not present
  father = pop@id[match(pop@father, pop@id)]
  father[is.na(father)] = "0"
  
  # Determine within-family ID of mother, "0" if not present
  mother = pop@id[match(pop@mother, pop@id)]
  mother[is.na(mother)] = "0"
  
  # PLINK's code for a missing phenotype is -9, so a recorded value written
  # as -9 would be read back as missing without any message
  if(length(y)!=pop@nInd){
    stop("traits must give one value per individual")
  }
  phenoChar = as.character(c(y))
  if(any(phenoChar[!is.na(c(y))]=="-9")){
    stop("a phenotype is written as -9, which PLINK reads as missing")
  }
  phenoChar[is.na(c(y))] = "-9"

  # The columns of the .fam file, which begin each line of the .ped file
  famLine = paste(rep("1", pop@nInd), # Family ID
                  pop@id, # Within-family ID
                  father, # Within-family ID of father
                  mother, # Within-family ID of mother
                  sex, # Sex
                  phenoChar) # Phenotype
  
  # Then each SNP's two alleles, written as 1 and 2 and separated by spaces.
  # The characters of each line are laid out in a column of a raw matrix, so
  # the lines are made without writing out each allele as a string of its
  # own. write() was once used, which wrote one value at a time and took
  # about a minute for a thousand individuals.
  nSnp = ncol(H1)
  if(nSnp>0L){
    chars = matrix(charToRaw(" "), nrow=4L*nSnp, ncol=pop@nInd)
    one = as.integer(charToRaw("1"))
    chars[seq.int(1L, by=4L, length.out=nSnp),] = as.raw(as.integer(t(H1))+one)
    chars[seq.int(3L, by=4L, length.out=nSnp),] = as.raw(as.integer(t(H2))+one)
    # The last row holds the space after the last allele, which is dropped
    genoLine = vapply(seq_len(pop@nInd), function(i){
      rawToChar(chars[-(4L*nSnp), i])
    }, character(1))
    famLine = paste(famLine, genoLine)
  }
  
  # Free up some memory
  rm(H1, H2)
  
  # Write .ped file
  writeLines(famLine, paste0(baseName,".ped"))
  
  ## Make .map file
  map = rbind(map$chr, # Chromosome
              map$id, # Variant id
              as.character(map$pos*100), # Genetic map position (cM)
              as.character(map$site) # Physical map position
              )
  
  # Write .map file
  write(map, file=paste0(baseName,".map"), ncolumns=nrow(map))
  
  # Don't return anything
  return(invisible())
}
