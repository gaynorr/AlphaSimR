#' @useDynLib AlphaSimR, .registration = TRUE
#' @import Rcpp
#' @importFrom methods new validObject is .hasSlot slot slot<-
#' @importFrom methods show classLabel
#' @importFrom stats aggregate var cov2cor lm coef model.matrix
#' @importFrom stats rnorm dnorm qnorm pnorm pgamma qgamma rbinom runif rpois
#' @importFrom stats na.omit setNames integrate uniroot sd optimize contr.sum
#' @importFrom stats approx approxfun
#' @importFrom utils combn read.table write.table packageDescription
#' @importFrom R6 R6Class
#' @importFrom Rdpack reprompt

#' @description
#' The successor to the 'AlphaSim' software for breeding program
#' simulation [Faux et al. (2016) <doi:10.3835/plantgenome2016.02.0013>].
#' Used for stochastic simulations of breeding programs to the level of DNA
#' sequence for every individual. Contained is a wide range of functions for
#' modeling common tasks in a breeding program, such as selection and crossing.
#' These functions allow for constructing simulations of highly complex plant and
#' animal breeding programs via scripting in the R software environment. Such
#' simulations can be used to evaluate overall breeding program performance and
#' conduct research into breeding program design, such as implementation of
#' genomic selection. Founder genomes can be simulated from the demographic
#' history of a population with a built-in coalescent simulator, which uses the
#' algorithm of Kelleher et al. (2016) <doi:10.1371/journal.pcbi.1004842>, or
#' with the included 'Markovian Coalescent Simulator' ('MaCS')
#' [Chen et al. (2009) <doi:10.1101/gr.083634.108>].
#'
#' Please see the introductory vignette for instructions for using this package.
#' The vignette can be viewed using the following command:
#' \code{vignette("AlphaSimR",package="AlphaSimR")}
#' @keywords internal
"_PACKAGE"
