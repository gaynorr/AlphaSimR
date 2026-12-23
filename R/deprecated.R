# Deprecated SimParam methods ----

# The message given when one of the functions that addTrait replaced is
# called. args names the arguments that add the effects the function models
# besides the additive, or is NULL for addTraitA.
traitDeprecation = function(old, args=NULL){
  return(paste0(
    "SP$", old, " is deprecated. Use SP$addTrait",
    if(!is.null(args)) paste0(" and set ", args),
    ", which gives the same results from a seed. See ?`SimParam-addTrait`."))
}

# Deprecated matrix solvers ----

# The message given when one of the EM solvers is called. new is the solver
# that estimates the variance components, and Mlist and Vu how the marker
# matrices and their variances are passed to solveRRBLUPMK to hold them fixed.
emDeprecation = function(old, new, Mlist, Vu){
  return(paste0(
    old, " is deprecated. To estimate the variance components, use ", new,
    ". To hold them fixed, use solveRRBLUPMK(Y, X, ", Mlist, ", Vu=", Vu,
    ", Ve=Ve)."))
}

#' @title Solve RR-BLUP with EM
#'
#' @description
#' This function is deprecated. Use \code{\link{solveRRBLUP}} to estimate
#' the variance components, which is far faster, or \code{\link{solveRRBLUPMK}} with
#' \code{Vu} and \code{Ve} to hold them fixed.
#'
#' Solves a univariate mixed model of form \eqn{y=X\beta+Mu+e} using
#' the Expectation-Maximization algorithm.
#'
#' @param Y a matrix with n rows and 1 column, for one trait, without
#' missing values. Remove the row of a record with a missing value from every
#' argument that has one row per record.
#' @param X a matrix with n rows and x columns
#' @param M a matrix with n rows and m columns
#' @param Vu initial guess for variance of marker effects
#' @param Ve initial guess for error variance
#' @param tol tolerance for declaring convergence
#' @param maxIter maximum iteration for attempting convergence
#' @param useEM should EM algorithm be used. If false, no estimation of
#' variance components is performed. The initial values are treated as true.
#'
#' @details
#' The model is solved in one of two ways. Henderson's mixed model equations
#' work with a square matrix of the fixed effects plus the markers. Written
#' on the records instead, the model works with a square matrix of the
#' records. The two give the same answer, and the cost of each is the cost of
#' the other with the number of records and the number of markers exchanged,
#' so the smaller of those two numbers names the cheaper method.
#'
#' Estimating variance components requires the trace of the marker block of
#' the inverse coefficient matrix, which only Henderson's equations supply, so
#' \code{useEM = TRUE} always uses the marker side however many records there
#' are. With \code{useEM = FALSE} the choice is free and the cheaper method is
#' taken.
#'
#' @return A list with the variance of the marker effects \code{Vu},
#' the error variance \code{Ve}, the fixed effects \code{beta}, the marker
#' effects \code{u} and the number of iterations \code{iter}
#'
#' @export
solveRRBLUP_EM = function(Y, X, M, Vu, Ve, tol, maxIter, useEM){
  .Deprecated(msg=emDeprecation("solveRRBLUP_EM", "solveRRBLUP",
                                "list(M)", "Vu"))
  return(.solveRRBLUP_EM(Y, X, M, Vu, Ve, tol, maxIter, useEM))
}

#' @title Solve RR-BLUP with EM and 2 random effects
#'
#' @description
#' This function is deprecated. Use \code{\link{solveRRBLUPMK}}, which
#' estimates the variance components far faster, or holds them fixed when
#' given \code{Vu} and \code{Ve}.
#'
#' Solves a univariate mixed model of form \eqn{y=X\beta+M_1u_1+M_2u_2+e} using
#' the Expectation-Maximization algorithm.
#'
#' @param Y a matrix with n rows and 1 column, for one trait, without
#' missing values. Remove the row of a record with a missing value from every
#' argument that has one row per record.
#' @param X a matrix with n rows and x columns
#' @param M1 a matrix with n rows and m columns
#' @param M2 a matrix with n rows and m columns, as many as \code{M1}
#' @param Vu1 initial guess for variance of the first marker effects
#' @param Vu2 initial guess for variance of the second marker effects
#' @param Ve initial guess for error variance
#' @param tol tolerance for declaring convergence
#' @param maxIter maximum iteration for attempting convergence
#' @param useEM should EM algorithm be used. If false, no estimation of
#' variance components is performed. The initial values are treated as true.
#'
#' @return A list with the variance of the marker effects \code{Vu} for each term,
#' the error variance \code{Ve}, the fixed effects \code{beta}, the marker
#' effects \code{u}, with a column for each term, and the number of iterations \code{iter}
#'
#' @export
solveRRBLUP_EM2 = function(Y, X, M1, M2, Vu1, Vu2, Ve, tol, maxIter, useEM){
  .Deprecated(msg=emDeprecation("solveRRBLUP_EM2", "solveRRBLUPMK",
                                "list(M1, M2)", "c(Vu1, Vu2)"))
  # u has a column for each term, so the terms need the same number of
  # markers. The C++ code would fail without saying why.
  if(ncol(M2)!=ncol(M1)){
    stop("M2 must have as many columns as M1; solveRRBLUPMK accepts ",
         "marker matrices with different numbers of columns")
  }
  return(.solveRRBLUP_EM2(Y, X, M1, M2, Vu1, Vu2, Ve, tol, maxIter, useEM))
}

#' @title Solve RR-BLUP with EM and 3 random effects
#'
#' @description
#' This function is deprecated. Use \code{\link{solveRRBLUPMK}}, which
#' estimates the variance components far faster, or holds them fixed when
#' given \code{Vu} and \code{Ve}.
#'
#' Solves a univariate mixed model of form \eqn{y=X\beta+M_1u_1+M_2u_2+M_3u_3+e} using
#' the Expectation-Maximization algorithm.
#'
#' @param Y a matrix with n rows and 1 column, for one trait, without
#' missing values. Remove the row of a record with a missing value from every
#' argument that has one row per record.
#' @param X a matrix with n rows and x columns
#' @param M1 a matrix with n rows and m columns
#' @param M2 a matrix with n rows and m columns, as many as \code{M1}
#' @param M3 a matrix with n rows and m columns, as many as \code{M1}
#' @param Vu1 initial guess for variance of the first marker effects
#' @param Vu2 initial guess for variance of the second marker effects
#' @param Vu3 initial guess for variance of the third marker effects
#' @param Ve initial guess for error variance
#' @param tol tolerance for declaring convergence
#' @param maxIter maximum iteration for attempting convergence
#' @param useEM should EM algorithm be used. If false, no estimation of
#' variance components is performed. The initial values are treated as true.
#'
#' @return A list with the variance of the marker effects \code{Vu} for each term,
#' the error variance \code{Ve}, the fixed effects \code{beta}, the marker
#' effects \code{u}, with a column for each term, and the number of iterations \code{iter}
#'
#' @export
solveRRBLUP_EM3 = function(Y, X, M1, M2, M3, Vu1, Vu2, Vu3, Ve, tol, maxIter,
                           useEM){
  .Deprecated(msg=emDeprecation("solveRRBLUP_EM3", "solveRRBLUPMK",
                                "list(M1, M2, M3)", "c(Vu1, Vu2, Vu3)"))
  # See solveRRBLUP_EM2
  if((ncol(M2)!=ncol(M1)) || (ncol(M3)!=ncol(M1))){
    stop("M2 and M3 must have as many columns as M1; solveRRBLUPMK ",
         "accepts marker matrices with different numbers of columns")
  }
  return(.solveRRBLUP_EM3(Y, X, M1, M2, M3, Vu1, Vu2,
                          Vu3, Ve, tol, maxIter, useEM))
}

# Defunct functions ----

#' @title Fast RR-BLUP (defunct)
#'
#' @description
#' This function was removed in AlphaSimR 3.0.1. Use
#' \code{\link{RRBLUP}} with \code{solver="cg"} in its place. To hold
#' \code{Vu} and \code{Ve} fixed, as \code{fastRRBLUP} did, supply them
#' with \code{estVarComp=FALSE}; otherwise they are estimated by REML.
#'
#' @param ... ignored
#'
#' @return Does not return; always stops with an error.
#'
#' @export
fastRRBLUP = function(...){
  .Defunct(new="RRBLUP",
           msg=paste("fastRRBLUP was removed in AlphaSimR 3.0.1.",
                     "Use RRBLUP(..., solver=\"cg\") in its place, with",
                     "estVarComp=FALSE to hold Vu and Ve fixed."))
}
