#include "alphasimr.h"

#if !defined(ARMA_BLAS_CAPITALS)
#define arma_dsyevr dsyevr
#else
#define arma_dsyevr DSYEVR
#endif

// LAPACK's dsyevr, with Armadillo's integer type for LAPACK, that of the
// LAPACK it links, and the hidden lengths of the three one-character
// arguments where Armadillo passes them, as R's own declaration in
// R_ext/Lapack.h has them
extern "C"
void arma_fortran(arma_dsyevr)(const char* JOBZ, const char* RANGE,
                               const char* UPLO, const arma::blas_int* N,
                               double* A, const arma::blas_int* LDA,
                               const double* VL, const double* VU,
                               const arma::blas_int* IL,
                               const arma::blas_int* IU, const double* ABSTOL,
                               arma::blas_int* M, double* W, double* Z,
                               const arma::blas_int* LDZ,
                               arma::blas_int* ISUPPZ, double* WORK,
                               const arma::blas_int* LWORK,
                               arma::blas_int* IWORK,
                               const arma::blas_int* LIWORK,
                               arma::blas_int* INFO
#if defined(ARMA_USE_FORTRAN_HIDDEN_ARGS)
                               , arma::blas_len JOBZ_LEN,
                               arma::blas_len RANGE_LEN,
                               arma::blas_len UPLO_LEN
#endif
                               );
#if defined(ARMA_USE_FORTRAN_HIDDEN_ARGS)
#define ARMA_DSYEVR_LENS , 1, 1, 1
#else
#define ARMA_DSYEVR_LENS
#endif

#include "mme.h"
#include "packedGv.h"
#include <utility>

// Solvers defined in mmeMultiTrait.cpp and mmeMultiKernel.cpp. The defaults
// repeat those of the definitions, which Rcpp reads to build the R
// interface, so they are declared here rather than in mme.h, where the
// defining files would see them twice.
Rcpp::List solveRRBLUPMV(const arma::mat& Y, const arma::mat& X,
                         const arma::mat& M, int maxIter=1000,
                         double tol=1e-6);
Rcpp::List solveRRBLUPMK(const arma::mat& y, const arma::mat& X,
                         const arma::field<arma::mat>& Mlist,
                         int maxIter=40);
Rcpp::List solveRRBLUPMKFixed(const arma::mat& y, const arma::mat& X,
                              const arma::field<arma::mat>& Mlist,
                              const arma::vec& theta);
Rcpp::List solveRRBLUPMKStart(const arma::mat& y, const arma::mat& X,
                              const arma::field<arma::mat>& Mlist,
                              int maxIter,
                              const arma::field<arma::mat>& VuStart,
                              const arma::mat& VeStart);

// The multikernel fit used by the callRRBLUP functions below. theta holds
// supplied variance components, Vu_1..Vu_k and then Ve, which are then held
// fixed, and is empty when they are to be estimated by REML. VuStart, one
// matrix per term with one row per trait, and VeStart hold supplied values
// for REML to start from instead, and are empty when it uses its own.
Rcpp::List fitRRBLUPMK(const arma::mat& y, const arma::mat& X,
                       const arma::field<arma::mat>& Mlist, int maxIter,
                       const arma::vec& theta,
                       const arma::field<arma::mat>& VuStart,
                       const arma::mat& VeStart){
  if(theta.n_elem>0){
    return solveRRBLUPMKFixed(y, X, Mlist, theta);
  }
  if(VuStart.n_elem>0){
    return solveRRBLUPMKStart(y, X, Mlist, maxIter, VuStart, VeStart);
  }
  return solveRRBLUPMK(y, X, Mlist, maxIter);
}

// Factorization of a mixed model coefficient matrix.
//
// The EM algorithm needs only two things from the coefficient matrix C: the
// solution of C*x=b, and the trace of the diagonal block of C^-1 belonging to
// each random effect. Neither requires the full inverse.
//
// C is symmetric and, with a positive value on the diagonal of every random
// effect block, positive definite, so C=L*L.t(). Writing Linv for inv(L),
//
//   C^-1     = Linv.t()*Linv
//   C^-1*b   = Linv.t()*(Linv*b)
//   diag(C^-1)_i = sum of squares of column i of Linv
//
// so the trace of a diagonal block is a sum of squares over the matching
// columns. Building Linv costs a Cholesky factorization plus a triangular
// inverse, about two thirds of what forming the full inverse costs, and both
// quantities above are then quadratic rather than cubic in the matrix size.
//
// A matrix that is not positive definite, which happens when X is rank
// deficient, falls back to the general inverse so that behavior is unchanged.
//
// Only the EM algorithm asks for a trace. Inverting the Cholesky factor costs
// another third of a cube and holds a second matrix the size of C, so a
// factorization that will only ever be solved against keeps the factor itself
// and substitutes through it instead. Set needTrace to false in that case.
class CoefMatFactor {
public:
  void compute(const arma::mat& C, bool needTrace = true){
    hasTrace = needTrace;
    // Factored in place, so the factor is never held twice
    useChol = arma::chol(Lfac, C, "lower");
    if(useChol && needTrace){
      useChol = arma::inv(Linv, arma::trimatl(Lfac));
      Lfac.reset();
    }
    if(useChol){
      Full.reset();
    }else{
      Linv.reset();
      Lfac.reset();
      hasTrace = true; // The fallback inverse supplies a trace either way
      Full = arma::inv(C);
    }
  }

  arma::mat solve(const arma::mat& b) const {
    if(useChol){
      if(hasTrace){
        return Linv.t()*(Linv*b);
      }
      // Forward substitution through L, then back substitution through L'.
      // Transposing the triangular view rather than the matrix keeps this
      // from building a transposed copy of the factor.
      return arma::solve(arma::trimatl(Lfac).t(),
                         arma::solve(arma::trimatl(Lfac), b));
    }
    return Full*b;
  }

  // Trace of the diagonal block of C^-1 spanning columns [first,last].
  // Only valid when the factorization was computed with needTrace.
  double blockTrace(arma::uword first, arma::uword last) const {
    if(useChol){
      return arma::accu(arma::square(Linv.cols(first,last)));
    }
    return arma::sum(Full(arma::span(first,last),
                          arma::span(first,last)).diag());
  }

private:
  arma::mat Linv; // inverse of the lower Cholesky factor, for a trace
  arma::mat Lfac; // the lower Cholesky factor itself, when no trace is wanted
  arma::mat Full; // full inverse, used only for the fallback
  bool useChol = false;
  bool hasTrace = true;
};

// Symmetric eigendecomposition, eigenvalues in ascending order. Up to
// eigenDcRows rows it is Armadillo's eig_sym with LAPACK's divide and
// conquer routine, dsyevd. Above that it calls dsyevr directly.
//
// dsyevd needs a workspace of 1+6N+2N^2 doubles, whose length LAPACK counts
// in a 32-bit integer, as R's LAPACK and Armadillo's blas_int are here. From
// about 32,700 rows the length overflows, and a workspace query returns one
// far too small without reporting an error. Armadillo therefore falls back
// to dsyev above 32,000 rows, which is safe but slow, and says so only at a
// warning level it does not print. eigen2 was written in 2017 for the errors
// such large matrices gave, and dsyevr asks for a workspace of only about 33N
// doubles and 10N integers. Below the limit dsyevd is the faster routine:
// at 8,000 rows it took 36 seconds where dsyevr took 41 on a full rank
// matrix, and 33 seconds against about 200 when half the eigenvalues were
// tied, as they are in a cross product of more markers than records.
// Eigenvectors of tied eigenvalues may differ between the two by a rotation
// within their space, which nothing the solvers compute from them depends
// on.
//
// X is symmetrized first: dsyevr reads only its lower triangle, and eig_sym
// warns about a matrix that is not symmetric, as a product such as M'*M can
// be in its last bits. eigval and eigvec are set to the right sizes. If
// calcVec is false, eigvec is not used. Returns zero on success and nonzero
// otherwise, as LAPACK's info does.
const arma::uword eigenDcRows = 32000;

int eigen2(arma::vec& eigval, arma::mat& eigvec, arma::mat X,
           bool calcVec){
  X = 0.5*(X+X.t());
  const arma::uword n = X.n_rows;
  if(n<=eigenDcRows){
    bool ok = calcVec ? arma::eig_sym(eigval, eigvec, X, "dc") :
      arma::eig_sym(eigval, X);
    return ok ? 0 : 1;
  }
  char JOBZ = calcVec ? 'V' : 'N';
  char RANGE = 'A';
  char UPLO = 'L';
  arma::blas_int N = arma::blas_int(n);
  arma::blas_int LDA = N;
  double VL = 0.0;
  double VU = 0.0;
  arma::blas_int IL = 0;
  arma::blas_int IU = 0;
  double ABSTOL = 0.0;
  arma::blas_int M = 0;
  arma::blas_int LDZ = calcVec ? N : 1;
  eigval.set_size(n);
  // Without eigenvectors LAPACK does not touch Z, and eigvec is left alone
  double zUnused = 0.0;
  double* Z = &zUnused;
  if(calcVec){
    eigvec.set_size(n, n);
    Z = eigvec.memptr();
  }
  arma::Col<arma::blas_int> ISUPPZ(2*n);
  // Workspace query
  double tmpWORK = 0.0;
  arma::blas_int LWORK = -1;
  arma::blas_int tmpIWORK = 0;
  arma::blas_int LIWORK = -1;
  arma::blas_int INFO = 0;
  arma_fortran(arma_dsyevr)(&JOBZ, &RANGE, &UPLO, &N, X.memptr(), &LDA, &VL,
                            &VU, &IL, &IU, &ABSTOL, &M, eigval.memptr(),
                            Z, &LDZ, ISUPPZ.memptr(), &tmpWORK,
                            &LWORK, &tmpIWORK, &LIWORK, &INFO
                            ARMA_DSYEVR_LENS);
  if(INFO!=0){
    return int(INFO);
  }
  LWORK = arma::blas_int(tmpWORK);
  LIWORK = tmpIWORK;
  arma::vec WORK(LWORK);
  arma::Col<arma::blas_int> IWORK(LIWORK);
  arma_fortran(arma_dsyevr)(&JOBZ, &RANGE, &UPLO, &N, X.memptr(), &LDA, &VL,
                            &VU, &IL, &IU, &ABSTOL, &M, eigval.memptr(),
                            Z, &LDZ, ISUPPZ.memptr(),
                            WORK.memptr(), &LWORK, IWORK.memptr(), &LIWORK,
                            &INFO ARMA_DSYEVR_LENS);
  return int(INFO);
}

// Objective function for REML using the FaST-LMM algorithm of Lippert et al.
// (2011), doi:10.1038/nmeth.1681. Written from the published description of
// the method; no code is taken from the FaST-LMM software.
//
// Unlike objREML and objREML2, the fixed effects are not projected out of
// the problem in advance. They are re-estimated by generalized least squares
// at every delta, which is why the restricted likelihood carries the
// log|X'*H^-1*X| term explicitly. The two formulations differ by a constant
// and are minimized at the same delta.
//
// param is log(delta). The parameter spans twenty decades and the likelihood
// is flat over most of them on a linear scale, so the search is made on the
// log scale.
Rcpp::List objREMLFastLMM(double param, Rcpp::List args){
  double df = args["df"];
  arma::vec yt = args["yt"];
  arma::mat Xt = args["Xt"];
  arma::vec s2 = args["s2"];
  double yy0 = args["yy0"];
  arma::vec Xy0 = args["Xy0"];
  arma::mat XX0 = args["XX0"];
  double nNull = args["nNull"];
  FastLMMFit fit = fastLMMFit(exp(param), yt, Xt, s2, yy0, Xy0, XX0, nNull);
  double value;
  if(fit.ok){
    value = df*log(fit.r) + fit.logDetH + fit.logDetA;
  }else{
    // X is rank deficient at this delta, so the point is excluded
    value = 1.0e100;
  }
  return Rcpp::List::create(Rcpp::Named("objective") = value,
                            Rcpp::Named("output") = 0);
}

// Finds the delta that minimizes the FaST-LMM REML objective.
//
// A coarse grid over log(delta) brackets the optimum before the bracket is
// refined, as recommended for FaST-LMM. Each grid point is linear in the rank
// of M*M', so the grid costs far less than the decomposition that precedes
// it, and it guards against the search settling on a local optimum.
double fastLMMDelta(Rcpp::List args){
  // delta = Ve/Vu carries the scale of the kernel, which is arbitrary:
  // multiplying the kernel by c multiplies the optimal delta by c and leaves
  // the fit unchanged. The search therefore runs from ten decades below the
  // smallest positive eigenvalue to ten above the largest, rather than around
  // one. A single average is not enough: a large eigenvalue whose direction
  // is absorbed by the fixed effects would set the scale while the variance
  // is estimated from the small ones, and the optimum could fall outside the
  // range. Eigenvalues within rounding of zero are not positive for this
  // purpose, since they would only widen the range.
  arma::vec s2 = args["s2"];
  double sMax = (s2.n_elem>0) ? s2.max() : 0.0;
  double sMin = sMax;
  double sTol = double(s2.n_elem)*arma::datum::eps*sMax;
  for(arma::uword i=0; i<s2.n_elem; ++i){
    if((s2(i)>sTol) && (s2(i)<sMin)) sMin = s2(i);
  }
  if(!(sMax>0.0) || !std::isfinite(sMax) || !(sMin>0.0)){
    sMin = 1.0;
    sMax = 1.0;
  }
  double logLower = log(1.0e-10)+log(sMin);
  double logUpper = log(1.0e10)+log(sMax);
  // Five grid points per decade, which is the density of the original
  // twenty-decade grid of 100 points
  int nGrid = std::max(100, int(std::ceil(5.0*(logUpper-logLower)/log(10.0)))+1);
  double step = (logUpper-logLower)/double(nGrid-1);
  int best = 0;
  double bestVal = 0.0;
  for(int i=0; i<nGrid; ++i){
    Rcpp::List gridOut = objREMLFastLMM(logLower+double(i)*step, args);
    double value = gridOut["objective"];
    if( (i==0) || (value<bestVal) ){
      bestVal = value;
      best = i;
    }
  }
  int lowIdx = (best>0) ? (best-1) : 0;
  int highIdx = (best<(nGrid-1)) ? (best+1) : (nGrid-1);
  Rcpp::List optRes = optimize(*objREMLFastLMM, args,
                               logLower+double(lowIdx)*step,
                               logLower+double(highIdx)*step,
                               1000, false, true, true);
  double logDelta = optRes["parameter"];
  return exp(logDelta);
}

// Produces a sum to zero design matrix with an intercept
arma::mat makeX(arma::uvec& x){
  arma::uword nTrain = x.n_elem;
  arma::uword nLevels = x.max();
  arma::mat X(nTrain,nLevels);
  if(nLevels==1){
    X.ones();
  }else{
    X.zeros();
    X.col(0).ones();
    for(arma::uword i=0; i<nTrain; ++i){
      if(x(i)==nLevels){
        X(i,arma::span(1,nLevels-1)).fill(-1.0);
      }else{
        X(i,x(i))=1;
      }
    }
  }
  return X;
}

// The intercept of each trait's fit, from fixed effects whose first columns
// are the design of makeX for the levels x. With every trait on every record
// it is the first fixed effect, the mean of the levels. A trait that is not
// recorded in some of the levels says nothing about them, and its fit drops a
// contrast, so that its first fixed effect is no longer a mean of anything.
// Its intercept is then the mean over the levels it is recorded in.
arma::rowvec fittedIntercept(const arma::mat& beta, const arma::uvec& x,
                             const arma::mat& Y){
  arma::rowvec mu = beta.row(0);
  if(Y.is_finite()){
    return mu;
  }
  const arma::uword nLevels = x.max();
  for(arma::uword j=0; j<Y.n_cols; ++j){
    std::vector<bool> seen(nLevels, false);
    for(arma::uword i=0; i<Y.n_rows; ++i){
      if(std::isfinite(Y(i,j))){
        seen[x(i)-1] = true;
      }
    }
    double total = 0.0, count = 0.0, last = 0.0;
    for(arma::uword l=0; l+1<nLevels; ++l){
      if(seen[l]){
        total += beta(1+l,j);
        count += 1.0;
      }
      last -= beta(1+l,j);
    }
    if(seen[nLevels-1]){
      total += last;
      count += 1.0;
    }
    if( (count>0.0) && (count<double(nLevels)) ){
      mu(j) += total/count;
    }
  }
  return mu;
}

// Produces a genotype design matrix
// z is an indicator vector matching y to individuals in G
// nGeno is the number of genotypes in the G matrix
arma::mat makeZ(arma::uvec& z, arma::uword nGeno){
  arma::uword nTrain = z.n_elem;
  arma::mat Z(nTrain,nGeno,arma::fill::zeros);
  for(arma::uword i=0; i<nTrain; ++i){
    Z(i,z(i)) = 1;
  }
  return Z;
}


//' @title Solve RR-BLUP
//'
//' @description
//' Solves a univariate mixed model of form \eqn{y=X\beta+Mu+e}, where
//' \eqn{u \sim N(0,I\sigma^2_u)} and \eqn{e \sim N(0,I\sigma^2_e)}. The
//' variance components are estimated by REML
//' \insertCite{patterson1971Recovery}{AlphaSimR} using the factored spectral
//' approach of FaST-LMM \insertCite{lippert2011FaST}{AlphaSimR}.
//'
//' @details
//' REML is reduced to a one dimensional search over delta, the ratio of the
//' residual variance to the marker variance. FaST-LMM works with M*M' itself
//' and re-estimates the fixed effects at every delta. One decomposition
//' therefore supplies the likelihood, the generalized least squares solution
//' for the fixed effects, and the BLUPs, and that decomposition is taken in
//' whichever of the two spaces is smaller. When there are fewer markers than
//' records the eigenvectors of M'*M serve in place of those of M*M', the rank
//' deficient directions are summarized analytically, and no matrix larger
//' than M is ever formed.
//'
//' This is an independent implementation of the published method. It shares
//' no code with the FaST-LMM software distributed by Microsoft.
//'
//' @param y a matrix with n rows and 1 column, for one trait, without
//' missing values. Remove the row of a record with a missing value from every
//' argument that has one row per record.
//' @param X a matrix with n rows and x columns. Columns that are linearly
//' dependent on the others are dropped and get a fixed effect of zero. An
//' intercept, a column whose values are all the same, is always kept.
//' @param M a matrix with n rows and m columns
//'
//' @return A list with the marker variance \code{Vu}, the residual variance
//' \code{Ve}, the fixed effects \code{beta} and the marker effects \code{u}.
//'
//' @references
//' \insertAllCited{}
//'
//' @export
// [[Rcpp::export]]
Rcpp::List solveRRBLUP(const arma::mat& y, const arma::mat& X,
                       const arma::mat& M){
  arma::uword n = y.n_rows;
  arma::uword m = M.n_cols;
  if( (X.n_rows!=n) || (M.n_rows!=n) ){
    Rcpp::stop("solveRRBLUP: y, X and M must have the same number of rows");
  }
  if(!y.is_finite() || !M.is_finite()){
    Rcpp::stop("solveRRBLUP: y and M must not contain missing or infinite "
               "values");
  }
  // Columns of X that depend on the others are dropped, and the fit uses Xr,
  // an orthonormal basis for the span of the rest, so a badly scaled X costs
  // no precision; see fixedDesign
  const FixedDesign fd = fixedDesign(X);
  if(fd.keep.n_elem==0){
    Rcpp::stop("solveRRBLUP: X must have at least one nonzero column");
  }
  const arma::mat& Xr = fd.Q;
  arma::uword q = Xr.n_cols;
  if(q>=n){
    Rcpp::stop("solveRRBLUP: the rank of X must be smaller than the number "
               "of records");
  }
  double df = double(n)-double(q);

  // A least squares fit is taken off y and added back to the fixed effects
  // at the end, which keeps a large mean from swamping the sums of squares
  arma::mat b0;
  arma::vec yv = removeLeastSquares(Xr, y, b0).col(0);

  arma::vec s2;  // eigenvalues of M*M' that are kept
  arma::vec yt;  // U'*y
  arma::mat Xt;  // U'*X
  arma::mat MtU; // M'*U, low rank branch only
  arma::mat U;   // full rank branch only
  // Quantities outside the span of the kept eigenvectors
  double yy0 = 0.0;
  arma::vec Xy0(q, arma::fill::zeros);
  arma::mat XX0(q, q, arma::fill::zeros);
  double nNull = 0.0;

  if(m<n){
    // M'*M and M*M' share their nonzero eigenvalues, and the eigenvectors of
    // the larger follow from those of the smaller as U = M*V*diag(1/s). The
    // rotations below use that identity, so U itself is never formed.
    arma::vec Mty = M.t()*yv;
    arma::mat MtX = M.t()*Xr;
    arma::vec eigval(m);
    arma::mat eigvec(m,m);
    eigen2(eigval, eigvec, M.t()*M);
    double cutoff = rankCutoff(eigval.max(), n);
    arma::uvec keep = find(eigval>cutoff);
    s2 = eigval(keep);
    arma::mat Vk = eigvec.cols(keep);
    arma::vec sInv = 1.0/sqrt(s2);
    yt = sInv%(Vk.t()*Mty);
    Xt = Vk.t()*MtX;
    Xt.each_col() %= sInv;
    MtU = Vk;
    MtU.each_row() %= sqrt(s2).t();
    // The remaining n-k directions have a zero eigenvalue. Their
    // contribution is the same for every delta apart from a factor of
    // 1/delta, so it is summarized here rather than being stored.
    nNull = double(n)-double(s2.n_elem);
    // The parts of y and X in the null space are formed before their cross
    // products. Subtracting cross products instead, as in X'*X-Xt'*Xt, can
    // leave XX0 slightly negative when X lies in the span of the kernel,
    // and a tiny delta then turns that into a negative precision for the
    // fixed effects. The projection on the span is applied through the
    // rotated values already in hand, U*U'*v = M*Vk*diag(1/sqrt(s2))*(U'*v),
    // where U'*v is yt or Xt.
    arma::vec y0 = yv-M*(Vk*(sInv%yt));
    arma::mat X0 = Xr-M*(Vk*(Xt.each_col()%sInv));
    yy0 = arma::dot(y0, y0);
    Xy0 = X0.t()*y0;
    XX0 = X0.t()*X0;
  }else{
    // M*M' is the smaller of the two, and its decomposition spans all of
    // R^n, so there is no null space to account for
    arma::mat K = M*M.t();
    arma::vec eigval(n);
    U.set_size(n,n);
    eigen2(eigval, U, K);
    K.reset();
    eigval.elem(find(eigval<=rankCutoff(eigval.max(), n))).zeros();
    s2 = eigval;
    yt = U.t()*yv;
    Xt = U.t()*Xr;
  }

  Rcpp::List args = Rcpp::List::create(Rcpp::Named("df")=df,
                                       Rcpp::Named("yt")=yt,
                                       Rcpp::Named("Xt")=Xt,
                                       Rcpp::Named("s2")=s2,
                                       Rcpp::Named("yy0")=yy0,
                                       Rcpp::Named("Xy0")=Xy0,
                                       Rcpp::Named("XX0")=XX0,
                                       Rcpp::Named("nNull")=nNull);

  // Estimate variances. A coarse grid over log(delta) brackets the optimum
  // before the bracket is refined, as recommended for FaST-LMM. Each grid
  // point is linear in the rank of M*M', so the grid costs far less than the
  // decomposition that precedes it, and it guards against the search
  // settling on a local optimum.
  double delta = fastLMMDelta(args);

  // Solve the mixed model equations at the estimated delta
  FastLMMFit fit = fastLMMFit(delta, yt, Xt, s2, yy0, Xy0, XX0, nNull);
  if(!fit.ok){
    Rcpp::stop("solveRRBLUP: mixed model equations could not be solved");
  }
  arma::mat beta = fixedEffectsFromBasis(fd, fit.beta+b0, X.n_cols);

  // The BLUPs are u = M'*H^-1*(y-X*beta), which the decomposition already
  // in hand applies without a second factorization
  arma::vec et = yt-Xt*fit.beta; // U'*(y-X*beta)
  arma::vec etd = et/(s2+delta);
  arma::mat u;
  if(m<n){
    // u is MtU*etd, the sqrt(s2) in MtU canceling the 1/sqrt(s2) of the
    // rotation. Eigenvectors of M'*M below the cutoff are given no effect:
    // the likelihood was fitted with their eigenvalues set to zero, so the
    // BLUPs are those of that same model. Along the kept ones the null
    // space term M'*(I-U*U')*e is exactly zero, and forming it as
    // M'*e-MtU*et would only leave rounding that 1/delta amplifies, which
    // ruined the effects when delta was tiny, as for a response with almost
    // no residual variation. Along the discarded ones 1/delta would also
    // stand in for 1/(s+delta), which is far too large when delta is tiny.
    u = MtU*etd;
  }else{
    // An eigenvalue set to zero by the rank rule was fitted as having no
    // genetic variance, so its direction gets no effect. Left in, it would
    // carry a gain of 1/delta where the kernel itself implies 1/(s+delta).
    etd.elem(find(s2==0.0)).zeros();
    u = M.t()*(U*etd);
  }

  double Vu = fit.r/df;
  double Ve = delta*Vu;
  return Rcpp::List::create(Rcpp::Named("Vu")=Vu,
                            Rcpp::Named("Ve")=Ve,
                            Rcpp::Named("beta")=beta,
                            Rcpp::Named("u")=u);
}

// Stops if any argument of an EM solver has a missing or infinite value, which
// would otherwise make every result NaN without any error
void checkFiniteEM(const std::vector<const arma::mat*>& args,
                   const char* name){
  for(const arma::mat* A : args){
    if(!A->is_finite()){
      Rcpp::stop("%s: no argument may contain missing or infinite values",
                 name);
    }
  }
}

//' @title Solve RR-BLUP with EM
//'
//' @description
//' Solves a univariate mixed model of form \eqn{y=X\beta+Mu+e} using
//' the Expectation-Maximization algorithm.
//'
//' @param Y a matrix with n rows and 1 column, for one trait, without
//' missing values. Remove the row of a record with a missing value from every
//' argument that has one row per record.
//' @param X a matrix with n rows and x columns
//' @param M a matrix with n rows and m columns
//' @param Vu initial guess for variance of marker effects
//' @param Ve initial guess for error variance
//' @param tol tolerance for declaring convergence
//' @param maxIter maximum iteration for attempting convergence
//' @param useEM should EM algorithm be used. If false, no estimation of
//' variance components is performed. The initial values are treated as true.
//'
//' @details
//' The model is solved in one of two ways. Henderson's mixed model equations
//' work with a square matrix of the fixed effects plus the markers. Written
//' on the records instead, the model works with a square matrix of the
//' records. The two give the same answer, and the cost of each is the cost of
//' the other with the number of records and the number of markers exchanged,
//' so the smaller of those two numbers names the cheaper method.
//'
//' Estimating variance components requires the trace of the marker block of
//' the inverse coefficient matrix, which only Henderson's equations supply, so
//' \code{useEM = TRUE} always uses the marker side however many records there
//' are. With \code{useEM = FALSE} the choice is free and the cheaper method is
//' taken.
//'
//' @return A list with the variance of the marker effects \code{Vu},
//' the error variance \code{Ve}, the fixed effects \code{beta}, the marker
//' effects \code{u} and the number of iterations \code{iter}
//'
//' @export
// [[Rcpp::export]]
Rcpp::List solveRRBLUP_EM(arma::mat& Y, arma::mat& X,
                          arma::mat& M, double Vu, double Ve, 
                          double tol, int maxIter,
                          bool useEM){
  checkFiniteEM({&Y, &X, &M}, "solveRRBLUP_EM");
  double lambda = Ve/Vu;
  double delta=0,VeN=0,VuN=0;
  int iter=0;
  arma::uword n=Y.n_rows,m=M.n_cols,q=X.n_cols;
  // The EM algorithm needs the trace of the marker block of the inverse
  // coefficient matrix, which is a property of Henderson's equations, so
  // estimating variance components always uses the marker side. With the
  // variance components held fixed either method gives the same answer and
  // the cheaper one is taken. See useRecordSide for how that is decided.
  if(!useEM && useRecordSide(n,m)){
    // V = M*M'*Vu + I*Ve, factored once and solved against the fixed effects
    // and the response together. Nothing of size m by n is formed: M'
    // multiplies a single vector of records rather than the whole of V^-1.
    arma::mat V = M*M.t();
    V *= Vu;
    V.diag() += Ve;
    arma::mat rhs = arma::join_rows(X,Y);
    arma::mat Vinvrhs;
    if(!arma::solve(Vinvrhs, V, rhs, arma::solve_opts::likely_sympd)){
      Rcpp::stop("solveRRBLUP_EM: mixed model equations could not be solved");
    }
    V.reset();
    rhs.reset();
    const arma::mat VinvX = Vinvrhs.head_cols(q);
    const arma::mat VinvY = Vinvrhs.tail_cols(1);
    arma::mat beta = solve(X.t()*VinvX, X.t()*VinvY);
    arma::mat u = M.t()*(VinvY-VinvX*beta)*Vu;
    return Rcpp::List::create(Rcpp::Named("Vu")=Vu,
                              Rcpp::Named("Ve")=Ve,
                              Rcpp::Named("beta")=beta,
                              Rcpp::Named("u")=u,
                              Rcpp::Named("iter")=iter);
  }
  arma::mat RHS(q+m,q+m),LHS(q+m,1),Rvec(q+m,1);
  const arma::mat XtM = X.t()*M;
  RHS(arma::span(0,q-1),arma::span(0,q-1)) = X.t()*X;
  RHS(arma::span(0,q-1),arma::span(q,q+m-1)) = XtM;
  RHS(arma::span(q,q+m-1),arma::span(0,q-1)) = XtM.t();
  RHS(arma::span(q,q+m-1),arma::span(q,q+m-1)) = M.t()*M;
  RHS(arma::span(q,q+m-1),arma::span(q,q+m-1)).diag() += lambda;
  Rvec(arma::span(0,q-1),0) = X.t()*Y;
  Rvec(arma::span(q,q+m-1),0) = M.t()*Y;
  CoefMatFactor RHSfac;
  // Only the EM iterations ask for a trace, so a single solve keeps the
  // Cholesky factor rather than paying to invert it
  RHSfac.compute(RHS, useEM);
  LHS = RHSfac.solve(Rvec);
  if(useEM){
    const double YtY = as_scalar(Y.t()*Y);
    VeN = as_scalar(YtY-LHS.t()*Rvec)/(n-q);
    VuN = as_scalar(
      LHS(arma::span(q,q+m-1),0).t()*LHS(arma::span(q,q+m-1),0)+
        Ve*RHSfac.blockTrace(q, q+m-1)
    )/m;
    delta = VeN/VuN-lambda;
    while(fabs(delta)>tol){
      Ve = VeN;
      Vu = VuN;
      RHS(arma::span(q,q+m-1),arma::span(q,q+m-1)).diag() += delta;
      lambda += delta;
      RHSfac.compute(RHS);
      LHS = RHSfac.solve(Rvec);
      iter++;
      if(iter>=maxIter){
        Rcpp::Rcerr<<"Warning: did not converge, reached maxIter\n";
        break;
      }
      VeN = as_scalar(YtY-LHS.t()*Rvec)/(n-q);
      VuN = as_scalar(
        LHS(arma::span(q,q+m-1),0).t()*LHS(arma::span(q,q+m-1),0)+
          Ve*RHSfac.blockTrace(q, q+m-1)
      )/m;
      delta = VeN/VuN-lambda;
    }
  }
  return Rcpp::List::create(Rcpp::Named("Vu")=Vu,
                            Rcpp::Named("Ve")=Ve,
                            Rcpp::Named("beta")=LHS.rows(arma::span(0,q-1)),
                            Rcpp::Named("u")=LHS.rows(arma::span(q,q+m-1)),
                            Rcpp::Named("iter")=iter);
}

//' @title Solve RR-BLUP with EM and 2 random effects
//'
//' @description
//' Solves a univariate mixed model of form \eqn{y=X\beta+M_1u_1+M_2u_2+e} using
//' the Expectation-Maximization algorithm.
//'
//' @param Y a matrix with n rows and 1 column, for one trait, without
//' missing values. Remove the row of a record with a missing value from every
//' argument that has one row per record.
//' @param X a matrix with n rows and x columns
//' @param M1 a matrix with n rows and m columns
//' @param M2 a matrix with n rows and m columns, as many as \code{M1}
//' @param Vu1 initial guess for variance of the first marker effects
//' @param Vu2 initial guess for variance of the second marker effects
//' @param Ve initial guess for error variance
//' @param tol tolerance for declaring convergence
//' @param maxIter maximum iteration for attempting convergence
//' @param useEM should EM algorithm be used. If false, no estimation of
//' variance components is performed. The initial values are treated as true.
//'
//' @return A list with the variance of the marker effects \code{Vu} for each term,
//' the error variance \code{Ve}, the fixed effects \code{beta}, the marker
//' effects \code{u}, with a column for each term, and the number of iterations \code{iter}
//'
//' @export
// [[Rcpp::export]]
Rcpp::List solveRRBLUP_EM2(const arma::mat& Y, const arma::mat& X,
                           const arma::mat& M1, const arma::mat& M2, 
                           double Vu1, double Vu2, double Ve, 
                           double tol, int maxIter, bool useEM){
  checkFiniteEM({&Y, &X, &M1, &M2}, "solveRRBLUP_EM2");
  double lambda1 = Ve/Vu1;
  double lambda2 = Ve/Vu2;
  double delta1=0,delta2=0,VeN=0,Vu1N=0,Vu2N=0;
  int iter=0;
  arma::uword n=Y.n_rows,m=M1.n_cols,q=X.n_cols;
  if(!useEM & (n<(2*m))){
    arma::mat Vinv = inv_sympd(M1*M1.t()*Vu1+M2*M2.t()*Vu2+arma::eye(n,n)*Ve);
    arma::mat beta = solve(X.t()*Vinv*X, X.t()*Vinv*Y);
    arma::mat u(m,2);
    u.col(0) = M1.t()*Vinv*(Y-X*beta)*Vu1;
    u.col(1) = M2.t()*Vinv*(Y-X*beta)*Vu2;
    arma::vec Vu(2);
    Vu(0) = Vu1;
    Vu(1) = Vu2;
    return Rcpp::List::create(Rcpp::Named("Vu")=Vu,
                              Rcpp::Named("Ve")=Ve,
                              Rcpp::Named("beta")=beta,
                              Rcpp::Named("u")=u,
                              Rcpp::Named("iter")=iter);
  }
  arma::mat RHS(q+2*m,q+2*m),LHS(q+2*m,1),Rvec(q+2*m,1);
  // Top row
  RHS(arma::span(0,q-1),arma::span(0,q-1)) = X.t()*X;
  RHS(arma::span(0,q-1),arma::span(q,q+m-1)) = X.t()*M1;
  RHS(arma::span(0,q-1),arma::span(q+m,q+2*m-1)) = X.t()*M2;
  // Second row
  RHS(arma::span(q,q+m-1),arma::span(0,q-1)) =
    RHS(arma::span(0,q-1),arma::span(q,q+m-1)).t();
  RHS(arma::span(q,q+m-1),arma::span(q,q+m-1)) = M1.t()*M1;
  RHS(arma::span(q,q+m-1),arma::span(q+m,q+2*m-1)) = M1.t()*M2;
  // Third row
  RHS(arma::span(q+m,q+2*m-1),arma::span(0,q-1)) =
    RHS(arma::span(0,q-1),arma::span(q+m,q+2*m-1)).t();
  RHS(arma::span(q+m,q+2*m-1),arma::span(q,q+m-1)) =
    RHS(arma::span(q,q+m-1),arma::span(q+m,q+2*m-1)).t();
  RHS(arma::span(q+m,q+2*m-1),arma::span(q+m,q+2*m-1)) = M2.t()*M2;
  // Add to diagonal
  RHS(arma::span(q,q+m-1),arma::span(q,q+m-1)).diag() += lambda1;
  RHS(arma::span(q+m,q+2*m-1),arma::span(q+m,q+2*m-1)).diag() += lambda2;
  Rvec(arma::span(0,q-1),0) = X.t()*Y;
  Rvec(arma::span(q,q+m-1),0) = M1.t()*Y;
  Rvec(arma::span(q+m,q+2*m-1),0) = M2.t()*Y;
  CoefMatFactor RHSfac;
  // Only the EM iterations ask for a trace, so a single solve keeps the
  // Cholesky factor rather than paying to invert it
  RHSfac.compute(RHS, useEM);
  LHS = RHSfac.solve(Rvec);
  if(useEM){
    const double YtY = as_scalar(Y.t()*Y);
    VeN = as_scalar(YtY-LHS.t()*Rvec)/(n-q);
    Vu1N = as_scalar(
      LHS(arma::span(q,q+m-1),0).t()*LHS(arma::span(q,q+m-1),0)+
        Ve*RHSfac.blockTrace(q, q+m-1)
    )/m;
    Vu2N = as_scalar(
      LHS(arma::span(q+m,q+2*m-1),0).t()*LHS(arma::span(q+m,q+2*m-1),0)+
        Ve*RHSfac.blockTrace(q+m, q+2*m-1)
    )/m;
    delta1 = VeN/Vu1N-lambda1;
    delta2 = VeN/Vu2N-lambda2;
    while((fabs(delta1)>tol) || (fabs(delta2)>tol)){
      Ve = VeN;
      Vu1 = Vu1N;
      Vu2 = Vu2N;
      RHS(arma::span(q,q+m-1),arma::span(q,q+m-1)).diag() += delta1;
      RHS(arma::span(q+m,q+2*m-1),arma::span(q+m,q+2*m-1)).diag() += delta2;
      lambda1 += delta1;
      lambda2 += delta2;
      RHSfac.compute(RHS);
      LHS = RHSfac.solve(Rvec);
      iter++;
      if(iter>=maxIter){
        Rcpp::Rcerr<<"Warning: did not converge, reached maxIter\n";
        break;
      }
      VeN = as_scalar(YtY-LHS.t()*Rvec)/(n-q);
      Vu1N = as_scalar(
        LHS(arma::span(q,q+m-1),0).t()*LHS(arma::span(q,q+m-1),0)+
          Ve*RHSfac.blockTrace(q, q+m-1)
      )/m;
      Vu2N = as_scalar(
        LHS(arma::span(q+m,q+2*m-1),0).t()*LHS(arma::span(q+m,q+2*m-1),0)+
          Ve*RHSfac.blockTrace(q+m, q+2*m-1)
      )/m;
      delta1 = VeN/Vu1N-lambda1;
      delta2 = VeN/Vu2N-lambda2;
    }
  }
  arma::vec Vu(2);
  Vu(0) = Vu1;
  Vu(1) = Vu2;
  arma::mat u(m,2);
  u.col(0) = LHS.rows(arma::span(q,q+m-1));
  u.col(1) = LHS.rows(arma::span(q+m,q+2*m-1));
  return Rcpp::List::create(Rcpp::Named("Vu")=Vu,
                            Rcpp::Named("Ve")=Ve,
                            Rcpp::Named("beta")=LHS.rows(arma::span(0,q-1)),
                            Rcpp::Named("u")=u,
                            Rcpp::Named("iter")=iter);
}

//' @title Solve RR-BLUP with EM and 3 random effects
//'
//' @description
//' Solves a univariate mixed model of form \eqn{y=X\beta+M_1u_1+M_2u_2+M_3u_3+e} using
//' the Expectation-Maximization algorithm.
//'
//' @param Y a matrix with n rows and 1 column, for one trait, without
//' missing values. Remove the row of a record with a missing value from every
//' argument that has one row per record.
//' @param X a matrix with n rows and x columns
//' @param M1 a matrix with n rows and m columns
//' @param M2 a matrix with n rows and m columns, as many as \code{M1}
//' @param M3 a matrix with n rows and m columns, as many as \code{M1}
//' @param Vu1 initial guess for variance of the first marker effects
//' @param Vu2 initial guess for variance of the second marker effects
//' @param Vu3 initial guess for variance of the third marker effects
//' @param Ve initial guess for error variance
//' @param tol tolerance for declaring convergence
//' @param maxIter maximum iteration for attempting convergence
//' @param useEM should EM algorithm be used. If false, no estimation of
//' variance components is performed. The initial values are treated as true.
//'
//' @return A list with the variance of the marker effects \code{Vu} for each term,
//' the error variance \code{Ve}, the fixed effects \code{beta}, the marker
//' effects \code{u}, with a column for each term, and the number of iterations \code{iter}
//'
//' @export
// [[Rcpp::export]]
Rcpp::List solveRRBLUP_EM3(const arma::mat& Y, const arma::mat& X,
                           const arma::mat& M1, const arma::mat& M2, 
                           const arma::mat& M3, double Vu1, double Vu2, 
                           double Vu3, double Ve, double tol, 
                           int maxIter, bool useEM){
  checkFiniteEM({&Y, &X, &M1, &M2, &M3}, "solveRRBLUP_EM3");
  double lambda1 = Ve/Vu1;
  double lambda2 = Ve/Vu2;
  double lambda3 = Ve/Vu3;
  double delta1=0,delta2=0,delta3=0,VeN=0,Vu1N=0,Vu2N=0,Vu3N=0;
  int iter=0;
  arma::uword n=Y.n_rows,m=M1.n_cols,q=X.n_cols;
  if(!useEM & (n<(3*m))){
    arma::mat Vinv = inv_sympd(M1*M1.t()*Vu1+M2*M2.t()*Vu2+M3*M3.t()*Vu3+arma::eye(n,n)*Ve);
    arma::mat beta = solve(X.t()*Vinv*X, X.t()*Vinv*Y);
    arma::mat u(m,3);
    u.col(0) = M1.t()*Vinv*(Y-X*beta)*Vu1;
    u.col(1) = M2.t()*Vinv*(Y-X*beta)*Vu2;
    u.col(2) = M3.t()*Vinv*(Y-X*beta)*Vu3;
    arma::vec Vu(3);
    Vu(0) = Vu1;
    Vu(1) = Vu2;
    Vu(2) = Vu3;
    return Rcpp::List::create(Rcpp::Named("Vu")=Vu,
                              Rcpp::Named("Ve")=Ve,
                              Rcpp::Named("beta")=beta,
                              Rcpp::Named("u")=u,
                              Rcpp::Named("iter")=iter);
  }
  arma::mat RHS(q+3*m,q+3*m),LHS(q+3*m,1),Rvec(q+3*m,1);
  // Top row
  RHS(arma::span(0,q-1),arma::span(0,q-1)) = X.t()*X;
  RHS(arma::span(0,q-1),arma::span(q,q+m-1)) = X.t()*M1;
  RHS(arma::span(0,q-1),arma::span(q+m,q+2*m-1)) = X.t()*M2;
  RHS(arma::span(0,q-1),arma::span(q+2*m,q+3*m-1)) = X.t()*M3;
  // Second row
  RHS(arma::span(q,q+m-1),arma::span(0,q-1)) =
    RHS(arma::span(0,q-1),arma::span(q,q+m-1)).t();
  RHS(arma::span(q,q+m-1),arma::span(q,q+m-1)) = M1.t()*M1;
  RHS(arma::span(q,q+m-1),arma::span(q+m,q+2*m-1)) = M1.t()*M2;
  RHS(arma::span(q,q+m-1),arma::span(q+2*m,q+3*m-1)) = M1.t()*M3;
  // Third row
  RHS(arma::span(q+m,q+2*m-1),arma::span(0,q-1)) =
    RHS(arma::span(0,q-1),arma::span(q+m,q+2*m-1)).t();
  RHS(arma::span(q+m,q+2*m-1),arma::span(q,q+m-1)) =
    RHS(arma::span(q,q+m-1),arma::span(q+m,q+2*m-1)).t();
  RHS(arma::span(q+m,q+2*m-1),arma::span(q+m,q+2*m-1)) = M2.t()*M2;
  RHS(arma::span(q+m,q+2*m-1),arma::span(q+2*m,q+3*m-1)) = M2.t()*M3;
  // Fourth row
  RHS(arma::span(q+2*m,q+3*m-1),arma::span(0,q-1)) =
    RHS(arma::span(0,q-1),arma::span(q+2*m,q+3*m-1)).t();
  RHS(arma::span(q+2*m,q+3*m-1),arma::span(q,q+m-1)) =
    RHS(arma::span(q,q+m-1),arma::span(q+2*m,q+3*m-1)).t();
  RHS(arma::span(q+2*m,q+3*m-1),arma::span(q+m,q+2*m-1)) =
    RHS(arma::span(q+m,q+2*m-1),arma::span(q+2*m,q+3*m-1)).t();
  RHS(arma::span(q+2*m,q+3*m-1),arma::span(q+2*m,q+3*m-1)) = M3.t()*M3;
  // Add to diagonal
  RHS(arma::span(q,q+m-1),arma::span(q,q+m-1)).diag() += lambda1;
  RHS(arma::span(q+m,q+2*m-1),arma::span(q+m,q+2*m-1)).diag() += lambda2;
  RHS(arma::span(q+2*m,q+3*m-1),arma::span(q+2*m,q+3*m-1)).diag() += lambda3;
  Rvec(arma::span(0,q-1),0) = X.t()*Y;
  Rvec(arma::span(q,q+m-1),0) = M1.t()*Y;
  Rvec(arma::span(q+m,q+2*m-1),0) = M2.t()*Y;
  Rvec(arma::span(q+2*m,q+3*m-1),0) = M3.t()*Y;
  CoefMatFactor RHSfac;
  // Only the EM iterations ask for a trace, so a single solve keeps the
  // Cholesky factor rather than paying to invert it
  RHSfac.compute(RHS, useEM);
  LHS = RHSfac.solve(Rvec);
  if(useEM){
    const double YtY = as_scalar(Y.t()*Y);
    VeN = as_scalar(YtY-LHS.t()*Rvec)/(n-q);
    Vu1N = as_scalar(
      LHS(arma::span(q,q+m-1),0).t()*LHS(arma::span(q,q+m-1),0)+
        Ve*RHSfac.blockTrace(q, q+m-1)
    )/m;
    Vu2N = as_scalar(
      LHS(arma::span(q+m,q+2*m-1),0).t()*LHS(arma::span(q+m,q+2*m-1),0)+
        Ve*RHSfac.blockTrace(q+m, q+2*m-1)
    )/m;
    Vu3N = as_scalar(
      LHS(arma::span(q+2*m,q+3*m-1),0).t()*LHS(arma::span(q+2*m,q+3*m-1),0)+
        Ve*RHSfac.blockTrace(q+2*m, q+3*m-1)
    )/m;
    delta1 = VeN/Vu1N-lambda1;
    delta2 = VeN/Vu2N-lambda2;
    delta3 = VeN/Vu3N-lambda3;
    while((fabs(delta1)>tol) || (fabs(delta2)>tol) || (fabs(delta3)>tol)){
      Ve = VeN;
      Vu1 = Vu1N;
      Vu2 = Vu2N;
      Vu3 = Vu3N;
      RHS(arma::span(q,q+m-1),arma::span(q,q+m-1)).diag() += delta1;
      RHS(arma::span(q+m,q+2*m-1),arma::span(q+m,q+2*m-1)).diag() += delta2;
      RHS(arma::span(q+2*m,q+3*m-1),arma::span(q+2*m,q+3*m-1)).diag() += delta3;
      lambda1 += delta1;
      lambda2 += delta2;
      lambda3 += delta3;
      RHSfac.compute(RHS);
      LHS = RHSfac.solve(Rvec);
      iter++;
      if(iter>=maxIter){
        Rcpp::Rcerr<<"Warning: did not converge, reached maxIter\n";
        break;
      }
      VeN = as_scalar(YtY-LHS.t()*Rvec)/(n-q);
      Vu1N = as_scalar(
        LHS(arma::span(q,q+m-1),0).t()*LHS(arma::span(q,q+m-1),0)+
          Ve*RHSfac.blockTrace(q, q+m-1)
      )/m;
      Vu2N = as_scalar(
        LHS(arma::span(q+m,q+2*m-1),0).t()*LHS(arma::span(q+m,q+2*m-1),0)+
          Ve*RHSfac.blockTrace(q+m, q+2*m-1)
      )/m;
      Vu3N = as_scalar(
        LHS(arma::span(q+2*m,q+3*m-1),0).t()*LHS(arma::span(q+2*m,q+3*m-1),0)+
          Ve*RHSfac.blockTrace(q+2*m, q+3*m-1)
      )/m;
      delta1 = VeN/Vu1N-lambda1;
      delta2 = VeN/Vu2N-lambda2;
      delta3 = VeN/Vu3N-lambda3;
    }
  }
  arma::vec Vu(3);
  Vu(0) = Vu1;
  Vu(1) = Vu2;
  Vu(2) = Vu3;
  arma::mat u(m,3);
  u.col(0) = LHS.rows(arma::span(q,q+m-1));
  u.col(1) = LHS.rows(arma::span(q+m,q+2*m-1));
  u.col(2) = LHS.rows(arma::span(q+2*m,q+3*m-1));
  return Rcpp::List::create(Rcpp::Named("Vu")=Vu,
                            Rcpp::Named("Ve")=Ve,
                            Rcpp::Named("beta")=LHS.rows(arma::span(0,q-1)),
                            Rcpp::Named("u")=u,
                            Rcpp::Named("iter")=iter);
}

// The conjugate gradient iteration reads the marker genotypes twice per
// iteration, and at one byte per marker those reads are limited by memory
// bandwidth. The iteration therefore works from a copy packed to one bit per
// allele: marker j of the chip is bit j%8 of column j/8, and row i*P+h holds
// haplotype h of individual i, so an individual's haplotypes sit next to each
// other. For a diploid this is a quarter of the size of the dosage matrix.
// Bits past the last marker are zero.
//
// The copy is built a tile of individuals at a time. Markers that are close
// together in the genome then share the cache lines read for the tile, and
// each block writes only its own rows, so the result does not depend on the
// number of threads.
arma::Mat<unsigned char> packChipPlanes(const PackedGeno& g, const LociPos& pos,
                                        int nThreads){
  arma::uword ploidy = g.ploidy;
  arma::uword nInd = g.nInd;
  arma::uword nLoci = pos.base.size();
  arma::uword nCol = (nLoci+7)/8;
  arma::uword nRow = nInd*ploidy;
  arma::Mat<unsigned char> planes(nRow,nCol);
  const arma::uword kPackTile = 64;
  arma::uword nBlocks = countBlocks(nInd);
  if(nBlocks < static_cast<arma::uword>(nThreads)){
    nThreads = static_cast<int>(nBlocks);
  }
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nThreads)
#endif
  for(arma::uword block=0; block<nBlocks; ++block){
    arma::uword indStart = blockStart(nInd, nBlocks, block);
    arma::uword indEnd = blockStart(nInd, nBlocks, block+1);
    for(arma::uword t0=indStart; t0<indEnd; t0+=kPackTile){
      arma::uword t1 = std::min(t0+kPackTile, indEnd);
      for(arma::uword c=0; c<nCol; ++c){
        arma::uword nb = std::min(8*c+8, nLoci)-8*c;
        unsigned char* col = planes.colptr(c);
        // The column's markers' positions are copied out once, so that the
        // record loop below does not look them up for every bit
        const unsigned char* base[8];
        arma::uword indStride[8], hapStride[8];
        unsigned int bit[8];
        for(arma::uword k=0; k<nb; ++k){
          arma::uword j = 8*c+k;
          base[k] = pos.base[j];
          indStride[k] = pos.indStride[j];
          hapStride[k] = pos.hapStride[j];
          bit[k] = (unsigned int) pos.bit[j];
        }
        for(arma::uword i=t0; i<t1; ++i){
          for(arma::uword h=0; h<ploidy; ++h){
            unsigned int b = 0;
            for(arma::uword k=0; k<nb; ++k){
              const unsigned char* p = base[k]+indStride[k]*i+hapStride[k]*h;
              b |= ((unsigned int) ((*p>>bit[k]) & 1u))<<k;
            }
            col[i*ploidy+h] = (unsigned char) b;
          }
        }
      }
    }
  }
  return planes;
}

// The records the deflation of the preconditioner is estimated from, nSub of
// them evenly spaced through the nInd records, so that the deflation of the
// conjugate gradient route of the RR-BLUP models, mkDeflation in
// mmeFastMK.cpp, draws no random numbers.
arma::uvec deflationSubset(arma::uword nInd, arma::uword nSub){
  arma::uvec sub(nSub);
  for(arma::uword i=0; i<nSub; ++i){
    sub(i) = ((2*i+1)*nInd)/(2*nSub);
  }
  return sub;
}

// Applies the deflation of the preconditioner, v += W*(shrink%(W'*v)).
//
// The products with W are written out rather than sent to BLAS. The
// conjugate gradient iteration alternates them with the products with the
// genotypes, which run on OpenMP threads, and BLAS threads left spinning
// after a call slowed those products down. W'*v is one dot product per
// column of W, each taken over every marker in order, and W*c is split over
// blocks of markers, each of which adds the columns of W in order, so neither
// result depends on the number of threads.
void applyDeflation(arma::vec& v, const arma::mat& W, const arma::vec& shrink,
                    int nThreads){
  arma::uword nLoci = W.n_rows;
  arma::uword k = W.n_cols;
  arma::vec c(k);
  const double* vPtr = v.memptr();
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nThreads)
#endif
  for(arma::uword j=0; j<k; ++j){
    const double* Wcol = W.colptr(j);
    double sum = 0.0;
    for(arma::uword i=0; i<nLoci; ++i){
      sum += Wcol[i]*vPtr[i];
    }
    c(j) = sum*shrink(j);
  }
  arma::uword nBlocks = countBlocks(nLoci);
  int blockThreads = nThreads;
  if(nBlocks < static_cast<arma::uword>(blockThreads)){
    blockThreads = static_cast<int>(nBlocks);
  }
  double* outPtr = v.memptr();
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(blockThreads)
#endif
  for(arma::uword block=0; block<nBlocks; ++block){
    arma::uword start = blockStart(nLoci, nBlocks, block);
    arma::uword stop = blockStart(nLoci, nBlocks, block+1);
    for(arma::uword j=0; j<k; ++j){
      const double* Wcol = W.colptr(j);
      double cj = c(j);
      for(arma::uword i=start; i<stop; ++i){
        outPtr[i] += Wcol[i]*cj;
      }
    }
  }
}

// applyDeflation for several vectors that share W, each with its own shrink
// factors: V.col(i) holds marker i's value of every vector, one row per
// vector, and S.col(s) the shrink factors of vector s. W is read once for
// all of them rather than once for each, which matters because W can be far
// larger than the vectors. Every vector's sums are taken in the same order
// as applyDeflation takes them, so each gets exactly the result it would get
// on its own.
void applyDeflationMulti(arma::mat& V, const arma::mat& W, const arma::mat& S,
                         int nThreads){
  const arma::uword nS = V.n_rows;
  const arma::uword nLoci = W.n_rows;
  const arma::uword k = W.n_cols;
  arma::mat C(nS, k);
  const double* vPtr = V.memptr();
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nThreads)
#endif
  for(arma::uword j=0; j<k; ++j){
    const double* Wcol = W.colptr(j);
    double* cj = C.colptr(j);
    for(arma::uword s=0; s<nS; ++s){
      cj[s] = 0.0;
    }
    for(arma::uword i=0; i<nLoci; ++i){
      double w = Wcol[i];
      const double* vi = vPtr+i*nS;
      for(arma::uword s=0; s<nS; ++s){
        cj[s] += w*vi[s];
      }
    }
    for(arma::uword s=0; s<nS; ++s){
      cj[s] *= S(j,s);
    }
  }
  arma::uword nBlocks = countBlocks(nLoci);
  int blockThreads = nThreads;
  if(nBlocks < static_cast<arma::uword>(blockThreads)){
    blockThreads = static_cast<int>(nBlocks);
  }
  double* outPtr = V.memptr();
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(blockThreads)
#endif
  for(arma::uword block=0; block<nBlocks; ++block){
    arma::uword start = blockStart(nLoci, nBlocks, block);
    arma::uword stop = blockStart(nLoci, nBlocks, block+1);
    for(arma::uword j=0; j<k; ++j){
      const double* Wcol = W.colptr(j);
      const double* cj = C.colptr(j);
      for(arma::uword i=start; i<stop; ++i){
        double w = Wcol[i];
        double* oi = outPtr+i*nS;
        for(arma::uword s=0; s<nS; ++s){
          oi[s] += w*cj[s];
        }
      }
    }
  }
}

// Called by RRBLUP function
// The markers of this function and of the other callRRBLUP functions below
// are read straight from the population's packed genotypes, see PackedGeno.
// theta holds supplied variance components, Vu and then Ve, and is empty
// when they are to be estimated. Supplied ones are held fixed by the
// multikernel solver with a single term, which is the same model, because
// the spectral solver below only estimates them.
// [[Rcpp::export]]
Rcpp::List callRRBLUP(arma::mat y, arma::uvec x,
                      const Rcpp::S4& pop,
                      arma::Col<int>& lociPerChr, arma::uvec lociLoc,
                      int nThreads, arma::vec theta){
  PackedGeno g(pop);
  arma::uword ploidy = g.ploidy;
  arma::mat X = makeX(x);
  arma::mat M = genoToGenoA(genoDosage(g,lociPerChr,lociLoc,0,ploidy,nThreads),
                            ploidy,nThreads);
  arma::rowvec Mmean = mean(M);
  if(theta.n_elem>0){
    arma::field<arma::mat> Mlist(1);
    Mlist(0) = std::move(M);
    Rcpp::List ans = solveRRBLUPMKFixed(y, X, Mlist, theta);
    arma::field<arma::mat> uf = ans["u"];
    arma::vec u = uf(0).col(0);
    arma::mat beta = ans["beta"];
    return Rcpp::List::create(Rcpp::Named("alpha")=u,
                              Rcpp::Named("beta")=-as_scalar(Mmean*u),
                              Rcpp::Named("mu")=beta(0),
                              Rcpp::Named("Vu")=ans["Vu"],
                              Rcpp::Named("Ve")=ans["Ve"]);
  }
  Rcpp::List ans = solveRRBLUP(y, X, M);
  arma::vec u = ans["u"];
  arma::mat beta = ans["beta"];
  return Rcpp::List::create(Rcpp::Named("alpha")=u,
                            Rcpp::Named("beta")=-as_scalar(Mmean*u),
                            Rcpp::Named("mu")=beta(0),
                            Rcpp::Named("Vu")=ans["Vu"],
                            Rcpp::Named("Ve")=ans["Ve"]);
}

// Called by RRBLUP function
// [[Rcpp::export]]
Rcpp::List callRRBLUP2(arma::mat y, arma::uvec x,
                       const Rcpp::S4& pop,
                       arma::Col<int>& lociPerChr, arma::uvec lociLoc,
                       double Vu, double Ve, double tol, int maxIter,
                       bool useEM, int nThreads){
  PackedGeno g(pop);
  arma::uword ploidy = g.ploidy;
  arma::mat X = makeX(x);
  arma::mat M = genoToGenoA(genoDosage(g,lociPerChr,lociLoc,0,ploidy,nThreads),
                            ploidy,nThreads);
  arma::rowvec Mmean = mean(M);
  Rcpp::List ans = solveRRBLUP_EM(y, X, M, Vu, Ve, 
                                  tol, maxIter, useEM);
  arma::vec u = ans["u"];
  arma::mat beta = ans["beta"];
  return Rcpp::List::create(Rcpp::Named("alpha")=u,
                            Rcpp::Named("beta")=-as_scalar(Mmean*u),
                            Rcpp::Named("mu")=beta(0),
                            Rcpp::Named("Vu")=ans["Vu"],
                            Rcpp::Named("Ve")=ans["Ve"]);
}

// Intercepts -Mmean*U, one per column of U. Each is taken as the product of a
// row with a column, which is how a single trait fit has always worked it
// out, so a single trait result is the same to the last bit.
arma::rowvec negMeanProduct(const arma::rowvec& Mmean, const arma::mat& U){
  arma::rowvec out(U.n_cols);
  for(arma::uword k=0; k<U.n_cols; ++k){
    out(k) = -as_scalar(Mmean*U.col(k));
  }
  return out;
}

// Average effects and dominance effects of a dominance model, trait by trait,
// from the fitted additive effects ua and dominance deviations ud. freqMat
// holds the genotype frequencies of each marker that is not fixed, and meanD
// the fitted effect of the summed dominance codes for each trait. Shared by
// callRRBLUP_D and the fast mode of RRBLUP_D.
void domAverageEffects(const arma::mat& freqMat, const arma::uvec& fixed,
                       const arma::mat& ua, const arma::mat& ud,
                       const arma::rowvec& meanDAll, arma::uword ploidy,
                       int nThreads, arma::mat& alpha, arma::mat& d){
  //Scaled genotypes
  double dP = double(ploidy);
  arma::vec xx(ploidy+1);
  for(arma::uword i=0; i<xx.n_elem; ++i)
    xx(i) = double(i);
  arma::vec xa = (xx-dP/2.0)*(2.0/dP);
  arma::vec xd = xx%(dP-xx)*(2.0/dP)*(2.0/dP);

  arma::uword m = ua.n_rows;
  arma::uword nT = ua.n_cols;
  alpha.set_size(m,nT);
  d.set_size(m,nT);
  for(arma::uword k=0; k<nT; ++k){
    double meanD = meanDAll(k);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nThreads)
#endif
    for(arma::uword j=0; j<m; ++j){
      double genoMu, gvMu;
      arma::vec gv(ploidy+1);
      if(fixed(j) == 1){
        d(j,k) = 0;
        alpha(j,k) = 0;
      }else{
        d(j,k) = ud(j,k) + meanD;
        gv = xa*ua(j,k) + xd*d(j,k);
        genoMu = accu(freqMat.col(j)%xa);
        gvMu = accu(freqMat.col(j)%gv);
        alpha(j,k) = accu(freqMat.col(j)%(gv-gvMu)%(xa-genoMu))/
          accu(freqMat.col(j)%(xa-genoMu)%(xa-genoMu));
      }
    }
  }
}

// Average effects of each parent in an SCA model, trait by trait, from the
// fitted maternal, paternal and dominance effects. Mmean1 and Mmean2 are the
// mean maternal and paternal codes, p12 the frequency of records carrying the
// allele on both haplotypes, and meanD the fitted effect of the summed
// dominance codes for each trait. Shared by callRRBLUP_SCA and the fast mode
// of RRBLUP_SCA.
void scaAverageEffects(const arma::rowvec& Mmean1, const arma::rowvec& Mmean2,
                       const arma::rowvec& p12, const arma::uvec& fixed,
                       const arma::mat& u0, const arma::mat& u1,
                       const arma::mat& u2, const arma::rowvec& meanDAll,
                       int nThreads, arma::mat& alpha1, arma::mat& alpha2,
                       arma::mat& d){
  arma::rowvec p1 = (Mmean1+1)/2;
  arma::rowvec p2 = (Mmean2+1)/2;
  arma::rowvec intraD = p12-p1%p2;
  arma::uword m = u0.n_rows;
  arma::uword nT = u0.n_cols;
  alpha1.set_size(m,nT);
  alpha2.set_size(m,nT);
  d.set_size(m,nT);
  for(arma::uword k=0; k<nT; ++k){
    double meanD = meanDAll(k);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nThreads)
#endif
    for(arma::uword i=0; i<Mmean1.n_cols; ++i){
      double gv1, gv0, gvMu, alpha, numer, denom;
      if(fixed(i)==0){
        d(i,k) = u2(i,k) + meanD;
        //alpha1
        gv1 = (p2(i)+intraD(i)/p1(i))*(u0(i,k)+u1(i,k)) +
          ((1-p2(i))-intraD(i)/p1(i))*d(i,k);
        gv0 = (p2(i)-intraD(i)/(1-p1(i)))*d(i,k) +
          ((1-p2(i))+intraD(i)/(1-p1(i)))*(-u0(i,k)-u1(i,k));
        gvMu = p1(i)*gv1+(1-p1(i))*gv0;
        numer = p1(i)*(gv1-gvMu)*(1.0-Mmean1(i)) +
          (1-p1(i))*(gv0-gvMu)*(-1.0-Mmean1(i));
        denom = p1(i)*(1.0-Mmean1(i))*(1.0-Mmean1(i)) +
          (1-p1(i))*(-1.0-Mmean1(i))*(-1.0-Mmean1(i));
        alpha = numer/denom;
        if(!std::isfinite(alpha)) alpha=0;
        alpha1(i,k) = alpha;
        //alpha2
        gv1 = (p1(i)+intraD(i)/p2(i))*(u0(i,k)+u1(i,k)) +
          ((1-p1(i))-intraD(i)/p2(i))*d(i,k);
        gv0 = (p1(i)-intraD(i)/(1-p2(i)))*d(i,k) +
          ((1-p1(i))+intraD(i)/(1-p2(i)))*(-u0(i,k)-u1(i,k));
        gvMu = p2(i)*gv1+(1-p2(i))*gv0;
        numer = p2(i)*(gv1-gvMu)*(1.0-Mmean2(i)) +
          (1-p2(i))*(gv0-gvMu)*(-1.0-Mmean2(i));
        denom = p2(i)*(1.0-Mmean2(i))*(1.0-Mmean2(i)) +
          (1-p2(i))*(-1.0-Mmean2(i))*(-1.0-Mmean2(i));
        alpha = numer/denom;
        if(!std::isfinite(alpha)) alpha=0;
        alpha2(i,k) = alpha;
      }else{
        alpha1(i,k) = 0;
        alpha2(i,k) = 0;
        d(i,k) = 0;
      }
    }
  }
}

// Called by RRBLUP_D function
// theta holds supplied variance components, as in callRRBLUP, or is empty,
// and VuStart and VeStart values to start REML from, see fitRRBLUPMK
// [[Rcpp::export]]
Rcpp::List callRRBLUP_D(arma::mat y, arma::uvec x,
                        const Rcpp::S4& pop,
                        arma::Col<int>& lociPerChr, arma::uvec lociLoc,
                        int maxIter, int nThreads, arma::vec theta,
                        const arma::field<arma::mat>& VuStart,
                        const arma::mat& VeStart){
  // Fit GS model
  PackedGeno g(pop);
  arma::uword ploidy = g.ploidy;
  arma::Mat<unsigned char> M = genoDosage(g,lociPerChr,lociLoc,0,ploidy,nThreads);
  arma::field<arma::mat> Mlist(2);
  Mlist(0) = genoToGenoA(M,ploidy,nThreads);
  arma::rowvec Mmean = mean(Mlist(0));
  Mlist(1) = genoToGenoD(M,ploidy,nThreads);
  arma::mat X;
  X = join_rows(makeX(x),sum(Mlist(1),1));
  
  // Calculate genotype frequencies
  arma::mat freqMat(ploidy+1,M.n_cols);
  arma::uvec fixed(M.n_cols);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nThreads)
#endif
  for(arma::uword j=0; j<M.n_cols; ++j){
    arma::uvec freq(ploidy+1,arma::fill::zeros);
    for(arma::uword i=0; i<M.n_rows; ++i){
      freq(M(i,j)) += 1;
    }
    if(any(freq == M.n_rows)){
      fixed(j) = 1;
    }else{
      fixed(j) = 0;
      for(arma::uword i=0; i<freq.n_elem; ++i){
        freqMat(i,j) = double(freq(i))/double(M.n_rows);
      }
    }
  }

  // The genotypes are only needed for the frequencies above, so they are
  // freed before the model is fitted rather than held through it
  M.reset();
  Rcpp::List ans = fitRRBLUPMK(y, X, Mlist, maxIter, theta, VuStart,
                               VeStart);
  arma::mat beta = ans["beta"];
  arma::rowvec mu = fittedIntercept(beta, x, y);

  // Clear memory
  y.reset();
  X.reset();
  Mlist.reset();

  // Solve for average effect, trait by trait. The frequencies above are the
  // same for every trait, and a multiple trait fit has one column of fixed
  // effects and of marker effects per trait.
  arma::field<arma::mat> u = ans["u"];
  arma::mat alpha, d;
  domAverageEffects(freqMat, fixed, u(0), u(1), beta.row(beta.n_rows-1),
                    ploidy, nThreads, alpha, d);

  return Rcpp::List::create(
    Rcpp::Named("alpha")=alpha,
    Rcpp::Named("beta")=negMeanProduct(Mmean,alpha),
    Rcpp::Named("a")=u(0),
    Rcpp::Named("d")=d,
    Rcpp::Named("mu")=mu,
    Rcpp::Named("Vu")=ans["Vu"],
    Rcpp::Named("Ve")=ans["Ve"]
  );
}

// Called by RRBLUP_D2 function
// [[Rcpp::export]]
Rcpp::List callRRBLUP_D2(arma::mat y, arma::uvec x,
                         const Rcpp::S4& pop,
                         arma::Col<int>& lociPerChr, arma::uvec lociLoc,
                         int maxIter, double Va, double Vd, double Ve,
                         double tol, bool useEM, int nThreads){
  PackedGeno g(pop);
  arma::uword ploidy = g.ploidy;
  arma::Mat<unsigned char> M = genoDosage(g,lociPerChr,lociLoc,0,ploidy,nThreads);
  arma::mat Ma = genoToGenoA(M,ploidy,nThreads);
  arma::rowvec Mmean = mean(Ma);
  arma::mat Md = genoToGenoD(M,ploidy,nThreads);
  arma::mat X;
  X = join_rows(makeX(x),sum(Md,1));

  //Scaled genotypes
  double dP = double(ploidy);
  arma::vec xx(ploidy+1);
  for(arma::uword i=0; i<xx.n_elem; ++i)
    xx(i) = double(i);
  arma::vec xa = (xx-dP/2.0)*(2.0/dP);
  arma::vec xd = xx%(dP-xx)*(2.0/dP)*(2.0/dP);
  
  // Calculate genotype frequencies
  arma::mat freqMat(ploidy+1,M.n_cols);
  arma::uvec fixed(M.n_cols);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nThreads)
#endif
  for(arma::uword j=0; j<M.n_cols; ++j){
    arma::uvec freq(ploidy+1,arma::fill::zeros);
    for(arma::uword i=0; i<M.n_rows; ++i){
      freq(M(i,j)) += 1;
    }
    if(any(freq == M.n_rows)){
      fixed(j) = 1;
    }else{
      fixed(j) = 0;
      for(arma::uword i=0; i<freq.n_elem; ++i){
        freqMat(i,j) = double(freq(i))/double(M.n_rows);
      }
    }
  }

  // The genotypes are only needed for the frequencies above, so they are
  // freed before the model is fitted rather than held through it
  arma::uword m = M.n_cols;
  M.reset();
  Rcpp::List ans = solveRRBLUP_EM2(y,X,Ma,Md,Va,Vd,Ve,tol,maxIter,useEM);

  // Clear memory
  y.reset();
  X.reset();
  Ma.reset();
  Md.reset();

  // Solve for average effect
  arma::vec alpha(m), d(m);
  arma::mat beta = ans["beta"];
  double meanD = beta(beta.n_elem-1);
  arma::mat u = ans["u"];
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nThreads)
#endif
  for(arma::uword j=0; j<m; ++j){
    double genoMu, gvMu;
    arma::vec gv(ploidy+1);
    if(fixed(j) == 1){
      d(j) = 0;
      alpha(j) = 0;
    }else{
      d(j) = u(j,1) + meanD;
      gv = xa*u(j,0) + xd*d(j);
      genoMu = accu(freqMat.col(j)%xa);
      gvMu = accu(freqMat.col(j)%gv);
      alpha(j) = accu(freqMat.col(j)%(gv-gvMu)%(xa-genoMu))/
        accu(freqMat.col(j)%(xa-genoMu)%(xa-genoMu));
    }
  }
  
  return Rcpp::List::create(
    Rcpp::Named("alpha")=alpha,
    Rcpp::Named("beta")=-as_scalar(Mmean*alpha),
    Rcpp::Named("a")=u.col(0),
    Rcpp::Named("d")=d,
    Rcpp::Named("mu")=beta(0),
    Rcpp::Named("Vu")=ans["Vu"],
    Rcpp::Named("Ve")=ans["Ve"]
  );
}

// Called by RRBLUP function
// Y can have missing values, for traits not recorded on some individuals, as
// it can for the multiple trait models below.
// VuStart and VeStart are values to start REML from, or empty for its own
// [[Rcpp::export]]
Rcpp::List callRRBLUP_MV(arma::mat Y, arma::uvec x,
                         const Rcpp::S4& pop,
                         arma::Col<int>& lociPerChr, arma::uvec lociLoc,
                         int maxIter, int nThreads,
                         const arma::mat& VuStart, const arma::mat& VeStart){
  PackedGeno g(pop);
  arma::uword ploidy = g.ploidy;
  arma::mat X = makeX(x);
  arma::mat M = genoToGenoA(genoDosage(g,lociPerChr,lociLoc,0,ploidy,nThreads),
                            ploidy,nThreads);
  arma::rowvec Mmean = mean(M);
  const bool warm = (VuStart.n_elem>0) && (VeStart.n_elem>0);
  Rcpp::List ans = solveRRBLUPMVStart(Y, X, M, maxIter, 1e-6,
                                      warm ? &VuStart : nullptr,
                                      warm ? &VeStart : nullptr);
  arma::mat u = ans["u"];
  arma::mat beta = ans["beta"];
  return Rcpp::List::create(Rcpp::Named("alpha")=u,
                            Rcpp::Named("beta")=-(Mmean*u),
                            Rcpp::Named("mu")=fittedIntercept(beta, x, Y),
                            Rcpp::Named("Vu")=ans["Vu"],
                            Rcpp::Named("Ve")=ans["Ve"]);
}

// Called by RRBLUP_GCA function
// theta holds supplied variance components, as in callRRBLUP, or is empty,
// and VuStart and VeStart values to start REML from, see fitRRBLUPMK
// [[Rcpp::export]]
Rcpp::List callRRBLUP_GCA(arma::mat y, arma::uvec x,
                          const Rcpp::S4& pop,
                          arma::Col<int>& lociPerChr, arma::uvec lociLoc,
                          int maxIter, int nThreads, arma::vec theta,
                          const arma::field<arma::mat>& VuStart,
                          const arma::mat& VeStart){
  PackedGeno g(pop);
  arma::uword ploidy = g.ploidy;
  arma::field<arma::mat> Mlist(2);
  Mlist(0) = genoToGenoA(genoDosage(g,lociPerChr,lociLoc,0,ploidy/2,
                         nThreads),ploidy/2,nThreads);
  Mlist(1) = genoToGenoA(genoDosage(g,lociPerChr,lociLoc,ploidy/2,ploidy,
                         nThreads),ploidy/2,nThreads);
  arma::rowvec Mmean1 = mean(Mlist(0));
  arma::rowvec Mmean2 = mean(Mlist(1));
  arma::mat X = makeX(x);
  Rcpp::List ans = fitRRBLUPMK(y,X,Mlist,maxIter,theta,VuStart,VeStart);
  // A multiple trait fit has one column of effects per trait
  arma::field<arma::mat> u = ans["u"];
  arma::mat beta = ans["beta"];
  return Rcpp::List::create(Rcpp::Named("alpha1")=u(0),
                            Rcpp::Named("alpha2")=u(1),
                            Rcpp::Named("beta1")=negMeanProduct(Mmean1,u(0)),
                            Rcpp::Named("beta2")=negMeanProduct(Mmean2,u(1)),
                            Rcpp::Named("mu")=fittedIntercept(beta, x, y),
                            Rcpp::Named("Vu")=ans["Vu"],
                            Rcpp::Named("Ve")=ans["Ve"]);
}

// Called by RRBLUP_GCA2 function
// [[Rcpp::export]]
Rcpp::List callRRBLUP_GCA2(arma::mat y, arma::uvec x,
                           const Rcpp::S4& pop,
                           arma::Col<int>& lociPerChr, arma::uvec lociLoc,
                           int maxIter, double Vu1, double Vu2, double Ve,
                           double tol, bool useEM, int nThreads){
  PackedGeno g(pop);
  arma::uword ploidy = g.ploidy;
  arma::mat M1 = genoToGenoA(genoDosage(g,lociPerChr,lociLoc,0,ploidy/2,
                                        nThreads),ploidy/2,nThreads);
  arma::mat M2 = genoToGenoA(genoDosage(g,lociPerChr,lociLoc,ploidy/2,ploidy,
                                        nThreads),ploidy/2,nThreads);
  arma::rowvec Mmean1 = mean(M1);
  arma::rowvec Mmean2 = mean(M2);
  arma::mat X = makeX(x);
  Rcpp::List ans = solveRRBLUP_EM2(y,X,M1,M2,Vu1,Vu2,Ve,tol,maxIter,useEM);
  arma::mat u = ans["u"];
  arma::mat beta = ans["beta"];
  return Rcpp::List::create(Rcpp::Named("alpha1")=u.col(0),
                            Rcpp::Named("alpha2")=u.col(1),
                            Rcpp::Named("beta1")=-as_scalar(Mmean1*u.col(0)),
                            Rcpp::Named("beta2")=-as_scalar(Mmean2*u.col(1)),
                            Rcpp::Named("mu")=beta(0),
                            Rcpp::Named("Vu")=ans["Vu"],
                            Rcpp::Named("Ve")=ans["Ve"]);
}

// Called by RRBLUP_SCA function
// theta holds supplied variance components, as in callRRBLUP, or is empty,
// and VuStart and VeStart values to start REML from, see fitRRBLUPMK
// Only works with diploids
// [[Rcpp::export]]
Rcpp::List callRRBLUP_SCA(arma::mat y, arma::uvec x,
                          const Rcpp::S4& pop,
                          arma::Col<int>& lociPerChr, arma::uvec lociLoc,
                          int maxIter, int nThreads, arma::vec theta,
                          const arma::field<arma::mat>& VuStart,
                          const arma::mat& VeStart){
  PackedGeno g(pop);
  arma::uword ploidy = g.ploidy;
  arma::field<arma::mat> Mlist(3);
  // The maternal and paternal dosages are each read once. Their sum is the
  // genotype dosage, the same byte for byte as reading it a third time.
  arma::Mat<unsigned char> M = genoDosage(g,lociPerChr,lociLoc,0,ploidy/2,
                                          nThreads);
  arma::Mat<unsigned char> Mpat = genoDosage(g,lociPerChr,lociLoc,ploidy/2,
                                             ploidy,nThreads);
  Mlist(0) = genoToGenoA(M,ploidy/2,nThreads);
  Mlist(1) = genoToGenoA(Mpat,ploidy/2,nThreads);
  M += Mpat;
  Mpat.reset();
  // Identify fixed markers
  arma::uword m = M.n_cols;
  double n = double(y.n_rows);
  arma::uvec fixed(m,arma::fill::ones);
  arma::rowvec p12(m);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nThreads)
#endif
  for(arma::uword j=0; j<M.n_cols; ++j){
    p12(j) = accu(Mlist(0).col(j)%Mlist(1).col(j)+
      Mlist(0).col(j)+Mlist(1).col(j)+1)/(4*n);
    unsigned char firstGeno = M(0,j);
    for(arma::uword i=1; i<M.n_rows; ++i){
      if(firstGeno != M(i,j)){
        fixed(j) = 0;
        break;
      }
    }
  }
  
  // Set dominance genotypes
  Mlist(2) = genoToGenoD(M,ploidy,nThreads);
  M.reset();
  
  arma::rowvec Mmean1 = mean(Mlist(0));
  arma::rowvec Mmean2 = mean(Mlist(1));
  arma::mat X;
  X = join_rows(makeX(x),sum(Mlist(2),1));
  
  Rcpp::List ans = fitRRBLUPMK(y, X, Mlist, maxIter, theta, VuStart,
                               VeStart);
  arma::mat beta = ans["beta"];
  arma::rowvec mu = fittedIntercept(beta, x, y);
  
  // Clear memory
  y.reset();
  X.reset();
  Mlist.reset();
  
  // Solve for average effect, trait by trait. The frequencies above are the
  // same for every trait, and a multiple trait fit has one column of fixed
  // effects and of marker effects per trait.
  arma::field<arma::mat> u = ans["u"];
  arma::mat alpha1, alpha2, d;
  scaAverageEffects(Mmean1, Mmean2, p12, fixed, u(0), u(1), u(2),
                    beta.row(beta.n_rows-1), nThreads, alpha1, alpha2, d);

  return Rcpp::List::create(
    Rcpp::Named("alpha1")=alpha1,
    Rcpp::Named("alpha2")=alpha2,
    Rcpp::Named("beta1")=negMeanProduct(Mmean1,alpha1),
    Rcpp::Named("beta2")=negMeanProduct(Mmean2,alpha2),
    Rcpp::Named("a1")=u(0),
    Rcpp::Named("a2")=u(1),
    Rcpp::Named("d")=d,
    Rcpp::Named("mu")=mu,
    Rcpp::Named("Vu")=ans["Vu"],
    Rcpp::Named("Ve")=ans["Ve"]
  );
}

// Called by RRBLUP_SCA2 function
// [[Rcpp::export]]
Rcpp::List callRRBLUP_SCA2(arma::mat y, arma::uvec x,
                           const Rcpp::S4& pop,
                           arma::Col<int>& lociPerChr, arma::uvec lociLoc,
                           int maxIter, double Vu1, double Vu2, double Vu3,
                           double Ve, double tol, bool useEM,
                           int nThreads){
  PackedGeno g(pop);
  arma::uword ploidy = g.ploidy;
  // The maternal and paternal dosages are each read once. Their sum is the
  // genotype dosage, the same byte for byte as reading it a third time.
  arma::Mat<unsigned char> M = genoDosage(g,lociPerChr,lociLoc,0,ploidy/2,
                                          nThreads);
  arma::Mat<unsigned char> Mpat = genoDosage(g,lociPerChr,lociLoc,ploidy/2,
                                             ploidy,nThreads);
  arma::mat M1 = genoToGenoA(M,ploidy/2,nThreads);
  arma::mat M2 = genoToGenoA(Mpat,ploidy/2,nThreads);
  M += Mpat;
  Mpat.reset();
  // Identify fixed markers
  arma::uword m = M.n_cols;
  double n = double(y.n_rows);
  arma::uvec fixed(m,arma::fill::ones);
  arma::rowvec p12(m);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nThreads)
#endif
  for(arma::uword j=0; j<M.n_cols; ++j){
    p12(j) = accu(M1.col(j)%M2.col(j)+
      M1.col(j)+M2.col(j)+1)/(4*n);
    unsigned char firstGeno = M(0,j);
    for(arma::uword i=1; i<M.n_rows; ++i){
      if(firstGeno != M(i,j)){
        fixed(j) = 0;
        break;
      }
    }
  }
  
  // Set dominance genotypes
  arma::mat M3 = genoToGenoD(M,ploidy,nThreads);
  M.reset();
  
  arma::rowvec Mmean1 = mean(M1);
  arma::rowvec Mmean2 = mean(M2);
  arma::mat X;
  X = join_rows(makeX(x),sum(M3,1));
  
  Rcpp::List ans = solveRRBLUP_EM3(y,X,M1,M2,M3,Vu1,Vu2,Vu3,Ve,tol,maxIter,useEM);
  
  // Clear memory
  y.reset();
  X.reset();
  M1.reset();
  M2.reset();
  M3.reset();
  
  // Solve for average effect
  
  arma::rowvec p1 = (Mmean1+1)/2;
  arma::rowvec p2 = (Mmean2+1)/2;
  arma::rowvec intraD = p12-p1%p2;
  arma::vec alpha1(m), alpha2(m), d(m);
  arma::mat beta = ans["beta"];
  double meanD = beta(beta.n_elem-1);
  arma::mat u = ans["u"];
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nThreads)
#endif
  for(arma::uword i=0; i<Mmean1.n_cols; ++i){
    double gv1, gv0, gvMu, alpha, numer, denom;
    if(fixed(i)==0){
      d(i) = u(i,2) + meanD;
      //alpha1
      gv1 = (p2(i)+intraD(i)/p1(i))*(u(i,0)+u(i,1)) + 
        ((1-p2(i))-intraD(i)/p1(i))*d(i);
      gv0 = (p2(i)-intraD(i)/(1-p1(i)))*d(i) + 
        ((1-p2(i))+intraD(i)/(1-p1(i)))*(-u(i,0)-u(i,1));
      gvMu = p1(i)*gv1+(1-p1(i))*gv0;
      numer = p1(i)*(gv1-gvMu)*(1.0-Mmean1(i)) + 
        (1-p1(i))*(gv0-gvMu)*(-1.0-Mmean1(i));
      denom = p1(i)*(1.0-Mmean1(i))*(1.0-Mmean1(i)) + 
        (1-p1(i))*(-1.0-Mmean1(i))*(-1.0-Mmean1(i));
      alpha = numer/denom;
      if(!std::isfinite(alpha)) alpha=0;
      alpha1(i) = alpha;
      //alpha2
      gv1 = (p1(i)+intraD(i)/p2(i))*(u(i,0)+u(i,1)) + 
        ((1-p1(i))-intraD(i)/p2(i))*d(i);
      gv0 = (p1(i)-intraD(i)/(1-p2(i)))*d(i) + 
        ((1-p1(i))+intraD(i)/(1-p2(i)))*(-u(i,0)-u(i,1));
      gvMu = p2(i)*gv1+(1-p2(i))*gv0;
      numer = p2(i)*(gv1-gvMu)*(1.0-Mmean2(i)) + 
        (1-p2(i))*(gv0-gvMu)*(-1.0-Mmean2(i));
      denom = p2(i)*(1.0-Mmean2(i))*(1.0-Mmean2(i)) + 
        (1-p2(i))*(-1.0-Mmean2(i))*(-1.0-Mmean2(i));
      alpha = numer/denom;
      if(!std::isfinite(alpha)) alpha=0;
      alpha2(i) = alpha;
    }else{
      alpha1(i) = 0;
      alpha2(i) = 0;
      d(i) = 0;
    }
  }
  
  return Rcpp::List::create(
    Rcpp::Named("alpha1")=alpha1,
    Rcpp::Named("alpha2")=alpha2,
    Rcpp::Named("beta1")=-as_scalar(Mmean1*alpha1),
    Rcpp::Named("beta2")=-as_scalar(Mmean2*alpha2),
    Rcpp::Named("a1")=u.col(0),
    Rcpp::Named("a2")=u.col(1),
    Rcpp::Named("d")=d,
    Rcpp::Named("mu")=beta(0),
    Rcpp::Named("Vu")=ans["Vu"],
    Rcpp::Named("Ve")=ans["Ve"]
  );
}
