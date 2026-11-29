#include "mme.h"
#include "mmeChol.h"

// Multiple trait, single kernel mixed models,
//
//   Y = X*B + G + E,  vec(G) ~ N(0, Vu (x) Kn),  vec(E) ~ N(0, Ve (x) I),
//
// for t traits on n records, with Kn the n by n kernel on the records and Vu
// and Ve unstructured t by t covariance matrices. The variance components are
// estimated by REML. This is an independent implementation from the published
// description of Zhou and Stephens (2014), doi:10.1038/nmeth.2848, together
// with textbook REML algebra for the EM and average information steps; no code
// is taken from any other software.
//
// The method rests on two rotations. Writing Kn = U*diag(s)*U', the rotated
// records U'*Y are independent across rows, row i having covariance
// s_i*Vu + Ve. Writing Ve = L*L' and L^-1*Vu*L^-T = Q*diag(lambda)*Q', the
// matrix T = Q'*L^-1 then diagonalizes every row at once, because
//
//   T*(s_i*Vu + Ve)*T' = diag(1 + s_i*lambda).
//
// B is unrestricted, so in the coordinates given by T the model separates into
// t univariate weighted least squares problems that share the rotation, and
// every quantity the likelihood and its derivatives need is linear in n.

namespace {

// The rotated problem. Only the rows of U'*Y with a positive eigenvalue need to
// be held when the kernel is of low rank, because every row of the null space
// has the same covariance, Ve. Those rows enter only through the sums of
// squares and products below, which are zero when every row is held.
struct MvData {
  arma::mat Yt;   // rotated responses, n1 by t
  arma::mat Xt;   // rotated fixed effects design, n1 by c
  arma::vec s;    // eigenvalues of the kernel for the held rows, n1
  arma::mat YY0;  // Y0'*Y0 over the rows that are not held, t by t
  arma::mat XY0;  // X0'*Y0, c by t
  arma::mat XX0;  // X0'*X0, c by c
  double nNull = 0.0; // number of rows that are not held
  double n = 0.0;     // number of records
  double r = 0.0;     // number of positive eigenvalues
  double scale = 1.0; // divisor of the kernel's eigenvalues; see rotateData
};

// Everything known at one value of (Vu, Ve). The quantities in transformed
// coordinates are kept so that the average information matrix can be formed
// from them without repeating the fit.
struct MvEval {
  bool ok = false;
  double LL = 0.0;
  arma::mat B;      // fixed effects, c by t
  arma::mat Su;     // sum_i s_i*(a_i*a_i' - P_ii), t by t
  arma::mat Se;     // sum_i (a_i*a_i' - P_ii), t by t
  arma::mat T;      // Q'*L^-1
  arma::mat D;      // 1/(1+s_i*lambda_k), n1 by t
  arma::mat Ahat;   // P*y for the held rows, transformed coordinates
  arma::mat Q0;     // sum of Ahat*Ahat' over the null rows
  arma::mat XA0;    // X0'*Ahat over the null rows, c by t
  arma::field<arma::mat> Winv; // inverse of X'*V^-1*X for each transformed trait
};

// Restricted log-likelihood, fixed effects and scores at (Vu, Ve).
//
// In transformed coordinates the generalized least squares problem for trait k
// has weights d_ik = 1/(1+s_i*lambda_k) on the held rows and 1 on the null
// rows. With a_i the rows of P*y and P_ii the diagonal blocks of P, the
// derivative of the restricted log-likelihood with respect to Vu is
// 0.5*sum_i s_i*(a_i*a_i' - P_ii), and with respect to Ve the same sum without
// s_i. Both are computed in transformed coordinates, where P_ii is diagonal,
// and returned in the original ones.
MvEval evalMv(const MvData& d, const arma::mat& Vu, const arma::mat& Ve,
              const char* name){
  MvEval out;
  const arma::uword t = d.Yt.n_cols;
  const arma::uword c = d.Xt.n_cols;
  arma::mat L;
  if(!arma::chol(L, Ve, "lower")){
    return out;
  }
  arma::mat Linv;
  if(!arma::inv(Linv, arma::trimatl(L))){
    return out;
  }
  arma::mat A = Linv*Vu*Linv.t();
  A = 0.5*(A+A.t());
  arma::vec lambda;
  arma::mat Q;
  if(!arma::eig_sym(lambda, Q, A)){
    return out;
  }
  // Vu may sit on the boundary of the parameter space, where a rounding error
  // leaves a slightly negative eigenvalue. A clearly negative one means Vu is
  // not a covariance matrix.
  double lamMax = std::max(lambda.max(), 1.0);
  if(lambda.min() < -1.0e-8*lamMax){
    return out;
  }
  lambda.elem(find(lambda<0.0)).zeros();
  out.T = Q.t()*Linv;
  const arma::mat& T = out.T;

  arma::mat Yh = d.Yt*T.t();
  arma::mat XYh0 = d.XY0*T.t();
  arma::mat YYh0 = T*d.YY0*T.t();
  out.D = 1.0/(1.0+d.s*lambda.t());
  const arma::mat& D = out.D;

  arma::mat Bh(c, t);
  arma::mat H(d.Xt.n_rows, t); // leverages x_i'*W_k^-1*x_i
  arma::vec trWX0(t);
  out.Winv.set_size(t);
  double logDetW = 0.0;
  for(arma::uword k=0; k<t; ++k){
    arma::mat XtD = d.Xt;
    XtD.each_col() %= D.col(k);
    arma::mat W = d.Xt.t()*XtD + d.XX0;
    W = 0.5*(W+W.t());
    double ld;
    if(!invAndLogDet(out.Winv(k), ld, W)){
      Rcpp::stop("%s: X is not of full column rank", name);
    }
    logDetW += ld;
    Bh.col(k) = out.Winv(k)*(XtD.t()*Yh.col(k) + XYh0.col(k));
    H.col(k) = sum((d.Xt*out.Winv(k))%d.Xt, 1);
    trWX0(k) = accu(out.Winv(k)%d.XX0);
  }

  arma::mat R = Yh - d.Xt*Bh;
  out.Ahat = D%R;
  out.Q0 = YYh0 - XYh0.t()*Bh - Bh.t()*XYh0 + Bh.t()*d.XX0*Bh;
  out.Q0 = 0.5*(out.Q0+out.Q0.t());
  out.XA0 = XYh0 - d.XX0*Bh;
  arma::mat Pd = D - D%D%H; // diagonals of the blocks P_ii

  double yPy = accu(out.Ahat%R) + trace(out.Q0);
  double logDetVe = 2.0*accu(log(L.diag()));
  double logDetV = d.n*logDetVe + accu(log(1.0+d.s*lambda.t()));
  double logDetXVX = logDetW - double(c)*logDetVe;
  double df = d.n*double(t) - double(c*t);
  out.LL = -0.5*(df*log(2.0*arma::datum::pi) + logDetV + logDetXVX + yPy);

  arma::mat AhatS = out.Ahat;
  AhatS.each_col() %= d.s;
  arma::mat Suh = out.Ahat.t()*AhatS - arma::diagmat(d.s.t()*Pd);
  arma::mat Seh = out.Ahat.t()*out.Ahat - arma::diagmat(sum(Pd, 0)) +
    out.Q0 - arma::diagmat(d.nNull - trWX0);
  out.Su = T.t()*Suh*T;
  out.Su = 0.5*(out.Su+out.Su.t());
  out.Se = T.t()*Seh*T;
  out.Se = 0.5*(out.Se+out.Se.t());

  // Back to the original coordinates, B = Bh*(T')^-1 = Bh*Q'*L'
  out.B = Bh*Q.t()*L.t();
  out.ok = true;
  return out;
}

// The refinement steps work with the lower Cholesky factors of Vu and Ve
// rather than with the matrices themselves. Any value of the factors gives a
// valid pair of covariance matrices, so a step cannot leave the parameter
// space, and an estimate whose correlation approaches one, which is common
// with few records, is approached smoothly instead of being cut off.
arma::vec packChol(const arma::mat& Lu, const arma::mat& Le,
                   const arma::uvec& rowIdx, const arma::uvec& colIdx){
  arma::uword nPar = rowIdx.n_elem;
  arma::vec phi(2*nPar);
  for(arma::uword p=0; p<nPar; ++p){
    phi(p) = Lu(rowIdx(p), colIdx(p));
    phi(nPar+p) = Le(rowIdx(p), colIdx(p));
  }
  return phi;
}

void unpackChol(const arma::vec& phi, arma::mat& Vu, arma::mat& Ve,
                arma::uword t, const arma::uvec& rowIdx,
                const arma::uvec& colIdx){
  arma::uword nPar = rowIdx.n_elem;
  arma::mat Lu(t, t, arma::fill::zeros), Le(t, t, arma::fill::zeros);
  for(arma::uword p=0; p<nPar; ++p){
    Lu(rowIdx(p), colIdx(p)) = phi(p);
    Le(rowIdx(p), colIdx(p)) = phi(nPar+p);
  }
  Vu = Lu*Lu.t();
  Ve = Le*Le.t();
}

// Gradient of the restricted log-likelihood, 0.5*trace(S*E) for each
// parameter.
arma::vec gradParam(const MvEval& ev, const arma::uvec& rowIdx,
                    const arma::uvec& colIdx){
  arma::uword nPar = rowIdx.n_elem;
  arma::vec g(2*nPar);
  for(arma::uword p=0; p<nPar; ++p){
    double w = (rowIdx(p)==colIdx(p)) ? 0.5 : 1.0;
    g(p) = w*ev.Su(rowIdx(p), colIdx(p));
    g(nPar+p) = w*ev.Se(rowIdx(p), colIdx(p));
  }
  return g;
}

// Average information matrix of Gilmour et al. (1995), with elements
// 0.5*w_a'*P*w_b for the working variates w_a = dV/dtheta_a*P*y.
//
// In transformed coordinates the working variate of a parameter is
// s_i^e*M*a_i on held row i, with M = T*E*T' and e equal to 1 for Vu and 0 for
// Ve, and M*a_i on a null row for Ve. P is the diagonal weighting by d_ik less
// a projection that is separate for each transformed trait, so both terms of
// w_a'*P*w_b reduce to the weighted cross products of Ahat collected below,
// and no vector of length n*t is formed for any parameter.
arma::mat aiMatrix(const MvData& d, const MvEval& ev,
                   const arma::uvec& rowIdx, const arma::uvec& colIdx){
  const arma::uword t = d.Yt.n_cols;
  const arma::uword nPar = rowIdx.n_elem;
  const arma::uword nTot = 2*nPar;

  // C(e)_k = Ahat'*diag(d_k%s^e)*Ahat and G(e)_k = X'*diag(d_k%s^e)*Ahat
  arma::field<arma::mat> C(3, t), G(2, t);
  for(arma::uword k=0; k<t; ++k){
    arma::vec w = ev.D.col(k);
    for(arma::uword e=0; e<3; ++e){
      arma::mat Aw = ev.Ahat;
      Aw.each_col() %= w;
      C(e,k) = ev.Ahat.t()*Aw;
      if(e<2){
        G(e,k) = d.Xt.t()*Aw;
      }
      w %= d.s;
    }
  }

  // M for each parameter, and its exponent of s
  arma::field<arma::mat> M(nTot);
  arma::uvec ex(nTot);
  for(arma::uword p=0; p<nPar; ++p){
    arma::mat E(t, t, arma::fill::zeros);
    E(rowIdx(p), colIdx(p)) = 1.0;
    E(colIdx(p), rowIdx(p)) = 1.0;
    M(p) = ev.T*E*ev.T.t();
    M(nPar+p) = M(p);
    ex(p) = 1;
    ex(nPar+p) = 0;
  }

  // g_a for each transformed trait k, which is X'*V^-1*w_a for that trait
  arma::field<arma::mat> g(nTot);
  for(arma::uword a=0; a<nTot; ++a){
    g(a).set_size(d.Xt.n_cols, t);
    for(arma::uword k=0; k<t; ++k){
      g(a).col(k) = G(ex(a),k)*M(a).col(k);
    }
    if(ex(a)==0){
      g(a) += ev.XA0*M(a);
    }
  }

  arma::mat AI(nTot, nTot);
  for(arma::uword a=0; a<nTot; ++a){
    for(arma::uword b=0; b<=a; ++b){
      double val = 0.0;
      for(arma::uword k=0; k<t; ++k){
        val += as_scalar(M(a).row(k)*C(ex(a)+ex(b),k)*M(b).col(k));
        val -= as_scalar(g(a).col(k).t()*ev.Winv(k)*g(b).col(k));
      }
      if( (ex(a)==0) && (ex(b)==0) ){
        val += accu((M(a)*M(b))%ev.Q0.t());
      }
      AI(a,b) = AI(b,a) = 0.5*val;
    }
  }
  return AI;
}

bool isPosDef(const arma::mat& V){
  arma::mat L;
  return arma::chol(L, V, "lower");
}

// Rotates the problem by the eigendecomposition of the kernel F*F'.
//
// When F has fewer columns than rows, the eigenvectors of F*F' with a
// positive eigenvalue are F*V*S^-1 for the eigenpairs (S^2, V) of the
// smaller cross product F'*F, as in callRRBLUP, so no n by n matrix is
// formed. The rotated records are then S^-1*V'*(F'*Y), and the rest of the
// records lie in the null space and are summarized by their cross products,
// those of the whole records less those of the held part. A thin singular
// value decomposition of F gives the same directions, to rounding, but made
// three trait RRBLUP six to eight times slower at 20,000 and 50,000 records
// with 4,000 markers. Otherwise Kn is decomposed itself, every row is held
// and an eigenvalue that is zero up to rounding is set to zero.
//
// Ur receives the eigenvectors of the held rows, n by n1, when needUr is
// set; forming them costs about as much as F'*F, and REML alone does not
// use them.
MvData rotateData(const arma::mat& Y, const arma::mat& X, const arma::mat& F,
                  const arma::mat& Kn, bool useFactor, arma::mat& Ur,
                  const char* name, bool needUr=true){
  MvData d;
  const arma::uword n = Y.n_rows;
  d.n = double(n);
  if(useFactor){
    // eigen2 writes into its outputs, so they are sized first
    const arma::uword m = F.n_cols;
    arma::mat V(m, m);
    arma::vec sv2(m);
    arma::mat FtF = F.t()*F;
    if(eigen2(sv2, V, 0.5*(FtF+FtF.t()))!=0){
      Rcpp::stop("%s: decomposition of the kernel failed", name);
    }
    FtF.reset();
    // The rule is applied to the eigenvalues of F*F', which are those of
    // F'*F, exactly as on the other path
    double svMax2 = sv2.n_elem>0 ? sv2.max() : 0.0;
    arma::uvec keep = find(sv2>rankCutoff(svMax2, n));
    d.s = sv2(keep);
    arma::mat Vs = V.cols(keep);
    V.reset();
    Vs.each_row() /= sqrt(d.s).t();
    d.Yt = Vs.t()*(F.t()*Y);
    d.Xt = Vs.t()*(F.t()*X);
    d.nNull = double(n) - double(keep.n_elem);
    // The cross products of the projection on the null space, those of the
    // records less those of their held part
    d.YY0 = Y.t()*Y - d.Yt.t()*d.Yt;
    d.XY0 = X.t()*Y - d.Xt.t()*d.Yt;
    d.XX0 = X.t()*X - d.Xt.t()*d.Xt;
    if(needUr){
      Ur = F*Vs;
    }else{
      Ur.reset();
    }
  }else{
    arma::vec eigval(n);
    Ur.set_size(n, n);
    if(eigen2(eigval, Ur, 0.5*(Kn+Kn.t()))!=0){
      Rcpp::stop("%s: decomposition of the kernel failed", name);
    }
    // Only rounding error is clipped; a clearly negative eigenvalue means the
    // kernel is not a covariance matrix
    double eigAbs = arma::abs(eigval).max();
    if(eigval.min() < -std::sqrt(arma::datum::eps)*eigAbs){
      Rcpp::stop("%s: K must be positive semidefinite", name);
    }
    eigval.elem(find(eigval<=rankCutoff(eigval.max(), n))).zeros();
    d.s = eigval;
    d.Yt = Ur.t()*Y;
    d.Xt = Ur.t()*X;
    d.YY0.zeros(Y.n_cols, Y.n_cols);
    d.XY0.zeros(X.n_cols, Y.n_cols);
    d.XX0.zeros(X.n_cols, X.n_cols);
  }
  d.r = double(accu(d.s>0.0));
  if(d.r==0.0){
    Rcpp::stop("%s: the kernel has no positive eigenvalue", name);
  }
  // The kernel is fitted on the scale of its mean positive eigenvalue. Its
  // units are arbitrary: multiplying it by c and dividing Vu by c leaves the
  // model unchanged, but changes the curvature of the genetic coordinates
  // relative to the residual ones, and with it how the Newton steps, the
  // eigenvalue floor on their Hessian and the starting values behave. With
  // the eigenvalues normalized the fit is the same whatever the units, and
  // the callers divide the fitted Vu by d.scale to return to them.
  d.scale = arma::mean(d.s.elem(find(d.s>0.0)));
  d.s /= d.scale;
  return d;
}

// Starting values. Each trait is first fitted on its own by the FaST-LMM REML
// search of Lippert et al. (2011), which supplies the diagonals of Vu and Ve.
// The off-diagonals take the correlation among the least squares residuals of
// the traits, which is the phenotypic correlation net of the fixed effects,
// for both matrices. If that leaves either matrix singular the off-diagonals
// start at zero instead.
void startValues(const MvData& d, arma::mat& Vu, arma::mat& Ve,
                 const char* name){
  const arma::uword t = d.Yt.n_cols;
  const arma::uword c = d.Xt.n_cols;
  arma::vec vu(t), ve(t);
  for(arma::uword k=0; k<t; ++k){
    arma::vec yt = d.Yt.col(k);
    arma::vec Xy0 = d.XY0.col(k);
    Rcpp::List args = Rcpp::List::create(Rcpp::Named("df")=d.n-double(c),
                                         Rcpp::Named("yt")=yt,
                                         Rcpp::Named("Xt")=d.Xt,
                                         Rcpp::Named("s2")=d.s,
                                         Rcpp::Named("yy0")=d.YY0(k,k),
                                         Rcpp::Named("Xy0")=Xy0,
                                         Rcpp::Named("XX0")=d.XX0,
                                         Rcpp::Named("nNull")=d.nNull);
    double delta = fastLMMDelta(args);
    FastLMMFit fit = fastLMMFit(delta, yt, d.Xt, d.s, d.YY0(k,k), Xy0,
                                d.XX0, d.nNull);
    if(!fit.ok){
      Rcpp::stop("%s: X is not of full column rank", name);
    }
    vu(k) = fit.r/(d.n-double(c));
    ve(k) = delta*vu(k);
  }
  // A component estimated at the edge of the search would hold EM near zero
  // for many iterations, so each starts at no less than a thousandth of the
  // total. The kernel's scale enters through its mean eigenvalue.
  double sMean = accu(d.s)/d.n;
  for(arma::uword k=0; k<t; ++k){
    double tot = vu(k)*sMean + ve(k);
    if(!(tot>0.0)) tot = 1.0;
    vu(k) = std::max(vu(k), 1.0e-3*tot/std::max(sMean, arma::datum::eps));
    ve(k) = std::max(ve(k), 1.0e-3*tot);
  }

  // Correlation of the least squares residuals, from the rotated data
  arma::mat XX = d.Xt.t()*d.Xt + d.XX0;
  arma::mat XY = d.Xt.t()*d.Yt + d.XY0;
  arma::mat YY = d.Yt.t()*d.Yt + d.YY0;
  arma::mat Bols;
  arma::mat Rr;
  if(arma::solve(Bols, XX, XY, arma::solve_opts::no_approx)){
    Rr = YY - XY.t()*Bols;
  }else{
    Rr = arma::eye(t, t);
  }
  arma::vec sd = sqrt(arma::clamp(Rr.diag(), arma::datum::eps,
                                  arma::datum::inf));
  arma::mat rho = Rr/(sd*sd.t());
  rho.diag().ones();

  Vu = arma::diagmat(sqrt(vu))*rho*arma::diagmat(sqrt(vu));
  Ve = arma::diagmat(sqrt(ve))*rho*arma::diagmat(sqrt(ve));
  if(!isPosDef(Vu) || !isPosDef(Ve)){
    Vu = arma::diagmat(vu);
    Ve = arma::diagmat(ve);
  }
}

// REML estimation of Vu and Ve.
//
// The first few iterations are EM steps, which increase the likelihood from
// any start but converge slowly, as Zhou and Stephens (2014) describe. Newton
// steps follow, taken in the Cholesky factors of Vu and Ve. Their Hessian is
// the average information matrix carried through the Jacobian of V = L*L',
// plus the exact second order term of that map, which keeps the curvature
// where a factor approaches singularity. A direction of negative curvature
// has the sign of its eigenvalue reversed, so the step is always one of
// ascent. A step is halved up to ten times until the likelihood does not
// fall, and an EM step is taken instead if that fails.
//
// The EM step is the REML expectation-maximization update for a random term
// with r levels and a residual with n,
//
//   Vu <- Vu + Vu*Su*Vu/r,  Ve <- Ve + Ve*Se*Ve/n,
//
// written with the score matrices above. The expected sum of squares of the
// random term divides by s_i on each row, and this form cancels it, so rows
// with a small eigenvalue cause no loss of precision and rows with a zero one
// drop out.
//
// Iteration stops when the restricted log-likelihood changes by less than tol
// in a step taken after the initial EM steps.
//
// VuStart and VeStart, when given, are values to start from instead, on the
// normalized kernel scale of d and the standardized traits, as when an
// earlier fit is refitted. They are raised off the boundary by floorStart
// against the usual starting values. The EM steps are there to bring a rough
// start to where Newton steps work, so a supplied start goes straight to
// Newton steps.
MvEval fitMv(const MvData& d, arma::mat& Vu, arma::mat& Ve, int maxIter,
             double tol, int& iter, const char* name,
             const arma::mat* VuStart=nullptr,
             const arma::mat* VeStart=nullptr){
  const arma::uword t = d.Yt.n_cols;
  const bool warm = (VuStart!=nullptr) && (VeStart!=nullptr);
  const int nEM = warm ? 0 : 5;
  arma::uvec rowIdx, colIdx;
  paramIndex(t, rowIdx, colIdx);
  const arma::uword nPar = rowIdx.n_elem;
  const arma::uword nTot = 2*nPar;

  startValues(d, Vu, Ve, name);
  if(warm){
    Vu = floorStart(*VuStart, Vu);
    Ve = floorStart(*VeStart, Ve);
  }
  MvEval cur = evalMv(d, Vu, Ve, name);
  if(!cur.ok){
    Rcpp::stop("%s: starting values are not valid covariance matrices",
               name);
  }
  bool converged = false;
  for(iter=1; iter<=maxIter; ++iter){
    arma::mat VuNew, VeNew;
    MvEval next;
    bool accepted = false;
    if(iter>nEM){
      arma::mat Lu = lowerChol(Vu), Le = lowerChol(Ve);
      arma::mat AI = aiMatrix(d, cur, rowIdx, colIdx);
      arma::vec gV = gradParam(cur, rowIdx, colIdx);
      arma::mat J(nTot, nTot, arma::fill::zeros);
      J.submat(0, 0, nPar-1, nPar-1) = cholJacobian(Lu, rowIdx, colIdx);
      J.submat(nPar, nPar, nTot-1, nTot-1) = cholJacobian(Le, rowIdx, colIdx);
      arma::mat Kc(nTot, nTot, arma::fill::zeros);
      Kc.submat(0, 0, nPar-1, nPar-1) =
        cholCurvature(gradMatrix(gV, 0, t, rowIdx, colIdx), rowIdx, colIdx);
      Kc.submat(nPar, nPar, nTot-1, nTot-1) =
        cholCurvature(gradMatrix(gV, nPar, t, rowIdx, colIdx), rowIdx, colIdx);
      arma::vec gL = J.t()*gV;
      // Negative Hessian of the likelihood with respect to the factors
      arma::mat negH = J.t()*AI*J - Kc;
      negH = 0.5*(negH+negH.t());
      arma::vec hVal;
      arma::mat hVec;
      if(arma::eig_sym(hVal, hVec, negH)){
        hVal = arma::abs(hVal);
        double floorVal = 1.0e-10*std::max(hVal.max(), 1.0e-300);
        hVal.elem(find(hVal<floorVal)).fill(floorVal);
        arma::vec step = hVec*((hVec.t()*gL)/hVal);
        arma::vec phi = packChol(Lu, Le, rowIdx, colIdx);
        double alpha = 1.0;
        for(int h=0; h<10; ++h){
          unpackChol(phi+alpha*step, VuNew, VeNew, t, rowIdx, colIdx);
          next = evalMv(d, VuNew, VeNew, name);
          if(next.ok && (next.LL>=cur.LL)){
            accepted = true;
            break;
          }
          alpha *= 0.5;
        }
      }
    }
    if(!accepted){
      VuNew = Vu + Vu*cur.Su*Vu/d.r;
      VuNew = 0.5*(VuNew+VuNew.t());
      VeNew = Ve + Ve*cur.Se*Ve/d.n;
      VeNew = 0.5*(VeNew+VeNew.t());
      next = evalMv(d, VuNew, VeNew, name);
      if(!next.ok){
        Rcpp::stop("%s: REML iteration left the parameter space", name);
      }
    }
    double change = next.LL - cur.LL;
    Vu = VuNew;
    Ve = VeNew;
    cur = next;
    if( (iter>nEM) && (std::abs(change)<tol) ){
      converged = true;
      break;
    }
  }
  if(!converged){
    iter = maxIter;
    Rf_warning("%s: REML did not converge within maxIter iterations", name);
  }
  return cur;
}

// The part of P*y on the records, n by t, in the original trait coordinates,
// that lies in the span of the held rows, for the residuals r = y - X*B at
// the final estimates. It is only used for the BLUPs, M'*P*y*Vu or
// K*Z'*P*y*Vu, and the rest of P*y, the projection of the residuals on the
// null space scaled by Ve^-1, contributes nothing to those: M' and K*Z' are
// zero on that space. Forming it would add only rounding, amplified by
// Ve^-1*Vu, which ruined the effects when Ve was close to zero.
//
// The fit works through T, which is ill conditioned when Ve is close to
// singular. That happens when the REML estimate of a residual correlation is
// at or near one, and the BLUPs would lose precision there. Each held row is
// therefore solved against its own covariance s_i*Vu + Ve, which stays well
// conditioned for a positive s_i whenever Vu is positive definite.
arma::mat recordPy(const arma::mat& Y, const arma::mat& X, const arma::mat& Ur,
                   const MvData& d, const MvEval& ev, const arma::mat& Vu,
                   const arma::mat& Ve, const char* name){
  arma::mat R = Y - X*ev.B;
  arma::mat Rt = Ur.t()*R;
  arma::mat At(Rt.n_rows, Rt.n_cols, arma::fill::zeros);
  for(arma::uword i=0; i<Rt.n_rows; ++i){
    // A row whose eigenvalue was set to zero has no genetic variance in the
    // fitted kernel, so it contributes nothing to the BLUPs, as the rows
    // outside the span do. Dividing its residual by Ve would only let the
    // eigenvalue that was discarded back in, amplified by Ve^-1.
    if(d.s(i)==0.0){
      continue;
    }
    arma::mat Omega = d.s(i)*Vu + Ve;
    arma::vec a;
    if(!arma::solve(a, Omega, Rt.row(i).t(), arma::solve_opts::likely_sympd)){
      Rcpp::stop("%s: mixed model equations could not be solved", name);
    }
    At.row(i) = a.t();
  }
  return Ur*At;
}

// The results in the original units of the kernel and of each trait, from a
// fit on the normalized kernel scale of d and the standardized traits of ts.
// With D = diag(ts.sd), the covariance matrices are D*V*D, the fixed effects
// and effects are scaled by D column by column, and the likelihood gains the
// Jacobian of the scaling, -(n-p)*sum(log(sd)), as well as the -logDetR per
// trait of fitting through the orthonormal basis of the fixed effects.
Rcpp::List mvResult(const FixedDesign& fd, const MvData& d, const MvEval& ev,
                    const TraitScale& ts, const arma::mat& Vu,
                    const arma::mat& Ve, const arma::mat& B0,
                    const arma::mat& uFit, arma::uword nColX, int iter){
  const arma::mat D = arma::diagmat(ts.sd);
  const double nt = double(ts.sd.n_elem);
  const double p = double(fd.Q.n_cols);
  double LL = ev.LL - (d.n-p)*arma::accu(arma::log(ts.sd)) - nt*fd.logDetR;
  return Rcpp::List::create(Rcpp::Named("Vu")=D*(Vu/d.scale)*D,
                            Rcpp::Named("Ve")=D*Ve*D,
                            Rcpp::Named("beta")=fixedEffectsFromBasis(fd,
                                                  ev.B*D+B0, nColX),
                            Rcpp::Named("u")=uFit*D,
                            Rcpp::Named("LL")=LL,
                            Rcpp::Named("iter")=iter);
}

// Supplied Vu and Ve, in the units of the kernel and of each trait as
// mvResult returns them, taken to the normalized kernel scale of d and the
// standardized traits of ts that fitMv works on
void startScale(const MvData& d, const TraitScale& ts, const arma::mat& VuIn,
                const arma::mat& VeIn, arma::mat& Vu, arma::mat& Ve,
                const char* name){
  const arma::uword t = ts.sd.n_elem;
  if( (VuIn.n_rows!=t) || (VuIn.n_cols!=t) || (VeIn.n_rows!=t) ||
      (VeIn.n_cols!=t) ){
    Rcpp::stop("%s: Vu and Ve must be square with one row per trait", name);
  }
  const arma::mat Dinv = arma::diagmat(1.0/ts.sd);
  Vu = Dinv*(0.5*(VuIn+VuIn.t()))*Dinv*d.scale;
  Ve = Dinv*(0.5*(VeIn+VeIn.t()))*Dinv;
}

void checkInput(const arma::mat& Y, const arma::mat& X, const char* name){
  if(Y.n_rows!=X.n_rows){
    Rcpp::stop("%s: Y and X must have the same number of rows", name);
  }
  if(Y.n_cols<1){
    Rcpp::stop("%s: Y must have at least one column", name);
  }
  if(X.n_cols<1){
    Rcpp::stop("%s: X must have at least one column", name);
  }
  if(!Y.is_finite() || !X.is_finite()){
    Rcpp::stop("%s: Y and X must not contain missing or infinite values",
               name);
  }
}

// The fixed effects design the fit uses. Columns of X that depend on the
// others are dropped, as described for independentColumns in mme.h, and get
// a fixed effect of zero, and the rest are replaced by an orthonormal basis
// for their span, so a badly scaled X costs no precision; see fixedDesign.
FixedDesign fixedEffectDesign(const arma::mat& X, const char* name){
  FixedDesign fd = fixedDesign(X);
  if(fd.keep.n_elem==0){
    Rcpp::stop("%s: X must have at least one nonzero column", name);
  }
  if(fd.keep.n_elem>=X.n_rows){
    Rcpp::stop("%s: the rank of X must be smaller than the number of "
               "records", name);
  }
  return fd;
}

} // namespace

// Variance components of the multiple trait model on a kernel among the
// records, for callers that need only those and not the effects, such as
// RRBLUP's fast mode, which estimates them on a subset of its records and
// solves for the marker effects on all of them afterward. The kernel is F*F'
// when useFactor is true and Kn otherwise, as in rotateData. Vu is returned on
// the scale of the kernel and Ve and Vu in the units of the traits. VuStart
// and VeStart, when given, are values in those units to start from.
void remlMultiTrait(const arma::mat& Y, const arma::mat& X,
                    const arma::mat& F, const arma::mat& Kn, bool useFactor,
                    int maxIter, double tol, arma::mat& Vu, arma::mat& Ve,
                    const char* name, const arma::mat* VuStart,
                    const arma::mat* VeStart){
  checkInput(Y, X, name);
  const FixedDesign fd = fixedEffectDesign(X, name);
  arma::mat B0;
  const arma::mat Ys = removeLeastSquares(fd.Q, Y, B0);
  const TraitScale ts = traitScale(Ys);
  arma::mat Ur;
  MvData d = rotateData(ts.Y, fd.Q, F, Kn, useFactor, Ur, name, false);
  Ur.reset();
  arma::mat VuFit, VeFit, Vu0, Ve0;
  const bool warm = (VuStart!=nullptr) && (VeStart!=nullptr);
  if(warm){
    startScale(d, ts, *VuStart, *VeStart, Vu0, Ve0, name);
  }
  int iter = 0;
  fitMv(d, VuFit, VeFit, maxIter, tol, iter, name, warm ? &Vu0 : nullptr,
        warm ? &Ve0 : nullptr);
  const arma::mat D = arma::diagmat(ts.sd);
  Vu = D*(VuFit/d.scale)*D;
  Ve = D*VeFit*D;
}

//' @title Solve Multivariate RR-BLUP
//'
//' @description
//' Solves a multivariate mixed model of form \eqn{Y=X\beta+Mu+e}, where the
//' marker effects of the t traits have covariance \eqn{V_u} among traits and
//' are independent across markers, and the errors have covariance \eqn{V_e}
//' among traits and are independent across records. \eqn{V_u} and \eqn{V_e}
//' are unstructured and estimated by REML.
//'
//' @details
//' The records are rotated by the eigendecomposition of \eqn{MM'}, and the
//' traits by a second transformation that diagonalizes \eqn{V_u} and
//' \eqn{V_e} together, following \insertCite{zhou2014Efficient;textual}{AlphaSimR}.
//' The likelihood and its derivatives are then linear in the number of
//' records. When there are fewer markers than records, the eigenvectors come
//' from the eigendecomposition of \eqn{M'M} and the records in the null space
//' of \eqn{MM'} are summarized, so no matrix with n rows and n columns is
//' formed.
//'
//' Starting values come from univariate REML fits of each trait, by the method
//' of \insertCite{lippert2011FaST;textual}{AlphaSimR}, with the correlation
//' among least squares residuals for both covariance matrices. Five EM
//' iterations follow, and then Newton steps in the Cholesky factors of
//' \eqn{V_u} and \eqn{V_e}, whose Hessian is built from the average
//' information matrix \insertCite{gilmour1995Average}{AlphaSimR}. Working
//' with the factors keeps both matrices positive semidefinite, so an
//' estimate on the boundary of the parameter space, such as a correlation of
//' one, is reached without leaving it. An EM step is taken whenever a Newton
//' step fails to increase the likelihood. Iteration stops when the restricted
//' log-likelihood changes by less than \code{tol}.
//'
//' @param Y a matrix with n rows and q columns
//' @param X a matrix with n rows and x columns. Columns that are linearly
//' dependent on the others are dropped and get a fixed effect of zero. An
//' intercept, a column whose values are all the same, is always kept.
//' @param M a matrix with n rows and m columns
//' @param maxIter maximum number of iterations
//' @param tol tolerance for convergence
//'
//' @return A list containing
//' \describe{
//'   \item{Vu}{q by q covariance matrix of the marker effects}
//'   \item{Ve}{q by q covariance matrix of the errors}
//'   \item{beta}{x by q matrix of fixed effects}
//'   \item{u}{m by q matrix of marker effects}
//'   \item{LL}{the restricted log-likelihood
//'     \eqn{-\frac{1}{2}[(N-p)\log(2\pi)+\log|V|+\log|X'V^{-1}X|+y'Py]} of
//'     \eqn{y=vec(Y)}, where N is nq, p is q times the rank of X and the
//'     \eqn{\log|X'X|} term is excluded}
//'   \item{iter}{number of iterations taken}
//' }
//' A warning is given if \code{maxIter} is reached without convergence.
//'
//' @references
//' \insertAllCited{}
//'
//' @export
// [[Rcpp::export]]
Rcpp::List solveRRBLUPMV(const arma::mat& Y, const arma::mat& X,
                         const arma::mat& M, int maxIter=1000,
                         double tol=1e-6){
  return solveRRBLUPMVStart(Y, X, M, maxIter, tol, nullptr, nullptr);
}

// The fit of solveRRBLUPMV, with REML started from VuStart and VeStart when
// they are given, in the units solveRRBLUPMV returns them in. Used by RRBLUP
// given an earlier fit of several traits to start from outside fast mode.
Rcpp::List solveRRBLUPMVStart(const arma::mat& Y, const arma::mat& X,
                              const arma::mat& M, int maxIter, double tol,
                              const arma::mat* VuStart,
                              const arma::mat* VeStart){
  const char* name = "solveRRBLUPMV";
  checkInput(Y, X, name);
  if(M.n_rows!=Y.n_rows){
    Rcpp::stop("%s: Y and M must have the same number of rows", name);
  }
  const FixedDesign fd = fixedEffectDesign(X, name);
  const arma::mat& Xr = fd.Q;
  // A least squares fit is taken off Y and added back to the fixed effects
  // at the end, which keeps a large mean from swamping the sums of squares
  arma::mat B0;
  const arma::mat Ys = removeLeastSquares(Xr, Y, B0);
  const TraitScale ts = traitScale(Ys);
  arma::mat Ur;
  bool useFactor = M.n_cols<M.n_rows;
  arma::mat Kn;
  if(!useFactor){
    Kn = M*M.t();
  }
  MvData d = rotateData(ts.Y, Xr, M, Kn, useFactor, Ur, name);
  Kn.reset();
  arma::mat Vu, Ve, Vu0, Ve0;
  const bool warm = (VuStart!=nullptr) && (VeStart!=nullptr);
  if(warm){
    startScale(d, ts, *VuStart, *VeStart, Vu0, Ve0, name);
  }
  int iter = 0;
  MvEval ev = fitMv(d, Vu, Ve, maxIter, tol, iter, name,
                    warm ? &Vu0 : nullptr, warm ? &Ve0 : nullptr);
  // u = (Vu (x) M')*vec(P*y) = M'*(P*y)*Vu, in the fitted units: Vu on the
  // scale of M and the traits standardized. recordPy works on the
  // normalized scale of d, where Vu is as fitted.
  arma::mat uFit = M.t()*recordPy(ts.Y, Xr, Ur, d, ev, Vu, Ve, name)*
    (Vu/d.scale);
  return mvResult(fd, d, ev, ts, Vu, Ve, B0, uFit, X.n_cols, iter);
}

//' @title Solve Multivariate Model
//'
//' @description
//' Solves a multivariate mixed model of form \eqn{Y=X\beta+Zu+e}, where the
//' random effects have covariance \eqn{V_u \otimes K} and the errors
//' \eqn{V_e \otimes I}, with \eqn{V_u} and \eqn{V_e} the unstructured
//' covariance matrices among the q traits. They are estimated by REML.
//'
//' @details
//' The method is the one described for \code{\link{solveRRBLUPMV}}, with the
//' kernel \eqn{ZKZ'} on the records in place of \eqn{MM'}
//' \insertCite{zhou2014Efficient}{AlphaSimR}. K may be singular, and Z may
//' map several records to one level. When there are fewer levels than
//' records, K is factored as \eqn{K=FF'} and the method works with \eqn{ZF},
//' so no matrix with n rows and n columns is formed.
//'
//' @param Y a matrix with n rows and q columns
//' @param X a matrix with n rows and x columns. Columns that are linearly
//' dependent on the others are dropped and get a fixed effect of zero. An
//' intercept, a column whose values are all the same, is always kept.
//' @param Z a matrix with n rows and m columns
//' @param K a matrix with m rows and m columns
//' @param tol tolerance for convergence
//' @param maxIter maximum number of iterations
//'
//' @return A list containing
//' \describe{
//'   \item{Vu}{q by q covariance matrix of the random effects}
//'   \item{Ve}{q by q covariance matrix of the errors}
//'   \item{beta}{x by q matrix of fixed effects}
//'   \item{u}{m by q matrix of random effects}
//'   \item{LL}{the restricted log-likelihood
//'     \eqn{-\frac{1}{2}[(N-p)\log(2\pi)+\log|V|+\log|X'V^{-1}X|+y'Py]} of
//'     \eqn{y=vec(Y)}, where N is nq, p is q times the rank of X and the
//'     \eqn{\log|X'X|} term is excluded}
//'   \item{iter}{number of iterations taken}
//' }
//' A warning is given if \code{maxIter} is reached without convergence.
//'
//' @references
//' \insertAllCited{}
//'
//' @export
// [[Rcpp::export]]
Rcpp::List solveMVM(const arma::mat& Y, const arma::mat& X,
                    const arma::mat& Z, const arma::mat& K,
                    double tol=1e-6, int maxIter=1000){
  const char* name = "solveMVM";
  checkInput(Y, X, name);
  if(Z.n_rows!=Y.n_rows){
    Rcpp::stop("%s: Y and Z must have the same number of rows", name);
  }
  if( (K.n_rows!=Z.n_cols) || (K.n_cols!=Z.n_cols) ){
    Rcpp::stop("%s: K must be square with one row for each column of Z",
               name);
  }
  const FixedDesign fd = fixedEffectDesign(X, name);
  const arma::mat& Xr = fd.Q;
  // A least squares fit is taken off Y and added back to the fixed effects
  // at the end, which keeps a large mean from swamping the sums of squares
  arma::mat B0;
  const arma::mat Ys = removeLeastSquares(Xr, Y, B0);
  arma::mat Ks = 0.5*(K+K.t());
  arma::mat Ur, F, Kn;
  bool useFactor = Z.n_cols<Z.n_rows;
  if(useFactor){
    // K = Uk*diag(sk)*Uk', so Z*K*Z' = F*F' for F = Z*Uk*diag(sqrt(sk)).
    // Eigenvalues that are not positive carry nothing into the kernel.
    arma::uword m = Ks.n_rows;
    arma::vec sk(m);
    arma::mat Uk(m, m);
    if(eigen2(sk, Uk, Ks)!=0){
      Rcpp::stop("%s: decomposition of K failed", name);
    }
    // Only rounding error is clipped. A clearly negative eigenvalue means K
    // is not a covariance matrix.
    double skAbs = arma::abs(sk).max();
    if(sk.min() < -std::sqrt(arma::datum::eps)*skAbs){
      Rcpp::stop("%s: K must be positive semidefinite", name);
    }
    // Every positive eigenvalue is kept, however small next to the largest:
    // Z can scale a direction back up, so the effective rank is only decided
    // by the decomposition of F in rotateData, after Z has been applied
    arma::uvec keep = find(sk>0.0);
    F = Z*Uk.cols(keep);
    F.each_row() %= sqrt(sk(keep)).t();
    // The model fitted has the covariance F*F' among the levels' effects,
    // without the eigenvalues that were dropped. The BLUPs use the same
    // matrix, so that they describe the model that was fitted.
    if(keep.n_elem<m){
      arma::mat Uh = Uk.cols(keep);
      Uh.each_row() %= sqrt(sk(keep)).t();
      Ks = Uh*Uh.t();
    }
  }else{
    // Ks is checked itself, since Z*K*Z' cannot see levels without a
    // record, and the same positive semidefinite matrix is used for the
    // BLUPs; see psdKernel
    Ks = psdKernel(Ks, std::string(name)+": K must be positive semidefinite");
    Kn = kernelOnRecords(Z, Ks);
  }
  const TraitScale ts = traitScale(Ys);
  MvData d = rotateData(ts.Y, Xr, F, Kn, useFactor, Ur, name);
  F.reset();
  Kn.reset();
  arma::mat Vu, Ve;
  int iter = 0;
  MvEval ev = fitMv(d, Vu, Ve, maxIter, tol, iter, name);
  // u = (Vu (x) K*Z')*vec(P*y) = K*Z'*(P*y)*Vu, in the fitted units: Vu on the
  // scale of K and the traits standardized. recordPy works on the
  // normalized scale of d, where Vu is as fitted.
  arma::mat uFit = Ks*(Z.t()*recordPy(ts.Y, Xr, Ur, d, ev, Vu, Ve, name))*
    (Vu/d.scale);
  return mvResult(fd, d, ev, ts, Vu, Ve, B0, uFit, X.n_cols, iter);
}
