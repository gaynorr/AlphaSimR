#include "alphasimr.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <tuple>
#include <vector>

// Exact gamete moments for a quadrivalent, as simulated by quadrivalent() and
// sampleQuadChiasmata() in meiosis.cpp, for the expected progeny of gca and
// sca. Nothing here draws random numbers.
//
// The quantity computed is Q(t1, t2): the expected number of ordered pairs of
// the two copies a gamete receives from a quadrivalent, one copy read at
// locus t1 and the other at t2, that come from the same parental homolog. The
// gamete moments follow from it, because the homologs are shuffled before
// pairing. Double reduction at t is alpha(t) = (Q(t, t) - 2)/2.
//
// The model. The four homologs pair in a cross: before the exchange point e,
// which is uniform along the chromosome, homologs 1 and 2 pair on one arm
// and 3 and 4 on another (the head); after it, 2 and 3 pair and 1 and 4 (the
// tail). The gamete's two copies attach to the centromeres of homolog 1 and
// of a homolog chosen uniformly from the other three. Each chiasma on an arm
// exchanges a random chromatid of each of the arm's two homologs.
//
// Write the homologs as bit pairs (a, b): 1 = (0,0), 2 = (1,0), 3 = (1,1),
// 4 = (0,1). The head pairs differ in a, so a head chiasma flips a for the
// copies it involves, on the arm named by b. The tail pairs differ in b, so a
// tail chiasma flips b, on the arm named by a. Two copies come from the same
// homolog when both of their bits agree, which is a sum of products of the
// signs (-1)^bit. Over an interval with N chiasmata on one arm, the sign of a
// single copy on that arm has expectation 0^N times its starting value, and
// the product of the signs of two copies on the same arm has expectation z^N
// times its starting value plus (z^N - 1)/3, with z = -1/2. In the tail the
// arm a copy uses depends on its a bit, so the calculation splits on the a
// bits and multiplies by their indicators at e. Carrying the signs from the
// loci back to the centromere, where both copies' homologs are known, leaves
// Q given e as a sum of terms, each a product over arms and intervals of
// lambda^N with lambda in {0, z, z^2}.
//
// Expectations. Read outward from e, each arm's type 1 chiasmata form a
// renewal process with Gamma(v, rate 2v(1-p)) gaps. The arms are tied
// together only through their first chiasmata, by the order in which the
// sampler draws them: the first arm's is at the equilibrium residual
// distance D1, and each later arm's is the remainder of a gap known to be
// longer than the shortest such distance so far, m. That is a Markov chain
// in m, and the arms are put in a uniformly random order. Given each arm's
// first chiasma, a term factors over arms, and each factor is a sum over the
// gamma gaps, done on a lattice. No term involves more than two arms, as a
// check of every order of the loci, the centromere and e shows, so only the
// joint distribution of two arms' first chiasmata is needed, J, and one
// arm's, g, both summed over the chain. Type 2 chiasmata are a Poisson
// process at rate 2p on each arm, which multiplies a term by
// exp(-2p(1-lambda)d) for each interval of length d. Q is then averaged over
// e.
//
// The result therefore depends on how sampleQuadChiasmata orders and couples
// the arms, not only on the gamma model, and has to change with it.

namespace {

const double kZ = -0.5;

// Arms: 0 and 1 are the head arms named by b, 2 and 3 the tail arms named by
// a. Mask bits: 0 = a of copy A, 1 = b of A, 2 = a of copy B, 3 = b of B.
const int kBitAA = 0, kBitBA = 1, kBitAB = 2, kBitBB = 3;

struct Factor{
  int arm;
  double lo, hi;
  bool loE, hiE; // an end at the exchange point
  double lam;
  bool operator<(const Factor& o) const{
    return std::tie(arm, lo, hi, loE, hiE, lam) <
      std::tie(o.arm, o.lo, o.hi, o.loE, o.hiE, o.lam);
  }
};

struct Term{
  double coef;
  unsigned mask;
  std::vector<Factor> f;
  int caseA, caseB; // a bits in the tail, or -1 outside it
};

typedef std::vector<Term> Poly;

Term withFactor(Term t, int arm, double lo, double hi, bool loE, bool hiE,
                double lam){
  t.f.push_back({arm, lo, hi, loE, hiE, lam});
  return t;
}

// Carries a polynomial across one interval in which copy A's bit bitA evolves
// on armA and copy B's bit bitB on armB
Poly propInterval(const Poly& poly, double lo, double hi, bool loE, bool hiE,
                  int armA, int armB, int bitA, int bitB){
  Poly out;
  out.reserve(poly.size()*2);
  for(const Term& t : poly){
    bool hasA = (t.mask>>bitA)&1u, hasB = (t.mask>>bitB)&1u;
    if(!hasA && !hasB){
      out.push_back(t);
    }else if(hasA && !hasB){
      out.push_back(withFactor(t, armA, lo, hi, loE, hiE, 0.0));
    }else if(!hasA && hasB){
      out.push_back(withFactor(t, armB, lo, hi, loE, hiE, 0.0));
    }else if(armA!=armB){
      out.push_back(withFactor(withFactor(t, armA, lo, hi, loE, hiE, 0.0),
                               armB, lo, hi, loE, hiE, 0.0));
    }else{
      // z^N chi + (z^N - 1)/3 chi', chi' without the two bits
      out.push_back(withFactor(t, armA, lo, hi, loE, hiE, kZ));
      Term t2 = t;
      t2.mask &= ~((1u<<bitA)|(1u<<bitB));
      t2.coef = t.coef/3.0;
      out.push_back(withFactor(t2, armA, lo, hi, loE, hiE, kZ));
      t2.coef = -t.coef/3.0;
      out.push_back(t2);
    }
  }
  return out;
}

Poly headProp(const Poly& poly, double lo, double hi, bool loE, bool hiE,
              int bj){
  return propInterval(poly, lo, hi, loE, hiE, 0, bj, kBitAA, kBitAB);
}

Poly tailProp(const Poly& poly, double lo, double hi, bool loE, bool hiE){
  Poly out;
  for(const Term& t : poly){
    for(int ca=0; ca<2; ++ca){
      for(int cb=0; cb<2; ++cb){
        if(t.caseA>=0 && (t.caseA!=ca || t.caseB!=cb)) continue;
        Term t2 = t;
        t2.caseA = ca;
        t2.caseB = cb;
        Poly one = propInterval(Poly(1, t2), lo, hi, loE, hiE, 2+ca, 2+cb,
                                kBitBA, kBitBB);
        out.insert(out.end(), one.begin(), one.end());
      }
    }
  }
  return out;
}

// Leaving the tail at e: multiply by the indicator of the term's a bits
Poly exitTail(const Poly& poly){
  Poly out;
  for(const Term& t : poly){
    if(t.caseA<0){
      out.push_back(t);
      continue;
    }
    for(unsigned sA=0; sA<2; ++sA){
      for(unsigned sB=0; sB<2; ++sB){
        Term t2 = t;
        t2.caseA = t2.caseB = -1;
        double sign = ((sA && t.caseA) ? -1.0 : 1.0)*
          ((sB && t.caseB) ? -1.0 : 1.0);
        t2.coef = t.coef/4.0*sign;
        t2.mask ^= (sA<<kBitAA)|(sB<<kBitAB);
        out.push_back(t2);
      }
    }
  }
  return out;
}

Poly multChar(Poly poly, unsigned mask){
  for(Term& t : poly) t.mask ^= mask;
  return poly;
}

struct Point{
  double pos;
  unsigned mask;
};

// Carries the characters at points on one side of the centromere cc back to
// it. The centromere lies before e, so points before it are all in the head.
Poly sideToC(std::vector<Point> pts, bool right, double cc, double e,
             int bj){
  Poly poly(1, Term{1.0, 0u, {}, -1, -1});
  if(pts.empty()) return poly;
  // Farthest from the centromere first
  std::sort(pts.begin(), pts.end(), [right](const Point& x, const Point& y){
    return right ? x.pos>y.pos : x.pos<y.pos;
  });
  double cur = pts[0].pos;
  bool curE = false;
  poly = multChar(poly, pts[0].mask);
  std::size_t k = 1;
  while(true){
    double nextPt = (k<pts.size()) ? pts[k].pos : cc;
    if(right){
      if(!curE && cur>e && nextPt<=e){
        poly = exitTail(tailProp(poly, e, cur, true, false));
        cur = e;
        curE = true;
        continue;
      }
      if(!curE && cur>e){
        poly = tailProp(poly, nextPt, cur, false, false);
      }else{
        poly = headProp(poly, nextPt, cur, false, curE, bj);
      }
    }else{
      poly = headProp(poly, cur, nextPt, false, false, bj);
    }
    if(k>=pts.size()) break;
    poly = multChar(poly, pts[k].mask);
    cur = pts[k].pos;
    curE = false;
    ++k;
  }
  return exitTail(poly);
}

Poly multPoly(const Poly& p1, const Poly& p2){
  Poly out;
  out.reserve(p1.size()*p2.size());
  for(const Term& a : p1){
    for(const Term& b : p2){
      Term t{a.coef*b.coef, a.mask^b.mask, a.f, -1, -1};
      t.f.insert(t.f.end(), b.f.begin(), b.f.end());
      out.push_back(t);
    }
  }
  return out;
}

unsigned charMask(int copy, bool aBit, bool bBit){
  unsigned m = 0;
  if(aBit) m |= 1u<<(copy==0 ? kBitAA : kBitAB);
  if(bBit) m |= 1u<<(copy==0 ? kBitBA : kBitBB);
  return m;
}

// Q given e, for c < e, as monomials with their coefficients. Only the order
// of e among the loci matters to the result's form; e is used for that.
std::map<std::vector<Factor>, double> symbolicQ(double t1, double t2,
                                                double cc, double e){
  // Bits of copy B at the centromere for homologs 2, 3 and 4; copy A is on
  // homolog 1, whose bits are zero
  const unsigned stateB[3] = {1u<<kBitAB, (1u<<kBitAB)|(1u<<kBitBB),
                              1u<<kBitBB};
  const int bjOf[3] = {0, 1, 1};
  std::map<std::vector<Factor>, double> mons;
  for(int j=0; j<3; ++j){
    for(int u=0; u<2; ++u){
      for(int w=0; w<2; ++w){
        // (1/4)(1 + s_a)(1 + s_b), s = chi_u(t1) chi_w(t2)
        for(int bits=0; bits<4; ++bits){
          bool aBit = bits&1, bBit = bits&2;
          unsigned m1 = charMask(u, aBit, bBit), m2 = charMask(w, aBit, bBit);
          std::vector<Point> pts;
          if(t1==t2){
            pts.push_back({t1, m1^m2});
          }else{
            pts.push_back({t1, m1});
            pts.push_back({t2, m2});
          }
          std::vector<Point> R, L;
          unsigned atC = 0;
          for(const Point& pt : pts){
            if(pt.pos>cc) R.push_back(pt);
            else if(pt.pos<cc) L.push_back(pt);
            else atC ^= pt.mask;
          }
          Poly poly = multPoly(sideToC(R, true, cc, e, bjOf[j]),
                               sideToC(L, false, cc, e, bjOf[j]));
          for(const Term& t : poly){
            unsigned m = t.mask^atC;
            double val = (std::bitset<4>(m&stateB[j]).count()%2) ? -1.0 : 1.0;
            std::vector<Factor> key = t.f;
            std::sort(key.begin(), key.end());
            mons[key] += t.coef*val/12.0;
          }
        }
      }
    }
  }
  return mons;
}

// The lattice: distances from e in bins of width h, on [0, Dmax), and what
// the expectations need
struct Lattice{
  double v, p, h;
  arma::uword n;
  arma::vec mid, pe, pf; // equilibrium first chiasma, gap
  double peOver;
  arma::vec g;           // one arm's first chiasma, overflow last
  arma::mat J;           // two arms' first chiasmata, overflow last
  // Only the first nUse bins reach the chromosome, and beyond them every
  // arm's phi is 1, so gUse and JUse lump the rest into one last bin
  arma::uword nUse;
  arma::vec gUse;
  arma::mat JUse;
};

Lattice makeLattice(double v, double p, double maxLen, double binsPerGap){
  // The same limits as in meiosis
  if((1.0-p)<1.0e-6){
    v = 1.0;
    p = 0.0;
  }
  if(p<1.0e-6) p = 0.0;
  Lattice L;
  L.v = v;
  L.p = p;
  double rate = 2.0*v*(1.0-p), scale = 1.0/rate, mu = v*scale;
  // The bins scale with the mean gap between type 1 chiasmata
  L.h = mu/binsPerGap;
  // Past maxLen the lattice only has to hold where the chain of first
  // chiasmata can be, and the first arm's lies beyond it with probability
  // below 1e-7, which is put in the last bin
  double Dmax = maxLen+R::qgamma(1.0-1.0e-7, v+1.0, scale, 1, 0);
  arma::uword n = arma::uword(std::ceil(Dmax/L.h));
  L.n = n;
  Dmax = n*L.h;
  L.mid.set_size(n);
  for(arma::uword i=0; i<n; ++i) L.mid(i) = (i+0.5)*L.h;
  auto S = [&](double x){ return R::pgamma(x, v, scale, 0, 0); };
  auto F = [&](double x){ return R::pgamma(x, v, scale, 1, 0); };
  auto Fe = [&](double x){
    return (x*S(x)+mu*R::pgamma(x, v+1.0, scale, 1, 0))/mu;
  };
  L.pe.set_size(n);
  L.pf.set_size(n);
  for(arma::uword i=0; i<n; ++i){
    L.pe(i) = Fe((i+1)*L.h)-Fe(i*L.h);
    L.pf(i) = F((i+1)*L.h)-F(i*L.h);
  }
  L.peOver = std::max(1.0-arma::accu(L.pe), 0.0);
  // K(m, r): the bin of the remainder of a gap known to exceed the bin
  // center of m, with the overflow beyond Dmax last
  arma::vec s(2*n+1);
  for(arma::uword k=0; k<=2*n; ++k) s(k) = S((k+0.5)*L.h);
  arma::mat K(n, n+1, arma::fill::zeros);
  for(arma::uword m=0; m<n; ++m){
    if(s(m)<=0.0){
      K(m,n) = 1.0;
      continue;
    }
    for(arma::uword r=0; r<n; ++r) K(m,r) = (s(m+r)-s(m+r+1))/s(m);
    K(m,n) = s(m+n)/s(m);
  }
  // The new minimum is below m when the remainder lies in a lower bin
  arma::mat Klow(n, n, arma::fill::zeros);
  for(arma::uword m=0; m<n; ++m){
    for(arma::uword r=0; r<m; ++r) Klow(m,r) = K(m,r);
  }
  // T(m, m'): the distribution of the new minimum
  arma::mat T = Klow;
  for(arma::uword m=0; m<n; ++m){
    T(m,m) = std::max(1.0-arma::accu(Klow.row(m)), 0.0);
  }
  // Qk(D_k, m_k) for the arms in sampling order, overflow row last
  std::vector<arma::mat> Q(4);
  Q[0].zeros(n+1, n);
  for(arma::uword i=0; i<n; ++i) Q[0](i,i) = L.pe(i);
  Q[0](n, n-1) = L.peOver;
  for(int k=1; k<4; ++k){
    arma::rowvec piM = arma::sum(Q[k-1], 0);
    arma::mat W = K.each_col()%piM.t(); // W(m, r)
    arma::mat Qk(n+1, n, arma::fill::zeros);
    for(arma::uword r=0; r<n; ++r){
      for(arma::uword m=0; m<r; ++m) Qk(r,m) = W(m,r);
      double diag = 0.0;
      for(arma::uword m=r; m<n; ++m) diag += W(m,r);
      Qk(r,r) = diag;
    }
    for(arma::uword m=0; m<n; ++m) Qk(n,m) = W(m,n);
    Q[k] = Qk;
  }
  L.g.zeros(n+1);
  for(int k=0; k<4; ++k) L.g += arma::sum(Q[k], 1);
  L.g /= 4.0;
  L.J.zeros(n+1, n+1);
  for(int k=0; k<3; ++k){
    arma::mat A = Q[k];
    for(int l=k+1; l<4; ++l){
      arma::mat Mkl = A*K;
      L.J += Mkl+Mkl.t();
      A = A*T;
    }
  }
  L.J /= 12.0;
  arma::uword m = std::min(n, arma::uword(std::ceil(maxLen/L.h))+1);
  L.nUse = m;
  L.gUse.set_size(m+1);
  L.gUse.head(m) = L.g.head(m);
  L.gUse(m) = arma::accu(L.g.tail(n+1-m));
  L.JUse.set_size(m+1, m+1);
  L.JUse.submat(0, 0, m-1, m-1) = L.J.submat(0, 0, m-1, m-1);
  arma::vec side = arma::sum(L.J.submat(0, m, m-1, n), 1);
  L.JUse.submat(0, m, m-1, m) = side;
  L.JUse.submat(m, 0, m, m-1) = side.t();
  L.JUse(m,m) = arma::accu(L.J.submat(m, m, n, n));
  return L;
}

// phi(D) = E[product over chiasmata of y | first chiasma at D], from y on the
// first bins, one column per exchange point. Beyond them y is 1, and so is
// phi, in the last row.
arma::mat armPhi(const Lattice& L, const arma::mat& Y){
  arma::uword n = Y.n_rows, nE = Y.n_cols;
  arma::mat out(n+1, nE, arma::fill::ones);
  arma::vec cum = arma::cumsum(L.pf);
  for(arma::uword c=0; c<nE; ++c){
    arma::uword last = 0;
    bool any = false;
    for(arma::uword i=n; i>0; --i){
      if(Y(i-1,c)!=1.0){
        last = i-1;
        any = true;
        break;
      }
    }
    if(!any) continue;
    // YV(i) for rows at or after last stays Y(last) for last, 1 beyond
    arma::vec YV(n, arma::fill::ones);
    YV(last) = Y(last,c);
    for(arma::uword i=last; i>0; --i){
      arma::uword row = i-1;
      arma::uword kmax = last-row;
      double sum = 0.0;
      for(arma::uword k=1; k<=kmax; ++k) sum += L.pf(k-1)*YV(row+k);
      double V = sum+(1.0-cum(kmax-1));
      YV(row) = Y(row,c)*V;
    }
    out.col(c).head(n) = YV;
  }
  return out;
}

// One arm's factors of a monomial as phi on the lattice, one column per
// exchange point, with the arm's type 2 chiasmata folded into each column
arma::mat armTerm(const Lattice& L, const std::vector<Factor>& f,
                  const arma::vec& e){
  arma::uword nE = e.n_elem;
  arma::mat Y(L.nUse, nE, arma::fill::ones);
  arma::rowvec typeTwo(nE, arma::fill::ones);
  for(const Factor& fc : f){
    for(arma::uword c=0; c<nE; ++c){
      double lo = fc.loE ? e(c) : fc.lo, hi = fc.hiE ? e(c) : fc.hi;
      double dlo, dhi;
      if(fc.arm<2){
        dlo = e(c)-hi;
        dhi = e(c)-lo;
      }else{
        dlo = lo-e(c);
        dhi = hi-e(c);
      }
      // A chiasma lies anywhere in its bin, so a bin the interval only
      // partly covers contributes lambda with the probability that it is
      // inside. Testing the bin center instead rounds every interval's ends
      // the same way at every exchange point when the loci and the exchange
      // points fall on the lattice, and the error then does not average out.
      if(!(dhi>dlo)) continue;
      double first = std::max(std::floor(dlo/L.h), 0.0);
      double end = std::min(std::ceil(dhi/L.h), double(L.nUse));
      for(arma::uword i=arma::uword(first); double(i)<end; ++i){
        double binLo = i*L.h, binHi = binLo+L.h;
        double cover = (std::min(dhi, binHi)-std::max(dlo, binLo))/L.h;
        if(cover<=0.0) continue;
        if(cover>1.0) cover = 1.0;
        Y(i,c) *= 1.0-cover+cover*fc.lam;
      }
      typeTwo(c) *= std::exp(-2.0*L.p*(1.0-fc.lam)*(dhi-dlo));
    }
  }
  arma::mat phi = armPhi(L, Y);
  phi.each_row() %= typeTwo;
  return phi;
}

typedef std::map<std::vector<Factor>, double> Monomials;

// The sum of the monomials' expectations, times their coefficients, at each
// exchange point. A monomial is a product of one factor for each arm it
// involves, and the arms' first chiasmata are dependent, so its expectation
// is g'phi for one arm and phi_a'J phi_b for two. The
// same arm factor turns up in many monomials, so each is worked out once,
// and the two-arm terms are summed by their second arm before J is applied.
arma::rowvec expectPoly(const Lattice& L, const Monomials& mons,
                        const arma::vec& e){
  arma::uword nE = e.n_elem;
  arma::rowvec res(nE, arma::fill::zeros);
  std::map<std::vector<Factor>, std::size_t> index;
  std::vector<arma::mat> phis;
  auto getPhi = [&](const std::vector<Factor>& f){
    auto it = index.find(f);
    if(it!=index.end()) return it->second;
    phis.push_back(armTerm(L, f, e));
    index[f] = phis.size()-1;
    return phis.size()-1;
  };
  arma::mat one;
  std::map<std::size_t, arma::mat> byB;
  for(const auto& mn : mons){
    double coef = mn.second;
    if(std::abs(coef)<1.0e-15) continue;
    const std::vector<Factor>& f = mn.first;
    if(f.empty()){
      res += coef;
      continue;
    }
    // The factors are sorted by arm, so each arm's are together
    std::vector<std::size_t> ids;
    for(std::size_t k=0; k<f.size(); ){
      std::size_t k2 = k;
      while(k2<f.size() && f[k2].arm==f[k].arm) ++k2;
      std::vector<Factor> armF(f.begin()+k, f.begin()+k2);
      ids.push_back(getPhi(armF));
      k = k2;
    }
    if(ids.size()==1){
      if(one.n_elem==0) one.zeros(L.nUse+1, nE);
      one += coef*phis[ids[0]];
    }else if(ids.size()==2){
      auto it = byB.find(ids[1]);
      if(it==byB.end()){
        it = byB.emplace(ids[1], arma::mat(L.nUse+1, nE,
                                            arma::fill::zeros)).first;
      }
      it->second += coef*phis[ids[0]];
    }else{
      // A change to the model in symbolicQ that makes terms of three or four
      // arms needs their expectations, through the chain, here
      Rcpp::stop("internal error: a quadrivalent term involves more than "
                 "two arms");
    }
  }
  if(one.n_elem!=0) res += L.gUse.t()*one;
  for(const auto& b : byB){
    res += arma::sum(b.second%(L.JUse*phis[b.first]), 0);
  }
  return res;
}

// The monomials of symbolicQ, worked out once for each order of the loci,
// the centromere and the exchange point, ties included, on stand-in
// positions given by their ranks, and then given the real positions.
// symbolicQ uses positions only to compare them and as the ends of
// intervals, so this gives what calling it with the real positions would, and
// there are only a few dozen orders. Substituting increasing positions for
// increasing ranks also keeps each monomial's factors in order.
class SymbolicCache{
  std::map<std::array<int, 4>, Monomials> byOrder;
public:
  Monomials get(double t1, double t2, double cc, double e){
    const double pts[4] = {t1, t2, cc, e};
    std::vector<double> vals(pts, pts+4);
    std::sort(vals.begin(), vals.end());
    vals.erase(std::unique(vals.begin(), vals.end()), vals.end());
    std::array<int, 4> rank;
    for(int k=0; k<4; ++k){
      rank[k] = int(std::lower_bound(vals.begin(), vals.end(), pts[k])-
                    vals.begin());
    }
    auto it = byOrder.find(rank);
    if(it==byOrder.end()){
      it = byOrder.emplace(rank, symbolicQ(rank[0], rank[1], rank[2],
                                           rank[3])).first;
    }
    Monomials out;
    for(const auto& mn : it->second){
      std::vector<Factor> f = mn.first;
      for(Factor& fc : f){
        fc.lo = vals[std::size_t(fc.lo)];
        fc.hi = vals[std::size_t(fc.hi)];
      }
      out.emplace_hint(out.end(), std::move(f), mn.second);
    }
    return out;
  }
};

// Q(t1, t2) averaged over the exchange point
double quadQ(const Lattice& L, double t1, double t2, double genLen,
             double cc, SymbolicCache& sym){
  arma::uword nE = std::max(arma::uword(std::ceil(genLen/L.h)),
                            arma::uword(100));
  double total = 0.0;
  for(int side=0; side<2; ++side){
    // The centromere has to lie before e, so e before it is reflected
    std::vector<double> ee;
    double a1 = t1, a2 = t2, c0 = cc;
    if(side==1){
      a1 = genLen-t1;
      a2 = genLen-t2;
      c0 = genLen-cc;
    }
    for(arma::uword i=0; i<nE; ++i){
      double e = (i+0.5)*genLen/nE;
      if(side==0 && e>=cc) ee.push_back(e);
      if(side==1 && e<cc) ee.push_back(genLen-e);
    }
    if(ee.empty()) continue;
    // Group exchange points by their order among the loci, and build each
    // group's terms from one inside the group, never one tied with a locus
    std::map<int, std::vector<double> > groups;
    for(double e : ee) groups[(e>a1)+2*(e>a2)].push_back(e);
    for(const auto& gr : groups){
      const std::vector<double>& es = gr.second;
      double eRep = (*std::min_element(es.begin(), es.end())+
                     *std::max_element(es.begin(), es.end()))/2.0;
      total += arma::accu(expectPoly(L, sym.get(a1, a2, c0, eRep),
                                     arma::vec(es)));
    }
  }
  return total/double(nE);
}

// Q from two lattices, one with bins half the width of the other's. The
// lattice's error is close to proportional to the bin width, so
// 2 Q(h/2) - Q(h) removes most of it, and two coarse lattices then do better
// than one fine one in a small part of the time, which grows with the cube of
// the number of bins.
struct QuadCalc{
  Lattice coarse, fine;
  mutable SymbolicCache sym;
  QuadCalc(double v, double p, double maxLen, double binsPerGap):
    coarse(makeLattice(v, p, maxLen, binsPerGap)),
    fine(makeLattice(v, p, maxLen, 2.0*binsPerGap)){}
  double operator()(double t1, double t2, double genLen, double cc) const{
    double qc = quadQ(coarse, t1, t2, genLen, cc, sym);
    return 2.0*quadQ(fine, t1, t2, genLen, cc, sym)-qc;
  }
};

void checkQuadSettings(double v, double p, double binsPerGap){
  if(!(v>0.0) || !std::isfinite(v) || !(p>=0.0 && p<=1.0)){
    Rcpp::stop("v must be positive and p in [0, 1]");
  }
  if(!(binsPerGap>=1.0) || !std::isfinite(binsPerGap)){
    Rcpp::stop("binsPerGap must be at least one");
  }
}

void checkChromosome(double genLen, double centromere){
  if(!(genLen>0.0) || !std::isfinite(genLen)){
    Rcpp::stop("genLen must be positive and finite");
  }
  if(!(centromere>=0.0 && centromere<=genLen)){
    Rcpp::stop("centromere must lie on the chromosome");
  }
}

void checkPosition(double t, double genLen){
  if(!(t>=0.0 && t<=genLen)){
    Rcpp::stop("positions must lie on the chromosome");
  }
}

} // namespace

// Q(t1, t2) for a quadrivalent, for pairs of positions on one chromosome:
// the expected number of ordered pairs of the gamete's two copies from the
// quadrivalent, one read at t1 and the other at t2, that come from the same
// parental homolog. Q(t, t) is 2 plus twice the probability of double
// reduction at t.
// t1, t2, positions in Morgans
// genLen, the chromosome's genetic length
// centromere, the centromere's position
// v, p, the crossover interference parameter and the proportion of type 2
//   chiasmata, as in SimParam
// binsPerGap, the coarser lattice's bins per mean gap between type 1
//   chiasmata, which sets the accuracy; tests change it
// [[Rcpp::export]]
arma::vec quadSameHomolog(const arma::vec& t1, const arma::vec& t2,
                          double genLen, double centromere, double v,
                          double p, double binsPerGap=16.0){
  if(t1.n_elem!=t2.n_elem){
    Rcpp::stop("t1 and t2 must have the same length");
  }
  checkChromosome(genLen, centromere);
  checkQuadSettings(v, p, binsPerGap);
  for(arma::uword i=0; i<t1.n_elem; ++i){
    checkPosition(t1(i), genLen);
    checkPosition(t2(i), genLen);
  }
  arma::vec output(t1.n_elem);
  if(t1.n_elem==0) return output;
  QuadCalc Q(v, p, genLen, binsPerGap);
  for(arma::uword i=0; i<t1.n_elem; ++i){
    output(i) = Q(t1(i), t2(i), genLen, centromere);
  }
  return output;
}

// What gca and sca need from one parent's quadrivalents, for loci and pairs
// of loci on any of the chromosomes. Returns a list of alpha, the
// probability of double reduction at each locus, and Q, as quadSameHomolog
// gives it, for each pair, whose two loci must be on the same chromosome.
// Alpha is interpolated linearly between nodes no more than gridStep apart,
// with nodes at the ends of each chromosome and at its centromere, where
// alpha has a kink, so a locus's value does not depend on which other loci
// are asked for. Q is calculated for each pair, because along the diagonal
// t1 = t2 it has a kink that a grid smooths over. One pair of lattices,
// long enough for the longest chromosome, serves all of them.
// lociChr, pairChr, chromosome of each locus and pair, counting from one
// lociPos, pos1, pos2, their positions in Morgans
// genLen, centromere, of each chromosome
// v, p, binsPerGap, as for quadSameHomolog
// gridStep, the largest gap between alpha's nodes, in Morgans
// [[Rcpp::export]]
Rcpp::List quadGameteTerms(const arma::uvec& lociChr, const arma::vec& lociPos,
                           const arma::uvec& pairChr, const arma::vec& pos1,
                           const arma::vec& pos2, const arma::vec& genLen,
                           const arma::vec& centromere, double v, double p,
                           double gridStep=0.025, double binsPerGap=16.0){
  arma::uword nChr = genLen.n_elem;
  if(centromere.n_elem!=nChr){
    Rcpp::stop("genLen and centromere must have the same length");
  }
  if(lociChr.n_elem!=lociPos.n_elem || pairChr.n_elem!=pos1.n_elem ||
     pairChr.n_elem!=pos2.n_elem){
    Rcpp::stop("each locus and pair needs a chromosome and positions");
  }
  checkQuadSettings(v, p, binsPerGap);
  if(!(gridStep>0.0) || !std::isfinite(gridStep)){
    Rcpp::stop("gridStep must be positive");
  }
  std::vector<bool> used(nChr, false);
  for(arma::uword i=0; i<lociChr.n_elem; ++i){
    if(lociChr(i)<1 || lociChr(i)>nChr){
      Rcpp::stop("chromosome out of range");
    }
    used[lociChr(i)-1] = true;
  }
  for(arma::uword i=0; i<pairChr.n_elem; ++i){
    if(pairChr(i)<1 || pairChr(i)>nChr){
      Rcpp::stop("chromosome out of range");
    }
    used[pairChr(i)-1] = true;
  }
  double maxLen = 0.0;
  for(arma::uword c=0; c<nChr; ++c){
    if(!used[c]) continue;
    checkChromosome(genLen(c), centromere(c));
    maxLen = std::max(maxLen, genLen(c));
  }
  for(arma::uword i=0; i<lociChr.n_elem; ++i){
    checkPosition(lociPos(i), genLen(lociChr(i)-1));
  }
  for(arma::uword i=0; i<pairChr.n_elem; ++i){
    checkPosition(pos1(i), genLen(pairChr(i)-1));
    checkPosition(pos2(i), genLen(pairChr(i)-1));
  }
  arma::vec alpha(lociChr.n_elem), Qpair(pairChr.n_elem);
  if(lociChr.n_elem==0 && pairChr.n_elem==0){
    return Rcpp::List::create(Rcpp::Named("alpha")=alpha,
                              Rcpp::Named("Q")=Qpair);
  }
  QuadCalc Q(v, p, maxLen, binsPerGap);

  // Alpha's nodes, one chromosome at a time
  for(arma::uword c=0; c<nChr; ++c){
    std::vector<arma::uword> loci;
    for(arma::uword i=0; i<lociChr.n_elem; ++i){
      if(lociChr(i)==c+1) loci.push_back(i);
    }
    if(loci.empty()) continue;
    double L = genLen(c), cc = centromere(c);
    std::vector<double> nodes;
    auto addSegment = [&](double lo, double hi){
      if(!(hi>lo)) return;
      double k = std::ceil((hi-lo)/gridStep);
      for(double j=0.0; j<k; j+=1.0) nodes.push_back(lo+(hi-lo)*j/k);
    };
    addSegment(0.0, cc);
    addSegment(cc, L);
    nodes.push_back(L);
    std::vector<double> val(nodes.size());
    for(std::size_t j=0; j<nodes.size(); ++j){
      val[j] = (Q(nodes[j], nodes[j], L, cc)-2.0)/2.0;
    }
    for(arma::uword i : loci){
      double t = lociPos(i);
      std::size_t j = std::upper_bound(nodes.begin(), nodes.end(), t)-
        nodes.begin();
      if(j==0) j = 1;
      if(j>=nodes.size()) j = nodes.size()-1;
      double w = (t-nodes[j-1])/(nodes[j]-nodes[j-1]);
      alpha(i) = (1.0-w)*val[j-1]+w*val[j];
    }
  }
  for(arma::uword i=0; i<pairChr.n_elem; ++i){
    arma::uword c = pairChr(i)-1;
    Qpair(i) = Q(pos1(i), pos2(i), genLen(c), centromere(c));
  }
  return Rcpp::List::create(Rcpp::Named("alpha")=alpha,
                            Rcpp::Named("Q")=Qpair);
}
