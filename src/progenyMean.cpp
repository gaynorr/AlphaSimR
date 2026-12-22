#include "alphasimr.h"
#include "packedGv.h"

// Expected genetic values of the progeny of parents crossed to a population
// of mates. Every parent is taken to be crossed equally often to every mate.
//
// A gamete of a parent with ploidy P has h=P/2 haplotypes, one from each
// bivalent. The parent's haplotypes pair at random, separately for each
// chromosome. Let g and m be the dosages of the gametes of the parent and the
// mate, which are independent given the two. A trait's additive and
// imprinting values are linear in g and m, so only their means matter.
// Dominance also needs the mean of g^2 and epistasis the mean of g1*g2 for
// the two loci of a pair:
//   E(g)     = x/2
//   E(g^2)   = x/2 + x*(x-1)*h*(h-1)/(P*(P-1))
//   E(g1*g2) = h*((1-r)*s/P + r*c) + h*(h-1)*c,  c = (x1*x2-s)/(P*(P-1))
// where x is the parent's dosage, s the number of its haplotypes that carry
// the allele at both loci, and r the probability that the loci of a bivalent
// recombine. The first part of the last one is two alleles from the same
// bivalent, which come from the same haplotype unless the loci recombine, and
// the second part is alleles from different bivalents. E(g1*g2) is thus
// linear in s and x1*x2, and holds for loci on different chromosomes with
// r=1/2. Linkage disequilibrium, phase and linkage enter through s and r.
//
// Quadrivalents can pass on two copies of the same haplotype segment, which
// raises E(g^2) and changes E(g1*g2), though not E(g). Both moments are set
// by Q, the expected number of ordered pairs of the gamete's haplotypes, one
// read at each locus, that come from the same parental haplotype:
//   E(g1*g2) = Q*s/P + (h^2-Q)*c
// which with only bivalents is Q = h*(1-r), giving the formula above, and
// for one locus is Q = h + 2*D, D the expected number of pairs of the
// gamete's haplotypes that double reduction makes copies of the same one.
// The caller passes D for each locus and, for each epistatic pair, the
// amount by which quadrivalents change Q, both worked out in quadrivalent.cpp.
// Empty vectors mean only bivalents, and then the arithmetic is unchanged.

namespace {

// Mean of the square of the dosage of a gamete, with D expected pairs of its
// haplotypes from double reduction
double meanGameteSq(double x, double dP, double D=0.0){
  double h = dP/2.0;
  double out = x/2.0+x*(x-1.0)*h*(h-1.0)/(dP*(dP-1.0));
  if(D!=0.0){
    out += 2.0*D*(x/dP-x*(x-1.0)/(dP*(dP-1.0)));
  }
  return out;
}

// Coefficients of s and x1*x2 in E(g1*g2), dQ the change in Q from
// quadrivalents, or empty for none
struct PairCoef{
  arma::vec joint, prod;
  PairCoef(const arma::vec& r, double dP, const arma::vec& dQ){
    double h = dP/2.0;
    prod = (h*r+h*(h-1.0))/(dP*(dP-1.0));
    joint = h*(1.0-r)/dP-prod;
    if(dQ.n_elem>0){
      prod -= dQ/(dP*(dP-1.0));
      joint += dQ/dP+dQ/(dP*(dP-1.0));
    }
  }
};

// Calls f(j, i, x1, x2, s) for individuals indStart to indEnd and every pair
// of loci, in the order of the pairs for each individual
template<class F>
void forPairs(const PackedGeno& g, const LociPos& pos, const arma::uvec& loc1,
              const arma::uvec& loc2, arma::uword indStart,
              arma::uword indEnd, const F& f){
  const arma::uword kTile = 32;
  for(arma::uword t0=indStart; t0<indEnd; t0+=kTile){
    arma::uword t1 = std::min(t0+kTile, indEnd);
    for(arma::uword i=0; i<loc1.n_elem; ++i){
      arma::uword l1 = loc1(i), l2 = loc2(i);
      arma::uword hs1 = pos.hapStride(l1), hs2 = pos.hapStride(l2);
      arma::uword bit1 = pos.bit(l1), bit2 = pos.bit(l2);
      for(arma::uword j=t0; j<t1; ++j){
        const unsigned char* p1 = pos.base[l1]+pos.indStride(l1)*j;
        const unsigned char* p2 = pos.base[l2]+pos.indStride(l2)*j;
        unsigned int x1 = 0, x2 = 0, s = 0;
        for(arma::uword h=0; h<g.ploidy; ++h){
          unsigned int a = (p1[hs1*h]>>bit1) & 1u;
          unsigned int b = (p2[hs2*h]>>bit2) & 1u;
          x1 += a;
          x2 += b;
          s += a & b;
        }
        f(j, i, x1, x2, s);
      }
    }
  }
}

// The effects of one trait as progenyMean and crossMean use them, checked
// against the loci found in the two populations and against what is known
// about the meiosis of their parents
struct ProgenyEffects{
  arma::vec a, d, im, e;
  arma::uvec loc1, loc2;
  double intercept;
  bool hasE;
  arma::uword nLoci;
  ProgenyEffects(const Rcpp::S4& trait, const PackedGeno& g1,
                 const LociPos& pos1, const PackedGeno& g2,
                 const LociPos& pos2, const arma::vec& rec1,
                 const arma::vec& rec2, const arma::vec& dr1,
                 const arma::vec& dr2, const arma::vec& dq1,
                 const arma::vec& dq2){
    a = Rcpp::as<arma::vec>(trait.slot("addEff"));
    nLoci = a.n_elem;
    if(pos1.base.size()!=nLoci || pos2.base.size()!=nLoci){
      Rcpp::stop("number of loci does not match the number of effects");
    }
    if(g1.ploidy%2!=0 || g2.ploidy%2!=0 || g1.ploidy==0 || g2.ploidy==0){
      Rcpp::stop("parents need an even ploidy level");
    }
    if(g1.nInd==0 || g2.nInd==0){
      Rcpp::stop("there must be at least one parent and one mate");
    }
    d.zeros(nLoci);
    im.zeros(nLoci);
    if(hasEffect(trait, "domEff")){
      d = Rcpp::as<arma::vec>(trait.slot("domEff"));
    }
    if(hasEffect(trait, "impEff")){
      if(g1.ploidy!=g2.ploidy){
        Rcpp::stop("traits with imprinting need parents with the same ploidy level");
      }
      im = Rcpp::as<arma::vec>(trait.slot("impEff"));
    }
    if(d.n_elem!=nLoci || im.n_elem!=nLoci){
      Rcpp::stop("number of loci does not match the number of effects");
    }
    if((dr1.n_elem!=0 && dr1.n_elem!=nLoci) ||
       (dr2.n_elem!=0 && dr2.n_elem!=nLoci)){
      Rcpp::stop("double reduction does not match the number of loci");
    }
    hasE = hasEffect(trait, "epiEff");
    if(hasE){
      arma::mat E = Rcpp::as<arma::mat>(trait.slot("epiEff"));
      if(E.n_cols!=3 || E.n_rows!=rec1.n_elem || E.n_rows!=rec2.n_elem){
        Rcpp::stop("epiEff does not match the recombination probabilities");
      }
      loc1.set_size(E.n_rows);
      loc2.set_size(E.n_rows);
      for(arma::uword i=0; i<E.n_rows; ++i){
        if(!(E(i,0)>=1 && E(i,0)<=nLoci && E(i,1)>=1 && E(i,1)<=nLoci)){
          Rcpp::stop("epiEff refers to a locus the trait does not have");
        }
        loc1(i) = arma::uword(E(i,0))-1; // R to C++
        loc2(i) = arma::uword(E(i,1))-1;
      }
      e = E.col(2);
    }
    if((dq1.n_elem!=0 && dq1.n_elem!=e.n_elem) ||
       (dq2.n_elem!=0 && dq2.n_elem!=e.n_elem)){
      Rcpp::stop("quadrivalent pair terms do not match the epistatic pairs");
    }
    intercept = trait.slot("intercept");
  }
};

} // namespace

// Expected genetic value of each parent's progeny for one trait.
// parents and mates are populations whose genotypes hold the trait's loci,
//   each with its own copy of the trait, because the loci of a population
//   stored by founder haplotype are numbered when they are decoded
// parentRec and mateRec, for each epistatic pair of loci, the probability
//   that they recombine in the parents and in the mates
// parentDr and mateDr, for each locus, the expected number of pairs of a
//   gamete's haplotypes that double reduction makes copies of the same one,
//   or empty for only bivalents
// parentDq and mateDq, for each epistatic pair, the change in Q from
//   quadrivalents, or empty for only bivalents
// isMother, are the parents the mothers of the progeny
// [[Rcpp::export]]
arma::vec progenyMean(const Rcpp::S4& trait, const Rcpp::S4& parents,
                      const Rcpp::S4& mateTrait, const Rcpp::S4& mates,
                      const arma::vec& parentRec, const arma::vec& mateRec,
                      const arma::vec& parentDr, const arma::vec& mateDr,
                      const arma::vec& parentDq, const arma::vec& mateDq,
                      bool isMother, int nThreads){
  PackedGeno gP(parents), gM(mates);
  LociPos posP = findLoci(gP, Rcpp::as<arma::Col<int> >(trait.slot("lociPerChr")),
                          Rcpp::as<arma::uvec>(trait.slot("lociLoc")));
  LociPos posM = findLoci(gM, Rcpp::as<arma::Col<int> >(mateTrait.slot("lociPerChr")),
                          Rcpp::as<arma::uvec>(mateTrait.slot("lociLoc")));
  ProgenyEffects eff(trait, gP, posP, gM, posM, parentRec, mateRec,
                     parentDr, mateDr, parentDq, mateDq);
  const arma::vec& a = eff.a;
  const arma::vec& d = eff.d;
  const arma::vec& im = eff.im;
  const arma::vec& e = eff.e;
  const arma::uvec& loc1 = eff.loc1;
  const arma::uvec& loc2 = eff.loc2;
  arma::uword nLoci = eff.nLoci;
  bool hasE = eff.hasE;
  double pP = double(gP.ploidy), pM = double(gM.ploidy);
  double dP = (pP+pM)/2.0; // Ploidy of the progeny
  double sc = 2.0/dP;

  // Means over the mates of their gametes' dosage and its square
  arma::Mat<arma::uword> counts = countGenotypes(gM, posM, nThreads);
  arma::vec m(nLoci, arma::fill::zeros), mSq(nLoci, arma::fill::zeros);
  for(arma::uword l=0; l<nLoci; ++l){
    for(arma::uword x=0; x<counts.n_rows; ++x){
      double f = double(counts(x,l))/double(gM.nInd);
      m(l) += f*double(x)/2.0;
      mSq(l) += f*meanGameteSq(double(x), pM,
                               mateDr.n_elem ? mateDr(l) : 0.0);
    }
  }

  // What each locus adds for each dosage of the parent, and a constant
  double imSign = isMother ? 1.0 : -1.0;
  arma::uword nGeno = gP.ploidy+1;
  arma::mat tab(nGeno, nLoci);
  double constant = eff.intercept;
  for(arma::uword l=0; l<nLoci; ++l){
    for(arma::uword k=0; k<nGeno; ++k){
      double x = double(k), g = x/2.0;
      double ySq = meanGameteSq(x, pP, parentDr.n_elem ? parentDr(l) : 0.0)+
        2.0*g*m(l)+mSq(l);
      tab(k,l) = a(l)*(sc*(g+m(l))-1.0)+
        d(l)*sc*sc*(dP*(g+m(l))-ySq)+
        imSign*im(l)*sc*(m(l)-g);
    }
  }
  arma::vec wJoint, wProd;
  if(hasE){
    // The mean of m1*m2 over the mates, from integer sums, which are the
    // same whichever thread adds them
    arma::uword nPair = e.n_elem;
    arma::uword nBlocks = countBlocks(gM.nInd);
    arma::Mat<arma::uword> sumJoint(nPair, nBlocks, arma::fill::zeros);
    arma::Mat<arma::uword> sumProd(nPair, nBlocks, arma::fill::zeros);
    int nt = std::max(1, std::min(nThreads, int(nBlocks)));
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nt)
#endif
    for(arma::uword block=0; block<nBlocks; ++block){
      arma::uword* sj = sumJoint.colptr(block);
      arma::uword* sp = sumProd.colptr(block);
      forPairs(gM, posM, loc1, loc2, blockStart(gM.nInd, nBlocks, block),
               blockStart(gM.nInd, nBlocks, block+1),
               [&](arma::uword, arma::uword i, unsigned int x1,
                   unsigned int x2, unsigned int s){
                 sj[i] += s;
                 sp[i] += x1*x2;
               });
    }
    PairCoef coefM(mateRec, pM, mateDq), coefP(parentRec, pP, parentDq);
    for(arma::uword i=0; i<nPair; ++i){
      arma::uword l1 = loc1(i), l2 = loc2(i);
      double mm = (coefM.joint(i)*double(arma::accu(sumJoint.row(i)))+
                   coefM.prod(i)*double(arma::accu(sumProd.row(i))))/
                     double(gM.nInd);
      // The parts of the pair's value that are linear in one parental dosage
      for(arma::uword k=0; k<nGeno; ++k){
        double g = double(k)/2.0;
        tab(k,l1) += e(i)*(sc*sc*g*m(l2)-sc*g);
        tab(k,l2) += e(i)*(sc*sc*g*m(l1)-sc*g);
      }
      constant += e(i)*(sc*sc*mm-sc*(m(l1)+m(l2))+1.0);
    }
    wJoint = sc*sc*(e%coefP.joint);
    wProd = sc*sc*(e%coefP.prod);
  }

  // Individuals are split into blocks that own their part of the output, and
  // each sums its loci and pairs in order
  arma::vec output(gP.nInd);
  output.fill(constant);
  arma::uword nBlocks = countBlocks(gP.nInd);
  nThreads = std::max(1, std::min(nThreads, int(nBlocks)));
  DosageTiles tiles(gP, posP);
  const arma::uword kTile = 32;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nThreads)
#endif
  for(arma::uword block=0; block<nBlocks; ++block){
    arma::uword indStart = blockStart(gP.nInd, nBlocks, block);
    arma::uword indEnd = blockStart(gP.nInd, nBlocks, block+1);
    std::vector<unsigned char> buf(nLoci*kTile);
    for(arma::uword t0=indStart; t0<indEnd; t0+=kTile){
      arma::uword nj = std::min(t0+kTile, indEnd)-t0;
      tiles.decode(t0, nj, kTile, buf.data());
      double* out = output.memptr()+t0;
      for(arma::uword l=0; l<nLoci; ++l){
        const double* eff = tab.colptr(l);
        const unsigned char* b = &buf[l*kTile];
        for(arma::uword j=0; j<nj; ++j){
          out[j] += eff[b[j]];
        }
      }
    }
    if(hasE){
      double* out = output.memptr();
      forPairs(gP, posP, loc1, loc2, indStart, indEnd,
               [&](arma::uword j, arma::uword i, unsigned int x1,
                   unsigned int x2, unsigned int s){
                 out[j] += wJoint(i)*double(s)+wProd(i)*double(x1*x2);
               });
    }
  }
  return output;
}

// Expected genetic value of the progeny of each of a set of crosses for one
// trait, the same as progenyMean gives a mother with that father as her only
// mate. It needs only the crosses asked for, where progenyMean needs every
// combination, and it gives the value of selfing an individual when it is
// both the mother and the father.
// females and males, with their copies of the trait, are populations whose
//   genotypes hold the trait's loci, as for progenyMean
// female and male, the C++ indices of the mother and the father of each
//   cross, which the caller has checked
// femaleRec to maleDq, what progenyMean takes for the parents and the mates,
//   here for the mothers and the fathers
// [[Rcpp::export]]
arma::vec crossMean(const Rcpp::S4& femaleTrait, const Rcpp::S4& females,
                    const Rcpp::S4& maleTrait, const Rcpp::S4& males,
                    const arma::uvec& female, const arma::uvec& male,
                    const arma::vec& femaleRec, const arma::vec& maleRec,
                    const arma::vec& femaleDr, const arma::vec& maleDr,
                    const arma::vec& femaleDq, const arma::vec& maleDq,
                    int nThreads){
  PackedGeno gF(females), gM(males);
  LociPos posF = findLoci(gF, Rcpp::as<arma::Col<int> >(femaleTrait.slot("lociPerChr")),
                          Rcpp::as<arma::uvec>(femaleTrait.slot("lociLoc")));
  LociPos posM = findLoci(gM, Rcpp::as<arma::Col<int> >(maleTrait.slot("lociPerChr")),
                          Rcpp::as<arma::uvec>(maleTrait.slot("lociLoc")));
  ProgenyEffects eff(femaleTrait, gF, posF, gM, posM, femaleRec, maleRec,
                     femaleDr, maleDr, femaleDq, maleDq);
  if(female.n_elem!=male.n_elem){
    Rcpp::stop("female and male must have the same length");
  }
  if(female.n_elem>0 && (female.max()>=gF.nInd || male.max()>=gM.nInd)){
    Rcpp::stop("a cross refers to a parent that does not exist");
  }
  arma::uword nLoci = eff.nLoci;
  arma::uword nPair = eff.e.n_elem;
  double pF = double(gF.ploidy), pM = double(gM.ploidy);
  double dP = (pF+pM)/2.0; // Ploidy of the progeny
  double sc = 2.0/dP;
  PairCoef coefF(femaleRec, pF, femaleDq), coefM(maleRec, pM, maleDq);
  DosageTiles tilesF(gF, posF), tilesM(gM, posM);

  // Crosses are split into blocks that own their part of the output, and
  // each cross sums its loci and pairs in order, so the result does not
  // depend on the number of threads
  arma::uword nCross = female.n_elem;
  arma::vec output(nCross);
  arma::uword nBlocks = countBlocks(nCross);
  nThreads = std::max(1, std::min(nThreads, int(nBlocks)));
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nThreads)
#endif
  for(arma::uword block=0; block<nBlocks; ++block){
    std::vector<unsigned char> xF(nLoci), xM(nLoci);
    arma::vec ggF(nPair), ggM(nPair);
    for(arma::uword c=blockStart(nCross, nBlocks, block);
        c<blockStart(nCross, nBlocks, block+1); ++c){
      arma::uword jF = female(c), jM = male(c);
      tilesF.decode(jF, 1, 1, xF.data());
      tilesM.decode(jM, 1, 1, xM.data());
      double out = eff.intercept;
      for(arma::uword l=0; l<nLoci; ++l){
        double f = double(xF[l]), m = double(xM[l]);
        double g = f/2.0, h = m/2.0;
        double ySq = meanGameteSq(f, pF, femaleDr.n_elem ? femaleDr(l) : 0.0)+
          2.0*g*h+meanGameteSq(m, pM, maleDr.n_elem ? maleDr(l) : 0.0);
        out += eff.a(l)*(sc*(g+h)-1.0)+
          eff.d(l)*sc*sc*(dP*(g+h)-ySq)+
          eff.im(l)*sc*(h-g);
      }
      if(eff.hasE){
        // E(g1*g2) of each parent's gamete for every epistatic pair
        forPairs(gF, posF, eff.loc1, eff.loc2, jF, jF+1,
                 [&](arma::uword, arma::uword i, unsigned int x1,
                     unsigned int x2, unsigned int s){
                   ggF(i) = coefF.joint(i)*double(s)+coefF.prod(i)*double(x1*x2);
                 });
        forPairs(gM, posM, eff.loc1, eff.loc2, jM, jM+1,
                 [&](arma::uword, arma::uword i, unsigned int x1,
                     unsigned int x2, unsigned int s){
                   ggM(i) = coefM.joint(i)*double(s)+coefM.prod(i)*double(x1*x2);
                 });
        for(arma::uword i=0; i<nPair; ++i){
          arma::uword l1 = eff.loc1(i), l2 = eff.loc2(i);
          double g1 = double(xF[l1])/2.0, g2 = double(xF[l2])/2.0;
          double h1 = double(xM[l1])/2.0, h2 = double(xM[l2])/2.0;
          out += eff.e(i)*(sc*sc*(ggF(i)+g1*h2+g2*h1+ggM(i))-
            sc*(g1+g2+h1+h2)+1.0);
        }
      }
      output(c) = out;
    }
  }
  return output;
}
