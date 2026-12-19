// The conjugate gradient route of the RR-BLUP models: RRBLUP, RRBLUP_D,
// RRBLUP_GCA and RRBLUP_SCA with direct FALSE.
//
// Each model has one or more random terms, each a matrix of marker codes with
// its own variance, or for several traits its own covariance matrix among the
// traits:
//
//   RRBLUP      additive dosage
//   RRBLUP_D    additive dosage and dominance
//   RRBLUP_GCA  maternal and paternal haplotype dosage
//   RRBLUP_SCA  maternal and paternal haplotype dosage and dominance
//
// Every term has its own variance ratio, and two or three covariance matrices
// cannot be diagonalized together with Ve, so the traits cannot be separated
// by a canonical transformation as one term's could. The model is therefore
// solved as one system over the effects of every term and trait, by
// preconditioned conjugate gradient, iterating on the genotypes rather than
// on a stored coefficient matrix (Stranden and Lidauer, 1999,
// doi:10.3168/jds.S0022-0302(99)75535-9). RRBLUP is the case of one term.
//
// The system is written in whitened effects. The responses are multiplied by
// Le^-T, for Ve = Le*Le', which leaves errors with identity covariance, and
// each term's covariance on that scale, Le^-1*Vu_k*Le^-T, is written as
// F_k*F_k' over its non-negative eigenvalues. With U_k = A_k*F_k'*Le' the
// effects A_k are independent with unit variance, and the coefficient matrix
// is the identity plus F'*W'*S*W*F, which is positive definite whatever Vu_k
// is. A term or direction with no variance has no columns in F_k and drops
// out, with no special case, and a single trait is one column.
//
// The genotypes are read from a copy packed to one bit per allele, see
// packChipPlanes in MME.cpp, and every term is read from it through
// lookup tables over four markers at a time. A dominance code, x*(P-x)
// scaled, counts the unordered pairs of haplotypes carrying different
// alleles, so it is a sum over pairs of haplotypes of the exclusive or of
// their bits, and is looked up the same way as an allele count.
//
// The preconditioner scales each whitened direction of each term, and
// deflates the largest eigenvalues that the relationships between
// individuals give the equations; see directionScale and mkDeflation.

#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstring>
#include <utility>

#include "mme.h"
#include "mmeChol.h"
#include "rng.h"

// Defined in mmeMultiKernel.cpp
Rcpp::List solvePartialMV(const arma::mat& Y, const arma::mat& X,
                          const arma::mat& M, const arma::mat* K,
                          int maxIter, double tol, const arma::mat* VuStart,
                          const arma::mat* VeStart, const char* name);

// Defined in MME.cpp
arma::uvec deflationSubset(arma::uword nInd, arma::uword nSub);
arma::rowvec fittedIntercept(const arma::mat& beta, const arma::uvec& x,
                             const arma::mat& Y);
void applyDeflation(arma::vec& v, const arma::mat& W, const arma::vec& shrink,
                    int nThreads);
void applyDeflationMulti(arma::mat& V, const arma::mat& W, const arma::mat& S,
                         int nThreads);

namespace {

enum class TermKind { additive, maternal, paternal, dominance };

// How a random term is read from the packed genotypes. An additive term sums
// the alleles on haplotypes [hapStart,hapEnd), and its code is
// scale*count-constant. A dominance term counts the pairs of haplotypes with
// different alleles, and its code is scale*count.
struct FastTerm{
  TermKind kind;
  arma::uword hapStart;
  arma::uword hapEnd;
  double scale;
  double constant;
};

// The codes match genoToGenoA and genoToGenoD, which the direct form of the
// models uses: (x-P/2)*(2/P) for a dosage x at ploidy P, the same with P/2
// for the dosage of either parent's haplotypes, and x*(P-x)*(2/P)^2 for
// dominance
FastTerm makeTerm(TermKind kind, arma::uword ploidy){
  FastTerm t;
  t.kind = kind;
  double dP = double(ploidy);
  arma::uword half = ploidy/2;
  switch(kind){
  case TermKind::additive:
    t.hapStart = 0;
    t.hapEnd = ploidy;
    t.scale = 2.0/dP;
    t.constant = 1.0;
    break;
  case TermKind::maternal:
    t.hapStart = 0;
    t.hapEnd = half;
    t.scale = 2.0/double(half);
    t.constant = 1.0;
    break;
  case TermKind::paternal:
    t.hapStart = half;
    t.hapEnd = ploidy;
    t.scale = 2.0/double(half);
    t.constant = 1.0;
    break;
  case TermKind::dominance:
    t.hapStart = 0;
    t.hapEnd = ploidy;
    t.scale = (2.0/dP)*(2.0/dP);
    t.constant = 0.0;
    break;
  }
  return t;
}

// The alleles of individual i at marker j, one per haplotype
inline void readBits(const arma::Mat<unsigned char>& planes,
                     arma::uword ploidy, arma::uword i, arma::uword j,
                     unsigned int* b){
  const unsigned char* col = planes.colptr(j/8);
  unsigned int s = (unsigned int) (j%8);
  for(arma::uword h=0; h<ploidy; ++h){
    b[h] = ((unsigned int) col[i*ploidy+h]>>s) & 1u;
  }
}

// A term's code for one individual at one marker, from its alleles
inline double termValue(const FastTerm& t, const unsigned int* b,
                        arma::uword ploidy){
  if(t.kind==TermKind::dominance){
    unsigned int x = 0;
    for(arma::uword h=0; h<ploidy; ++h){
      x += b[h];
    }
    // The number of unordered pairs of haplotypes with different alleles
    return t.scale*double(x*((unsigned int) ploidy-x));
  }
  unsigned int x = 0;
  for(arma::uword h=t.hapStart; h<t.hapEnd; ++h){
    x += b[h];
  }
  return t.scale*double(x)-t.constant;
}

// Builds the lookup tables of one term for the products below, for every
// column of the packed genotypes and every trait. Entry
// q of the low half byte's table starts at q*nT and of the high one's at
// (16+q)*nT, from tab.
void buildTables(double* tabBase, arma::uword tabStride,
                 const arma::mat& Ut, double scale, arma::uword nCol){
  arma::uword nT = Ut.n_rows;
  arma::uword nLoci = Ut.n_cols;
  std::vector<double> v(8*nT);
  for(arma::uword c=0; c<nCol; ++c){
    for(arma::uword b=0; b<8; ++b){
      arma::uword j = 8*c+b;
      for(arma::uword k=0; k<nT; ++k){
        v[b*nT+k] = (j<nLoci) ? scale*Ut(k,j) : 0.0;
      }
    }
    double* tab = tabBase+c*tabStride;
    for(arma::uword half=0; half<2; ++half){
      double* tb = tab+16*half*nT;
      const double* vb = v.data()+4*half*nT;
      for(arma::uword k=0; k<nT; ++k){
        tb[k] = 0.0;
      }
      for(unsigned int q=1; q<16; ++q){
        unsigned int low = q & (0u-q);
        unsigned int bit = (low==1u) ? 0 : ((low==2u) ? 1 : ((low==4u) ? 2 : 3));
        const double* prev = tb+(q & (q-1u))*nT;
        const double* add = vb+bit*nT;
        double* out = tb+q*nT;
        for(arma::uword k=0; k<nT; ++k){
          out[k] = prev[k]+add[k];
        }
      }
    }
  }
}

// A product with a single row reads one table of 256 entries for each byte,
// entry v holding the sum of entry v&15 of the low half byte's table and
// entry v>>4 of the high one's, which is the sum the half byte tables add,
// so the result is the same to the last bit. A lookup and an addition are
// saved for every byte. The tables of a column are then 2 KB for each term
// and stay in the first level cache; with several rows they grow with the
// rows, and 256 entries for every pass made fits 14 to 53 percent slower.
// The single row passes, the records' alone at the end of each solve and
// every pass of the augmented solve, are much of a fit, and on 20,000 or
// more records RRBLUP took 3 to 6 percent less time.
//
// The rows of the table workspace multTerms needs for nRow rows of nTerm
// terms
inline arma::uword tableRows(arma::uword nRow, arma::uword nTerm){
  return ((nRow==1) ? 256 : 32*nRow)*nTerm;
}

// Expands the half byte tables of a single row, which buildTables has put
// at the start of each term's 256 entries, into the table of 256 entries.
// Each column is expanded on its own, so the columns are split over blocks
// of threads with no effect on the result.
void expandByteTables(arma::mat& tabs, arma::uword nTerm, int nThreads){
  const arma::uword nCol = tabs.n_cols;
  const arma::uword nBlocks = countBlocks(nCol);
  if(nBlocks < static_cast<arma::uword>(nThreads)){
    nThreads = static_cast<int>(nBlocks);
  }
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nThreads)
#endif
  for(arma::uword block=0; block<nBlocks; ++block){
    arma::uword colStart = blockStart(nCol, nBlocks, block);
    arma::uword colEnd = blockStart(nCol, nBlocks, block+1);
    double half[32];
    for(arma::uword c=colStart; c<colEnd; ++c){
      for(arma::uword t=0; t<nTerm; ++t){
        double* tab = tabs.colptr(c)+256*t;
        std::copy(tab, tab+32, half);
        for(unsigned int v=0; v<256; ++v){
          tab[v] = half[v & 15u]+half[16+(v>>4)];
        }
      }
    }
  }
}

// Adds one byte's contribution from a table to an individual's results
inline void addLookup(double* ti, const double* tab, unsigned int b,
                      arma::uword nT){
  const double* lo = tab+(b & 15u)*nT;
  const double* hi = tab+(16+(b>>4))*nT;
  for(arma::uword k=0; k<nT; ++k){
    ti[k] += lo[k]+hi[k];
  }
}

// The record loops of multTerms and multTermsT with the ploidy P, the model
// and the number of traits NT fixed at compile time. Every lookup's term and
// byte are then constants: a byte is a haplotype's, row[a], or for a
// dominance term the exclusive or of a pair, row[a]^row[b], read straight
// from the record's packed genotypes. An earlier form built a record's bytes
// in an array, by loops over the haplotypes and their pairs, and looked them
// up through a list made at run time. GCC at -O2 does not unroll those loops
// for a tetraploid, and the array they wrote to the stack, read back to
// address the bins, made the transpose two to three times slower than the
// general loop. Nothing here depends on the compiler unrolling a loop.
//
// The models are 0 for RRBLUP_D (additive and dominance), 1 for RRBLUP_GCA
// (maternal and paternal), 2 for RRBLUP_SCA (maternal, paternal and
// dominance) and 3 for RRBLUP (additive). The general loops cost about twice
// as much per product, which is why a model of one term needs fixed loops of
// its own as much as the others do. Their lookups are made in the order the general loops make
// them: for each term in turn, an additive term looks up each of its
// haplotypes and a dominance term each pair of haplotypes, a before b. The
// additions are therefore the same, in the same order, and give the same
// result.

// One lookup: the term whose table and bins it uses, and its byte
struct FixedLook{
  std::size_t term;
  std::size_t a;
  std::size_t b;
  bool pair;
};

// The lookups of model M at ploidy P, in order
template<std::size_t P, int M>
struct FixedLooks{
  static constexpr std::size_t nPair = P*(P-1)/2;
  static constexpr std::size_t N = ((M==1) || (M==3)) ? P : P+nPair;
  struct Arr{
    FixedLook v[N];
  };
  static constexpr Arr make(){
    Arr r{};
    std::size_t n = 0;
    if((M==0) || (M==3)){
      for(std::size_t h=0; h<P; ++h){
        r.v[n++] = {0, h, h, false};
      }
    }else{
      for(std::size_t h=0; h<P/2; ++h){
        r.v[n++] = {0, h, h, false};
      }
      for(std::size_t h=P/2; h<P; ++h){
        r.v[n++] = {1, h, h, false};
      }
    }
    if((M==0) || (M==2)){
      std::size_t t = (M==0) ? 1 : 2;
      for(std::size_t h=0; h+1<P; ++h){
        for(std::size_t h2=h+1; h2<P; ++h2){
          r.v[n++] = {t, h, h2, true};
        }
      }
    }
    return r;
  }
  static constexpr Arr looks = make();
};

// The byte lookup L of model M reads from a record's haplotypes
template<std::size_t P, int M, std::size_t L>
inline unsigned int fixedByte(const unsigned char* row){
  constexpr FixedLook l = FixedLooks<P,M>::looks.v[L];
  if constexpr(l.pair){
    return (unsigned int) (row[l.a]^row[l.b]);
  }else{
    return (unsigned int) row[l.a];
  }
}

// One record of multTermsFixed at one column. As in multMcRecord in
// MME.cpp, the loops over traits are pack expansions, so that every index
// into the accumulators is a constant and they can be kept in registers.
template<std::size_t P, int M, std::size_t... L, std::size_t... K>
inline void multTermsRecord(double* ti, const unsigned char* row,
                            const double* tabCol, std::index_sequence<L...>,
                            std::index_sequence<K...>){
  constexpr std::size_t NT = sizeof...(K);
  constexpr arma::uword termLen = 32*NT;
  double s[NT] = {ti[K]...};
  auto one = [&](auto lc){
    constexpr std::size_t l = decltype(lc)::value;
    unsigned int b = fixedByte<P,M,l>(row);
    const double* tab = tabCol+FixedLooks<P,M>::looks.v[l].term*termLen;
    const double* lo = tab+(b & 15u)*NT;
    const double* hi = tab+(16+(b>>4))*NT;
    ((s[K] += lo[K]+hi[K]), ...);
  };
  (one(std::integral_constant<std::size_t,L>()), ...);
  ((ti[K] = s[K]), ...);
}

// Records [indStart,indEnd) of multTerms, Tt holding NT values per record
template<std::size_t P, int M, std::size_t NT>
void multTermsFixed(double* tPtr, const arma::Mat<unsigned char>& planes,
                    const double* tabsPtr, arma::uword tabStride,
                    arma::uword indStart, arma::uword indEnd){
  const arma::uword nCol = planes.n_cols;
  for(arma::uword c=0; c<nCol; ++c){
    const unsigned char* col = planes.colptr(c);
    const double* tabCol = tabsPtr+c*tabStride;
    for(arma::uword i=indStart; i<indEnd; ++i){
      multTermsRecord<P,M>(tPtr+i*NT, col+i*P, tabCol,
                           std::make_index_sequence<FixedLooks<P,M>::N>{},
                           std::make_index_sequence<NT>{});
    }
  }
}

// One record of multTermsFixedByte at one column, through the tables of 256
// entries of a single row, see tableRows
template<std::size_t P, int M, std::size_t... L>
inline void multTermsRecordByte(double* ti, const unsigned char* row,
                                const double* tabCol,
                                std::index_sequence<L...>){
  double s = *ti;
  auto one = [&](auto lc){
    constexpr std::size_t l = decltype(lc)::value;
    unsigned int b = fixedByte<P,M,l>(row);
    s += tabCol[FixedLooks<P,M>::looks.v[l].term*256+b];
  };
  (one(std::integral_constant<std::size_t,L>()), ...);
  *ti = s;
}

// Records [indStart,indEnd) of multTerms for a single row
template<std::size_t P, int M>
void multTermsFixedByte(double* tPtr, const arma::Mat<unsigned char>& planes,
                        const double* tabsPtr, arma::uword tabStride,
                        arma::uword indStart, arma::uword indEnd){
  const arma::uword nCol = planes.n_cols;
  for(arma::uword c=0; c<nCol; ++c){
    const unsigned char* col = planes.colptr(c);
    const double* tabCol = tabsPtr+c*tabStride;
    for(arma::uword i=indStart; i<indEnd; ++i){
      multTermsRecordByte<P,M>(tPtr+i, col+i*P, tabCol,
                               std::make_index_sequence<FixedLooks<P,M>::N>{});
    }
  }
}

// One record of multTermsT at one column, into each term's two sets of
// 256*NT bins, one bin for each value of a byte, the set of the record's
// parity. The general loop adds each byte into a bin for each half byte,
// two additions to memory per byte; a bin for the whole byte takes one, and
// the stores are what limit the transpose. multTermsT folds the 256 bins
// into the 32 of the half bytes afterward, at a cost per column rather than
// per record.
template<std::size_t P, int M, std::size_t NT, std::size_t... L>
inline void multTermsTRecord(double* binPtr, const unsigned char* row,
                             const double* ti, arma::uword parity,
                             std::index_sequence<L...>){
  constexpr arma::uword setLen = 256*NT;
  auto one = [&](auto lc){
    constexpr std::size_t l = decltype(lc)::value;
    unsigned int b = fixedByte<P,M,l>(row);
    double* bt = binPtr+(2*FixedLooks<P,M>::looks.v[l].term+parity)*setLen+
      b*NT;
    for(std::size_t k=0; k<NT; ++k){
      bt[k] += ti[k];
    }
  };
  (one(std::integral_constant<std::size_t,L>()), ...);
}

// Every record of multTermsT at one column
template<std::size_t P, int M, std::size_t NT>
void multTermsTFixed(double* binPtr, const unsigned char* col,
                     const double* tPtr, arma::uword nInd){
  for(arma::uword i=0; i<nInd; ++i){
    multTermsTRecord<P,M,NT>(binPtr, col+i*P, tPtr+i*NT, i & 1u,
                             std::make_index_sequence<FixedLooks<P,M>::N>{});
  }
}

// The ploidies with fixed record loops in this file: those of mme.h, and
// one, for the single haplotype a diploid has from each parent, see
// ParentTerm
inline bool fastFixedPloidy(arma::uword ploidy){
  return (ploidy==1) || fixedPloidy(ploidy);
}

template<class F>
void withFastFixedPloidy(arma::uword ploidy, F&& f){
  if(ploidy==1){
    f(std::integral_constant<std::size_t,1>());
  }else{
    withFixedPloidy(ploidy, std::forward<F>(f));
  }
}

// The model of a list of terms, or -1 for one with no fixed loops
inline int fixedModel(const std::vector<FastTerm>& terms){
  if( (terms.size()==1) && (terms[0].kind==TermKind::additive) ){
    return 3;
  }
  if( (terms.size()==2) && (terms[0].kind==TermKind::additive) &&
      (terms[1].kind==TermKind::dominance) ){
    return 0;
  }
  if( (terms.size()==2) && (terms[0].kind==TermKind::maternal) &&
      (terms[1].kind==TermKind::paternal) ){
    return 1;
  }
  if( (terms.size()==3) && (terms[0].kind==TermKind::maternal) &&
      (terms[1].kind==TermKind::paternal) &&
      (terms[2].kind==TermKind::dominance) ){
    return 2;
  }
  return -1;
}

// Whether the products take the fixed loops: a ploidy of one, two or four, with
// up to maxFixedTraits traits, fitting one of the four models
inline bool fixedTemplated(arma::uword ploidy, arma::uword nT,
                           const std::vector<FastTerm>& terms){
  return fastFixedPloidy(ploidy) && (nT>=1) && (nT<=maxFixedTraits) &&
    (fixedModel(terms)>=0);
}

// Calls f(std::integral_constant<int,M>()) for M equal to model, which
// fixedModel must have returned
template<class F>
void withFixedModel(int model, F&& f){
  if(model==0){
    f(std::integral_constant<int,0>());
  }else if(model==1){
    f(std::integral_constant<int,1>());
  }else if(model==2){
    f(std::integral_constant<int,2>());
  }else{
    f(std::integral_constant<int,3>());
  }
}

// The general record loops of multTerms and multTermsT, for any ploidy and
// number of traits, in functions of their own, so that they do not share
// registers with the fixed ones in the parallel region.

// Records [indStart,indEnd) of multTerms
void multTermsGeneral(arma::mat& Tt, const arma::Mat<unsigned char>& planes,
                      arma::uword ploidy, const std::vector<FastTerm>& terms,
                      const arma::mat& tabs, arma::uword indStart,
                      arma::uword indEnd){
  const arma::uword nTerm = terms.size();
  const arma::uword nT = Tt.n_rows;
  const arma::uword nCol = planes.n_cols;
  const arma::uword termLen = 32*nT;
  for(arma::uword c=0; c<nCol; ++c){
    const unsigned char* col = planes.colptr(c);
    const double* tabCol = tabs.colptr(c);
    for(arma::uword i=indStart; i<indEnd; ++i){
      double* ti = Tt.colptr(i);
      const unsigned char* row = col+i*ploidy;
      for(arma::uword t=0; t<nTerm; ++t){
        const FastTerm& term = terms[t];
        const double* tab = tabCol+t*termLen;
        if(term.kind==TermKind::dominance){
          for(arma::uword h=0; h+1<ploidy; ++h){
            for(arma::uword h2=h+1; h2<ploidy; ++h2){
              addLookup(ti, tab, (unsigned int) (row[h]^row[h2]), nT);
            }
          }
        }else{
          for(arma::uword h=term.hapStart; h<term.hapEnd; ++h){
            addLookup(ti, tab, (unsigned int) row[h], nT);
          }
        }
      }
    }
  }
}

// Applies every term's centered code matrix at once,
//   Tt = (sum_k Mc_k*Ut_k')'
// with one row of Tt per trait and one column per record. offset holds, for
// each marker and term, the constant of the code plus the mean of the code,
// which centering takes off. Each term is read through its own tables, and
// the work is split over blocks of records, each of which owns its columns
// of Tt and sums the columns of the genotypes in order, so the result does
// not depend on the number of threads.
void multTerms(arma::mat& Tt, const arma::Mat<unsigned char>& planes,
               arma::uword ploidy, const std::vector<FastTerm>& terms,
               const arma::mat& offset, const std::vector<arma::mat>& Ut,
               arma::mat& tabs, int nThreads){
  arma::uword nTerm = terms.size();
  arma::uword nT = Tt.n_rows;
  arma::uword nInd = Tt.n_cols;
  arma::uword nCol = planes.n_cols;
  arma::uword nLoci = offset.n_rows;
  // A diploid or tetraploid fitting one of the four models, with at most
  // maxFixedTraits traits, takes multTermsFixed, or for a single row
  // multTermsFixedByte when the workspace has room for its tables, which
  // tableRows gives it
  const bool fixed = fixedTemplated(ploidy, nT, terms);
  const int model = fixedModel(terms);
  const bool byteTabs = fixed && (nT==1) && (tabs.n_rows>=256*nTerm);
  arma::uword termLen = byteTabs ? 256 : 32*nT;
  arma::vec shift(nT, arma::fill::zeros);
  for(arma::uword t=0; t<nTerm; ++t){
    for(arma::uword j=0; j<nLoci; ++j){
      for(arma::uword k=0; k<nT; ++k){
        shift(k) += offset(j,t)*Ut[t](k,j);
      }
    }
    buildTables(tabs.memptr()+t*termLen, tabs.n_rows, Ut[t], terms[t].scale,
                nCol);
  }
  if(byteTabs){
    expandByteTables(tabs, nTerm, nThreads);
  }
  arma::uword nBlocks = countBlocks(nInd);
  if(nBlocks < static_cast<arma::uword>(nThreads)){
    nThreads = static_cast<int>(nBlocks);
  }
  const double* tabsPtr = tabs.memptr();
  const arma::uword tabStride = tabs.n_rows;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nThreads)
#endif
  for(arma::uword block=0; block<nBlocks; ++block){
    arma::uword indStart = blockStart(nInd, nBlocks, block);
    arma::uword indEnd = blockStart(nInd, nBlocks, block+1);
    for(arma::uword i=indStart; i<indEnd; ++i){
      double* ti = Tt.colptr(i);
      for(arma::uword k=0; k<nT; ++k){
        ti[k] = -shift(k);
      }
    }
    if(byteTabs){
      double* tPtr = Tt.memptr();
      withFastFixedPloidy(ploidy, [&](auto p){
        withFixedModel(model, [&](auto m){
          multTermsFixedByte<decltype(p)::value, decltype(m)::value>(
            tPtr, planes, tabsPtr, tabStride, indStart, indEnd);
        });
      });
      continue;
    }
    if(fixed){
      double* tPtr = Tt.memptr();
      withFastFixedPloidy(ploidy, [&](auto p){
        withFixedModel(model, [&](auto m){
          withFixedTraits(nT, [&](auto nt){
            multTermsFixed<decltype(p)::value, decltype(m)::value,
                           decltype(nt)::value>(tPtr, planes, tabsPtr,
                                                tabStride, indStart, indEnd);
          });
        });
      });
      continue;
    }
    multTermsGeneral(Tt, planes, ploidy, terms, tabs, indStart, indEnd);
  }
}

// Adds an individual's results into the bins of one byte
inline void addBins(double* bins, const double* ti, unsigned int b,
                    arma::uword nT){
  double* lo = bins+(b & 15u)*nT;
  double* hi = bins+(16+(b>>4))*nT;
  for(arma::uword k=0; k<nT; ++k){
    lo[k] += ti[k];
    hi[k] += ti[k];
  }
}

// Every record of multTermsT at one column, into each term's two sets of
// bins of 32*nT values
void multTermsTGeneral(double* binPtr, const unsigned char* col,
                       const arma::mat& Tt, arma::uword ploidy,
                       const std::vector<FastTerm>& terms){
  const arma::uword nTerm = terms.size();
  const arma::uword nT = Tt.n_rows;
  const arma::uword nInd = Tt.n_cols;
  const arma::uword setLen = 32*nT;
  for(arma::uword i=0; i<nInd; ++i){
    const double* ti = Tt.colptr(i);
    const unsigned char* row = col+i*ploidy;
    for(arma::uword t=0; t<nTerm; ++t){
      const FastTerm& term = terms[t];
      double* bt = binPtr+(2*t+(i & 1u))*setLen;
      if(term.kind==TermKind::dominance){
        for(arma::uword h=0; h+1<ploidy; ++h){
          for(arma::uword h2=h+1; h2<ploidy; ++h2){
            addBins(bt, ti, (unsigned int) (row[h]^row[h2]), nT);
          }
        }
      }else{
        for(arma::uword h=term.hapStart; h<term.hapEnd; ++h){
          addBins(bt, ti, (unsigned int) row[h], nT);
        }
      }
    }
  }
}

// Applies the transpose of every term's centered code matrix,
//   Wt_k = (Mc_k'*Tt')'
// one matrix per term, with one row per trait and one column per marker.
// Each term's values are added into bins chosen by the bit
// pattern of each byte it reads, records alternating between two sets of
// bins that are merged in a fixed order, and a marker's sum is then the sum
// of the bins whose pattern has its bit set. The fixed loops bin each whole
// byte, see multTermsTRecord, and the general loop each half byte. Split over blocks of columns,
// each of which works out its own columns of every Wt_k, so nothing is
// accumulated across threads.
void multTermsT(std::vector<arma::mat>& Wt, const arma::Mat<unsigned char>& planes,
                arma::uword ploidy, const std::vector<FastTerm>& terms,
                const arma::mat& offset, const arma::mat& Tt, int nThreads){
  arma::uword nTerm = terms.size();
  arma::uword nT = Tt.n_rows;
  arma::uword nInd = Tt.n_cols;
  arma::uword nCol = planes.n_cols;
  arma::uword nLoci = offset.n_rows;
  arma::vec tSum(nT, arma::fill::zeros);
  for(arma::uword i=0; i<nInd; ++i){
    const double* ti = Tt.colptr(i);
    for(arma::uword k=0; k<nT; ++k){
      tSum(k) += ti[k];
    }
  }
  arma::uword nBlocks = countBlocks(nCol);
  if(nBlocks < static_cast<arma::uword>(nThreads)){
    nThreads = static_cast<int>(nBlocks);
  }
  // A diploid or tetraploid fitting one of the four models, with at most
  // maxFixedTraits traits, takes multTermsTFixed
  const bool fixed = fixedTemplated(ploidy, nT, terms);
  const int model = fixedModel(terms);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nThreads)
#endif
  for(arma::uword block=0; block<nBlocks; ++block){
    arma::uword colStart = blockStart(nCol, nBlocks, block);
    arma::uword colEnd = blockStart(nCol, nBlocks, block+1);
    // For each term two sets of 32 bins of nT values: in each, the low half
    // byte's bins, then the high's. The fixed loops fill two sets of 256
    // bins instead, one for each value of a byte, which are folded into the
    // 32.
    const arma::uword setLen = 32*nT;
    const arma::uword binLen = fixed ? 256*nT : setLen;
    std::vector<double> bins(2*nTerm*binLen), merged(setLen);
    for(arma::uword c=colStart; c<colEnd; ++c){
      const unsigned char* col = planes.colptr(c);
      std::fill(bins.begin(), bins.end(), 0.0);
      if(fixed){
        const double* tPtr = Tt.memptr();
        double* binPtr = bins.data();
        withFastFixedPloidy(ploidy, [&](auto p){
          withFixedModel(model, [&](auto m){
            withFixedTraits(nT, [&](auto nt){
              multTermsTFixed<decltype(p)::value, decltype(m)::value,
                              decltype(nt)::value>(binPtr, col, tPtr, nInd);
            });
          });
        });
      }else{
        multTermsTGeneral(bins.data(), col, Tt, ploidy, terms);
      }
      for(arma::uword t=0; t<nTerm; ++t){
        const double* b0 = bins.data()+2*t*binLen;
        const double* b1 = b0+binLen;
        if(fixed){
          // Each byte value's sum goes to the bin of its low half byte and
          // the bin of its high one, the bins the general loop adds it to
          std::fill(merged.begin(), merged.end(), 0.0);
          for(unsigned int v=0; v<256; ++v){
            double* lo = merged.data()+(v & 15u)*nT;
            double* hi = merged.data()+(16+(v>>4))*nT;
            for(arma::uword k=0; k<nT; ++k){
              double s = b0[v*nT+k]+b1[v*nT+k];
              lo[k] += s;
              hi[k] += s;
            }
          }
        }else{
          for(arma::uword e=0; e<setLen; ++e){
            merged[e] = b0[e]+b1[e];
          }
        }
        double scale = terms[t].scale;
        for(arma::uword b=0; b<8; ++b){
          arma::uword j = 8*c+b;
          if(j>=nLoci){
            break;
          }
          const double* mb = merged.data()+16*(b/4)*nT;
          unsigned int bit = 1u<<(b%4);
          double* wj = Wt[t].colptr(j);
          for(arma::uword k=0; k<nT; ++k){
            double sum = 0.0;
            for(unsigned int q=1; q<16; ++q){
              if(q & bit){
                sum += mb[q*nT+k];
              }
            }
            wj[k] = scale*sum-offset(j,t)*tSum(k);
          }
        }
      }
    }
  }
}

// The dominance code summed over every marker, for each row of planes, which
// the direct form of the models fits as a covariate for inbreeding
// depression. Bits past the last marker are zero on every haplotype, so they
// add nothing. Split over blocks of rows, each summing its own rows in order.
arma::vec dominanceSum(const arma::Mat<unsigned char>& planes,
                       arma::uword ploidy, double scale, int nThreads){
  arma::uword nInd = planes.n_rows/ploidy;
  arma::uword nCol = planes.n_cols;
  unsigned int popcount[256];
  for(unsigned int v=0; v<256; ++v){
    unsigned int n = 0;
    for(unsigned int b=v; b>0; b>>=1){
      n += b & 1u;
    }
    popcount[v] = n;
  }
  arma::vec out(nInd);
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
    for(arma::uword i=indStart; i<indEnd; ++i){
      // A count of pairs is an integer, so it is summed exactly
      arma::uword count = 0;
      for(arma::uword c=0; c<nCol; ++c){
        const unsigned char* row = planes.colptr(c)+i*ploidy;
        for(arma::uword h=0; h+1<ploidy; ++h){
          for(arma::uword h2=h+1; h2<ploidy; ++h2){
            count += popcount[row[h]^row[h2]];
          }
        }
      }
      out(i) = scale*double(count);
    }
  }
  return out;
}

// Records with the same genotype at every marker. Training data often
// repeat a genotype, as when a line is recorded in several trials or
// environments, and each such record has the same codes. The products of
// the fast fits are therefore taken over the distinct genotypes only, see
// FastMKSystem::termsOnRecords, which makes their cost follow the number of
// genotypes rather than of records. planes is replaced by the planes of the
// distinct genotypes, numbered in the order of their first record, and
// genoOf gives each record's genotype; without repeats planes is left as it
// is and genoOf is the identity. Each record's bytes are hashed, and
// records whose hashes agree are compared byte for byte, so a collision of
// hashes cannot merge two genotypes. The numbering depends only on the
// genotypes, so it does not depend on the number of threads.
arma::uword mergeGenotypes(arma::Mat<unsigned char>& planes,
                           arma::uvec& genoOf, arma::uword ploidy,
                           int nThreads){
  const arma::uword nInd = planes.n_rows/ploidy;
  const arma::uword nCol = planes.n_cols;
  genoOf.set_size(nInd);
  for(arma::uword i=0; i<nInd; ++i){
    genoOf(i) = i;
  }
  if(nInd<2){
    return nInd;
  }
  // FNV-1a over each record's bytes, a column at a time, so that the
  // planes are read in the order they are stored
  std::vector<std::uint64_t> h(nInd, 1469598103934665603ULL);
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
    for(arma::uword c=0; c<nCol; ++c){
      const unsigned char* col = planes.colptr(c);
      for(arma::uword i=indStart; i<indEnd; ++i){
        std::uint64_t x = h[i];
        for(arma::uword b=0; b<ploidy; ++b){
          x = (x ^ col[i*ploidy+b])*1099511628211ULL;
        }
        h[i] = x;
      }
    }
  }
  std::vector<arma::uword> ord(nInd);
  for(arma::uword i=0; i<nInd; ++i){
    ord[i] = i;
  }
  std::sort(ord.begin(), ord.end(), [&](arma::uword a, arma::uword b){
    return (h[a]<h[b]) || ((h[a]==h[b]) && (a<b));
  });
  auto sameGeno = [&](arma::uword a, arma::uword b){
    for(arma::uword c=0; c<nCol; ++c){
      const unsigned char* col = planes.colptr(c);
      if(std::memcmp(col+a*ploidy, col+b*ploidy, ploidy)!=0){
        return false;
      }
    }
    return true;
  };
  // Each record's first record with the same genotype. Within a run of
  // equal hashes the records are in order, so a genotype's first record is
  // met first.
  std::vector<arma::uword> first(nInd);
  std::vector<arma::uword> seen;
  for(arma::uword r0=0; r0<nInd; ){
    arma::uword r1 = r0+1;
    while( (r1<nInd) && (h[ord[r1]]==h[ord[r0]]) ){
      ++r1;
    }
    seen.clear();
    for(arma::uword r=r0; r<r1; ++r){
      const arma::uword i = ord[r];
      first[i] = i;
      for(arma::uword q : seen){
        if(sameGeno(q, i)){
          first[i] = q;
          break;
        }
      }
      if(first[i]==i){
        seen.push_back(i);
      }
    }
    r0 = r1;
  }
  std::vector<arma::uword> keep;
  for(arma::uword i=0; i<nInd; ++i){
    if(first[i]==i){
      genoOf(i) = keep.size();
      keep.push_back(i);
    }else{
      genoOf(i) = genoOf(first[i]);
    }
  }
  const arma::uword nGeno = keep.size();
  if(nGeno<nInd){
    arma::Mat<unsigned char> distinct(nGeno*ploidy, nCol);
    for(arma::uword c=0; c<nCol; ++c){
      const unsigned char* col = planes.colptr(c);
      unsigned char* out = distinct.colptr(c);
      for(arma::uword g=0; g<nGeno; ++g){
        std::memcpy(out+g*ploidy, col+keep[g]*ploidy, ploidy);
      }
    }
    planes = std::move(distinct);
  }
  return nGeno;
}

// What one pass over the markers collects. Mmean holds the mean code of each
// term, one column per term. Dkl holds, for each marker, the diagonal entry
// of Mc_k'*S*Mc_l for every pair of terms, as a column of nTerm*nTerm values.
// genoCount holds the number of records with each dosage, and both11 the
// number carrying the allele on both haplotypes, for a diploid.
struct MarkerStats{
  arma::mat Mmean;
  arma::mat Dkl;
  arma::mat genoCount;
  arma::rowvec both11;
};

// The pass over the markers for any ploidy, record by record, with each
// record's genotype read through genoOf. Each marker is read once, its codes
// worked out for every term from the alleles, and everything accumulated
// into values for that marker alone, so the pass splits over blocks of
// markers with no memory shared between threads.
MarkerStats markerStatsGeneral(const arma::Mat<unsigned char>& planes,
                               arma::uword ploidy, arma::uword nLoci,
                               const std::vector<FastTerm>& terms,
                               const arma::mat& Q, const arma::uvec& genoOf,
                               int nThreads){
  arma::uword nTerm = terms.size();
  arma::uword nInd = genoOf.n_elem;
  arma::uword p = Q.n_cols;
  arma::rowvec Qsum = sum(Q,0); // Q'*1
  MarkerStats st;
  st.Mmean.set_size(nLoci,nTerm);
  st.Dkl.set_size(nTerm*nTerm,nLoci);
  st.genoCount.set_size(ploidy+1,nLoci);
  st.both11.set_size(nLoci);
  const double* QPtr = Q.memptr();
  double dn = double(nInd);
  arma::uword nBlocks = countBlocks(nLoci);
  if(nBlocks < static_cast<arma::uword>(nThreads)){
    nThreads = static_cast<int>(nBlocks);
  }
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nThreads)
#endif
  for(arma::uword block=0; block<nBlocks; ++block){
    arma::uword lociStart = blockStart(nLoci, nBlocks, block);
    arma::uword lociEnd = blockStart(nLoci, nBlocks, block+1);
    std::vector<unsigned int> b(ploidy);
    arma::vec v(nTerm), s1(nTerm), mean(nTerm);
    arma::mat sKL(nTerm,nTerm), QtM(p,nTerm);
    std::vector<double> count(ploidy+1);
    for(arma::uword j=lociStart; j<lociEnd; ++j){
      s1.zeros();
      sKL.zeros();
      QtM.zeros();
      std::fill(count.begin(), count.end(), 0.0);
      double nBoth = 0.0;
      for(arma::uword i=0; i<nInd; ++i){
        readBits(planes, ploidy, genoOf(i), j, b.data());
        unsigned int x = 0;
        for(arma::uword h=0; h<ploidy; ++h){
          x += b[h];
        }
        count[x] += 1.0;
        if( (ploidy==2) && (b[0]==1u) && (b[1]==1u) ){
          nBoth += 1.0;
        }
        for(arma::uword t=0; t<nTerm; ++t){
          v(t) = termValue(terms[t], b.data(), ploidy);
        }
        for(arma::uword t=0; t<nTerm; ++t){
          s1(t) += v(t);
          for(arma::uword t2=t; t2<nTerm; ++t2){
            sKL(t,t2) += v(t)*v(t2);
          }
          for(arma::uword r=0; r<p; ++r){
            QtM(r,t) += QPtr[i+r*nInd]*v(t);
          }
        }
      }
      for(arma::uword t=0; t<nTerm; ++t){
        mean(t) = s1(t)/dn;
        st.Mmean(j,t) = mean(t);
        // Centering a column takes its mean times Q'*1 off Q'*M
        for(arma::uword r=0; r<p; ++r){
          QtM(r,t) -= mean(t)*Qsum(r);
        }
      }
      // Centering takes n times the product of the means off M_k'*M_l, and
      // absorbing the fixed effects takes off the product of the projections
      for(arma::uword t=0; t<nTerm; ++t){
        for(arma::uword t2=t; t2<nTerm; ++t2){
          double d = sKL(t,t2)-dn*mean(t)*mean(t2)-
            arma::dot(QtM.col(t), QtM.col(t2));
          if( (t==t2) && (d<0.0) ){
            // Rounding only, the true value cannot be negative
            d = 0.0;
          }
          st.Dkl(t*nTerm+t2,j) = d;
          st.Dkl(t2*nTerm+t,j) = d;
        }
      }
      for(arma::uword x=0; x<=ploidy; ++x){
        st.genoCount(x,j) = count[x];
      }
      st.both11(j) = nBoth;
    }
  }
  return st;
}

// The pass over the markers. A marker's code takes one value for each
// pattern of alleles across the haplotypes, so every sum over the records is
// a sum over the patterns of the number of records with that pattern times
// its code. Only the counts are gathered genotype by genotype, each weighted
// by the genotype's number of records, together with, for each column of Q
// that is not constant, the sum of Q over the records of each pattern. The
// eight markers of a byte column are counted in one pass over its bytes.
// Gathering counts in place of codes made the pass four to six times
// faster: at 50,000 records and 20,000 markers it took 0.85 seconds rather
// than 3 to 5. For a diploid or tetraploid the codes are whole numbers on a
// common scale, and a fit gave the same result to the last bit as the sums
// record by record. With more than eight haplotypes the patterns are too
// many, and markerStatsGeneral works record by record.
MarkerStats markerStats(const arma::Mat<unsigned char>& planes,
                        arma::uword ploidy, arma::uword nLoci,
                        const std::vector<FastTerm>& terms,
                        const arma::mat& Q, const arma::uvec& genoOf,
                        int nThreads){
  if(ploidy>8){
    return markerStatsGeneral(planes, ploidy, nLoci, terms, Q, genoOf,
                              nThreads);
  }
  const arma::uword nTerm = terms.size();
  const arma::uword nInd = genoOf.n_elem;
  const arma::uword nGeno = planes.n_rows/ploidy;
  const arma::uword p = Q.n_cols;
  const arma::uword nPat = arma::uword(1) << ploidy;
  // Each term's code and the dosage of every pattern, worked out as the
  // general pass works them out
  std::vector<double> val(nTerm*nPat);
  std::vector<arma::uword> dose(nPat);
  {
    std::vector<unsigned int> b(ploidy);
    for(arma::uword pat=0; pat<nPat; ++pat){
      unsigned int x = 0;
      for(arma::uword h=0; h<ploidy; ++h){
        b[h] = (unsigned int) ((pat>>h) & 1u);
        x += b[h];
      }
      dose[pat] = x;
      for(arma::uword t=0; t<nTerm; ++t){
        val[t*nPat+pat] = termValue(terms[t], b.data(), ploidy);
      }
    }
  }
  // Each genotype's number of records and, for the columns of Q that vary,
  // the sum of Q over its records, in record order. A constant column, as
  // the intercept's is when it is the only fixed effect, needs no sums by
  // pattern: its part of Q'*M is its value times the sum of the codes.
  std::vector<arma::uword> varCols;
  for(arma::uword r=0; r<p; ++r){
    const double q0 = (nInd>0) ? Q(0,r) : 0.0;
    for(arma::uword i=1; i<nInd; ++i){
      if(Q(i,r)!=q0){
        varCols.push_back(r);
        break;
      }
    }
  }
  const arma::uword nV = varCols.size();
  std::vector<arma::uword> nRec(nGeno, 0);
  arma::mat Qg(nV, nGeno, arma::fill::zeros);
  for(arma::uword i=0; i<nInd; ++i){
    const arma::uword g = genoOf(i);
    nRec[g] += 1;
    for(arma::uword v=0; v<nV; ++v){
      Qg(v,g) += Q(i,varCols[v]);
    }
  }
  arma::rowvec Qsum = sum(Q,0); // Q'*1
  MarkerStats st;
  st.Mmean.set_size(nLoci,nTerm);
  st.Dkl.set_size(nTerm*nTerm,nLoci);
  st.genoCount.set_size(ploidy+1,nLoci);
  st.both11.set_size(nLoci);
  const double dn = double(nInd);
  arma::uword nBlocks = countBlocks(nLoci);
  if(nBlocks < static_cast<arma::uword>(nThreads)){
    nThreads = static_cast<int>(nBlocks);
  }
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nThreads)
#endif
  for(arma::uword block=0; block<nBlocks; ++block){
    arma::uword lociStart = blockStart(nLoci, nBlocks, block);
    arma::uword lociEnd = blockStart(nLoci, nBlocks, block+1);
    std::vector<arma::uword> cnt(8*nPat);
    std::vector<double> qs(8*nPat*nV);
    unsigned int pats[8];
    arma::vec s1(nTerm), mean(nTerm);
    arma::mat sKL(nTerm,nTerm), QtM(p,nTerm);
    std::vector<double> count(ploidy+1);
    for(arma::uword j0=lociStart; j0<lociEnd; ){
      // The markers [j0,j1) of byte column c
      const arma::uword c = j0/8;
      const arma::uword j1 = std::min(lociEnd, 8*c+8);
      const arma::uword nj = j1-j0;
      const unsigned int s0 = (unsigned int) (j0%8);
      std::fill(cnt.begin(), cnt.end(), 0);
      std::fill(qs.begin(), qs.end(), 0.0);
      const unsigned char* col = planes.colptr(c);
      for(arma::uword g=0; g<nGeno; ++g){
        const unsigned char* row = col+g*ploidy;
        for(arma::uword k=0; k<nj; ++k){
          pats[k] = 0;
        }
        for(arma::uword h=0; h<ploidy; ++h){
          const unsigned int byte = ((unsigned int) row[h]) >> s0;
          for(arma::uword k=0; k<nj; ++k){
            pats[k] |= ((byte>>k) & 1u) << h;
          }
        }
        for(arma::uword k=0; k<nj; ++k){
          cnt[k*nPat+pats[k]] += nRec[g];
        }
        if(nV>0){
          const double* qg = Qg.colptr(g);
          for(arma::uword k=0; k<nj; ++k){
            double* q = qs.data()+(k*nPat+pats[k])*nV;
            for(arma::uword v=0; v<nV; ++v){
              q[v] += qg[v];
            }
          }
        }
      }
      for(arma::uword k=0; k<nj; ++k){
        const arma::uword j = j0+k;
        const arma::uword* ck = cnt.data()+k*nPat;
        const double* qk = qs.data()+k*nPat*nV;
        s1.zeros();
        sKL.zeros();
        std::fill(count.begin(), count.end(), 0.0);
        for(arma::uword pat=0; pat<nPat; ++pat){
          if(ck[pat]==0){
            continue;
          }
          const double n = double(ck[pat]);
          count[dose[pat]] += n;
          for(arma::uword t=0; t<nTerm; ++t){
            const double vt = val[t*nPat+pat];
            s1(t) += n*vt;
            for(arma::uword t2=t; t2<nTerm; ++t2){
              sKL(t,t2) += n*vt*val[t2*nPat+pat];
            }
          }
        }
        for(arma::uword t=0; t<nTerm; ++t){
          for(arma::uword r=0; r<p; ++r){
            QtM(r,t) = Q(0,r)*s1(t);
          }
          for(arma::uword v=0; v<nV; ++v){
            double a = 0.0;
            for(arma::uword pat=0; pat<nPat; ++pat){
              if(ck[pat]>0){
                a += qk[pat*nV+v]*val[t*nPat+pat];
              }
            }
            QtM(varCols[v],t) = a;
          }
        }
        for(arma::uword t=0; t<nTerm; ++t){
          mean(t) = s1(t)/dn;
          st.Mmean(j,t) = mean(t);
          // Centering a column takes its mean times Q'*1 off Q'*M
          for(arma::uword r=0; r<p; ++r){
            QtM(r,t) -= mean(t)*Qsum(r);
          }
        }
        // Centering takes n times the product of the means off M_k'*M_l,
        // and absorbing the fixed effects takes off the product of the
        // projections
        for(arma::uword t=0; t<nTerm; ++t){
          for(arma::uword t2=t; t2<nTerm; ++t2){
            double d = sKL(t,t2)-dn*mean(t)*mean(t2)-
              arma::dot(QtM.col(t), QtM.col(t2));
            if( (t==t2) && (d<0.0) ){
              // Rounding only, the true value cannot be negative
              d = 0.0;
            }
            st.Dkl(t*nTerm+t2,j) = d;
            st.Dkl(t2*nTerm+t,j) = d;
          }
        }
        for(arma::uword x=0; x<=ploidy; ++x){
          st.genoCount(x,j) = count[x];
        }
        st.both11(j) = (ploidy==2) ? double(ck[3]) : 0.0;
      }
      j0 = j1;
    }
  }
  return st;
}

// A term's codes for a subset of rows of planes, as a dense matrix, for the exact
// traces that check the REML fit on every record. With fewer markers than records in the
// subset these are the codes themselves. Otherwise it is the cross product of
// the codes, M*M', built a panel of markers at a time, which is all the
// record side of the REML fit uses. The model depends on a term only through
// M*M', so the variance components are the same either way and on the same
// scale, the variance of a marker effect.
arma::mat subsetCodes(const arma::Mat<unsigned char>& planes,
                      arma::uword ploidy, arma::uword nLoci,
                      const FastTerm& term, const arma::uvec& subset,
                      int nThreads){
  arma::uword nSub = subset.n_elem;
  bool useCodes = nLoci<nSub;
  arma::uword panelWidth = useCodes ? nLoci : 256;
  arma::mat out, K;
  if(useCodes){
    out.set_size(nSub,nLoci);
  }else{
    K.zeros(nSub,nSub);
  }
  for(arma::uword start=0; start<nLoci; start+=panelWidth){
    arma::uword stop = std::min(start+panelWidth, nLoci);
    arma::mat panel(nSub,stop-start);
    arma::uword nBlocks = countBlocks(stop-start);
    int panelThreads = nThreads;
    if(nBlocks < static_cast<arma::uword>(panelThreads)){
      panelThreads = static_cast<int>(nBlocks);
    }
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(panelThreads)
#endif
    for(arma::uword block=0; block<nBlocks; ++block){
      arma::uword jStart = start+blockStart(stop-start, nBlocks, block);
      arma::uword jEnd = start+blockStart(stop-start, nBlocks, block+1);
      std::vector<unsigned int> b(ploidy);
      for(arma::uword j=jStart; j<jEnd; ++j){
        double* col = panel.colptr(j-start);
        for(arma::uword i=0; i<nSub; ++i){
          readBits(planes, ploidy, subset(i), j, b.data());
          col[i] = termValue(term, b.data(), ploidy);
        }
      }
    }
    if(useCodes){
      out = panel;
    }else{
      K += panel*panel.t();
    }
  }
  if(useCodes){
    return out;
  }
  return K;
}

// The result of a fast multikernel fit. U holds each term's marker effects,
// one column per trait, and beta the fixed effects for the uncentered codes,
// as the direct form returns them.
struct FastMKFit{
  std::vector<arma::mat> U;
  arma::mat beta;
  std::vector<arma::mat> Vu;
  arma::mat Ve;
  MarkerStats stats;
  arma::uword rank = 0; // eigenvalues the preconditioner deflated
};

// Sets fit.Vu and fit.Ve from VuIn and VeIn, the components supplied, as
// nT by nT matrices with one for each term, after checking them
void fastMKGivenVarComp(FastMKFit& fit, const arma::field<arma::mat>& VuIn,
                        const arma::mat& VeIn, arma::uword nT,
                        arma::uword nTerm, const std::string& name){
  if(VuIn.n_elem!=nTerm){
    Rcpp::stop("%s: Vu must have one entry per random term", name.c_str());
  }
  fit.Vu.resize(nTerm);
  for(arma::uword t=0; t<nTerm; ++t){
    fit.Vu[t] = 0.5*(VuIn(t)+VuIn(t).t());
  }
  fit.Ve = 0.5*(VeIn+VeIn.t());
  for(arma::uword t=0; t<nTerm; ++t){
    if( (fit.Vu[t].n_rows!=nT) || (fit.Vu[t].n_cols!=nT) ){
      Rcpp::stop("%s: Vu and Ve must be square with one row per trait",
                 name.c_str());
    }
  }
  if( (fit.Ve.n_rows!=nT) || (fit.Ve.n_cols!=nT) ){
    Rcpp::stop("%s: Vu and Ve must be square with one row per trait",
               name.c_str());
  }
  // Each Vu is checked on its own scale, because after whitening its
  // eigenvalues are measured against those of Ve^-1. A negative eigenvalue at
  // rounding level is set to zero, and the Vu returned is the one fitted. A Vu
  // that is positive definite is left as it was given.
  //
  // That is done with each trait divided by its standard deviation in Vu. In
  // the units of the traits, setting an eigenvalue to zero moves every
  // element by about the rounding of the largest, which can be more than the
  // whole variance of a trait recorded on a much smaller scale: with standard
  // deviations 1e7 times apart the predictions were wrong by a tenth of a
  // genetic standard deviation. The units are used only when that fails, as
  // it can when a variance is itself rounding next to the others, and they
  // decide whether Vu is refused.
  std::string psdMsg = name+": Vu must be positive semidefinite";
  for(arma::uword t=0; t<nTerm; ++t){
    if(choleskySucceeds(fit.Vu[t])){
      continue;
    }
    if(fit.Vu[t].is_finite()){
      arma::vec s = arma::sqrt(arma::abs(fit.Vu[t].diag()));
      s.elem(find(s==0.0)).ones();
      const arma::mat units = s*s.t();
      arma::vec val;
      if(arma::eig_sym(val, arma::mat(fit.Vu[t]/units)) &&
         (val.min()>=-std::sqrt(arma::datum::eps)*arma::abs(val).max())){
        fit.Vu[t] = psdKernel(fit.Vu[t]/units, psdMsg)%units;
        continue;
      }
    }
    fit.Vu[t] = psdKernel(fit.Vu[t], psdMsg);
  }
}

// The model on the scale whitened by Ve = Le*Le'. Each term's covariance
// there is F*F', and its whitened effects for term t are the rows
// off[t] to off[t+1]-1 of the stacked effects. Finv maps a term's effects
// back to its whitened effects, and Fdir holds the trait directions the term
// has variance in.
struct Whitened{
  arma::mat Le;
  arma::mat Linv;
  std::vector<arma::mat> F;
  std::vector<arma::mat> Finv;
  std::vector<arma::mat> Fdir;
  std::vector<arma::uword> off;
};

Whitened whitenTerms(const std::vector<arma::mat>& Vu, const arma::mat& Ve,
                     const std::string& name){
  const arma::uword nTerm = Vu.size();
  Whitened w;
  if(!arma::chol(w.Le, Ve, "lower")){
    Rcpp::stop("%s: Ve must be positive definite", name.c_str());
  }
  if(!arma::inv(w.Linv, arma::trimatl(w.Le))){
    Rcpp::stop("%s: Ve must be positive definite", name.c_str());
  }
  // These are eigenvalues of a covariance matrix among traits, so rankCutoff
  // does not apply, and a positive eigenvalue is kept however small it is
  // next to the others. The ratios of different directions need not be
  // comparable: an error variance close to zero for one trait makes one
  // direction's variance huge without making any other negligible. A tiny one
  // only adds a direction that barely moves.
  w.F.resize(nTerm);
  w.Finv.resize(nTerm);
  w.Fdir.resize(nTerm);
  w.off.assign(nTerm+1, 0);
  for(arma::uword t=0; t<nTerm; ++t){
    arma::mat A = w.Linv*Vu[t]*w.Linv.t();
    A = 0.5*(A+A.t());
    arma::vec lam;
    arma::mat Qv;
    if(!arma::eig_sym(lam, Qv, A)){
      Rcpp::stop("%s: decomposition of Vu failed", name.c_str());
    }
    arma::uvec keep = find(lam>0.0);
    w.F[t] = Qv.cols(keep);
    w.F[t].each_row() %= sqrt(lam(keep)).t();
    w.Finv[t] = Qv.cols(keep).t();
    w.Finv[t].each_col() /= sqrt(lam(keep));
    w.Fdir[t] = Qv.cols(keep);
    w.off[t+1] = w.off[t]+keep.n_elem;
  }
  return w;
}

// The preconditioner scales each whitened direction of each term, one row
// of the stacked effects, by the mean over the markers of its diagonal entry
// in the coefficient matrix. Whitening gives every effect unit prior
// variance, but F_k carries each direction's variance ratio, so directions
// can differ in scale by many orders of magnitude, as they do when one
// trait's error variance is far below another's, and a scale for each
// direction takes that out. Scaling each marker by its own diagonal, or
// inverting each marker's block over the terms and directions, gives a
// marker of low frequency as much weight as a common one, and on breeding
// populations took more iterations than one scale per direction, with or
// without the deflation. s holds the inverses of the scales, and lamMax the
// largest diagonal entry of the coefficient matrix, which restartedPCG
// judges rounding against.
struct DirScale{
  arma::vec s;
  double lamMax;
};

// With missing records, meanProj is the mean over the records of the
// projectors of FastMKSystem, which the diagonal entries then go through, and
// is otherwise empty.
DirScale directionScale(const MarkerStats& stats, const Whitened& w,
                        arma::uword nLoci, const arma::mat& meanProj){
  const arma::uword nTerm = w.F.size();
  const std::vector<arma::uword>& off = w.off;
  const arma::uword nR = off[nTerm];
  DirScale D;
  D.s.ones(nR);
  D.lamMax = 1.0;
  if((nR==0) || (nLoci==0)){
    return D;
  }
  for(arma::uword t=0; t<nTerm; ++t){
    if(off[t+1]==off[t]){
      continue;
    }
    // The diagonal of F_t'*F_t, which times the term's cross product at a
    // marker is that marker's diagonal entry, less the identity
    arma::vec ff = arma::sum(arma::square(w.F[t]), 0).t();
    arma::vec fs = ff;
    if(meanProj.n_elem>0){
      fs = arma::sum(w.F[t]%(meanProj*w.F[t]), 0).t();
    }
    arma::rowvec dkk = arma::clamp(stats.Dkl.row(t*nTerm+t), 0.0,
                                   arma::datum::inf);
    double meanD = arma::mean(dkk);
    double maxD = dkk.max();
    for(arma::uword c=0; c<ff.n_elem; ++c){
      D.s(off[t]+c) = 1.0/(1.0+meanD*fs(c));
      D.lamMax = std::max(D.lamMax, 1.0+maxD*ff(c));
    }
  }
  return D;
}

// Z = P^-1*R, each row of R scaled by its direction's s
void applyScale(arma::mat& Z, const arma::mat& R, const DirScale& D){
  Z = R;
  Z.each_col() %= D.s;
}

// A deflation of the preconditioner.
//
// The coefficient matrix is A = I+G'*G, where G takes the stacked whitened
// effects to the whitened fitted values of every record and trait, and the
// preconditioner's inverse is L*L', with L = diag(sqrt(s)) the same at every
// marker. The iteration then works, in effect, on L'*A*L, which has a mean
// eigenvalue near one but a few hundred to a few thousand eigenvalues far
// above it from the relationships between individuals, above all the family
// structure of a breeding program, and those set the number of iterations,
// as Vandenplas et al. (2018), doi:10.1186/s12711-018-0429-3, found for
// single-step SNP-BLUP. If W holds orthonormal approximations to their
// eigenvectors and theta their values,
//   P^-1 = L*(I+W*diag(sigma/theta-1)*W')*L'
// moves them down to about sigma and leaves the rest alone, and is positive
// definite for any orthonormal W and positive theta and sigma, so a rough W
// costs iterations, never the solution. This is the preconditioner of
// Frangella, Tropp and Udell (2023), doi:10.1137/21M1466244, with the
// eigenvectors estimated from a subset of the records rather than from a
// random sketch. A sketch estimates them better for the same rank, but takes
// one product with A per column, and with the genotypes packed those
// products cost more than the iterations they save. The equations are not
// scaled by their diagonal first: for one additive term, Jacobi scaling,
// which gives a marker of low frequency as much weight as a common one, took
// more iterations than no scaling at all on breeding populations.
//
// W is estimated from the rows of G*L for nSub records evenly spaced through
// the population, with their codes centered on the subset, and every trait,
// so nSub*nT rows. n/nSub*(Gs*L)'*(Gs*L) approximates (G*L)'*(G*L), and the
// mean of s stands in for L'*L on every eigenvalue. The leading eigenvectors
// are (Gs*L)'*U*diag(1/sqrt(g)) for the eigenpairs (g,U) of the cross
// product of the rows, (Gs*L)*(Gs*L)', which is formed a panel of markers at
// a time. When there are fewer directions than rows, the cross product of
// the directions, (Gs*L)'*(Gs*L), is decomposed instead, and its leading
// eigenvectors are W. The fixed effects other than the mean are left out of
// the approximation, which only has to be close. The records are evenly
// spaced rather than sampled, so that building the deflation draws no
// random numbers.
//
// The records are chosen so that nSub*nT is about nPrecond, which keeps the
// decomposition the size fastDeflation in R/GS.R sets for one term and
// trait. W has a row for every whitened direction of every marker, nR of
// them, so at most maxRank/nR eigenvalues are deflated, which holds W to the
// memory of maxRank eigenvectors of one term and trait. Eigenvalues above
// two are deflated and sigma is the largest one left, never less than one,
// so that sigma/theta stays near or above the reciprocal of the number of
// markers rather than rounding to zero and leaving P^-1 singular.
//
// The directions the records cannot see are left to deflateUnseen: they are
// in the null space of G*L, so W, built from the rows of Gs*L, is close to
// orthogonal to them, and the projection that follows the preconditioner
// removes what is left.
//
// With missing records, each record's rows of G go through its projector,
// see FastMKSystem. Without that, the eigenvalues of a trait recorded on few
// of the individuals would be taken as if it were recorded on all of them,
// and deflated far below the rest.
struct MKDeflation{
  arma::vec sqrtS;  // the diagonal of L
  arma::mat W;      // row j*nR+c for direction c of marker j
  arma::vec shrink; // sigma/theta-1
};

MKDeflation mkDeflation(const arma::Mat<unsigned char>& planes,
                        arma::uword ploidy, const std::vector<FastTerm>& terms,
                        const Whitened& w, const DirScale& P,
                        arma::uword nT, arma::uword nInd, arma::uword nLoci,
                        arma::uword nPrecond, arma::uword maxRank,
                        const arma::uvec& pattern,
                        const std::vector<arma::mat>& proj,
                        const arma::uvec& genoOf){
  MKDeflation D;
  const arma::uword nTerm = terms.size();
  const std::vector<arma::uword>& off = w.off;
  const arma::uword nR = off[nTerm];
  if((nR==0) || (nPrecond==0) || (maxRank==0) || (nT==0)){
    return D;
  }
  arma::uword nSub = std::max<arma::uword>(nPrecond/nT, 1);
  if(nSub>nInd){
    nSub = nInd;
  }
  const arma::uword nRow = nSub*nT;
  maxRank /= nR;
  arma::uword nDecomp = std::min(nRow, nR*nLoci);
  if(maxRank>=nDecomp){
    maxRank = (nDecomp>0) ? nDecomp-1 : 0;
  }
  if(maxRank==0){
    return D;
  }
  D.sqrtS = arma::sqrt(P.s);
  double ridge = arma::mean(P.s);
  // Term t's codes reach whitened trait k and scaled direction c through
  // H_t = F_t*diag(sqrt(s)) over the term's own directions, the same at
  // every marker
  std::vector<arma::mat> H(nTerm);
  for(arma::uword t=0; t<nTerm; ++t){
    if(off[t+1]>off[t]){
      H[t] = w.F[t];
      H[t].each_row() %= D.sqrtS.subvec(off[t], off[t+1]-1).t();
    }
  }

  // H_t through the projector of each pattern of missing traits
  const bool partial = !proj.empty();
  std::vector<std::vector<arma::mat>> Hp(partial ? nTerm : 0);
  for(arma::uword t=0; t<Hp.size(); ++t){
    for(const arma::mat& Pq : proj){
      Hp[t].push_back((off[t+1]>off[t]) ? arma::mat(Pq*H[t]) : arma::mat());
    }
  }

  arma::uvec sub = deflationSubset(nInd, nSub);
  const arma::uword panelWidth = std::max<arma::uword>(
    16, 8388608/std::max<arma::uword>(nRow*nR, 1));
  // One panel of Gs*L, for markers [start,stop), with row k*nSub+i for
  // record i and whitened trait k and column (j-start)*nR+c
  std::vector<unsigned int> bits(ploidy);
  arma::mat codes(nSub, nTerm);
  auto fillPanel = [&](arma::mat& panel, arma::uword start, arma::uword stop){
    panel.zeros(nRow, (stop-start)*nR);
    for(arma::uword j=start; j<stop; ++j){
      for(arma::uword i=0; i<nSub; ++i){
        readBits(planes, ploidy, genoOf(sub(i)), j, bits.data());
        for(arma::uword t=0; t<nTerm; ++t){
          codes(i,t) = termValue(terms[t], bits.data(), ploidy);
        }
      }
      codes.each_row() -= arma::mean(codes, 0);
      for(arma::uword t=0; t<nTerm; ++t){
        if(off[t+1]==off[t]){
          continue;
        }
        const double* ct = codes.colptr(t);
        for(arma::uword c=off[t]; c<off[t+1]; ++c){
          double* pc = panel.colptr((j-start)*nR+c);
          for(arma::uword k=0; k<nT; ++k){
            double h = H[t](k,c-off[t]);
            double* pk = pc+k*nSub;
            if(partial){
              for(arma::uword i=0; i<nSub; ++i){
                pk[i] += ct[i]*Hp[t][pattern(sub(i))](k,c-off[t]);
              }
              continue;
            }
            for(arma::uword i=0; i<nSub; ++i){
              pk[i] += ct[i]*h;
            }
          }
        }
      }
    }
  };

  double scale = double(nInd)/double(nSub);
  arma::mat panel;
  if(nR*nLoci<nRow){
    // Fewer directions than rows: the cross product of the directions is
    // the smaller matrix, and its leading eigenvectors are
    // W itself. The whole of Gs*L is then no larger than the cross product of
    // the rows would have been, so it is formed in one panel.
    arma::mat B;
    fillPanel(panel, 0, nLoci);
    B = panel.t()*panel;
    panel.reset();
    arma::vec g;
    arma::mat V;
    if(!arma::eig_sym(g, V, B)){
      // The scaling alone still converges
      return MKDeflation();
    }
    B.reset();
    // eig_sym returns the eigenvalues in ascending order
    g = arma::flipud(g);
    arma::vec theta = scale*g+ridge;
    arma::uword k = 0;
    while((k<maxRank) && (theta(k)>2.0) && (g(k)>0.0)){
      ++k;
    }
    if(k==0){
      return MKDeflation();
    }
    D.W = arma::fliplr(V.tail_cols(k));
    D.shrink = std::max(theta(k), 1.0)/theta.head(k)-1.0;
    return D;
  }
  arma::mat K(nRow, nRow, arma::fill::zeros);
  for(arma::uword start=0; start<nLoci; start+=panelWidth){
    arma::uword stop = std::min(start+panelWidth, nLoci);
    fillPanel(panel, start, stop);
    K += panel*panel.t();
  }
  // The panel is not held through the decomposition, which with K and its
  // eigenvectors is the largest allocation while the basis is built
  panel.reset();
  arma::vec g;
  arma::mat U;
  if(!arma::eig_sym(g, U, K)){
    // The scaling alone still converges
    return MKDeflation();
  }
  K.reset();
  // eig_sym returns the eigenvalues in ascending order. Only the k leading
  // eigenvectors are reversed, so that no copy of U is made.
  g = arma::flipud(g);
  arma::vec theta = scale*g+ridge;
  arma::uword k = 0;
  while((k<maxRank) && (theta(k)>2.0) && (g(k)>0.0)){
    ++k;
  }
  if(k==0){
    return MKDeflation();
  }
  double sigma = std::max(theta(k), 1.0);
  arma::mat Uk = arma::fliplr(U.tail_cols(k));
  U.reset();
  Uk.each_row() /= arma::sqrt(g.head(k)).t();
  D.W.set_size(nR*nLoci, k);
  for(arma::uword start=0; start<nLoci; start+=panelWidth){
    arma::uword stop = std::min(start+panelWidth, nLoci);
    fillPanel(panel, start, stop);
    D.W.rows(start*nR, stop*nR-1) = panel.t()*Uk;
  }
  D.shrink = sigma/theta.head(k)-1.0;
  return D;
}

// Z = P^-1*R with the deflation, L*(I+W*diag(shrink)*W')*L'*R. The scaling
// is elementwise and the deflation applied as for one trait, so neither
// depends on the number of threads.
void applyDeflatedPrecond(arma::mat& Z, const arma::mat& R,
                          const MKDeflation& D, int nThreads){
  const arma::uword nR = R.n_rows;
  const arma::uword nLoci = R.n_cols;
  arma::mat V = R;
  V.each_col() %= D.sqrtS;
  // A column of V holds one marker's directions, so V in memory has the
  // layout of the rows of W
  arma::vec v(V.memptr(), nR*nLoci, false, true);
  applyDeflation(v, D.W, D.shrink, nThreads);
  Z = V;
  Z.each_col() %= D.sqrtS;
}

// Directions the records cannot see. When some combination of the terms'
// codes at a marker is zero once centered and absorbed, as the maternal
// and paternal codes are for inbred lines, whose two haplotypes are the
// same, the effects along that combination do not change any prediction,
// and their BLUP is exactly zero: only the prior holds them. With a large
// variance ratio the data dwarf the prior, so rounding in the residual is
// as large as the prior's pull, and the iteration would let those effects
// drift. Their sum would stay right while the split between the terms went
// wrong. They are therefore removed exactly: every residual, search
// direction and product is kept orthogonal to them.
//
// The combinations are the null space of the terms' cross products at the
// marker, Dkl, among the terms with any variance. Those are all on the
// scale of the number of records, so their null space is found reliably,
// unlike that of the marker's block of the coefficient matrix, whose scales
// can differ by more than the precision of a double. For a null vector c,
// the effects F_k*a_k = c_k*w are unseen, for any w over the traits that
// every term in the combination can carry, and in whitened effects they are
// a_k = F_k^+*c_k*w. When every such term has variance in every trait
// direction, w is any vector and the traits' own directions serve as its
// basis. When some do not, as when a covariance matrix is singular, w is
// confined to the directions they all have variance in, the intersection
// of the column spaces of their F_k, found as the null space of the
// stacked projections onto the complements of those spaces. With more than
// one null vector the unseen effects are F_k*a_k = sum_q c_qk*w_q, and the
// weights are found together, because a combination of null vectors can be
// carried by every term when no single one of them is: the condition on
// vec(W) for each term k is (c_k'(x)P_k)*vec(W) = 0, for P_k the
// projection onto the trait directions it has no variance in.
//
// Returns an orthonormal basis of each marker's unseen directions in the
// stacked whitened effects, empty where there are none, and sets anyNull
// when any marker has one.
std::vector<arma::mat> unseenDirections(const MarkerStats& stats,
                                        const Whitened& w, arma::uword nT,
                                        arma::uword nInd, arma::uword nLoci,
                                        int nThreads, bool& anyNull){
  const arma::uword nTerm = w.F.size();
  const std::vector<arma::uword>& off = w.off;
  const arma::uword nR = off[nTerm];
  std::vector<arma::mat> nullBasis(nLoci);
  std::vector<arma::uword> active;
  for(arma::uword t=0; t<nTerm; ++t){
    if(off[t+1]>off[t]){
      active.push_back(t);
    }
  }
  arma::uword nA = active.size();
  arma::uword nBlocks = countBlocks(nLoci);
  int nullThreads = nThreads;
  if(nBlocks < static_cast<arma::uword>(nullThreads)){
    nullThreads = static_cast<int>(nBlocks);
  }
  std::vector<int> found(nBlocks, 0);
  // Anything else that throws inside the parallel region, such as an
  // allocation that fails, would end the R session, so it is caught and
  // reported after the region instead
  std::vector<int> failed(nBlocks, 0);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nullThreads)
#endif
  for(arma::uword block=0; block<nBlocks; ++block){
    try{
      arma::uword lociStart = blockStart(nLoci, nBlocks, block);
      arma::uword lociEnd = blockStart(nLoci, nBlocks, block+1);
      arma::mat D(nA,nA), C, N;
      arma::vec dl;
      for(arma::uword j=lociStart; (j<lociEnd)&&(nA>0); ++j){
        for(arma::uword a=0; a<nA; ++a){
          for(arma::uword b=0; b<nA; ++b){
            D(a,b) = stats.Dkl(active[a]*nTerm+active[b],j);
          }
        }
        if(!arma::eig_sym(dl, C, D)){
          continue;
        }
        arma::uvec nul = find(dl<=rankCutoff(dl.max(), nInd));
        if(nul.n_elem==0){
          continue;
        }
        std::vector<arma::vec> cols;
        arma::mat Cn = C.cols(nul);
        arma::uword nq = nul.n_elem;
        double cMax = arma::abs(Cn).max();
        std::vector<arma::uword> involved;
        bool allFull = true;
        for(arma::uword a=0; a<nA; ++a){
          if(arma::abs(Cn.row(a)).max()>1.0e-8*cMax){
            involved.push_back(a);
            if(off[active[a]+1]-off[active[a]]!=nT){
              allFull = false;
            }
          }
        }
        // A basis for the weights vec(W), the trait values of every null
        // vector stacked
        arma::mat Wb;
        if(allFull){
          Wb.eye(nT*nq,nT*nq);
        }else{
          arma::mat E(0,nT*nq);
          for(arma::uword a : involved){
            arma::uword t = active[a];
            if(off[t+1]-off[t]==nT){
              continue;
            }
            arma::mat P = arma::eye(nT,nT)-w.Fdir[t]*w.Fdir[t].t();
            E = join_cols(E, arma::kron(Cn.row(a), P));
          }
          // The form that reports failure rather than throwing, because
          // an exception cannot leave a parallel region. The marker is
          // then left without a null basis, as when eig_sym fails.
          if(!arma::null(Wb, E)){
            continue;
          }
        }
        for(arma::uword i=0; i<Wb.n_cols; ++i){
          arma::mat W = arma::reshape(Wb.col(i), nT, nq);
          arma::vec col(nR, arma::fill::zeros);
          for(arma::uword a : involved){
            arma::uword t = active[a];
            col.subvec(off[t], off[t+1]-1) = w.Finv[t]*(W*Cn.row(a).t());
          }
          if(arma::norm(col)>0.0){
            cols.push_back(col);
          }
        }
        if(!cols.empty()){
          N.set_size(nR, cols.size());
          for(arma::uword i=0; i<cols.size(); ++i){
            N.col(i) = cols[i];
          }
          // The columns can differ in length by many orders of magnitude, as
          // F_k^-1 does, and an orthonormal basis taken through the singular
          // value decomposition would find the short ones' directions only to
          // the ratio of the lengths times the precision, mixing in part of
          // the directions the records do see. Each column is normalized
          // first, and the basis then taken by QR.
          for(arma::uword c=0; c<N.n_cols; ++c){
            N.col(c) /= arma::norm(N.col(c));
          }
          arma::mat Qn, Rn;
          if(arma::qr_econ(Qn, Rn, N)){
            nullBasis[j] = Qn;
            found[block] = 1;
          }
        }
      }
    }catch(...){
      failed[block] = 1;
    }
  }
  if(std::find(failed.begin(), failed.end(), 1)!=failed.end()){
    Rcpp::stop("fast mode: finding the unseen effects of a marker failed");
  }
  anyNull = std::find(found.begin(), found.end(), 1)!=found.end();
  return nullBasis;
}

// Removes the unseen directions from each marker's column of R
void deflateUnseen(arma::mat& R, const std::vector<arma::mat>& nullBasis,
                   bool anyNull){
  if(!anyNull){
    return;
  }
  for(arma::uword j=0; j<nullBasis.size(); ++j){
    const arma::mat& N = nullBasis[j];
    if(N.n_cols>0){
      R.col(j) -= N*(N.t()*R.col(j));
    }
  }
}

// Takes each level's first response off every record of the level, giving
// Yc, and returns the responses taken off, one row per level. A response
// with a large mean keeps its variation in its low order bits, which any
// product with it rounds away: whitening by Le^-1, and absorbing the fixed
// effects through Q, whose entries are not exact either. That subtraction is
// exact wherever the level's responses share a large offset, since two
// doubles within a factor of two of each other subtract without rounding,
// and it changes nothing else, because the level's effect absorbs a
// constant. Taking one record's response off every level instead would fail
// when the levels' means differ by more than the precision of a double, as
// the largest would round the others' variation away.
arma::mat levelOffsets(const arma::mat& Y, const arma::uvec& x,
                       arma::mat& Yc){
  const arma::uword nInd = Y.n_rows;
  arma::uword nLevel = (nInd>0) ? x.max() : 0;
  arma::uvec firstOfLevel(nLevel);
  std::vector<bool> seen(nLevel, false);
  for(arma::uword i=0; i<nInd; ++i){
    arma::uword l = x(i)-1;
    if(!seen[l]){
      seen[l] = true;
      firstOfLevel(l) = i;
    }
  }
  if(!Y.is_finite()){
    // Each trait's first recorded response of the level, and zero for a
    // trait not recorded in it. A missing response is left as zero in Yc,
    // where nothing reads it.
    arma::mat levelOffset(nLevel, Y.n_cols, arma::fill::zeros);
    Yc.zeros(nInd, Y.n_cols);
    for(arma::uword j=0; j<Y.n_cols; ++j){
      std::vector<bool> have(nLevel, false);
      for(arma::uword i=0; i<nInd; ++i){
        if(!std::isfinite(Y(i,j))) continue;
        arma::uword l = x(i)-1;
        if(!have[l]){
          have[l] = true;
          levelOffset(l,j) = Y(i,j);
        }
        Yc(i,j) = Y(i,j)-levelOffset(l,j);
      }
    }
    return levelOffset;
  }
  arma::mat levelOffset = Y.rows(firstOfLevel);
  Yc = Y;
  for(arma::uword i=0; i<nInd; ++i){
    Yc.row(i) -= levelOffset.row(x(i)-1);
  }
  return levelOffset;
}

// How restartedPCG stopped for one right hand side. stalledAt is the
// residual relative to the right hand sides when the iteration stalled, and
// roundingBound the last correction relative to the effects when rounding
// limits their accuracy; each is zero otherwise. iter counts the products
// with the coefficient matrix this right hand side took.
struct PcgStatus{
  bool converged;
  double stalledAt;
  double roundingBound;
  arma::uword iter = 0;
};

// How restartedPCG stopped for every right hand side, and what it cost.
// passes counts the batched products with the coefficient matrix, each one
// pass over the genotypes, and products the right hand sides they carried,
// which is the better measure of the work: the time of a pass grows with
// the number of right hand sides in it.
struct PcgReport{
  std::vector<PcgStatus> status;
  arma::uword passes = 0;
  arma::uword products = 0;
};

// Preconditioned conjugate gradient on the stacked whitened effects, solving
// for each A[b] from its right hand side B[b]. Each right hand side is a
// block with its own recurrence, step lengths and tolerance tol(b), as if
// it were solved on its own, but the products with the coefficient matrix
// of every block that needs one are taken together, in one pass over the
// genotypes, because a pass costs far less than one per block.
// applyCoef(out, in) is that batched product, for a list of pointers to the
// blocks in, and precondition(Z, R) the products with the inverse of the
// preconditioner of the blocks R points to, into those Z points to, batched
// in the same way, because the deflation is far larger than a block. lamMax is the largest diagonal entry of the
// coefficient matrix. Within a block the terms and traits share one
// recurrence, because the terms are coupled through the records. With warm
// set the iteration starts from A as given, which the caller has projected,
// and otherwise from zero. A block stops on its own, when it converges or
// reaches maxIter products, and the rest go on without it, so a loose
// tolerance on some blocks saves their share of the passes that follow. The
// tolerance of 1e-8 that every test below names is tol(b).
//
// project(R) removes from R the directions the records cannot see, which
// applyCoef and precondition already leave out of their results. The
// residual of the recurrence is projected too after every step. Rounding in
// the step leaves it a part in those directions, which the preconditioner
// removes and the iteration can therefore never reduce, so with a large
// variance ratio that part alone could hold the residual above its
// tolerance until maxIter.
//
// Whitening gives every error unit variance, but the right hand sides of
// different directions can still differ in scale by many orders of
// magnitude, as they do when one trait's error variance is close to zero,
// because F_k carries the variance ratio of each direction. Two things
// follow. A test on the residual as a whole would stop once the largest
// direction had converged, so each row of the residual, one whitened
// direction of one term, is tested against its own initial value, as if
// it were fitted on its own, down to rounding level of the largest. And the
// step lengths, which come from sums over every direction, are then
// decided by the largest, so the smaller directions' part of the
// recurrence is lost to rounding and its residual stops describing them.
// When the recurrence claims convergence, the true residual b-A*x is
// therefore worked out, and if any direction has not converged the
// iteration is restarted from it. By then the largest directions have
// converged, so the restarted sums are no longer dominated by them. Every
// product with the coefficient matrix counts toward maxIter.
//
// A residual that is small next to the right hand sides does not make the
// effects accurate, though. Directions that only the prior holds, such as
// effects that cancel across markers whose codes are the same, have an
// eigenvalue of one against the data's, which can be many orders of
// magnitude larger, and their error is as large as their residual. The
// coefficient matrix is the identity plus a positive semidefinite matrix,
// so the error of the effects is never larger than the residual, and the
// residual is therefore also required to be small next to the effects
// themselves: 1e-8 of their norm bounds the relative error of the effects
// by 1e-8. On the whitened scale every effect has the prior's unit
// variance, so the traits are on the same footing in that test.
//
// A direction can sit at rounding level above its tolerance, as one whose
// right hand side is zero does when it is coupled to the others: its
// tolerance is then a fraction of nothing, and the rounding it picks up
// from the larger directions cannot be removed. The tolerance is not
// floored at a fraction of the largest direction instead, because that
// would release a direction far smaller than the largest, such as a trait
// whose error variance is far larger than another's, long before it had
// converged. A restart only follows a recurrence that has converged, so
// when a restart fails to halve the true residual of every direction still
// above its tolerance, and that residual is at rounding level of the
// product it was computed from, the iteration stops, because more of it
// cannot help. A residual that has stopped falling while still above
// rounding level is not progress lost to rounding, and never stops it.
//
// Stopping there does not make the effects accurate when the variance
// ratio is so large that rounding moves the directions only the prior
// holds. The residual bounds their error, but loosely: rounding in the
// directions the records see dominates it and barely affects the effects.
// The restarts measure the error more directly. Each one solves for a
// correction to the effects, which is small when the residual is rounding
// in well determined directions and as large as the drift when the effects
// are still moving along poorly determined ones. A last correction above
// 1e-6 of the effects is reported in roundingBound rather than passed over.
//
// When the tolerance is below the rounding of the product the residual is
// computed from, neither a small residual nor one small correction shows
// that the effects are accurate. Either can be small by chance, and with few
// distinct genotypes, whose products take few additions, the residual of
// poor effects can come out exactly zero. Before such a solution is accepted
// the residual is therefore worked out again from the effects times
// probeScale, with the factor divided back out. That changes nothing but the
// rounding, so the correction it leads to is another measure of how far
// rounding moves the effects, and the largest one is what is reported. It
// takes a variance ratio far beyond one a trait would have to get there, so
// other fits take no probes.
//
// A restart that does not change the effects at all, while the residual is
// still above rounding level, has stalled: the iteration cannot resolve a
// direction the residual lies in, as when terms' covariance matrices are
// aligned to within the precision of a double next to the variance ratio.
// Further
// restarts would only repeat it, so the iteration stops and says so in
// stalledAt.
//
// Each block steps through the same states as the iteration for a single
// right hand side would: a restart, which needs the true residual and so a
// product with A[b] unless it is the first from zero, then the recurrence,
// which needs a product with the search direction at every step, until the
// recurrence claims convergence and the next restart follows. With one
// block the arithmetic is that of the single iteration, step for step.
template<class ApplyCoef, class Precondition, class Project>
PcgReport restartedPCG(std::vector<arma::mat>& A,
                       const std::vector<arma::mat>& B, const arma::vec& tol,
                       bool warm, ApplyCoef applyCoef,
                       Precondition precondition, Project project,
                       double lamMax, arma::uword maxIter){
  const arma::uword nB = B.size();
  const arma::uword maxRestart = 20;
  // Factors that are not powers of two, which would leave the rounding as it
  // was
  const std::vector<double> probeScale = {1.1, 1.3, 0.7};
  enum class State { restart, iterate, done };
  // What a block preconditioned for: the first search direction of a
  // restart, or the next one of the recurrence
  enum class Wait { none, restart, step };
  struct Block{
    arma::mat R, Z, Ap, P, Aprev;
    arma::vec rowTol, prevNorm;
    double errTol = 0.0;
    double prevErr = arma::datum::inf;
    double lastMove = 0.0;
    double rz = 0.0;
    arma::uword restart = 0;
    arma::uword nProbe = 0;   // probes taken, the current one included
    bool probing = false;     // the next residual is a probe's
    double probeMove = 0.0;   // the largest correction a probe led to
    arma::mat Ascaled;
    State state = State::restart;
    Wait wait = Wait::none;
  };
  std::vector<Block> blk(nB);
  PcgReport report;
  report.status.assign(nB, PcgStatus{false, 0.0, 0.0});

  auto rowsConverged = [&](arma::uword b){
    const Block& k = blk[b];
    return arma::all(sqrt(sum(square(k.R),1))<=k.rowTol) &&
      (arma::norm(k.R, "fro")<=k.errTol*arma::norm(A[b], "fro"));
  };
  auto stop = [&](arma::uword b, bool converged){
    report.status[b].converged = converged;
    blk[b].state = State::done;
  };

  // Whether the residual of block b is too coarse to show that its effects
  // have converged
  auto belowRounding = [&](arma::uword b){
    const double aNorm = arma::norm(A[b], "fro");
    return (aNorm>0.0) && (blk[b].errTol*aNorm<
      arma::datum::eps*(lamMax*aNorm+arma::norm(B[b], "fro")));
  };

  // Ends block b, whose residual is as small as it can be made, or takes the
  // next probe first
  auto accept = [&](arma::uword b){
    Block& k = blk[b];
    if(belowRounding(b)){
      const double aNorm = arma::norm(A[b], "fro");
      if(k.nProbe>0){
        k.probeMove = std::max(k.probeMove, k.lastMove/aNorm);
      }
      if( (k.probeMove<=1.0e-6) && (k.nProbe<probeScale.size()) &&
          (k.restart<maxRestart) && (report.status[b].iter<maxIter) ){
        k.Ascaled = probeScale[k.nProbe]*A[b];
        ++k.nProbe;
        k.probing = true;
        k.lastMove = 0.0;
        k.state = State::restart;
        return;
      }
      if(k.probeMove>1.0e-6){
        report.status[b].roundingBound = k.probeMove;
      }
    }
    stop(b, true);
  };

  // A restart once the residual of block b is in hand: the tests for
  // convergence, rounding and a stall. A block that goes on waits for its
  // first search direction from the preconditioner.
  auto restartFrom = [&](arma::uword b){
    Block& k = blk[b];
    PcgStatus& s = report.status[b];
    if(k.probing){
      // The residual of a probe is only there to be solved for, unless it
      // is zero and there is nothing to solve
      k.probing = false;
      if(arma::norm(k.R, "fro")>0.0){
        k.wait = Wait::restart;
      }else{
        accept(b);
      }
      return;
    }
    if( rowsConverged(b) || (k.nProbe>0) ){
      accept(b);
      return;
    }
    if(k.restart>0){
      arma::vec rowNorm = sqrt(sum(square(k.R),1));
      double rNorm = arma::norm(k.R, "fro");
      bool errOpen = rNorm>k.errTol*arma::norm(A[b], "fro");
      if(k.restart>1){
        arma::uvec open = find(rowNorm>k.rowTol);
        double scale = lamMax*arma::norm(A[b], "fro")+arma::norm(B[b], "fro");
        bool atRounding = rNorm<=64.0*arma::datum::eps*scale;
        if( !atRounding &&
            (k.lastMove<=arma::datum::eps*arma::norm(A[b], "fro")) ){
          s.stalledAt = rNorm/scale;
          stop(b, false);
          return;
        }
        if(atRounding && arma::all(rowNorm(open)>0.5*k.prevNorm(open)) &&
           (!errOpen || (rNorm>0.5*k.prevErr))){
          double move = k.lastMove/arma::norm(A[b], "fro");
          if(errOpen && (move>1.0e-6)){
            s.roundingBound = move;
            stop(b, true);
          }else{
            accept(b);
          }
          return;
        }
      }
      k.prevNorm = rowNorm;
      k.prevErr = rNorm;
    }
    if(s.iter>=maxIter){
      stop(b, false);
      return;
    }
    k.wait = Wait::restart;
  };

  // The recurrence has claimed convergence, so the next restart follows
  auto claim = [&](arma::uword b){
    Block& k = blk[b];
    k.lastMove = arma::norm(A[b]-k.Aprev, "fro");
    ++k.restart;
    if(k.restart>maxRestart){
      stop(b, false);
    }else{
      k.state = State::restart;
    }
  };

  // Every block waiting for the preconditioner gets it in one batched call,
  // which reads the deflation once for all of them, and then goes on
  std::vector<arma::mat*> zOut;
  std::vector<const arma::mat*> rIn;
  auto preconditionWaiting = [&](){
    zOut.clear();
    rIn.clear();
    for(arma::uword b=0; b<nB; ++b){
      if(blk[b].wait!=Wait::none){
        zOut.push_back(&blk[b].Z);
        rIn.push_back(&blk[b].R);
      }
    }
    if(rIn.empty()){
      return;
    }
    precondition(zOut, rIn);
    for(arma::uword b=0; b<nB; ++b){
      Block& k = blk[b];
      if(k.wait==Wait::restart){
        k.wait = Wait::none;
        k.P = k.Z;
        k.rz = arma::accu(k.R%k.Z);
        if(!(k.rz>0.0)){
          // The residual is at rounding level in every direction the
          // preconditioner sees
          accept(b);
          continue;
        }
        k.Aprev = A[b];
        k.state = State::iterate;
      }else if(k.wait==Wait::step){
        k.wait = Wait::none;
        double rzNew = arma::accu(k.R%k.Z);
        if(!(rzNew>0.0)){
          // Nothing the preconditioner can see is left in the residual, so
          // there is no direction left to search in
          claim(b);
          continue;
        }
        k.P = k.Z+(rzNew/k.rz)*k.P;
        k.rz = rzNew;
      }
    }
  };

  for(arma::uword b=0; b<nB; ++b){
    Block& k = blk[b];
    const arma::uword nR = B[b].n_rows;
    const arma::uword nLoci = B[b].n_cols;
    double rNorm0 = arma::norm(B[b], "fro");
    k.rowTol = sqrt(sum(square(B[b]),1));
    k.rowTol.elem(find(k.rowTol<arma::datum::eps*rNorm0)).fill(
      arma::datum::eps*rNorm0);
    k.rowTol *= tol(b);
    k.errTol = tol(b);
    if(!warm){
      A[b].zeros(nR,nLoci);
      if(rNorm0<=0.0){
        stop(b, true);
        continue;
      }
      // The first residual is the right hand side itself, without a product
      k.R = B[b];
      restartFrom(b);
    }
  }
  preconditionWaiting();

  std::vector<const arma::mat*> in;
  std::vector<arma::uword> who;
  std::vector<arma::mat> out;
  while(true){
    // Every block that needs a product: its effects for the true residual
    // of a restart, or its search direction for a step of the recurrence.
    // A recurrence that has reached maxIter ends, unconverged, without one.
    in.clear();
    who.clear();
    for(arma::uword b=0; b<nB; ++b){
      Block& k = blk[b];
      if(k.state==State::iterate && report.status[b].iter>=maxIter){
        k.lastMove = arma::norm(A[b]-k.Aprev, "fro");
        if(k.nProbe>0){
          // The solution was already as good as it gets before the probe
          accept(b);
        }else{
          stop(b, false);
        }
      }
      if(k.state==State::restart){
        in.push_back(k.probing ? &k.Ascaled : &A[b]);
        who.push_back(b);
      }else if(k.state==State::iterate){
        in.push_back(&k.P);
        who.push_back(b);
      }
    }
    if(in.empty()){
      break;
    }
    out.resize(in.size());
    applyCoef(out, in);
    ++report.passes;
    report.products += in.size();
    for(arma::uword i=0; i<who.size(); ++i){
      const arma::uword b = who[i];
      Block& k = blk[b];
      ++report.status[b].iter;
      k.Ap = std::move(out[i]);
      if(k.state==State::restart){
        // The true residual
        if(k.probing){
          k.R = B[b]-k.Ap/probeScale[k.nProbe-1];
        }else{
          k.R = B[b]-k.Ap;
        }
        restartFrom(b);
        continue;
      }
      double pAp = arma::accu(k.P%k.Ap);
      if(!(pAp>0.0)){
        // The matrix is positive definite, so this is rounding once there is
        // nothing left to solve for
        claim(b);
        continue;
      }
      double step = k.rz/pAp;
      A[b] += step*k.P;
      k.R -= step*k.Ap;
      project(k.R);
      if(rowsConverged(b)){
        claim(b);
        continue;
      }
      k.wait = Wait::step;
    }
    preconditionWaiting();
  }
  return report;
}

// A maternal or paternal term taken over the distinct values of the
// haplotypes it reads. Hybrids share their parents even when no two hybrids
// have the same genotype: a testcross of 5,000 lines with 3 testers makes
// 15,000 genotypes from 5,000 maternal and 3 paternal values. planes holds
// only the term's haplotypes, once for each distinct value, and on them the
// term is an additive term at half the ploidy, with the scale and constant
// it has in the model.
struct ParentTerm{
  std::vector<FastTerm> terms; // the one term, as read from planes
  arma::uword ploidy = 0;
  arma::Mat<unsigned char> planes;
  arma::uvec valueOf;          // each record's value
  arma::uword nValue = 0;
  arma::mat offset;            // the term's column of FastMKData::offset
};

// Splits a model into its ParentTerms, or returns none when one pass over
// the genotypes for every term is expected to be faster. planes and genoOf
// are those of FastMKData. Only a model whose terms all read one parent's
// haplotypes is split, which is RRBLUP_GCA. The dominance term of RRBLUP_SCA
// needs a pass over every genotype whatever is done for the others, and
// splitting that model made its fits 40 percent slower. Two passes cost more
// than one that makes the same lookups: with no parent repeated, splitting
// made fits of RRBLUP_GCA 31 percent slower. The terms are therefore split
// only when their distinct values need at most 0.7 times the lookups. The
// choice depends only on the genotypes, not on the number of threads.
std::vector<ParentTerm> splitParents(const arma::Mat<unsigned char>& planes,
                                     const arma::uvec& genoOf,
                                     arma::uword ploidy,
                                     const std::vector<FastTerm>& terms,
                                     const arma::mat& offset, int nThreads){
  std::vector<ParentTerm> out;
  for(const FastTerm& term : terms){
    if( (term.kind!=TermKind::maternal) && (term.kind!=TermKind::paternal) ){
      return out;
    }
  }
  const arma::uword nGeno = planes.n_rows/ploidy;
  double together = 0.0, split = 0.0; // lookups in each column
  for(arma::uword t=0; t<terms.size(); ++t){
    const arma::uword h0 = terms[t].hapStart;
    const arma::uword nHap = terms[t].hapEnd-h0;
    ParentTerm pt;
    pt.terms.push_back(terms[t]);
    pt.terms[0].kind = TermKind::additive;
    pt.terms[0].hapStart = 0;
    pt.terms[0].hapEnd = nHap;
    pt.ploidy = nHap;
    pt.planes.set_size(nGeno*nHap, planes.n_cols);
    for(arma::uword c=0; c<planes.n_cols; ++c){
      const unsigned char* in = planes.colptr(c);
      unsigned char* o = pt.planes.colptr(c);
      for(arma::uword g=0; g<nGeno; ++g){
        std::memcpy(o+g*nHap, in+g*ploidy+h0, nHap);
      }
    }
    arma::uvec valueOfGeno;
    pt.nValue = mergeGenotypes(pt.planes, valueOfGeno, nHap, nThreads);
    pt.valueOf = valueOfGeno.elem(genoOf);
    pt.offset = offset.col(t);
    together += double(nGeno*nHap);
    split += double(pt.nValue*nHap);
    out.push_back(std::move(pt));
  }
  if(split>0.7*together){
    out.clear();
  }
  return out;
}

// Everything a fast multikernel fit needs that does not depend on the
// variance components: the packed genotypes, the fixed effects and their
// absorption, the marker statistics, and the responses with each level's
// offset taken off. A fit builds it once, so a REML fit can solve at many
// values of the variance components without reading the genotypes again for
// any of it.
struct FastMKData{
  arma::uword nT = 0;
  arma::uword nTerm = 0;
  arma::uword ploidy = 0;
  arma::uword nInd = 0;
  arma::uword nLoci = 0;
  int nThreads = 1;
  std::vector<FastTerm> terms;
  // The packed genotypes of the distinct genotypes, and each record's
  // genotype, see mergeGenotypes
  arma::Mat<unsigned char> planes;
  arma::uvec genoOf;
  arma::uword nGeno = 0;
  arma::mat X;
  FixedDesign fd;
  MarkerStats stats;
  arma::mat offset;      // what multTerms takes off each term's codes
  std::vector<ParentTerm> parents; // empty unless split, see splitParents
  arma::mat Yc;          // the responses less levelOffset
  arma::mat levelOffset; // one row per level of the fixed effects
  // With missing records, when partial is set: each record's pattern of
  // recorded traits, the traits of each pattern, the records of each trait
  // with its fixed effects on them, and the number of records each pair of
  // traits share. Each trait has fixed effects of its own because X can lose
  // rank on its records, as when it is not recorded in one of the levels.
  bool partial = false;
  arma::uvec pattern;
  std::vector<arma::uvec> patternTraits;
  std::vector<arma::uvec> obs;
  std::vector<FixedDesign> fdTrait;
  arma::umat nShared;
};

// Fills in what a fit needs to know about its missing records
void setPartial(FastMKData& d, const arma::mat& Y, const std::string& name){
  d.partial = true;
  d.pattern.set_size(d.nInd);
  std::vector<std::vector<bool>> seen;
  for(arma::uword i=0; i<d.nInd; ++i){
    std::vector<bool> has(d.nT);
    std::vector<arma::uword> traits;
    for(arma::uword j=0; j<d.nT; ++j){
      has[j] = std::isfinite(Y(i,j));
      if(has[j]) traits.push_back(j);
    }
    arma::uword q = 0;
    while( (q<seen.size()) && (seen[q]!=has) ){
      ++q;
    }
    if(q==seen.size()){
      seen.push_back(has);
      d.patternTraits.push_back(arma::uvec(traits));
    }
    d.pattern(i) = q;
  }
  d.nShared.zeros(d.nT, d.nT);
  for(arma::uword i=0; i<d.nInd; ++i){
    const arma::uvec& o = d.patternTraits[d.pattern(i)];
    d.nShared.submat(o, o) += 1;
  }
  d.obs.resize(d.nT);
  d.fdTrait.resize(d.nT);
  for(arma::uword j=0; j<d.nT; ++j){
    arma::vec yj = Y.col(j);
    d.obs[j] = arma::find_finite(yj);
    if(d.obs[j].n_elem>0){
      d.fdTrait[j] = fixedDesign(d.X.rows(d.obs[j]));
    }
    if( (d.fdTrait[j].keep.n_elem==0) ||
        (d.fdTrait[j].Q.n_cols>=d.obs[j].n_elem) ){
      Rcpp::stop("%s: trait %d must have more records than fixed effects",
                 name.c_str(), int(j)+1);
    }
  }
}

// kinds lists the terms, and domCovariate adds the summed dominance code to
// the fixed effects, as the direct form does for the models with dominance.
FastMKData fastMKData(const arma::mat& Y, arma::uvec x,
                      const PackedGeno& g, const LociPos& pos,
                      const std::vector<TermKind>& kinds,
                      bool domCovariate, int nThreads,
                      const std::string& name){
  FastMKData d;
  d.nT = Y.n_cols;
  d.nTerm = kinds.size();
  d.ploidy = g.ploidy;
  d.nInd = g.nInd;
  d.nLoci = pos.base.size();
  d.nThreads = nThreads;
  if(Y.n_rows!=d.nInd){
    Rcpp::stop("%s: the responses must have one row per individual",
               name.c_str());
  }
  if(Y.has_inf()){
    Rcpp::stop("%s: the responses must not be infinite", name.c_str());
  }
  for(TermKind kind : kinds){
    d.terms.push_back(makeTerm(kind, d.ploidy));
  }
  d.planes = packChipPlanes(g, pos, nThreads);
  d.nGeno = mergeGenotypes(d.planes, d.genoOf, d.ploidy, nThreads);

  // Fixed effects: the sum to zero design with an intercept, as in the
  // direct form, and for the models with dominance the summed dominance code
  d.X = makeX(x);
  if(domCovariate){
    double scale = makeTerm(TermKind::dominance, d.ploidy).scale;
    arma::vec dom = dominanceSum(d.planes, d.ploidy, scale, nThreads);
    d.X = join_rows(d.X, arma::vec(dom.elem(d.genoOf)));
  }

  // The fixed effects are absorbed with S = I-Q*Q', for an orthonormal basis
  // Q of their span. Columns of X that depend on the others, as the summed
  // dominance code can on the intercept, are dropped, as the direct form
  // drops them.
  d.fd = fixedDesign(d.X);

  d.stats = markerStats(d.planes, d.ploidy, d.nLoci, d.terms, d.fd.Q,
                        d.genoOf, nThreads);
  d.offset = d.stats.Mmean;
  for(arma::uword t=0; t<d.nTerm; ++t){
    d.offset.col(t) += d.terms[t].constant;
  }
  d.parents = splitParents(d.planes, d.genoOf, d.ploidy, d.terms, d.offset,
                           nThreads);
  d.levelOffset = levelOffsets(Y, x, d.Yc);
  if(!Y.is_finite()){
    setPartial(d, Y, name);
  }
  return d;
}

// The equations of a fast multikernel fit at one value of the variance
// components: the whitening, the coefficient matrix, its preconditioner and
// the right hand sides, with the workspace their products share. nPrecond
// and maxRank set the deflation of the preconditioner, see mkDeflation;
// either of them zero leaves the scaling of directionScale alone.
//
// Missing records. With every trait recorded, the whitened records Le^-1*y
// have independent errors of unit variance, and the fixed effects are
// absorbed by the projector S = I-Q*Q'. A record with only the traits o has
// the information matrix R = Ve_oo^-1, padded with zeros, where a complete one
// has Ve^-1 = Le^-T*Le^-1. On the same whitened scale that is Le'*R*Le, and it
// is the projector onto the rows of Le for the traits o: with
// Le[o,]' = Qo*Ro it is Qo*Qo'. So the missing traits are left out by putting
// each record's whitened values through its projector Pi, and the fixed
// effects are absorbed afterward by an orthonormal basis Uf of their whitened
// and projected design. Pi-Uf*Uf' is again a projector, in the place of S
// wherever it occurs, so nothing else in the equations, the preconditioner
// or the REML changes. The whitened records themselves are
// Pi*Le^-1*y = Le'*R*y = Qo*Ro^-T*y_o, which does not involve what is missing
// and is worked out that way, so that a Ve close to singular costs no
// precision. Le'*R also takes the whitened residuals back to P*y, with zero
// for a missing value. Simulated records need no change either: they are
// simulated complete, and the projector leaves out what was not recorded.
class FastMKSystem{
public:
  const FastMKData& d;
  Whitened w;
  DirScale P;
  bool anyNull = false;
  std::vector<arma::mat> nullBasis;
  MKDeflation defl;
  // Seconds the construction spent on the whitening and scaling, on the
  // unseen directions and on the deflation, for the trace of the REML fit
  double secScale = 0.0;
  double secUnseen = 0.0;
  double secDeflation = 0.0;

  FastMKSystem(const FastMKData& data, const std::vector<arma::mat>& Vu,
               const arma::mat& Ve, arma::uword nPrecond, arma::uword maxRank,
               const std::string& name) : d(data){
    auto t0 = std::chrono::steady_clock::now();
    w = whitenTerms(Vu, Ve, name);
    arma::mat meanProj;
    if(d.partial){
      setProjectors(name);
      meanProj.zeros(d.nT, d.nT);
      for(arma::uword i=0; i<d.nInd; ++i){
        meanProj += proj[d.pattern(i)]/double(d.nInd);
      }
    }
    P = directionScale(d.stats, w, d.nLoci, meanProj);
    auto t1 = std::chrono::steady_clock::now();
    nullBasis = unseenDirections(d.stats, w, d.nT, d.nInd, d.nLoci,
                                 d.nThreads, anyNull);
    auto t2 = std::chrono::steady_clock::now();
    defl = mkDeflation(d.planes, d.ploidy, d.terms, w, P, d.nT, d.nInd,
                       d.nLoci, nPrecond, maxRank, d.pattern, proj,
                       d.genoOf);
    auto t3 = std::chrono::steady_clock::now();
    secScale = std::chrono::duration<double>(t1-t0).count();
    secUnseen = std::chrono::duration<double>(t2-t1).count();
    secDeflation = std::chrono::duration<double>(t3-t2).count();
    Ut.resize(d.nTerm);
    Wt.resize(d.nTerm);
    sizeWork(d.nT);
  }

  // The number of whitened directions, the rows of the stacked effects. With
  // every variance zero it is zero, there are no effects to solve for, and
  // the model is fitted on its fixed effects alone, as the direct form fits
  // it.
  arma::uword nR() const{
    return w.off[d.nTerm];
  }

  // Absorbs the fixed effects from whitened records, and leaves out the
  // missing ones. Tin has one column per record and nT rows for each block.
  void absorb(arma::mat& Tin) const{
    if(!d.partial){
      Tin -= (Tin*d.fd.Q)*d.fd.Q.t();
      return;
    }
    eachRecord(Tin, proj);
    absorbFixed(Tin);
  }

  // Whitens records with missing values, given on the scale of the traits,
  // and absorbs the fixed effects from them
  void whitenAbsorb(arma::mat& Tin) const{
    eachRecord(Tin, white);
    absorbFixed(Tin);
  }

  // Whitened residuals, one block of nT rows, to P*y
  arma::mat unwhiten(const arma::mat& Ein) const{
    if(!d.partial){
      return w.Linv.t()*Ein;
    }
    arma::mat out = Ein;
    eachRecord(out, whiteT);
    return out;
  }

  // Generalized least squares estimates of the fixed effects with missing
  // records, from the records less the genetic values, on the scale of the
  // traits. They are for the basis of each trait's own design, trait by
  // trait.
  arma::vec fixedPartial(arma::mat Rin) const{
    eachRecord(Rin, white);
    return arma::solve(arma::trimatu(Rf), Uf.t()*arma::vectorise(Rin));
  }

  // Products with the coefficient matrix, out[b] = (I+F'*W'*S*W*F)*in[b],
  // with the effects of every term stacked in the rows of each block. The
  // blocks share one pass over the genotypes: multTerms and multTermsT treat
  // each block's traits as further traits, nT rows of the workspace for
  // each block, in the order of in.
  void applyCoef(std::vector<arma::mat>& out,
                 const std::vector<const arma::mat*>& in){
    const std::vector<arma::uword>& off = w.off;
    const arma::uword nT = d.nT;
    const arma::uword nB = in.size();
    sizeWork(nT*nB);
    for(arma::uword t=0; t<d.nTerm; ++t){
      if(off[t+1]==off[t]){
        Ut[t].zeros();
      }else if(nB==1){
        Ut[t] = w.F[t]*in[0]->rows(off[t], off[t+1]-1);
      }else{
        for(arma::uword b=0; b<nB; ++b){
          Ut[t].rows(b*nT, b*nT+nT-1) = w.F[t]*in[b]->rows(off[t],
                                                           off[t+1]-1);
        }
      }
    }
    rowsTerms(Tt, Ut);
    absorb(Tt); // S applied to each trait
    rowsTermsT(Wt, Tt);
    for(arma::uword b=0; b<nB; ++b){
      out[b] = *in[b];
      for(arma::uword t=0; t<d.nTerm; ++t){
        if(off[t+1]==off[t]){
          continue;
        }
        if(nB==1){
          out[b].rows(off[t], off[t+1]-1) += w.F[t].t()*Wt[t];
        }else{
          out[b].rows(off[t], off[t+1]-1) +=
            w.F[t].t()*Wt[t].rows(b*nT, b*nT+nT-1);
        }
      }
      project(out[b]);
    }
  }

  // Products with the inverse of the preconditioner, Z[b] = P^-1*R[b]. With
  // more than one block the deflation is applied to all of them together by
  // applyDeflationMulti, which reads W once and gives each block exactly the
  // result applyDeflation gives it on its own.
  void precondition(std::vector<arma::mat*>& Z,
                    const std::vector<const arma::mat*>& R) const{
    const arma::uword nB = R.size();
    if(defl.W.n_cols==0){
      for(arma::uword b=0; b<nB; ++b){
        applyScale(*Z[b], *R[b], P);
      }
    }else if(nB==1){
      applyDeflatedPrecond(*Z[0], *R[0], defl, d.nThreads);
    }else{
      // One row of V for each block, its scaled residual laid out as the rows
      // of W are, direction within marker
      const arma::uword nR = R[0]->n_rows;
      const arma::uword nLoci = R[0]->n_cols;
      arma::mat V(nB, nR*nLoci);
      for(arma::uword b=0; b<nB; ++b){
        arma::mat Vb = *R[b];
        Vb.each_col() %= defl.sqrtS;
        V.row(b) = arma::vectorise(Vb).t();
      }
      arma::mat S = arma::repmat(defl.shrink, 1, nB);
      applyDeflationMulti(V, defl.W, S, d.nThreads);
      for(arma::uword b=0; b<nB; ++b){
        *Z[b] = arma::reshape(V.row(b), nR, nLoci);
        Z[b]->each_col() %= defl.sqrtS;
      }
    }
    for(arma::uword b=0; b<nB; ++b){
      project(*Z[b]);
    }
  }

  // Removes the directions the records cannot see, see deflateUnseen
  void project(arma::mat& R) const{
    deflateUnseen(R, nullBasis, anyNull);
  }

  // The right hand sides F'*W'*Tt' for whitened records Tt, which the
  // caller has already absorbed the fixed effects from. Tt has nT rows for
  // each block, one per trait, and the result one matrix per block.
  std::vector<arma::mat> rhsBlocks(const arma::mat& Tin){
    const std::vector<arma::uword>& off = w.off;
    const arma::uword nT = d.nT;
    const arma::uword nB = (nT>0) ? Tin.n_rows/nT : 0;
    sizeWork(Tin.n_rows);
    rowsTermsT(Wt, Tin);
    std::vector<arma::mat> Bt(nB);
    for(arma::uword b=0; b<nB; ++b){
      Bt[b].set_size(nR(), d.nLoci);
      for(arma::uword t=0; t<d.nTerm; ++t){
        if(off[t+1]==off[t]){
          continue;
        }
        if(nB==1){
          Bt[b].rows(off[t], off[t+1]-1) = w.F[t].t()*Wt[t];
        }else{
          Bt[b].rows(off[t], off[t+1]-1) =
            w.F[t].t()*Wt[t].rows(b*nT, b*nT+nT-1);
        }
      }
      project(Bt[b]);
    }
    return Bt;
  }

  // The right hand side of a single block, Tt holding one row per trait
  arma::mat rhs(const arma::mat& Tin){
    std::vector<arma::mat> Bt = rhsBlocks(Tin);
    return std::move(Bt[0]);
  }

  // The genetic values W*U of every term's effects Uin, into Tout, with one
  // row of each for every trait of every block
  void fitted(arma::mat& Tout, const std::vector<arma::mat>& Uin){
    sizeWork(Uin[0].n_rows);
    rowsTerms(Tout, Uin);
  }

  // Solves the equations for each A[b] from the right hand side B[b], with
  // tolerance tol(b), from A as given when warm is set; see restartedPCG
  PcgReport solveBlocks(std::vector<arma::mat>& A,
                        const std::vector<arma::mat>& B, const arma::vec& tol,
                        bool warm, arma::uword maxIter){
    auto coef = [this](std::vector<arma::mat>& out,
                       const std::vector<const arma::mat*>& in){
      applyCoef(out, in);
    };
    auto prec = [this](std::vector<arma::mat*>& Z,
                       const std::vector<const arma::mat*>& R){
      precondition(Z, R);
    };
    auto proj = [this](arma::mat& R){
      project(R);
    };
    // The largest diagonal entry of the coefficient matrix, a lower bound on
    // its norm, for judging when a residual is at rounding level. Rounding
    // in a product with the coefficient matrix grows with the matrix times
    // the effects, not with the product, which is far smaller when the
    // effects cancel.
    return restartedPCG(A, B, tol, warm, coef, prec, proj, P.lamMax,
                        maxIter);
  }

  // Solves the equations for At from the single right hand side Bt, to the
  // tolerance of the final solve, from A0 if one is given and otherwise
  // from zero
  PcgStatus solve(arma::mat& At, const arma::mat& Bt, arma::uword maxIter,
                  const arma::mat* A0=nullptr){
    std::vector<arma::mat> A(1), B(1, Bt);
    arma::vec tol(1);
    tol(0) = 1.0e-8;
    if(A0!=nullptr){
      A[0] = *A0;
      project(A[0]);
    }
    PcgReport report = solveBlocks(A, B, tol, A0!=nullptr, maxIter);
    At = std::move(A[0]);
    return report.status[0];
  }

private:
  // With missing records, for each pattern of recorded traits, the projector
  // Pi and Le'*R with its transpose, and the basis of the fixed effects with
  // the triangular factor of the design it was found from. Uf has a row for
  // each trait within each record.
  std::vector<arma::mat> proj, white, whiteT;
  arma::mat Uf, Rf;

  void setProjectors(const std::string& name){
    const arma::uword nT = d.nT;
    for(const arma::uvec& o : d.patternTraits){
      arma::mat Pq(nT, nT, arma::fill::zeros), Wq(nT, nT, arma::fill::zeros);
      if(o.n_elem>0){
        arma::mat Qo, Ro, RoInvT;
        arma::mat Lo = w.Le.rows(o);
        if(!arma::qr_econ(Qo, Ro, Lo.t()) ||
           !arma::inv(RoInvT, arma::trimatl(Ro.t()))){
          Rcpp::stop("%s: Ve must be positive definite", name.c_str());
        }
        Pq = Qo*Qo.t();
        Wq.cols(o) = Qo*RoInvT;
      }
      proj.push_back(Pq);
      white.push_back(Wq);
      whiteT.push_back(Wq.t());
    }
    arma::uword nFix = 0;
    for(const FixedDesign& f : d.fdTrait){
      nFix += f.Q.n_cols;
    }
    arma::mat D(nT*d.nInd, nFix, arma::fill::zeros);
    arma::uword col = 0;
    for(arma::uword j=0; j<nT; ++j){
      const arma::mat& Qj = d.fdTrait[j].Q;
      for(arma::uword c=0; c<Qj.n_cols; ++c, ++col){
        for(arma::uword r=0; r<Qj.n_rows; ++r){
          arma::uword i = d.obs[j](r);
          const double* wj = white[d.pattern(i)].colptr(j);
          for(arma::uword a=0; a<nT; ++a){
            D(nT*i+a,col) = wj[a]*Qj(r,c);
          }
        }
      }
    }
    if(!arma::qr_econ(Uf, Rf, D)){
      Rcpp::stop("%s: QR decomposition of the fixed effects failed",
                 name.c_str());
    }
  }

  // Multiplies each record's values, in every block, by the matrix of its
  // pattern. Each record is on its own, so the result does not depend on the
  // number of threads.
  void eachRecord(arma::mat& Tin, const std::vector<arma::mat>& M) const{
    const arma::uword nT = d.nT;
    const arma::uword nB = Tin.n_rows/nT;
#ifdef _OPENMP
#pragma omp parallel num_threads(d.nThreads)
#endif
    {
      std::vector<double> y(nT);
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
      for(arma::uword i=0; i<Tin.n_cols; ++i){
        const double* m = M[d.pattern(i)].memptr();
        double* x = Tin.colptr(i);
        for(arma::uword b=0; b<nB; ++b, x+=nT){
          std::fill(y.begin(), y.end(), 0.0);
          for(arma::uword c=0; c<nT; ++c){
            for(arma::uword r=0; r<nT; ++r){
              y[r] += m[r+c*nT]*x[c];
            }
          }
          std::copy(y.begin(), y.end(), x);
        }
      }
    }
  }

  // Tin-Uf*Uf'*Tin for each block, laid out as the rows of Uf are
  void absorbFixed(arma::mat& Tin) const{
    const arma::uword nT = d.nT;
    const arma::uword nB = Tin.n_rows/nT;
    arma::mat Z(nT*Tin.n_cols, nB);
    for(arma::uword i=0; i<Tin.n_cols; ++i){
      for(arma::uword b=0; b<nB; ++b){
        for(arma::uword a=0; a<nT; ++a){
          Z(nT*i+a,b) = Tin(nT*b+a,i);
        }
      }
    }
    Z -= Uf*(Uf.t()*Z);
    for(arma::uword i=0; i<Tin.n_cols; ++i){
      for(arma::uword b=0; b<nB; ++b){
        for(arma::uword a=0; a<nT; ++a){
          Tin(nT*b+a,i) = Z(nT*i+a,b);
        }
      }
    }
  }

  arma::mat tabs;
  std::vector<arma::mat> Ut, Wt;
  arma::mat Tt;
  arma::mat Tg; // values of the distinct genotypes, see termsOnRecords
  std::vector<arma::mat> parentT, parentTabs; // the same for d.parents

  // The products of termsOnRecords and termsTOnRecords for a model split
  // into its parents' terms. A record's result is the sum of its parents'
  // values, always added in the order of the terms.
  void parentsOnRecords(arma::mat& Tout, const std::vector<arma::mat>& Uin){
    const arma::uword nRow = Tout.n_rows;
    const arma::uword nPar = d.parents.size();
    parentT.resize(nPar);
    parentTabs.resize(nPar);
    for(arma::uword t=0; t<nPar; ++t){
      const ParentTerm& pt = d.parents[t];
      parentT[t].set_size(nRow, pt.nValue);
      parentTabs[t].set_size(tableRows(nRow, 1), pt.planes.n_cols);
      const std::vector<arma::mat> Up(1, Uin[t]);
      multTerms(parentT[t], pt.planes, pt.ploidy, pt.terms, pt.offset, Up,
                parentTabs[t], d.nThreads);
    }
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(d.nThreads)
#endif
    for(arma::uword i=0; i<d.nInd; ++i){
      double* out = Tout.colptr(i);
      std::fill(out, out+nRow, 0.0);
      for(arma::uword t=0; t<nPar; ++t){
        const double* v = parentT[t].colptr(d.parents[t].valueOf(i));
        for(arma::uword r=0; r<nRow; ++r){
          out[r] += v[r];
        }
      }
    }
  }

  void parentsTOnRecords(std::vector<arma::mat>& Wout, const arma::mat& Tin){
    const arma::uword nPar = d.parents.size();
    parentT.resize(nPar);
    for(arma::uword t=0; t<nPar; ++t){
      const ParentTerm& pt = d.parents[t];
      parentT[t].zeros(Tin.n_rows, pt.nValue);
      for(arma::uword i=0; i<d.nInd; ++i){
        parentT[t].col(pt.valueOf(i)) += Tin.col(i);
      }
      std::vector<arma::mat> Wp(1);
      Wp[0].set_size(Tin.n_rows, d.nLoci);
      multTermsT(Wp, pt.planes, pt.ploidy, pt.terms, pt.offset, parentT[t],
                 d.nThreads);
      Wout[t] = Wp[0];
    }
  }

  // multTerms for the records, taken over the distinct genotypes and each
  // genotype's values copied to its records, see mergeGenotypes. Without
  // repeated genotypes the product is taken on the records directly.
  void termsOnRecords(arma::mat& Tout, const std::vector<arma::mat>& Uin,
                      arma::mat& tabsWork){
    if(!d.parents.empty()){
      parentsOnRecords(Tout, Uin);
      return;
    }
    if(d.nGeno==d.nInd){
      multTerms(Tout, d.planes, d.ploidy, d.terms, d.offset, Uin, tabsWork,
                d.nThreads);
      return;
    }
    Tg.set_size(Tout.n_rows, d.nGeno);
    multTerms(Tg, d.planes, d.ploidy, d.terms, d.offset, Uin, tabsWork,
              d.nThreads);
    const arma::uword nRow = Tout.n_rows;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(d.nThreads)
#endif
    for(arma::uword i=0; i<d.nInd; ++i){
      std::copy(Tg.colptr(d.genoOf(i)), Tg.colptr(d.genoOf(i))+nRow,
                Tout.colptr(i));
    }
  }

  // multTermsT for the records, with each genotype's records summed in
  // record order before a product over the distinct genotypes
  void termsTOnRecords(std::vector<arma::mat>& Wout, const arma::mat& Tin){
    if(!d.parents.empty()){
      parentsTOnRecords(Wout, Tin);
      return;
    }
    if(d.nGeno==d.nInd){
      multTermsT(Wout, d.planes, d.ploidy, d.terms, d.offset, Tin,
                 d.nThreads);
      return;
    }
    Tg.zeros(Tin.n_rows, d.nGeno);
    for(arma::uword i=0; i<d.nInd; ++i){
      Tg.col(d.genoOf(i)) += Tin.col(i);
    }
    multTermsT(Wout, d.planes, d.ploidy, d.terms, d.offset, Tg, d.nThreads);
  }

  // Sizes the workspace for nRow rows of traits, nT for each block. Only a
  // change of size reallocates it, and every product overwrites what it
  // uses, so nothing needs clearing.
  // multTerms and multTermsT over every row of Ut or Tin. The fixed loops
  // take at most maxFixedTraits rows, and a product with more took the
  // general loops, which cost about twice as much per row: at 20,000 records
  // and 4,000 markers a product took 0.036 seconds with 8 rows and 0.084 with
  // 9. A wider product is therefore taken maxFixedTraits rows at a time, each
  // a pass over the genotypes of its own. Each row's result depends only on
  // that row, so the passes give what one would, up to the order of the sums
  // within the fixed loops.
  bool chunkRows(arma::uword nRow) const{
    return (nRow>maxFixedTraits) &&
      fixedTemplated(d.ploidy, maxFixedTraits, d.terms);
  }

  void rowsTerms(arma::mat& Tout, const std::vector<arma::mat>& Uin){
    const arma::uword nRow = Uin[0].n_rows;
    if(!chunkRows(nRow)){
      termsOnRecords(Tout, Uin, tabs);
      return;
    }
    std::vector<arma::mat> Uc(d.nTerm);
    arma::mat Tc, tabc;
    for(arma::uword r0=0; r0<nRow; r0+=maxFixedTraits){
      const arma::uword r1 = std::min(nRow, r0+maxFixedTraits);
      for(arma::uword t=0; t<d.nTerm; ++t){
        Uc[t] = Uin[t].rows(r0, r1-1);
      }
      Tc.set_size(r1-r0, d.nInd);
      tabc.set_size(tableRows(r1-r0, d.nTerm), d.planes.n_cols);
      termsOnRecords(Tc, Uc, tabc);
      Tout.rows(r0, r1-1) = Tc;
    }
  }

  void rowsTermsT(std::vector<arma::mat>& Wout, const arma::mat& Tin){
    const arma::uword nRow = Tin.n_rows;
    if(!chunkRows(nRow)){
      termsTOnRecords(Wout, Tin);
      return;
    }
    std::vector<arma::mat> Wc(d.nTerm);
    for(arma::uword r0=0; r0<nRow; r0+=maxFixedTraits){
      const arma::uword r1 = std::min(nRow, r0+maxFixedTraits);
      for(arma::uword t=0; t<d.nTerm; ++t){
        Wc[t].set_size(r1-r0, d.nLoci);
      }
      termsTOnRecords(Wc, Tin.rows(r0, r1-1));
      for(arma::uword t=0; t<d.nTerm; ++t){
        Wout[t].rows(r0, r1-1) = Wc[t];
      }
    }
  }

  void sizeWork(arma::uword nRow){
    if((Tt.n_rows==nRow) && (Tt.n_cols==d.nInd) &&
       (tabs.n_rows==tableRows(nRow, d.nTerm))){
      return;
    }
    tabs.set_size(tableRows(nRow, d.nTerm), d.planes.n_cols);
    for(arma::uword t=0; t<d.nTerm; ++t){
      Ut[t].set_size(nRow, d.nLoci);
      Wt[t].set_size(nRow, d.nLoci);
    }
    Tt.set_size(nRow, d.nInd);
  }
};

// REML on every record, for one trait or several, by average information
// with Monte Carlo traces, every solve done by the PCG of FastMKSystem. It
// takes the place of a direct REML fit on a subset of records, whose memory
// and time grew with the square and the cube of the subset: on 20,000
// records and 4,000 markers that fit took 236 seconds and 13.7 GB for two
// traits of RRBLUP_D, and needed 32 GB for two of RRBLUP_SCA.
//
// The model is vec(Y) with covariance V = sum_k Vu_k (x) K_k + Ve (x) I, for
// t traits, K_k = M_k*M_k', and Vu_k and Ve unstructured t by t matrices.
// With Py = P*vec(Y) laid out as an n by t matrix, the derivative of the
// REML log-likelihood with respect to the element (a,b) of Vu_k, for a
// symmetric unit matrix E_ab, is half of
//
//   vec(Py)'*(E_ab (x) K_k)*vec(Py) - tr(P*(E_ab (x) K_k))
//
// The quadratic is the (a,b) element of Z_k'*Z_k, Z_k = M_k'*Py, and for Ve of
// Py'*Py.
//
// Traces. The trace equals the expected value of the same quadratic for
// records y* simulated from the model, because E[y*'*P*D*P*y*] =
// tr(P*D*P*V) = tr(P*D) for any D. So every trace is the mean over the
// simulated records of the quadratic the score uses. For one trait this is
// the "pred" form of the Monte Carlo trace (Garcia-Cortes et al. 1995), in
// which tr(C^kk) = m_k*theta_k - E||u*hat_k||^2 for the prediction error
// variance C^kk: the better of the two forms at low reliability (Hickey et
// al. 2009, Genet Sel Evol 41:23), and a prototype found the other, the
// "pev" form, far worse there. The identity sum_g tr(V_g*T_g) = tr(P*V) =
// t*(n-rank(X)) for the trace matrices T_g holds exactly. For one trait it
// gives the residual trace, which keeps the overall scale right however
// noisy the other traces are, and on the boundary kept the error variance
// where the samples' own estimate let it stray by up to 2 percent. For
// several traits it pins down only one combination of the residual
// parameters, and the samples give them all.
//
// On the whitened scale of FastMKSystem the effects of term k are
// U_k' = Le*F_k*A_k and the residuals E = Et'*Le' for the whitened
// residuals Et. With the BLUP identity U_k = Z_k*Vu_k, Z_k' = Le^-T*F_k^+'*A_k,
// where F_k^+' = F_k*(F_k'*F_k)^-1, so Z_k comes from the solution without a
// pass over the genotypes, and Py = E*Ve^-1 = Et'*Le^-1.
//
// Simulation. The records are simulated on the whitened scale as
// sum_k H_k*z_k*M_k' + z_e, with H_k the symmetric square root of F_k*F_k',
// the covariance of term k on that scale, and z_k and z_e independent
// Rademacher deviates, each -1 or 1, with t rows for each sample. The
// traces need only the simulated records' mean of zero and covariance V,
// which any deviates of mean zero and variance one give. Each quadratic is
// z'*B*z for the stacked deviates z, and Rademacher deviates take from its
// variance the part that comes from the diagonal of B, which standard normal
// ones leave in (Hutchinson 1990, Commun Stat Simul Comput 19:433), at no
// cost. Over 40 seeds of runMacs families with 4,000 records and 20,000
// markers, they lowered the mean of one less the correlation of RRBLUP_D's
// predictions with those of the direct fit by 11 percent at h2 0.3 and 28
// percent at 0.6, and that of RRBLUP not at all, as the exact variances of
// the quadratics predict. They are drawn once per fit and
// rescaled at every iteration, as common random numbers, so the iteration
// is deterministic given the draws and settles on a fixed point instead of
// wandering with fresh noise; the symmetric square root changes smoothly
// with the components, so that fixed point is smooth too. Gao et al. 2026
// (doi:10.31274/wcgalp.24005) and Bermann et al. 2025 (Genet Sel Evol 57:63)
// use five samples, and a prototype found five as accurate as ten, so five
// are the least. Four were enough on RRBLUP_D at 20,000 records, but on
// 2,000 records the worst of five seeds fell from a correlation with the
// predictions of the direct fit of 0.9996 to 0.997. Fewer records take more
// samples, up to fifty, as fastRemlControl in R/GS.R sets, because five
// cost accuracy on a few hundred records or fewer. Products wider than
// maxFixedTraits rows are taken in passes of that many, see rowsTerms. The
// deviates come from substreams of a generator seeded from R's state, one
// for each block of markers of each term and each block of records, with
// the blocks fixed by the size of the problem, so the draws and the fit do
// not depend on the number of threads.
//
// Average information. With the working variates f_ab = (E_ab (x) K_k)*Py
// and (E_ab (x) I)*Py, as n by t matrices, the average information is half of
// f'*P*f. On the whitened scale, P = (Le^-T (x) I)*(S - S*W*F*C^-1*F'*W'*S)*
// (Le^-1 (x) I), so f_i'*P*f_j = <S*f_i~, S*f_j~> - b_i'*C^-1*b_j with
// f~ = f*Le^-T and b = F'*W'*S*f~. The standard step needs one solve with a
// block of t rows for each free parameter; the augmented step of Stranden
// et al. 2024 (Genet Sel Evol 56:73), the default, needs one solve whose
// products take one pass of t rows, see below.
//
// Tolerances. No solve during the iterations needs the accuracy of the
// final one. The simulated records only feed the traces and the records
// only the score, so each is solved to a tolerance that tightens with the
// last change in the components, as in an inexact Newton method. A fixed
// loose tolerance there leaves an error in the traces that changes from one
// iteration to the next, and the iteration then never settles. The
// average information sets the step but not the point the iteration settles
// on, so it is solved to a fixed loose tolerance, 1e-2, which gave the same
// components to five figures as 1e-3 and 5 to 8 percent less time. On
// RRBLUP_D at 8,000 to 50,000 records the adaptive tolerances took 35 to 40
// percent less work than solving everything to 1e-8, with the same
// components to six figures and the same number of iterations; a scale of
// 1e-2 on the simulated records stalled the iteration in a prototype.
//
// Steps. There is no likelihood under PCG, because log|C| is not available,
// so a step cannot be tested for an increase. The components are moved by
// Fisher scoring on the elements of the matrices, on the traits standardized
// by their residual standard deviations, whose average information is
// positive definite, so the step points uphill however far it is from the
// optimum. Each matrix is kept positive semidefinite by an eigenvalue floor
// with an active set over the eigenvectors at it, and the size of a step is
// capped and damped when steps reverse; see the iteration below. For one
// trait the eigenvectors are the components themselves, and this is the
// floor and active set of each variance. An EM step is taken if the step
// cannot be formed.
//
// Missing records. FastMKSystem puts another projector in the place of S, and
// every expression above holds with it. The quadratics and working variates
// of Ve pair only the traits a record has, so for two traits never recorded
// together both are zero: the likelihood does not depend on their error
// covariance. That element is left out of the step and set by
// maxDetCompletion after it.
//
// Starting values. Without start, half of each trait's residual variance
// goes to the error and half is shared among the terms, see below. With
// start, the components there are the starting values instead, as when an
// earlier fit is refitted on a new generation, raised off the boundary by
// floorStart. The floors of the components and the deviates drawn do not
// depend on the start, so a warm start changes only the path to the fixed
// point and how soon the test below stops on it.
//
// Convergence. The fit stops when the largest change in an element of a
// component's contribution to the covariance of a record, relative to the
// geometric mean of the two traits' variances there, falls below a
// tolerance, 1e-2 by default, in two iterations in a row, and the distance
// still to go is below it too, as projected from the rate at which those
// two changes shrank. One small change is not enough: on two traits of
// RRBLUP_GCA with 20,000 records and 500 markers, the change fell from
// 0.14 to 0.0097 at the third iteration and then stayed near 0.01 for six
// more, while the first maternal variance was still 63 percent short of
// the direct REML's, and a fit stopped there predicted with a correlation
// of 0.917 with the direct fit. Two small changes are not enough either,
// because that plateau is a crawl, which the projection tells from
// convergence: it stops the fit after 10 or 11 iterations with a
// correlation of 0.9999. A relative change in the component itself
// never settles for one heading to zero. The tolerance is loose because the
// components carry Monte Carlo error of a few percent, so iterating further
// only polishes a fixed point no better than that: on RRBLUP_D, 1e-2 rather
// than 1e-4 moved the variances by 0.1 percent or less, left the
// predictions' correlation with those of the direct fit the same to six
// digits, and saved 10 to 14 percent of the time. The tests of the exact
// traces set it far tighter, to compare the fixed point with the direct
// REML.

// The tolerance the simulated records are solved to is
// max(pcgTol, min(mcTolMax, mcTolScale*change)) for the last change, and
// the records are solved the same way with recTolMax and recTolScale. The
// working variates are solved to aiTol. The augmented solve is held to
// max(augTolMin, min(augTolMax, augTolScale*change)) in the energy of its
// error, see solveAug.
//
// The simulated records set the length of the main solve: they are solved
// together with the records in passes of all their rows, and the records
// go on alone only in cheap passes of one row for a few iterations more.
// They are held loosely because they only estimate the traces, whose Monte
// Carlo error with five samples is a few percent, and because the
// tolerance follows the change it is already tight in the last iterations,
// which decide the fixed point. Over RRBLUP, RRBLUP_D and RRBLUP_SCA with
// 1,000 to 100,000 records, 4,000 or 20,000 markers, h2 from 0.1 to 0.6
// and one or two traits, 3e-2 rather than 1e-3 for both took 13 to 20
// percent less REML time with the same number of REML iterations in every
// case, and moved the variances by 2e-4 or less, against 2 to 10 percent
// between seeds. 1e-1 took 17 to 27 percent less, still with no more
// iterations, but moved the variances by up to 5e-4; 3e-2 leaves a margin
// below a setting not yet seen to fail. Holding the records themselves
// more loosely saved only 2 to 4 percent, since it only shortens their
// passes of one row.
const double mcTolMax = 3.0e-2;
const double mcTolScale = 3.0e-2;
const double recTolMax = 1.0e-3;
const double recTolScale = 1.0e-4;
const double aiTol = 1.0e-2;
const double augTolMin = 1.0e-10;
const double augTolMax = 1.0e-4;
const double augTolScale = 1.0e-2;
// The largest step of the REML, see fastMKReml
const double maxRemlStep = 0.3;
const double pcgTol = 1.0e-8;

// The settings of the REML fit on every record, which fastRemlControl in
// R/GS.R builds from its defaults and hidden options, so that the tests can
// check the Monte Carlo traces against exact ones and the iteration can be
// followed: the number of samples, the most iterations, whether the traces
// are exact, whether the iteration is reported, and the tolerance of the
// test of convergence.
struct McRemlControl{
  arma::uword nMC = 5;
  arma::uword maxIter = 20;
  bool exact = false;
  bool verbose = false;
  double tol = 1.0e-2;
  bool augmented = false;
};

McRemlControl mcRemlControl(const arma::vec& control){
  if((control.n_elem!=5) && (control.n_elem!=6)){
    Rcpp::stop("remlControl must have five or six elements");
  }
  McRemlControl ctrl;
  if(!(control(0)>=1.0) || !(control(1)>=1.0)){
    Rcpp::stop("the REML samples and iterations must be at least one");
  }
  ctrl.nMC = arma::uword(control(0));
  ctrl.maxIter = arma::uword(control(1));
  ctrl.exact = control(2)!=0.0;
  ctrl.verbose = control(3)!=0.0;
  if(!(control(4)>0.0)){
    Rcpp::stop("the REML tolerance must be positive");
  }
  ctrl.tol = control(4);
  ctrl.augmented = (control.n_elem==6) && (control(5)!=0.0);
  return ctrl;
}

// The Rademacher deviates of the simulated records: Zu[t] holds term
// t's effects, one row per sample and one column per marker, and Ze the
// errors, one row per sample and one column per record
struct McDraws{
  std::vector<arma::mat> Zu;
  arma::mat Ze;
};

McDraws mcDraws(arma::uword nTerm, arma::uword nLoci, arma::uword nInd,
                arma::uword nMC, int nThreads){
  McDraws draws;
  draws.Zu.resize(nTerm);
  for(arma::uword t=0; t<nTerm; ++t){
    draws.Zu[t].set_size(nMC, nLoci);
  }
  draws.Ze.set_size(nMC, nInd);
  const arma::uword nBlockM = countBlocks(nLoci);
  const arma::uword nBlockR = countBlocks(nInd);
  const arma::uword nWork = nTerm*nBlockM+nBlockR;
  // One substream for each work item, walked as clone(1) of the last, which
  // reaches each stream with one jump, see cloneStream
  dqrng::rng64_t baseRng = alphasimrRng::createRng();
  std::vector<alphasimrRng::rngPtr> rngs;
  rngs.reserve(nWork);
  rngs.push_back(baseRng->clone(1));
  for(arma::uword i=1; i<nWork; ++i){
    rngs.push_back(rngs[i-1]->clone(1));
  }
  if(nWork<static_cast<arma::uword>(nThreads)){
    nThreads = static_cast<int>(nWork);
  }
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nThreads)
#endif
  for(arma::uword work=0; work<nWork; ++work){
    alphasimrRng::rngEngine& rng = *rngs[work];
    arma::mat* Z;
    arma::uword start, stop;
    if(work<nTerm*nBlockM){
      arma::uword t = work/nBlockM;
      arma::uword b = work%nBlockM;
      Z = &draws.Zu[t];
      start = blockStart(nLoci, nBlockM, b);
      stop = blockStart(nLoci, nBlockM, b+1);
    }else{
      arma::uword b = work-nTerm*nBlockM;
      Z = &draws.Ze;
      start = blockStart(nInd, nBlockR, b);
      stop = blockStart(nInd, nBlockR, b+1);
    }
    arma::vec z = alphasimrRng::rsignVec((stop-start)*nMC, rng);
    for(arma::uword j=start; j<stop; ++j){
      for(arma::uword s=0; s<nMC; ++s){
        (*Z)(s,j) = z((j-start)*nMC+s);
      }
    }
  }
  return draws;
}

// What the REML fit on every record leaves for the final solve: the
// components, and each term's effects from the last solve, t by m, to start
// the final solve from
struct McRemlResult{
  std::vector<arma::mat> Vu;
  arma::mat Ve;
  std::vector<arma::mat> U;
};

// The symmetric square root of a positive semidefinite matrix
arma::mat sqrtPsd(const arma::mat& A){
  arma::vec val;
  arma::mat vec;
  if(!arma::eig_sym(val, vec, 0.5*(A+A.t()))){
    Rcpp::stop("fast mode REML: decomposition of a covariance failed");
  }
  val = sqrt(arma::clamp(val, 0.0, arma::datum::inf));
  arma::mat out = vec*arma::diagmat(val)*vec.t();
  return 0.5*(out+out.t());
}

McRemlResult fastMKReml(const FastMKData& d, arma::uword nPrecond,
                        arma::uword maxRank, arma::uword maxIter,
                        const McRemlControl& ctrl,
                        const FastMKFit* start,
                        const std::string& name){
  const arma::uword k = d.nTerm;
  const arma::uword t = d.nT;
  const arma::uword n = d.nInd;
  const arma::uword m = d.nLoci;
  const arma::mat& Q = d.fd.Q;
  const double dn = double(n);
  const double rankX = double(Q.n_cols);
  const arma::uword nMat = k+1;
  arma::uvec rowIdx, colIdx;
  paramIndex(t, rowIdx, colIdx);
  const arma::uword nPar = rowIdx.n_elem;

  // The responses with the fixed effects absorbed, S*Y
  arma::mat Ya = d.Yc-Q*(Q.t()*d.Yc);
  if(d.partial){
    // Each trait on its own records, and zero where it is missing
    Ya.zeros();
    for(arma::uword j=0; j<t; ++j){
      const arma::mat& Qj = d.fdTrait[j].Q;
      arma::vec yj = d.Yc.col(j);
      arma::vec yo = yj.elem(d.obs[j]);
      yo -= Qj*(Qj.t()*yo);
      for(arma::uword r=0; r<yo.n_elem; ++r){
        Ya(d.obs[j](r),j) = yo(r);
      }
    }
  }
  // The elements of Ve the likelihood depends on, in the order of paramIndex
  std::vector<bool> ident(nPar, true);
  bool allIdent = true;
  if(d.partial){
    for(arma::uword p=0; p<nPar; ++p){
      ident[p] = d.nShared(rowIdx(p), colIdx(p))>0;
      allIdent = allIdent && ident[p];
    }
  }
  // Sets the other elements of Ve, if the result keeps its eigenvalues at or
  // above fl
  auto complete = [&](arma::mat& Ve, double fl){
    if(allIdent) return;
    arma::mat Vc = Ve;
    arma::vec val;
    if(maxDetCompletion(Vc, d.nShared) && arma::eig_sym(val, Vc) &&
       (val.min()>=fl)){
      Ve = Vc;
    }
  };

  // Each term's contribution to the covariance of a record per unit of its
  // covariance, and the terms that can be estimated
  arma::vec contrib(nMat);
  std::vector<bool> est(nMat, true);
  arma::uword nEst = 0;
  for(arma::uword g=0; g<k; ++g){
    contrib(g) = arma::accu(d.stats.Dkl.row(g*k+g))/dn;
    est[g] = (contrib(g)>0.0) && std::isfinite(contrib(g));
    if(est[g]) ++nEst;
  }
  contrib(k) = 1.0;

  // Starting values as in the direct multiple trait REML: half of each
  // trait's residual variance after the fixed effects to the error, and half
  // shared among the terms on the scale of the records, every matrix with
  // the correlation among the residuals, or diagonal if that is singular
  arma::rowvec vy = arma::sum(arma::square(Ya), 0)/(dn-rankX);
  if(d.partial){
    for(arma::uword j=0; j<t; ++j){
      vy(j) *= (dn-rankX)/(double(d.obs[j].n_elem)-
                           double(d.fdTrait[j].Q.n_cols));
    }
  }
  for(arma::uword j=0; j<t; ++j){
    if(!(vy(j)>0.0) || !std::isfinite(vy(j))) vy(j) = 1.0;
  }
  arma::vec sd = sqrt(vy.t());
  arma::mat rho = arma::cor(Ya);
  if(d.partial){
    // Over the records two traits share, and zero when they share none
    for(arma::uword a=0; a<t; ++a){
      for(arma::uword b=0; b<t; ++b){
        arma::uvec both = arma::intersect(d.obs[a], d.obs[b]);
        arma::vec ya = Ya.col(a), yb = Ya.col(b);
        double len = arma::norm(ya.elem(both))*arma::norm(yb.elem(both));
        rho(a,b) = (len>0.0) ? arma::dot(ya, yb)/len : 0.0;
      }
    }
  }
  rho.diag().ones();
  if(!rho.is_finite()) rho = arma::eye(t, t);
  std::vector<arma::mat> V(nMat);
  {
    arma::mat Pr = arma::diagmat(sd)*rho*arma::diagmat(sd);
    arma::mat L;
    if(!arma::chol(L, Pr, "lower")){
      Pr = arma::diagmat(vy.t());
    }
    for(arma::uword g=0; g<k; ++g){
      V[g] = est[g] ? arma::mat(0.5/double(nEst)/contrib(g)*Pr) :
        arma::mat(t, t, arma::fill::zeros);
    }
    V[k] = (nEst>0) ? arma::mat(0.5*Pr) : Pr;
  }
  McRemlResult res;
  res.Vu.assign(V.begin(), V.begin()+k);
  res.Ve = V[k];
  if(nEst==0){
    if(!d.partial){
      res.Ve = Ya.t()*Ya/(dn-rankX);
      return res;
    }
    // With missing records the REML estimate has no closed form. The
    // starting value above is not it: it takes each trait's variance from
    // that trait's own records, and so ignores any selection of the
    // individuals it was recorded on. The direct REML is cheap without
    // marker effects, however many records there are, so it is used, with a
    // column of zeros in the place of the markers.
    arma::mat Yo(n, t);
    Yo.fill(arma::datum::nan);
    for(arma::uword j=0; j<t; ++j){
      for(arma::uword i : d.obs[j]){
        Yo(i,j) = d.Yc(i,j);
      }
    }
    Rcpp::List ans = solvePartialMV(Yo, d.X,
                                    arma::mat(n, 1, arma::fill::zeros),
                                    nullptr, 1000, 1.0e-6, nullptr, nullptr,
                                    name.c_str());
    res.Ve = Rcpp::as<arma::mat>(ans["Ve"]);
    return res;
  }
  // Ve is kept at or above a floor of 1e-8 of each trait's variance, on the
  // standardized scale
  const double veFloor = 1.0e-8;
  arma::mat Dsd = arma::diagmat(sd);
  arma::mat DsdInv = arma::diagmat(1.0/sd);
  // Factors on the standardized scale
  std::vector<arma::mat> Ls(nMat);
  for(arma::uword g=0; g<nMat; ++g){
    Ls[g] = est[g] ? lowerChol(DsdInv*V[g]*DsdInv) :
      arma::mat(t, t, arma::fill::zeros);
  }
  auto fromFactors = [&](){
    for(arma::uword g=0; g<nMat; ++g){
      arma::mat Vs = Ls[g]*Ls[g].t();
      if(g==k){
        complete(Vs, veFloor);
      }
      V[g] = Dsd*Vs*Dsd;
      V[g] = 0.5*(V[g]+V[g].t());
    }
  };
  fromFactors();
  // The floor of each term's eigenvalues on the standardized scale, 1e-8
  // of its largest starting eigenvalue
  arma::vec uFloor(nMat, arma::fill::zeros);
  for(arma::uword g=0; g<k; ++g){
    if(est[g]){
      uFloor(g) = 1.0e-8*arma::eig_sym(DsdInv*V[g]*DsdInv).max();
    }
  }
  // A supplied start replaces the default one only after the floors are set
  // from the default, so that the floors are the same however the fit starts
  if(start!=nullptr){
    for(arma::uword g=0; g<nMat; ++g){
      if(!est[g]) continue;
      const arma::mat& S = (g==k) ? start->Ve : start->Vu[g];
      Ls[g] = lowerChol(floorStart(DsdInv*S*DsdInv, DsdInv*V[g]*DsdInv));
    }
    fromFactors();
  }
  // The scale of each parameter on the standardized scale
  arma::vec wPar(nPar);
  for(arma::uword p=0; p<nPar; ++p){
    wPar(p) = sd(rowIdx(p))*sd(colIdx(p));
  }
  // The free parameters: every element of each matrix that can be estimated
  std::vector<arma::uword> freeMat;
  for(arma::uword g=0; g<nMat; ++g){
    if(est[g]) freeMat.push_back(g);
  }
  const arma::uword nFree = freeMat.size()*nPar;

  // With exact traces, each term's cross product over every record
  const arma::uword nMC = ctrl.exact ? 0 : ctrl.nMC;
  std::vector<arma::mat> K;
  if(ctrl.exact){
    arma::uvec all = arma::regspace<arma::uvec>(0, n-1);
    K.resize(k);
    for(arma::uword g=0; g<k; ++g){
      if(!est[g]) continue;
      arma::mat C = subsetCodes(d.planes, d.ploidy, m, d.terms[g],
                                arma::uvec(d.genoOf.elem(all)), d.nThreads);
      K[g] = (m<n) ? arma::mat(C*C.t()) : C;
    }
  }
  McDraws draws;
  if(nMC>0){
    draws = mcDraws(k, m, n, nMC*t, d.nThreads);
  }

  // The contribution of element (a,b) of matrix g to the covariance of a
  // record, relative to the geometric mean of the traits' variances there
  auto changeOf = [&](const std::vector<arma::mat>& Va,
                      const std::vector<arma::mat>& Vb){
    arma::mat Ptot(t, t, arma::fill::zeros);
    for(arma::uword g=0; g<nMat; ++g) Ptot += contrib(g)*Va[g];
    arma::vec sdP = sqrt(arma::clamp(Ptot.diag(), arma::datum::eps,
                                     arma::datum::inf));
    double ch = 0.0;
    for(arma::uword g=0; g<nMat; ++g){
      arma::mat dV = arma::abs(Va[g]-Vb[g])*contrib(g);
      dV /= sdP*sdP.t();
      ch = std::max(ch, dV.max());
    }
    return ch;
  };

  std::vector<arma::mat> A, Tsol;
  std::vector<arma::mat> Uprev; // each term's effects at the last solve
  double lastChange = 1.0;
  double prevChange = arma::datum::inf;
  arma::vec lastStep;
  double damp = 1.0;
  bool converged = false;
  bool solveCapped = false;
  arma::uword iter = 0;
  arma::uword passes = 0, products = 0;
  for(iter=1; iter<=ctrl.maxIter; ++iter){
    arma::uword augIters = 0;
    std::vector<arma::mat> Vu(V.begin(), V.begin()+k);
    FastMKSystem sys(d, Vu, V[k], nPrecond, maxRank, name);
    const Whitened& w = sys.w;
    const std::vector<arma::uword>& off = w.off;
    auto hasDir = [&](arma::uword g){ return off[g+1]>off[g]; };

    // The whitened records, absorbed: the real ones, then t rows for each
    // simulated set
    const arma::uword nB = 1+nMC;
    arma::mat Tt(nB*t, n);
    if(d.partial){
      arma::mat Yw = Ya.t();
      sys.whitenAbsorb(Yw);
      Tt.rows(0, t-1) = Yw;
    }else{
      Tt.rows(0, t-1) = w.Linv*Ya.t();
    }
    std::vector<arma::mat> H(k);
    if(nMC>0){
      std::vector<arma::mat> Us(k);
      for(arma::uword g=0; g<k; ++g){
        H[g] = hasDir(g) ? sqrtPsd(w.F[g]*w.F[g].t()) :
          arma::mat(t, t, arma::fill::zeros);
        Us[g].set_size(nMC*t, m);
        for(arma::uword s=0; s<nMC; ++s){
          Us[g].rows(s*t, s*t+t-1) = H[g]*draws.Zu[g].rows(s*t, s*t+t-1);
        }
      }
      arma::mat Ts(nMC*t, n);
      sys.fitted(Ts, Us);
      Ts += draws.Ze;
      sys.absorb(Ts);
      Tt.rows(t, nB*t-1) = Ts;
    }
    std::vector<arma::mat> B = sys.rhsBlocks(Tt);
    auto adaptiveTol = [&](double scale, double cap){
      return std::max(pcgTol, std::min(cap, scale*lastChange));
    };
    arma::vec tol(nB);
    tol.fill(adaptiveTol(mcTolScale, mcTolMax));
    tol(0) = adaptiveTol(recTolScale, recTolMax);
    // Start from the last solutions: the records' marker effects kept where
    // they were, on the new whitened scale, and the simulated ones as they
    // were
    bool warm = !A.empty();
    // The augmented step replaces the solve for the average information,
    // see below; the records are solved here either way. On 20,000 records
    // and 4,000 markers it took 23 to 68 percent less time than the
    // standard step, the more the more parameters there are: two traits of
    // RRBLUP_D 33 s rather than 43, and three traits of RRBLUP_SCA 27 s
    // rather than 84, with the same components.
    const bool aug = ctrl.augmented;
    if(warm){
      A[0].zeros(sys.nR(), m);
      for(arma::uword g=0; g<k; ++g){
        if(hasDir(g)){
          A[0].rows(off[g], off[g+1]-1) = w.Finv[g]*w.Linv*Uprev[g];
        }
      }
      for(arma::uword b=1; b<nB; ++b){
        if(A[b].n_rows!=sys.nR()) A[b].zeros(sys.nR(), m);
      }
      for(arma::uword b=0; b<nB; ++b) sys.project(A[b]);
    }else{
      A.resize(nB);
    }
    PcgReport rep = sys.solveBlocks(A, B, tol, warm, maxIter);
    solveCapped = solveCapped || !rep.status[0].converged;
    passes += rep.passes;
    products += rep.products;
    Uprev.assign(k, arma::mat());
    for(arma::uword g=0; g<k; ++g){
      Uprev[g] = hasDir(g) ?
        arma::mat(w.Le*(w.F[g]*A[0].rows(off[g], off[g+1]-1))) :
        arma::mat(t, m, arma::fill::zeros);
    }

    // Z_k' = Le^-T*F_k^+'*A_k for the records and every sample
    auto Zt = [&](arma::uword g, arma::uword b){
      return arma::mat(w.Linv.t()*(w.Finv[g].t()*
                                   A[b].rows(off[g], off[g+1]-1)));
    };
    // One pass forward: each term's whitened genetic values for the records,
    // M_k*Z_k for the working variates, and each sample's whitened genetic
    // values summed over the terms
    const arma::uword rG = k*t, rH = k*t, rS = nMC*t;
    const arma::uword nRow = rG+rH+rS;
    std::vector<arma::mat> Ui(k);
    std::vector<arma::mat> Zr(k);
    for(arma::uword g=0; g<k; ++g){
      Ui[g].zeros(nRow, m);
      if(!hasDir(g)) continue;
      Ui[g].rows(g*t, g*t+t-1) = w.F[g]*A[0].rows(off[g], off[g+1]-1);
      Zr[g] = Zt(g, 0);
      Ui[g].rows(rG+g*t, rG+g*t+t-1) = Zr[g];
      for(arma::uword s=0; s<nMC; ++s){
        Ui[g].rows(rG+rH+s*t, rG+rH+s*t+t-1) =
          w.F[g]*A[1+s].rows(off[g], off[g+1]-1);
      }
    }
    arma::mat Fw(nRow, n);
    sys.fitted(Fw, Ui);
    passes += 1;
    products += nRow;

    // The quadratics of the records and their expected values, the means
    // over the samples or, to check them, the exact traces
    std::vector<arma::mat> Dq(nMat), Dt(nMat);
    arma::mat Et = Tt.rows(0, t-1);
    {
      arma::mat G = Fw.rows(0, rG-1);
      sys.absorb(G);
      for(arma::uword g=0; g<k; ++g){
        if(hasDir(g)) Et -= G.rows(g*t, g*t+t-1);
      }
    }
    arma::mat Ze = sys.unwhiten(Et); // Py', t by n
    Dq[k] = Ze*Ze.t();
    for(arma::uword g=0; g<k; ++g){
      Dq[g] = hasDir(g) ? arma::mat(Zr[g]*Zr[g].t()) :
        arma::mat(t, t, arma::fill::zeros);
    }
    if(ctrl.exact){
      // P from V over every record, with the traits in blocks of n
      arma::mat Vfull = arma::kron(V[k], arma::eye(n, n));
      for(arma::uword g=0; g<k; ++g){
        if(est[g]) Vfull += arma::kron(V[g], K[g]);
      }
      arma::mat P;
      if(d.partial){
        // From the recorded values alone, with zeros for the rest
        arma::uword nObs = 0, nFix = 0;
        for(arma::uword j=0; j<t; ++j){
          nObs += d.obs[j].n_elem;
          nFix += d.fdTrait[j].Q.n_cols;
        }
        arma::uvec idx(nObs);
        arma::mat Xt(nObs, nFix, arma::fill::zeros);
        arma::uword r0 = 0, c0 = 0;
        for(arma::uword j=0; j<t; ++j){
          const arma::mat& Qj = d.fdTrait[j].Q;
          idx.subvec(r0, r0+Qj.n_rows-1) = d.obs[j]+j*n;
          Xt.submat(r0, c0, r0+Qj.n_rows-1, c0+Qj.n_cols-1) = Qj;
          r0 += Qj.n_rows;
          c0 += Qj.n_cols;
        }
        arma::mat Vi = arma::inv_sympd(arma::mat(Vfull.submat(idx, idx)));
        arma::mat ViX = Vi*Xt;
        P.zeros(n*t, n*t);
        P.submat(idx, idx) = Vi-ViX*arma::inv_sympd(arma::mat(Xt.t()*ViX))*
          ViX.t();
      }else{
        arma::mat Vi = arma::inv_sympd(Vfull);
        arma::mat Xt = arma::kron(arma::eye(t, t), Q);
        arma::mat ViX = Vi*Xt;
        P = Vi-ViX*arma::inv_sympd(Xt.t()*ViX)*ViX.t();
      }
      for(arma::uword g=0; g<nMat; ++g){
        Dt[g].zeros(t, t);
        if(!est[g]) continue;
        for(arma::uword a=0; a<t; ++a){
          for(arma::uword b=0; b<t; ++b){
            arma::mat Pab = P.submat(a*n, b*n, a*n+n-1, b*n+n-1);
            Dt[g](a,b) = (g<k) ? arma::accu(Pab%K[g]) : arma::trace(Pab);
          }
        }
        Dt[g] = 0.5*(Dt[g]+Dt[g].t());
      }
    }else{
      for(arma::uword g=0; g<nMat; ++g) Dt[g].zeros(t, t);
      arma::mat Gs = Fw.rows(rG+rH, nRow-1);
      sys.absorb(Gs);
      for(arma::uword s=0; s<nMC; ++s){
        arma::mat Es = Tt.rows((1+s)*t, (1+s)*t+t-1)-
          Gs.rows(s*t, s*t+t-1);
        arma::mat Zes = sys.unwhiten(Es);
        Dt[k] += Zes*Zes.t();
        for(arma::uword g=0; g<k; ++g){
          if(!hasDir(g)) continue;
          arma::mat Zs = Zt(g, 1+s);
          Dt[g] += Zs*Zs.t();
        }
      }
      for(arma::uword g=0; g<nMat; ++g) Dt[g] /= double(nMC);
      // The identity sum_g tr(V_g*T_g) = tr(P*V) = t*(n-rank(X)), for the
      // trace matrices T_g, holds exactly. For one trait the residual trace
      // is taken from it, which on the boundary kept the error variance
      // where the samples' estimate let it stray by up to 2 percent. For
      // several traits it pins down only one combination of
      // the residual parameters, and scaling the samples' residual traces to
      // meet it moved the genetic traces' Monte Carlo error into them: the
      // samples' residual traces average over every record and are the more
      // precise, so they are kept as they are.
      if(t==1){
        double held = 0.0;
        for(arma::uword g=0; g<k; ++g){
          if(est[g]) held += arma::trace(V[g]*Dt[g]);
        }
        double target = (dn-rankX)-held;
        double have = arma::trace(V[k]*Dt[k]);
        if((target>0.0) && (have>0.0) && std::isfinite(target/have)){
          Dt[k] *= target/have;
        }
      }
    }

    // The score with respect to the elements on and below the diagonal of
    // each free matrix: half of the quadratic less its expected value
    arma::vec gV(nFree);
    for(arma::uword i=0; i<freeMat.size(); ++i){
      arma::mat S = Dq[freeMat[i]]-Dt[freeMat[i]];
      for(arma::uword p=0; p<nPar; ++p){
        arma::uword a = rowIdx(p), b = colIdx(p);
        gV(i*nPar+p) = (a==b) ? 0.5*S(a,a) : 0.5*(S(a,b)+S(b,a));
      }
    }

    // The working variates on the whitened scale, absorbed: E_ab*(M_k*Z_k)'
    // for each term and E_ab*Py' for Ve, then whitened by Le^-1, a block of t
    // rows for each free parameter
    arma::mat Sf(nFree*t, n);
    for(arma::uword i=0; i<freeMat.size(); ++i){
      arma::uword g = freeMat[i];
      const arma::mat Hg = (g<k) ? arma::mat(Fw.rows(rG+g*t, rG+g*t+t-1)) :
        Ze;
      for(arma::uword p=0; p<nPar; ++p){
        arma::uword a = rowIdx(p), b = colIdx(p);
        arma::mat f(t, n, arma::fill::zeros);
        f.row(a) += Hg.row(b);
        if(a!=b) f.row(b) += Hg.row(a);
        if(d.partial){
          Sf.rows((i*nPar+p)*t, (i*nPar+p)*t+t-1) = f;
        }else{
          Sf.rows((i*nPar+p)*t, (i*nPar+p)*t+t-1) = w.Linv*f;
        }
      }
    }
    if(d.partial){
      sys.whitenAbsorb(Sf);
    }else{
      sys.absorb(Sf);
    }
    std::vector<arma::mat> Bf = sys.rhsBlocks(Sf);
    arma::vec tolT(nFree);
    tolT.fill(aiTol);
    bool warmT = (Tsol.size()==nFree);
    PcgReport repT;
    arma::mat AI(nFree, nFree, arma::fill::zeros);
    if(!aug){
    if(warmT){
      for(arma::uword b=0; b<nFree; ++b){
        if(Tsol[b].n_rows!=sys.nR()) Tsol[b].zeros(sys.nR(), m);
        sys.project(Tsol[b]);
      }
    }else{
      Tsol.assign(nFree, arma::mat());
    }
    repT = sys.solveBlocks(Tsol, Bf, tolT, warmT, maxIter);
    passes += repT.passes;
    products += repT.products;
    for(arma::uword i=0; i<nFree; ++i){
      for(arma::uword j=i; j<nFree; ++j){
        double v = arma::accu(Sf.rows(i*t, i*t+t-1)%Sf.rows(j*t, j*t+t-1))-
          0.5*(arma::accu(Bf[i]%Tsol[j])+arma::accu(Bf[j]%Tsol[i]));
        AI(i,j) = 0.5*v;
        AI(j,i) = 0.5*v;
      }
    }
    }

    // The Fisher scoring step on the elements of the matrices, on the
    // standardized scale: the average information is positive definite, so
    // the step points uphill however far it is from the optimum, which a
    // Newton step in the Cholesky factors does not, and with no likelihood
    // to search along it that matters. Each matrix is then brought back into
    // the positive semidefinite cone by raising any eigenvalue below a floor
    // to it, 1e-8 of the largest starting eigenvalue of the term, as the
    // floor of one trait is 1e-8 of its starting value. A Newton step in the
    // factors, as the direct REML takes with a line search on the
    // likelihood, settled 0.03 log-likelihood units below the optimum on 40
    // records with genetic correlations of one.
    arma::vec wFree(nFree);
    for(arma::uword i=0; i<freeMat.size(); ++i){
      wFree.subvec(i*nPar, i*nPar+nPar-1) = wPar;
    }
    arma::vec gS = gV%wFree;
    arma::mat AIs = AI%(wFree*wFree.t());
    AIs = 0.5*(AIs+AIs.t());
    AIs.diag() += 1.0e-10*std::max(AIs.diag().max(), 1.0e-300);
    std::vector<arma::mat> Vold = V;
    std::vector<arma::mat> Vs0(nMat);
    for(arma::uword g=0; g<nMat; ++g){
      Vs0[g] = DsdInv*V[g]*DsdInv;
    }
    bool ok = false;
    // The active set. An eigenvalue of a matrix at its floor whose score
    // still points down is held there: the step is solved over the changes
    // R*D*R' that leave the block of the held directions alone, in the basis
    // R of the matrix's eigenvectors, the kept ones first. Keeping the rest
    // of the full step instead would let the held direction's score push the
    // other components through the average information, and the iteration
    // settled 0.6 log-likelihood units below the optimum on 40 records with
    // genetic correlations of one; this is the counterpart of the active set
    // of one trait. A direction at the floor whose score points up is free,
    // and so is every other.
    //
    // A free direction that the step would carry through its floor while its
    // score points down is forced: it is moved by dH to a tenth of its value,
    // or to the floor if that is higher, held there, and the rest of the step
    // is solved given that move, with the score less AIs*dH, until the step
    // carries no free direction through its floor. Without this, at an
    // optimum where Vu of three traits has rank one, two directions end at
    // the floor but only one was ever close enough to it to be held. Each
    // step pushed the other through the floor, the floor took up the excess
    // while the rest of the step had been solved as if it had not, and the
    // next step undid it, so the iteration cycled 1 to 6 percent from the
    // optimum on 40 to 70 records. A direction that belongs at the floor
    // still reaches it, a tenth at a time. Moving it all the way there at
    // once threw a direction that had only overshot onto the floor and back:
    // on 40 records of two traits with Monte Carlo traces, RRBLUP_D then took
    // 19 iterations, and more than its cap of 20 with other BLAS libraries,
    // where moving it a tenth of the way takes 14.
    const arma::uword nFM = freeMat.size();
    std::vector<arma::vec> valS(nFM);
    std::vector<arma::mat> UsS(nFM), GsS(nFM);
    std::vector<std::vector<arma::uword>> forced(nFM);
    for(arma::uword i=0; i<nFM; ++i){
      arma::uword g = freeMat[i];
      arma::eig_sym(valS[i], UsS[i], 0.5*(Vs0[g]+Vs0[g].t()));
      // The score as a symmetric matrix, whose inner product with a change
      // in the matrix is the change in the log-likelihood
      arma::mat Gs(t, t);
      for(arma::uword p=0; p<nPar; ++p){
        arma::uword a = rowIdx(p), b = colIdx(p);
        double v = gS(i*nPar+p);
        if(a==b){
          Gs(a,a) = v;
        }else{
          Gs(a,b) = 0.5*v;
          Gs(b,a) = 0.5*v;
        }
      }
      GsS[i] = Gs;
    }
    arma::mat Bred(nFree, 0);
    arma::vec dH(nFree, arma::fill::zeros);
    auto buildBred = [&](){
      std::vector<arma::vec> cols;
      dH.zeros();
      for(arma::uword i=0; i<nFM; ++i){
        arma::uword g = freeMat[i];
        double fl = (g==k) ? veFloor : uFloor(g);
        const arma::vec& val = valS[i];
        const arma::mat& U = UsS[i];
        std::vector<bool> isForced(t, false);
        for(arma::uword f : forced[i]) isForced[f] = true;
        std::vector<arma::uword> lowV, highV;
        for(arma::uword j=0; j<t; ++j){
          if(isForced[j]) continue;
          if(val(j)<=10.0*fl){
            lowV.push_back(j);
          }else{
            highV.push_back(j);
          }
        }
        arma::uvec low(lowV), high(highV), frc(forced[i]);
        arma::mat R = U.cols(high);
        arma::uword nHeld = 0;
        if(low.n_elem>0){
          arma::mat N = U.cols(low);
          arma::vec hv;
          arma::mat hq;
          arma::eig_sym(hv, hq, N.t()*GsS[i]*N);
          arma::uvec down = find(hv<=0.0);
          arma::uvec up = find(hv>0.0);
          nHeld += down.n_elem;
          R = arma::join_rows(arma::join_rows(R, N*hq.cols(up)),
                              N*hq.cols(down));
        }
        if(frc.n_elem>0){
          R = arma::join_rows(R, U.cols(frc));
          nHeld += frc.n_elem;
          for(arma::uword f : forced[i]){
            arma::mat E = U.col(f)*U.col(f).t();
            for(arma::uword p=0; p<nPar; ++p){
              dH(i*nPar+p) += (std::max(fl, 0.1*val(f))-val(f))*
                E(rowIdx(p), colIdx(p));
            }
          }
        }
        const arma::uword nFreeDir = t-nHeld;
        const std::size_t firstCol = cols.size();
        for(arma::uword c=0; c<t; ++c){
          for(arma::uword r=c; r<t; ++r){
            if((r>=nFreeDir) && (c>=nFreeDir)) continue;
            arma::mat E = R.col(r)*R.col(c).t();
            if(r!=c) E += R.col(c)*R.col(r).t();
            arma::vec col(nFree, arma::fill::zeros);
            for(arma::uword p=0; p<nPar; ++p){
              col(i*nPar+p) = E(rowIdx(p), colIdx(p));
            }
            cols.push_back(col);
          }
        }
        if((g==k) && !allIdent && (cols.size()>firstCol)){
          // Only the changes that leave alone the elements of Ve the
          // likelihood does not depend on, which complete() sets: the
          // combinations of the columns whose values there are zero. Taking
          // the columns themselves with those values dropped, which holds Ve
          // less tightly when a direction is at its floor, stopped up to 1.8
          // log-likelihood units below the optimum on 60 records of three
          // traits with error correlations near one, two of them never
          // recorded together, where this mostly stopped within 0.03.
          arma::mat C(nFree, cols.size()-firstCol);
          for(arma::uword q=0; q<C.n_cols; ++q) C.col(q) = cols[firstCol+q];
          cols.resize(firstCol);
          std::vector<arma::uword> un;
          for(arma::uword p=0; p<nPar; ++p){
            if(!ident[p]) un.push_back(i*nPar+p);
          }
          arma::mat N = arma::null(arma::mat(C.rows(arma::uvec(un))));
          for(arma::uword q=0; q<N.n_cols; ++q){
            cols.push_back(C*N.col(q));
          }
        }
      }
      Bred.set_size(nFree, cols.size());
      for(arma::uword q=0; q<cols.size(); ++q) Bred.col(q) = cols[q];
    };
    buildBred();
    arma::vec step;
    arma::vec stepRed;
    bool haveStep = false;
    // The Fisher scoring step over the columns of Bred, given dH
    auto solveStd = [&](){
      if(!(AIs.is_finite() && gS.is_finite())) return false;
      if(Bred.n_cols==0){
        stepRed.reset();
        return true;
      }
      arma::mat AIr = Bred.t()*AIs*Bred;
      AIr = 0.5*(AIr+AIr.t());
      return arma::solve(stepRed, AIr, arma::vec(Bred.t()*(gS-AIs*dH)),
                         arma::solve_opts::no_approx) && stepRed.is_finite();
    };
    // The augmented step (Stranden et al. 2024, Genet Sel Evol 56:73). The
    // working variates, from the records' solution s^ at the current
    // components, are reduced to the coordinates of the active set and
    // scaled to the standardized traits, Sfr_j = sum_i Bred(i,j)*w_i*Sf_i,
    // with their right hand sides Bfr_j. The system
    //
    //   [ C      Bfr       ] [ s ]   [ b                  ]
    //   [ Bfr'   Sfr'*Sfr  ] [ d ] = [ Sfr'*S*y~ - tau2   ]
    //
    // has twice the average information as the Schur complement of C, and
    // its second right hand side less Bfr'*C^-1*b is twice the score, so
    // d is the Fisher scoring step, from one solve whose products take one
    // pass of t rows rather than one block of t rows for each parameter.
    // It starts from (s^, 0), where its residual is (0, twice the score).
    // The paper also takes s from it as the records' solution for the next
    // iteration, which is a first order prediction of the solution at the
    // new components; on the whitened scale here, whose whitening changes
    // with the components, that prediction did not hold and the iteration
    // diverged, so the records are solved in the main solve, where they
    // add t rows to passes that carry the samples anyway. The traces tau2
    // come from the samples, as the working variates' inner products with
    // the residuals less twice the score.
    //
    // Given a move dH toward the floor, the working variate of that move,
    // Sh = sum_i dH_i*w_i*Sf_i with right hand side Bh, is taken from both
    // right hand sides, b-Bh and Sfr'*S*y~ - tau2 - Sfr'*Sh. The Schur
    // complement's right hand side then falls by Sfr'*Sh-Bfr'*C^-1*Bh,
    // which is twice Bred'*AIs*dH, so d is the step given the move, from the
    // same one solve, and s no longer the records' solution, which it is not
    // used as.
    auto solveAug = [&](){
      const arma::uword nRed = Bred.n_cols;
      if(nRed==0){
        stepRed.reset();
        return true;
      }
      arma::mat Sfr(nRed*t, n, arma::fill::zeros);
      std::vector<arma::mat> Bfr(nRed);
      arma::vec rBot(nRed);
      for(arma::uword j=0; j<nRed; ++j){
        Bfr[j].zeros(sys.nR(), m);
        for(arma::uword i=0; i<nFree; ++i){
          double c = Bred(i,j)*wFree(i);
          if(c==0.0) continue;
          Sfr.rows(j*t, j*t+t-1) += c*Sf.rows(i*t, i*t+t-1);
          Bfr[j] += c*Bf[i];
        }
      }
      arma::mat rTop = B[0];
      arma::mat Sh;
      const bool moved = arma::any(dH!=0.0);
      if(moved){
        Sh.zeros(t, n);
        for(arma::uword i=0; i<nFree; ++i){
          double c = dH(i)*wFree(i);
          if(c==0.0) continue;
          Sh += c*Sf.rows(i*t, i*t+t-1);
          rTop -= c*Bf[i];
        }
      }
      const arma::mat Ya0 = Tt.rows(0, t-1);
      for(arma::uword j=0; j<nRed; ++j){
        const arma::mat Fj = Sfr.rows(j*t, j*t+t-1);
        // tau2 on the lagged point: <f, e> less twice the score
        double fe = arma::accu(Fj%Et);
        double twoG = 2.0*arma::dot(Bred.col(j), gS);
        rBot(j) = arma::accu(Fj%Ya0)-(fe-twoG);
        if(moved) rBot(j) -= arma::accu(Fj%Sh);
      }
      arma::mat FFr(nRed, nRed);
      for(arma::uword i=0; i<nRed; ++i){
        for(arma::uword j=i; j<nRed; ++j){
          double v = arma::accu(Sfr.rows(i*t, i*t+t-1)%
                                Sfr.rows(j*t, j*t+t-1));
          FFr(i,j) = v;
          FFr(j,i) = v;
        }
      }
      // Raised in proportion to each element, because the elements can
      // differ by a factor of 1e10 when Ve is close to singular, and a raise
      // relative to the largest would then swamp the smallest
      FFr.diag() *= 1.0+1.0e-12;
      arma::mat FFinv;
      if(!arma::inv_sympd(FFinv, FFr)) return false;
      // Preconditioned conjugate gradient on (s, d), preconditioned by
      // the preconditioner of C and FFr^-1, from the last solution of
      // the records and d = 0
      arma::mat s = A[0];
      arma::vec dl(nRed, arma::fill::zeros);
      auto opAug = [&](const arma::mat& xs, const arma::vec& xd,
                       arma::mat& ys, arma::vec& yd){
        std::vector<arma::mat> out(1);
        std::vector<const arma::mat*> in(1, &xs);
        sys.applyCoef(out, in);
        ys = std::move(out[0]);
        for(arma::uword j=0; j<nRed; ++j){
          if(xd(j)!=0.0) ys += xd(j)*Bfr[j];
        }
        sys.project(ys);
        yd = FFr*xd;
        for(arma::uword j=0; j<nRed; ++j){
          yd(j) += arma::accu(Bfr[j]%xs);
        }
        passes += 1;
        products += 1;
      };
      auto precAug = [&](const arma::mat& rs, const arma::vec& rd,
                         arma::mat& zs, arma::vec& zd){
        std::vector<arma::mat*> zo(1, &zs);
        std::vector<const arma::mat*> ri(1, &rs);
        sys.precondition(zo, ri);
        zd = FFinv*rd;
      };
      arma::mat ys;
      arma::vec yd;
      opAug(s, dl, ys, yd);
      arma::mat rs = rTop-ys;
      sys.project(rs);
      arma::vec rd = rBot-yd;
      // The solve stops when the energy of its error is a small part of the
      // energy it has gained. From (s^, 0), that gain is twice the rise in
      // the log-likelihood the step predicts, and the preconditioned
      // residual rz estimates the energy still missing. Neither depends on
      // how the records are whitened, which any test on the residuals of
      // the records' part does. Where Ve is close to singular, whitening
      // makes one direction's right hand side about 1e8 times the others',
      // and a tolerance relative to the norm of all of them passed after
      // one product with the rest of the step unresolved: REML then
      // reported convergence up to 0.9 log-likelihood units below the
      // optimum, on 150 records of three traits with the third recorded on
      // 30.
      //
      // The tolerance is augTolMax, or augTolScale times the last change in
      // the components when that is smaller, so that the steps are more
      // accurate near convergence. On 5,000 and 20,000 records with the
      // default settings, augTolMax took the same time, and the same number
      // of REML iterations, as the test on the residuals it replaced, and
      // 1e-6 took 3 to 14 percent longer.
      //
      // The step's own residual is also tested, against its first value,
      // because rz can be small with that residual not yet reduced.
      const double botNorm0 = arma::norm(rd);
      const double tolA = std::max(augTolMin, std::min(augTolMax,
                                                       augTolScale*lastChange));
      double energy = 0.0;
      arma::mat zs;
      arma::vec zd;
      precAug(rs, rd, zs, zd);
      arma::mat ps = zs;
      arma::vec pd = zd;
      double rz = arma::accu(rs%zs)+arma::dot(rd, zd);
      arma::uword its = 1;
      bool conv = false;
      while(its<maxIter){
        // The step is zero before the first product, so the solve always
        // takes one
        if((its>=2) && (rz<=tolA*energy) &&
           (arma::norm(rd)<=aiTol*botNorm0)){
          conv = true;
          break;
        }
        opAug(ps, pd, ys, yd);
        ++its;
        double pAp = arma::accu(ps%ys)+arma::dot(pd, yd);
        if(!(pAp>0.0)) break;
        double alpha = rz/pAp;
        energy += alpha*rz;
        s += alpha*ps;
        dl += alpha*pd;
        rs -= alpha*ys;
        rd -= alpha*yd;
        sys.project(rs);
        precAug(rs, rd, zs, zd);
        double rzNew = arma::accu(rs%zs)+arma::dot(rd, zd);
        if(!(rzNew>0.0)){
          conv = true;
          break;
        }
        ps = zs+(rzNew/rz)*ps;
        pd = zd+(rzNew/rz)*pd;
        rz = rzNew;
      }
      augIters += its;
      stepRed = dl;
      return conv && stepRed.is_finite();
    };
    // Solves for the step, forcing the directions it carries through their
    // floors, and solves again given them, until it forces none
    for(arma::uword pass=0; ; ++pass){
      haveStep = aug ? solveAug() : solveStd();
      if(!haveStep || (pass>=t*nFM)) break;
      arma::vec full = dH;
      if(Bred.n_cols>0) full += Bred*stepRed;
      bool added = false;
      for(arma::uword i=0; i<nFM; ++i){
        arma::uword g = freeMat[i];
        double fl = (g==k) ? veFloor : uFloor(g);
        arma::mat D(t, t);
        for(arma::uword p=0; p<nPar; ++p){
          arma::uword a = rowIdx(p), b = colIdx(p);
          D(a,b) = full(i*nPar+p);
          D(b,a) = full(i*nPar+p);
        }
        for(arma::uword j=0; j<t; ++j){
          if(valS[i](j)<=10.0*fl) continue;
          if(std::find(forced[i].begin(), forced[i].end(), j)!=
             forced[i].end()) continue;
          const arma::vec u = UsS[i].col(j);
          double q = valS[i](j)+arma::as_scalar(u.t()*D*u);
          double sc = arma::as_scalar(u.t()*GsS[i]*u);
          if((q<fl) && (sc<0.0)){
            forced[i].push_back(j);
            added = true;
          }
        }
      }
      if(!added) break;
      buildBred();
    }
    // The undamped change, reported when verbose
    double fullChange = arma::datum::inf;
    if(haveStep){
      step = dH;
      if(Bred.n_cols>0) step += Bred*stepRed;
      // The move toward the floor is taken whole, whatever the damping, or a
      // forced direction would only creep toward its floor by halves and the
      // test of convergence would pass with it still well above. It is
      // scaled with the rest only if seven halvings of the rest with it
      // whole do not bring the step within maxRemlStep.
      const bool moved = arma::any(dH!=0.0);
      bool scaleH = false;
      auto applyStep = [&](double alpha){
        const double aH = scaleH ? alpha : 1.0;
        for(arma::uword i=0; i<freeMat.size(); ++i){
          arma::uword g = freeMat[i];
          arma::mat Vs = Vs0[g];
          for(arma::uword p=0; p<nPar; ++p){
            arma::uword a = rowIdx(p), b = colIdx(p);
            double sp = alpha*(step(i*nPar+p)-dH(i*nPar+p))+
              aH*dH(i*nPar+p);
            Vs(a,b) += sp;
            if(a!=b) Vs(b,a) += sp;
          }
          // Before the floor, so that an element the step left behind does
          // not bring the floor into play and move the others, and after it,
          // because the floor moves every element
          if(g==k) complete(Vs, veFloor);
          arma::vec val;
          arma::mat vec;
          if(arma::eig_sym(val, vec, 0.5*(Vs+Vs.t()))){
            double fl = (g==k) ? veFloor : uFloor(g);
            val.elem(find(val<fl)).fill(fl);
            Vs = vec*arma::diagmat(val)*vec.t();
            if(g==k) complete(Vs, veFloor);
          }
          V[g] = Dsd*(0.5*(Vs+Vs.t()))*Dsd;
        }
      };
      applyStep(1.0);
      fullChange = changeOf(V, Vold);
      arma::vec stepC(nFree);
      for(arma::uword i=0; i<freeMat.size(); ++i){
        arma::uword g = freeMat[i];
        for(arma::uword p=0; p<nPar; ++p){
          stepC(i*nPar+p) = contrib(g)*(V[g](rowIdx(p), colIdx(p))-
                                        Vold[g](rowIdx(p), colIdx(p)))/
            wPar(p);
        }
      }
      bool reversed = false;
      if(lastStep.n_elem==nFree){
        for(arma::uword q=0; q<nFree; ++q){
          if((freeMat[q/nPar]==k) && !ident[q%nPar]) continue;
          if((stepC(q)*lastStep(q)<0.0) &&
             (std::abs(stepC(q))>=0.5*std::abs(lastStep(q)))){
            reversed = true;
          }
        }
      }
      // The damping halves when a step reverses the last without the change
      // halving, and doubles again after any step that does not reverse.
      // Doubling it only when a change halved left it where it had fallen:
      // at a damping of 0.25 each change is about 0.75 of the last, so from
      // a start with Ve ten times too large two traits of RRBLUP_D crawled
      // at that rate for 45 iterations, and took 61 in all rather than 27.
      if(reversed && (lastChange>=0.5*prevChange)){
        damp *= 0.5;
      }else if(!reversed || (lastChange<0.5*prevChange)){
        damp = std::min(1.0, 2.0*damp);
      }
      // The step is also halved until it changes no component by more than
      // maxRemlStep on the scale of the test of convergence. With several
      // traits the first steps can overshoot by the size of the components
      // themselves, as on 60 records and three traits of RRBLUP_SCA, and with
      // no likelihood to test them against the iteration then zig-zagged to
      // its cap.
      double alpha = damp;
      for(int h=0; h<=20; ++h){
        applyStep(alpha);
        if(changeOf(V, Vold)<=maxRemlStep){
          ok = true;
          break;
        }
        alpha *= 0.5;
        if((h==6) && moved && !scaleH){
          scaleH = true;
          alpha = damp;
        }
      }
      if(ok){
        lastStep = alpha*stepC;
      }
    }
    if(!ok){
      // The EM update V + V*S*V/r, with S the score matrix of V and r an
      // upper bound for the rank of its term, as in the direct REML, and Ve
      // floored
      for(arma::uword i=0; i<freeMat.size(); ++i){
        arma::uword g = freeMat[i];
        arma::mat S = Dq[g]-Dt[g];
        double r = (g<k) ? double(std::min(m, n)) : dn;
        arma::mat Vn = Vold[g]+Vold[g]*S*Vold[g]/r;
        arma::mat Vs = DsdInv*(0.5*(Vn+Vn.t()))*DsdInv;
        arma::vec val;
        arma::mat vec;
        if(arma::eig_sym(val, vec, 0.5*(Vs+Vs.t()))){
          double fl = (g==k) ? veFloor : uFloor(g);
          val.elem(find(val<fl)).fill(fl);
          Vs = vec*arma::diagmat(val)*vec.t();
          if(g==k) complete(Vs, veFloor);
        }
        V[g] = Dsd*(0.5*(Vs+Vs.t()))*Dsd;
      }
    }
    double change = changeOf(V, Vold);
    if(!ok) fullChange = change;
    if(ctrl.verbose){
      Rcpp::Rcout << name << " REML iteration " << iter << ": change "
                  << change << ", solve products " << rep.products << " in "
                  << rep.passes << " passes, records "
                  << rep.status[0].iter << " iterations, AI products "
                  << repT.products;
      if(aug){
        Rcpp::Rcout << ", augmented solve " << augIters << " iterations";
      }
      Rcpp::Rcout << ", undamped change " << fullChange << ", damping "
                  << damp << (ok ? "" : ", EM step") << std::endl;
    }
    prevChange = lastChange;
    lastChange = change;
    // The last two changes below the tolerance, and so the distance still
    // to go if the changes keep shrinking at the rate of those two, because
    // a change can dip below the tolerance while the iteration crawls, see
    // the comment above fastMKReml
    double rate = change/prevChange;
    double toGo = (rate<1.0) ? change*rate/(1.0-rate) : arma::datum::inf;
    if((change<ctrl.tol) && (prevChange<ctrl.tol) && (toGo<ctrl.tol)){
      converged = true;
      break;
    }
  }
  if(ctrl.verbose){
    Rcpp::Rcout << name << " REML: " << products << " products in "
                << passes << " passes" << std::endl;
  }
  if(!converged){
    Rf_warning("%s: REML did not converge in %d iterations", name.c_str(),
               int(ctrl.maxIter));
  }
  if(solveCapped){
    Rf_warning("%s: a solve for the records during REML reached maxIter "
               "without converging", name.c_str());
  }
  res.Vu.assign(V.begin(), V.begin()+k);
  res.Ve = V[k];
  res.U = Uprev;
  return res;
}

// Fits the multikernel model in fast mode. kinds and domCovariate are as
// for fastMKData, and nPrecond and maxRank as for FastMKSystem. With
// estVarComp the variance components are estimated by REML on every record,
// see fastMKReml, with remlControl as for mcRemlControl, starting from VuIn
// and VeIn when startGiven is set; otherwise VuIn and VeIn are used, see
// fastMKGivenVarComp.
FastMKFit fastMultiKernel(const arma::mat& Y, arma::uvec x,
                          const PackedGeno& g, const LociPos& pos,
                          const std::vector<TermKind>& kinds,
                          bool domCovariate,
                          const arma::field<arma::mat>& VuIn,
                          const arma::mat& VeIn, arma::uword maxIter,
                          bool estVarComp, bool startGiven,
                          arma::uword nPrecond, arma::uword maxRank,
                          const arma::vec& remlControl, int nThreads,
                          const std::string& name){
  FastMKData d = fastMKData(Y, x, g, pos, kinds, domCovariate, nThreads,
                            name);
  const arma::uword nTerm = d.nTerm;
  const arma::mat& Q = d.fd.Q;

  FastMKFit fit;
  McRemlResult reml;
  if(estVarComp){
    // A start is checked as values held fixed would be
    FastMKFit given;
    if(startGiven){
      fastMKGivenVarComp(given, VuIn, VeIn, d.nT, nTerm, name);
    }
    reml = fastMKReml(d, nPrecond, maxRank, maxIter,
                      mcRemlControl(remlControl),
                      startGiven ? &given : nullptr, name);
    fit.Vu = reml.Vu;
    fit.Ve = reml.Ve;
  }else{
    fastMKGivenVarComp(fit, VuIn, VeIn, d.nT, nTerm, name);
  }
  FastMKSystem sys(d, fit.Vu, fit.Ve, nPrecond, maxRank, name);
  fit.rank = sys.defl.W.n_cols;
  const std::vector<arma::mat>& F = sys.w.F;
  const std::vector<arma::uword>& off = sys.w.off;

  // Right hand side, F'*W'*S*Y* for the whitened responses Y* = Y*Le^-T,
  // from the responses with each level's offset taken off, with the fixed
  // effects absorbed before the result is whitened
  arma::mat Tt;
  if(d.partial){
    Tt = d.Yc.t();
    sys.whitenAbsorb(Tt);
  }else{
    Tt = sys.w.Linv*(d.Yc-Q*(Q.t()*d.Yc)).t();
  }
  const arma::mat Bt = sys.rhs(Tt);

  // After REML the solve starts from the marker effects of the last
  // solve, taken to the whitened scale of the final components
  arma::mat A0;
  const arma::mat* start = nullptr;
  if(estVarComp && (sys.nR()>0) && (reml.U.size()==nTerm)){
    A0.zeros(sys.nR(), d.nLoci);
    for(arma::uword t=0; t<nTerm; ++t){
      if((off[t+1]>off[t]) && (reml.U[t].n_cols==d.nLoci)){
        A0.rows(off[t], off[t+1]-1) = sys.w.Finv[t]*sys.w.Linv*reml.U[t];
      }
    }
    start = &A0;
  }
  arma::mat At;
  const PcgStatus status = sys.solve(At, Bt, maxIter, start);
  if(status.stalledAt>0.0){
    Rf_warning("%s: the iteration stalled without converging, with a "
               "residual of %.2g of the right hand sides", name.c_str(),
               status.stalledAt);
  }else if(!status.converged){
    Rf_warning("%s: reached maxIter without converging", name.c_str());
  }else if(status.roundingBound>0.0){
    Rf_warning("%s: rounding limits the accuracy of the solution; the "
               "marker effects still change by about %.2g of their size "
               "between restarts",
               name.c_str(), status.roundingBound);
  }

  sys.project(At);

  // Back to the marker effects of the original traits. On the whitened
  // scale the effects are F_k*A_k, held with one row per trait, and
  // U_k = U*_k*Le' undoes the whitening.
  std::vector<arma::mat> Ut(nTerm);
  fit.U.resize(nTerm);
  for(arma::uword t=0; t<nTerm; ++t){
    if(off[t+1]==off[t]){
      Ut[t].zeros(d.nT, d.nLoci);
    }else{
      Ut[t] = sys.w.Le*(F[t]*At.rows(off[t], off[t+1]-1));
    }
    fit.U[t] = Ut[t].t();
  }

  // Fixed effects, recovered from the solution. With the same fixed effects
  // for every trait and every trait recorded, generalized least squares
  // reduces to least squares trait by trait. They are found against the
  // centered codes, while the direct form, and the genetic values, use the
  // uncentered ones, so the intercept takes off the means times the effects.
  sys.fitted(Tt, Ut);
  // From the responses with each level's offset taken off, as for the right
  // hand side, and those offsets then added back. In the sum to zero design
  // of makeX the intercept is the mean of the levels and the first nLevel-1
  // contrasts are each level's departure from it, so the offsets add their
  // mean to the intercept and their departures from it to the contrasts.
  const arma::uword nLevel = d.levelOffset.n_rows;
  if(d.partial){
    // With missing records the traits' fixed effects are estimated together,
    // each on the basis of its own design. The intercept is the mean of the
    // levels a trait is recorded in, see fittedIntercept, so it is their mean
    // offset that is added back. The contrasts between levels are not used.
    arma::vec b = sys.fixedPartial(d.Yc.t()-Tt);
    fit.beta.set_size(d.X.n_cols, d.nT);
    arma::uword pos = 0;
    for(arma::uword j=0; j<d.nT; ++j){
      const arma::uword pj = d.fdTrait[j].Q.n_cols;
      fit.beta.col(j) = fixedEffectsFromBasis(
        d.fdTrait[j], arma::mat(b.subvec(pos, pos+pj-1)), d.X.n_cols);
      pos += pj;
    }
    arma::rowvec mu = fittedIntercept(fit.beta, x, Y);
    for(arma::uword j=0; j<d.nT; ++j){
      std::vector<bool> seen(nLevel, false);
      for(arma::uword i : d.obs[j]){
        seen[x(i)-1] = true;
      }
      double total = 0.0, count = 0.0;
      for(arma::uword l=0; l<nLevel; ++l){
        if(seen[l]){
          total += d.levelOffset(l,j);
          count += 1.0;
        }
      }
      mu(j) += total/count;
    }
    fit.beta.row(0) = mu;
  }else{
    arma::mat Bq = Q.t()*(d.Yc-Tt.t());
    fit.beta = fixedEffectsFromBasis(d.fd, Bq, d.X.n_cols);
  }
  if((nLevel>0) && !d.partial){
    arma::rowvec offsetMean = arma::mean(d.levelOffset, 0);
    fit.beta.row(0) += offsetMean;
    for(arma::uword l=0; l+1<nLevel; ++l){
      fit.beta.row(1+l) += d.levelOffset.row(l)-offsetMean;
    }
  }
  for(arma::uword t=0; t<nTerm; ++t){
    fit.beta.row(0) -= d.stats.Mmean.col(t).t()*fit.U[t];
  }
  fit.stats = std::move(d.stats);
  return fit;
}

// The variance components in the form the R functions expect: for one trait,
// one row per term, and otherwise a list of covariance matrices
Rcpp::RObject vuOut(const FastMKFit& fit){
  arma::uword nTerm = fit.Vu.size();
  if(fit.Ve.n_rows==1){
    arma::mat Vu(nTerm,1);
    for(arma::uword t=0; t<nTerm; ++t){
      Vu(t,0) = fit.Vu[t](0,0);
    }
    return Rcpp::wrap(Vu);
  }
  Rcpp::List Vu(nTerm);
  for(arma::uword t=0; t<nTerm; ++t){
    Vu[t] = Rcpp::wrap(fit.Vu[t]);
  }
  return Vu;
}

// Markers at which every record has the same dosage, which the direct form
// gives no effects
arma::uvec fixedMarkers(const arma::mat& genoCount, double nInd){
  arma::uvec fixed(genoCount.n_cols);
  for(arma::uword j=0; j<genoCount.n_cols; ++j){
    fixed(j) = arma::any(genoCount.col(j)==nInd) ? 1 : 0;
  }
  return fixed;
}

} // namespace

// Called by RRBLUP with direct FALSE, the model of one additive term
// x is an indicator vector for the fixed effect levels, as in callRRBLUP
// [[Rcpp::export]]
Rcpp::List callFastRRBLUP(const arma::mat& Y, arma::uvec x,
                          const Rcpp::S4& pop,
                          arma::Col<int>& lociPerChr, arma::uvec lociLoc,
                          const arma::field<arma::mat>& Vu,
                          const arma::mat& Ve, arma::uword maxIter,
                          bool estVarComp, bool startGiven,
                          arma::uword nPrecond, arma::uword maxRank,
                          const arma::vec& remlControl, int nThreads){
  PackedGeno g(pop);
  LociPos pos = findLoci(g, lociPerChr, lociLoc);
  std::vector<TermKind> kinds = {TermKind::additive};
  FastMKFit fit = fastMultiKernel(Y, x, g, pos, kinds, false, Vu, Ve,
                                  maxIter, estVarComp, startGiven, nPrecond,
                                  maxRank, remlControl, nThreads,
                                  "RRBLUP (direct FALSE)");
  // The breeding values are centered on the training population, and the
  // genetic values keep the fitted intercept, as for the direct fit
  arma::rowvec Mmean = fit.stats.Mmean.col(0).t();
  return Rcpp::List::create(
    Rcpp::Named("alpha")=fit.U[0],
    Rcpp::Named("beta")=negMeanProduct(Mmean,fit.U[0]),
    Rcpp::Named("mu")=fit.beta.row(0),
    Rcpp::Named("Vu")=fit.Vu[0],
    Rcpp::Named("Ve")=fit.Ve,
    Rcpp::Named("rank")=int(fit.rank)
  );
}

// Called by RRBLUP_D with direct FALSE
// x is an indicator vector for the fixed effect levels, as in callRRBLUP
// [[Rcpp::export]]
Rcpp::List callFastRRBLUP_D(const arma::mat& Y, arma::uvec x,
                            const Rcpp::S4& pop,
                            arma::Col<int>& lociPerChr, arma::uvec lociLoc,
                            const arma::field<arma::mat>& Vu,
                            const arma::mat& Ve, arma::uword maxIter,
                            bool estVarComp, bool startGiven,
                            arma::uword nPrecond, arma::uword maxRank,
                            const arma::vec& remlControl, int nThreads){
  PackedGeno g(pop);
  LociPos pos = findLoci(g, lociPerChr, lociLoc);
  std::vector<TermKind> kinds = {TermKind::additive, TermKind::dominance};
  FastMKFit fit = fastMultiKernel(Y, x, g, pos, kinds, true, Vu, Ve,
                                  maxIter, estVarComp, startGiven, nPrecond,
                                  maxRank, remlControl, nThreads,
                                  "RRBLUP_D (direct FALSE)");
  // Average effects from the genotype frequencies, as in callRRBLUP_D
  double dn = double(g.nInd);
  arma::uvec fixed = fixedMarkers(fit.stats.genoCount, dn);
  arma::mat freqMat = fit.stats.genoCount/dn;
  arma::mat alpha, d;
  domAverageEffects(freqMat, fixed, fit.U[0], fit.U[1],
                    fit.beta.row(fit.beta.n_rows-1), g.ploidy, nThreads,
                    alpha, d);
  arma::rowvec Mmean = fit.stats.Mmean.col(0).t();
  return Rcpp::List::create(
    Rcpp::Named("alpha")=alpha,
    Rcpp::Named("beta")=negMeanProduct(Mmean,alpha),
    Rcpp::Named("a")=fit.U[0],
    Rcpp::Named("d")=d,
    Rcpp::Named("mu")=fit.beta.row(0),
    Rcpp::Named("Vu")=vuOut(fit),
    Rcpp::Named("Ve")=fit.Ve,
    Rcpp::Named("rank")=int(fit.rank)
  );
}

// Called by RRBLUP_GCA with direct FALSE
// [[Rcpp::export]]
Rcpp::List callFastRRBLUP_GCA(const arma::mat& Y, arma::uvec x,
                              const Rcpp::S4& pop,
                              arma::Col<int>& lociPerChr, arma::uvec lociLoc,
                              const arma::field<arma::mat>& Vu,
                              const arma::mat& Ve, arma::uword maxIter,
                              bool estVarComp, bool startGiven,
                              arma::uword nPrecond, arma::uword maxRank,
                              const arma::vec& remlControl, int nThreads){
  PackedGeno g(pop);
  LociPos pos = findLoci(g, lociPerChr, lociLoc);
  std::vector<TermKind> kinds = {TermKind::maternal, TermKind::paternal};
  FastMKFit fit = fastMultiKernel(Y, x, g, pos, kinds, false, Vu, Ve,
                                  maxIter, estVarComp, startGiven, nPrecond,
                                  maxRank, remlControl, nThreads,
                                  "RRBLUP_GCA (direct FALSE)");
  arma::rowvec Mmean1 = fit.stats.Mmean.col(0).t();
  arma::rowvec Mmean2 = fit.stats.Mmean.col(1).t();
  return Rcpp::List::create(Rcpp::Named("alpha1")=fit.U[0],
                            Rcpp::Named("alpha2")=fit.U[1],
                            Rcpp::Named("beta1")=negMeanProduct(Mmean1,fit.U[0]),
                            Rcpp::Named("beta2")=negMeanProduct(Mmean2,fit.U[1]),
                            Rcpp::Named("mu")=fit.beta.row(0),
                            Rcpp::Named("Vu")=vuOut(fit),
                            Rcpp::Named("Ve")=fit.Ve,
                            Rcpp::Named("rank")=int(fit.rank));
}

// Called by RRBLUP_SCA with direct FALSE
// Only works with diploids
// [[Rcpp::export]]
Rcpp::List callFastRRBLUP_SCA(const arma::mat& Y, arma::uvec x,
                              const Rcpp::S4& pop,
                              arma::Col<int>& lociPerChr, arma::uvec lociLoc,
                              const arma::field<arma::mat>& Vu,
                              const arma::mat& Ve, arma::uword maxIter,
                              bool estVarComp, bool startGiven,
                              arma::uword nPrecond, arma::uword maxRank,
                              const arma::vec& remlControl, int nThreads){
  PackedGeno g(pop);
  if(g.ploidy!=2){
    Rcpp::stop("RRBLUP_SCA (direct FALSE): only diploids are supported");
  }
  LociPos pos = findLoci(g, lociPerChr, lociLoc);
  std::vector<TermKind> kinds = {TermKind::maternal, TermKind::paternal,
                                 TermKind::dominance};
  FastMKFit fit = fastMultiKernel(Y, x, g, pos, kinds, true, Vu, Ve,
                                  maxIter, estVarComp, startGiven, nPrecond,
                                  maxRank, remlControl, nThreads,
                                  "RRBLUP_SCA (direct FALSE)");
  // Average effects of each parent, as in callRRBLUP_SCA
  double dn = double(g.nInd);
  arma::uvec fixed = fixedMarkers(fit.stats.genoCount, dn);
  arma::rowvec Mmean1 = fit.stats.Mmean.col(0).t();
  arma::rowvec Mmean2 = fit.stats.Mmean.col(1).t();
  arma::rowvec p12 = fit.stats.both11/dn;
  arma::mat alpha1, alpha2, d;
  scaAverageEffects(Mmean1, Mmean2, p12, fixed, fit.U[0], fit.U[1], fit.U[2],
                    fit.beta.row(fit.beta.n_rows-1), nThreads,
                    alpha1, alpha2, d);
  return Rcpp::List::create(
    Rcpp::Named("alpha1")=alpha1,
    Rcpp::Named("alpha2")=alpha2,
    Rcpp::Named("beta1")=negMeanProduct(Mmean1,alpha1),
    Rcpp::Named("beta2")=negMeanProduct(Mmean2,alpha2),
    Rcpp::Named("a1")=fit.U[0],
    Rcpp::Named("a2")=fit.U[1],
    Rcpp::Named("d")=d,
    Rcpp::Named("mu")=fit.beta.row(0),
    Rcpp::Named("Vu")=vuOut(fit),
    Rcpp::Named("Ve")=fit.Ve,
    Rcpp::Named("rank")=int(fit.rank)
  );
}
