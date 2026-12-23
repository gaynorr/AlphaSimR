#include "alphasimr.h"

namespace {

// What the loops over loci and over pairs of loci share: the trait's
// effects, the parents' genotypes at its loci, and accumulators indexed by
// work block
struct HybridGvWork {
  bool hasD, hasGxe, hasI;
  arma::uword nInd;
  arma::vec a, d, g, s, xa, xd;
  double impScale; // Scales the paternal less the maternal dosage
  arma::Mat<unsigned char> femaleGeno, maleGeno;
  arma::uword nBlocks;
  int nThreads;
  arma::mat gv, gxe;
};

// nItems is the number of work items the loop is split over, which is the
// number of loci, or of pairs of loci for epistasis
HybridGvWork setupHybridGv(const Rcpp::S4& trait,
                           const Rcpp::S4& females,
                           const Rcpp::S4& males,
                           arma::uword nInd,
                           arma::uword nItems,
                           int nThreads){
  HybridGvWork w;
  w.hasD = hasEffect(trait, "domEff");
  w.hasGxe = hasEffect(trait, "gxeEff");
  w.nInd = nInd;
  arma::uword ploidyF = females.slot("ploidy");
  arma::uword ploidyM = males.slot("ploidy");
  // Calculate progeny ploidy without averaging
  // I'm not averaging because AlphaSimR scales for different ploidy
  arma::uword ploidy = ploidyF+ploidyM; 
  double dP = double(ploidy);
  const arma::Col<int>& lociPerChr = trait.slot("lociPerChr");
  arma::uvec lociLoc = trait.slot("lociLoc");
  w.a = Rcpp::as<arma::vec>(trait.slot("addEff"));
  if(w.hasD){
    w.d = Rcpp::as<arma::vec>(trait.slot("domEff"));
  }
  // The parents are inbred, so half of each one's dosage is the gamete it
  // passes on, and the progeny's ploidy used here counts both halves
  w.hasI = hasEffect(trait, "impEff");
  w.impScale = 2.0/dP;
  if(w.hasI){
    if(ploidyF!=ploidyM){
      Rcpp::stop("traits with imprinting need parents with the same ploidy level");
    }
    w.s = Rcpp::as<arma::vec>(trait.slot("impEff"));
  }
  // Accumulators are indexed by work block, not by thread, so that
  // their number and the order they are summed in do not depend on
  // how many threads are available
  w.nBlocks = countBlocks(nItems);
  if(w.nBlocks < static_cast<arma::uword>(nThreads)){
    nThreads = static_cast<int>(w.nBlocks);
  }
  w.nThreads = nThreads;
  w.gv.set_size(nInd,w.nBlocks);
  w.gv.fill(double(trait.slot("intercept"))/double(w.nBlocks));
  if(w.hasGxe){
    w.g = Rcpp::as<arma::vec>(trait.slot("gxeEff"));
    w.gxe.set_size(nInd,w.nBlocks);
    w.gxe.fill(double(trait.slot("gxeInt"))/double(w.nBlocks));
  }
  arma::vec x(ploidy+1); // Genotype dosage
  for(arma::uword i=0; i<x.n_elem; ++i)
    x(i) = double(i);
  w.xa = (x-dP/2.0)*(2.0/dP);
  w.xd = x%(dP-x)*(2.0/dP)*(2.0/dP);
  
  // Read in place from the packed genotypes, see PackedGeno
  PackedGeno femaleG(females);
  PackedGeno maleG(males);
  w.femaleGeno = genoDosage(femaleG, lociPerChr, lociLoc,
                            0, femaleG.ploidy, nThreads);
  w.maleGeno = genoDosage(maleG, lociPerChr, lociLoc,
                          0, maleG.ploidy, nThreads);
  return w;
}

// Sums the accumulators into the list getHybridGv returns
arma::field<arma::vec> finishHybridGv(const HybridGvWork& w){
  arma::field<arma::vec> output(w.hasGxe ? 2 : 1);
  output(0) = sum(w.gv,1);
  if(w.hasGxe){
    output(1) = sum(w.gxe,1);
  }
  return output;
}

// Genetic values for a trait with epistasis, which loops over pairs of loci.
// Parents are zero based.
arma::field<arma::vec> getHybridGvE(const Rcpp::S4& trait,
                                    const Rcpp::S4& females,
                                    const arma::uvec& femaleParents,
                                    const Rcpp::S4& males,
                                    const arma::uvec& maleParents,
                                    int nThreads){
  arma::mat E;
  E = Rcpp::as<arma::mat>(trait.slot("epiEff"));
  E.col(0) -= 1; //R to C++
  E.col(1) -= 1; //R to C++
  HybridGvWork w = setupHybridGv(trait, females, males, femaleParents.n_elem,
                                 E.n_rows, nThreads);
  
  //Loop through loci pairs
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(w.nThreads)
#endif
  for(arma::uword tid=0; tid<w.nBlocks; ++tid){
    arma::uword itemStart = blockStart(E.n_rows, w.nBlocks, tid);
    arma::uword itemEnd = blockStart(E.n_rows, w.nBlocks, tid+1);
    for(arma::uword i=itemStart; i<itemEnd; ++i){
    
      unsigned char geno1, geno2;
      for(arma::uword j=0; j<w.nInd; ++j){
        geno1 = w.femaleGeno(femaleParents(j),(E(i,0)))+w.maleGeno(maleParents(j),(E(i,0)));
        geno2 = w.femaleGeno(femaleParents(j),(E(i,1)))+w.maleGeno(maleParents(j),(E(i,1)));
        if(w.hasD){
          w.gv(j,tid) += w.a(E(i,0))*w.xa(geno1) +
            w.d(E(i,0))*w.xd(geno1) +
            w.a(E(i,1))*w.xa(geno2) +
            w.d(E(i,1))*w.xd(geno2) +
            E(i,2)*w.xa(geno1)*w.xa(geno2);
        }else{
          w.gv(j,tid) += w.a(E(i,0))*w.xa(geno1) +
            w.a(E(i,1))*w.xa(geno2) +
            E(i,2)*w.xa(geno1)*w.xa(geno2);
        }
        if(w.hasI){
          for(arma::uword c=0; c<2; ++c){
            arma::uword l = arma::uword(E(i,c));
            w.gv(j,tid) += w.s(l)*w.impScale*
              (double(w.maleGeno(maleParents(j),l))-
               double(w.femaleGeno(femaleParents(j),l)));
          }
        }
        if(w.hasGxe){
          w.gxe(j,tid) += w.g(E(i,0))*w.xa(geno1) +
            w.g(E(i,1))*w.xa(geno2);
        }
      }
    }
  }
  return finishHybridGv(w);
}

} // namespace

// Calculates genetic values for cross between two inbreds
// Returns output in a list with length 1 or 2
//   The first item contains genetic values
//   The second item contains GxE effects (optional)
// [[Rcpp::export]]
arma::field<arma::vec> getHybridGv(const Rcpp::S4& trait, 
                                   const Rcpp::S4& females,
                                   arma::uvec femaleParents,
                                   const Rcpp::S4& males,
                                   arma::uvec maleParents,
                                   int nThreads){
  // The parents index the genotype matrices inside a parallel region, where
  // the exception an out of range index throws cannot be caught safely, so
  // they are checked here first. This covers getHybridGvE as well. The
  // indexes are still one based, and a zero or negative index from R has
  // become 0 or a very large value.
  if(femaleParents.n_elem!=maleParents.n_elem){
    Rcpp::stop("femaleParents and maleParents must have the same length");
  }
  if(femaleParents.n_elem>0){
    arma::uword nFemale = Rcpp::as<arma::uword>(females.slot("nInd"));
    arma::uword nMale = Rcpp::as<arma::uword>(males.slot("nInd"));
    if((femaleParents.min()<1) || (femaleParents.max()>nFemale) ||
       (maleParents.min()<1) || (maleParents.max()>nMale)){
      Rcpp::stop("Invalid parent index");
    }
  }
  femaleParents -= 1; // R to C++
  maleParents -= 1; // R to C++
  if(hasEffect(trait, "epiEff")){
    return getHybridGvE(trait, females, femaleParents,
                        males, maleParents, nThreads);
  }
  arma::uword nLoci = Rcpp::as<arma::uword>(trait.slot("nLoci"));
  HybridGvWork w = setupHybridGv(trait, females, males, femaleParents.n_elem,
                                 nLoci, nThreads);
  
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(w.nThreads)
#endif
  for(arma::uword tid=0; tid<w.nBlocks; ++tid){
    arma::uword itemStart = blockStart(nLoci, w.nBlocks, tid);
    arma::uword itemEnd = blockStart(nLoci, w.nBlocks, tid+1);
    for(arma::uword i=itemStart; i<itemEnd; ++i){
      arma::vec eff(w.xa.n_elem),gEff(w.xa.n_elem);
      eff = w.xa*w.a(i);
      if(w.hasD){
        eff += w.xd*w.d(i);
      }
      if(w.hasGxe){
        gEff = w.xa*w.g(i);
      }
      for(arma::uword j=0; j<w.nInd; ++j){
        w.gv(j,tid) += eff(w.femaleGeno(femaleParents(j),i)+
          w.maleGeno(maleParents(j),i));
        if(w.hasI){
          w.gv(j,tid) += w.s(i)*w.impScale*
            (double(w.maleGeno(maleParents(j),i))-
             double(w.femaleGeno(femaleParents(j),i)));
        }
        if(w.hasGxe){
          w.gxe(j,tid) += gEff(w.femaleGeno(femaleParents(j),i)+
            w.maleGeno(maleParents(j),i));
        }
      }
    
    }
  }
  return finishHybridGv(w);
}
