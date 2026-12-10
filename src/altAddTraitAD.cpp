#include "alphasimr.h"

// Sets up the list of arguments needed for optimization
// [[Rcpp::export]]
Rcpp::List argAltAD(Rcpp::S4 LociMap,
                    Rcpp::S4 Pop,
                    double mean,
                    double varA,
                    double varD,
                    double inbrDepr,
                    int nThreads){
  
  // Create ploidy specific genotype dosage variables
  arma::uword ploidy = Pop.slot("ploidy");
  double dP = double(ploidy);
  arma::uword nInd = Pop.slot("nInd");
  arma::vec x(ploidy+1);
  for(arma::uword i=0; i<x.n_elem; ++i)
    x(i) = double(i);
  arma::vec xa = (x-dP/2.0)*(2.0/dP);
  arma::vec xd = x%(dP-x)*(2.0/dP)*(2.0/dP);
  
  // Extract loci information and genotypes
  const arma::Col<int>& lociPerChr = LociMap.slot("lociPerChr");
  arma::uword nLoci = accu(lociPerChr);
  arma::uvec lociLoc = LociMap.slot("lociLoc");
  // Read in place from the packed genotypes, see PackedGeno
  PackedGeno g(Pop);
  arma::Mat<unsigned char> genoMat = genoDosage(
    g, 
    lociPerChr, 
    lociLoc, 
    0, 
    g.ploidy, 
    nThreads
  );
  
  // Calculate genotype frequencies
  arma::mat genoFreq(ploidy+1, nLoci, arma::fill::zeros);
  arma::vec genoMu(nLoci), hetHWE(nLoci);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nThreads)
#endif
  for(arma::uword i=0; i<nLoci; ++i){
    // Count genotypes
    for(arma::uword j=0; j<nInd; ++j){
      ++genoFreq(genoMat(j,i), i);
    }
    
    // Convert to frequency
    genoFreq.col(i) = genoFreq.col(i)/double(nInd);
    
    // Calculate genotype mean
    genoMu(i) = accu(genoFreq.col(i)%x);
    
    // Calculate inbreeding depression value
    double p = genoMu(i)/dP;
    double q = 1-p;
    // Expected heterozygosity at HWE
    // Not looping over first and last genotypes, because xd will be 0
    for(arma::uword k=1; k<(ploidy); ++k){
      double dK = double(k);
      hetHWE(i) += xd(k)*choose(dP,dK)*std::pow(p,dK)*std::pow(q,dP-dK);
    }
  }
  
  // Sample random deviates
  // (this is outside OpenMP; if threaded, use alphasimrRng::cloneStream()!)
  dqrng::rng64_t rng = alphasimrRng::createRng();
  arma::vec a = alphasimrRng::rnormVec(nLoci, 0.0, 1.0, *rng);
  arma::vec domDegDev = alphasimrRng::rnormVec(nLoci, 0.0, 1.0, *rng);
  
  return Rcpp::List::create(Rcpp::Named("x")=x,
                            Rcpp::Named("xa")=xa,
                            Rcpp::Named("xd")=xd,
                            Rcpp::Named("genoMat")=genoMat,
                            Rcpp::Named("genoFreq")=genoFreq,
                            Rcpp::Named("genoMu")=genoMu,
                            Rcpp::Named("hetHWE")=hetHWE,
                            Rcpp::Named("a")=a,
                            Rcpp::Named("domDegDev")=domDegDev,
                            Rcpp::Named("mean")=mean,
                            Rcpp::Named("varA")=varA,
                            Rcpp::Named("varD")=varD,
                            Rcpp::Named("inbrDepr")=inbrDepr,
                            Rcpp::Named("nThreads")=nThreads);
}

namespace {

// The arguments set up by argAltAD, read once per call
struct AltADArgs {
  arma::Mat<unsigned char> genoMat;
  arma::mat genoFreq;
  arma::vec a, domDegDev, x, xa, xd, genoMu, hetHWE;
  int nThreads;
  explicit AltADArgs(const Rcpp::List& args) :
    genoMat(Rcpp::as<arma::Mat<unsigned char> >(args["genoMat"])),
    genoFreq(Rcpp::as<arma::mat>(args["genoFreq"])),
    a(Rcpp::as<arma::vec>(args["a"])),
    domDegDev(Rcpp::as<arma::vec>(args["domDegDev"])),
    x(Rcpp::as<arma::vec>(args["x"])),
    xa(Rcpp::as<arma::vec>(args["xa"])),
    xd(Rcpp::as<arma::vec>(args["xd"])),
    genoMu(Rcpp::as<arma::vec>(args["genoMu"])),
    hetHWE(Rcpp::as<arma::vec>(args["hetHWE"])),
    nThreads(Rcpp::as<int>(args["nThreads"])) {}
};

// Additive and dominance effects for a given mean and standard deviation of
// the dominance degree, scaled to hit the target additive variance, with
// the dominance variance and inbreeding depression they give
struct AltADEffects {
  arma::vec a, d;
  double varD, inbrDepr;
};

AltADEffects scaleAltAD(const AltADArgs& in, double meanDD, double stdDevDD,
                        double varA){
  const arma::Mat<unsigned char>& genoMat = in.genoMat;
  arma::uword nInd = genoMat.n_rows;
  arma::uword nLoci = genoMat.n_cols;
  int nThreads = in.nThreads;
  AltADEffects out;
  out.a = in.a;
  
  // Calculate d
  out.d = abs(in.a)%(in.domDegDev*stdDevDD + meanDD);
  
  // Allocate matrices for breeding values, dominance deviations, and means
  // Accumulators are indexed by work block, not by thread, so that
  // their number and the order they are summed in do not depend on
  // how many threads are available
  arma::uword nBlocks = countBlocks(nLoci);
  if(nBlocks < static_cast<arma::uword>(nThreads)){
    nThreads = static_cast<int>(nBlocks);
  }
  arma::mat bvMat(nInd, nBlocks, arma::fill::zeros); // Breeding values
  arma::mat ddMat(nInd, nBlocks, arma::fill::zeros); // Dominance deviations
  
  // Calculate breeding values and dominance deviations
  // Involves regressions for each locus
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nThreads)
#endif
  for(arma::uword tid=0; tid<nBlocks; ++tid){
    arma::uword itemStart = blockStart(nLoci, nBlocks, tid);
    arma::uword itemEnd = blockStart(nLoci, nBlocks, tid+1);
    for(arma::uword i=itemStart; i<itemEnd; ++i){
      // Decompose genetic values into breeding values and dominance deviations
      arma::vec gv = in.xa*out.a(i) + in.xd*out.d(i);
      double gvMu = accu(in.genoFreq.col(i)%gv); // Mean genetic value
      gv = gv - gvMu; // Centering genetic values
      arma::vec xc = in.x-in.genoMu(i); // Centered genotype dosage
    
      // Calculate average effect of an allele substitution (regression coefficient)
      double alpha = accu(in.genoFreq.col(i)%gv%xc)/
        accu(in.genoFreq.col(i)%xc%xc);
    
      // Calculate breeding values using alpha and dominance deviations using 
      // lack-of-fit
      arma::vec bv = xc*alpha;
      arma::vec dd = gv - bv;
    
      // Fill matrices for breeding values and dominance deviations
      // Accounts for the LD component of the variances
      for(arma::uword j=0; j<nInd; ++j){
        bvMat(j,tid) += bv(genoMat(j,i));
        ddMat(j,tid) += dd(genoMat(j,i));
      }
    }
  }
  
  // Calculate additive and dominance genetic variances for population
  double obsVarA = accu(sum(bvMat,1)%sum(bvMat,1)) / nInd;
  double obsVarD = accu(sum(ddMat,1)%sum(ddMat,1)) / nInd;
  
  // Scale effects to hit target additive variance
  double scale = sqrt(varA) / sqrt(obsVarA);
  out.a *= scale;
  out.d *= scale;
  out.varD = obsVarD*(scale*scale);
  
  // Calculate inbreeding depression
  out.inbrDepr = accu(in.hetHWE%out.d);
  return out;
}

} // namespace

// The objective function for optimization
// [[Rcpp::export]]
double objAltAD(arma::vec input, const Rcpp::List& args){
  AltADEffects eff = scaleAltAD(AltADArgs(args), input(0), input(1),
                                Rcpp::as<double>(args["varA"]));
  double varD = args["varD"];
  double inbrDepr = args["inbrDepr"];
  
  // Return distance between target and observed 
  // inbreeding depression and dominance variance (as standard deviation)
  return sqrt(std::pow(eff.inbrDepr-inbrDepr, 2) +
              std::pow(sqrt(eff.varD)-sqrt(varD), 2));
}

// Calculates the a and d effects and the intercept
// [[Rcpp::export]]
Rcpp::List finAltAD(arma::vec input, const Rcpp::List& args){
  // Assign new values of meanDD and stdDevDD
  double meanDD = input(0);
  double stdDevDD = input(1);
  double mean = args["mean"];
  AltADArgs in(args);
  AltADEffects eff = scaleAltAD(in, meanDD, stdDevDD,
                                Rcpp::as<double>(args["varA"]));
  const arma::Mat<unsigned char>& genoMat = in.genoMat;
  arma::uword nInd = genoMat.n_rows;
  arma::uword nLoci = genoMat.n_cols;
  int nThreads = in.nThreads;
  
  // Calculate GV
  // Genetic values use the same work blocks as the accumulators in
  // scaleAltAD
  arma::uword nBlocks = countBlocks(nLoci);
  if(nBlocks < static_cast<arma::uword>(nThreads)){
    nThreads = static_cast<int>(nBlocks);
  }
  arma::mat gvMat(nInd, nBlocks, arma::fill::zeros); // Genetic values
  
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nThreads)
#endif
  for(arma::uword tid=0; tid<nBlocks; ++tid){
    arma::uword itemStart = blockStart(nLoci, nBlocks, tid);
    arma::uword itemEnd = blockStart(nLoci, nBlocks, tid+1);
    for(arma::uword i=itemStart; i<itemEnd; ++i){
      arma::vec gv = in.xa*eff.a(i) + in.xd*eff.d(i);
      for(arma::uword j=0; j<nInd; ++j){
        gvMat(j,tid) += gv(genoMat(j,i));
      }
    }
  }
  
  gvMat = sum(gvMat,1);
  
  double intercept = mean - accu(gvMat) / nInd;
  
  return Rcpp::List::create(Rcpp::Named("a")=eff.a,
                            Rcpp::Named("d")=eff.d,
                            Rcpp::Named("intercept")=intercept,
                            Rcpp::Named("meanDD")=meanDD,
                            Rcpp::Named("varDD")=stdDevDD*stdDevDD,
                            Rcpp::Named("inbrDepr")=eff.inbrDepr,
                            Rcpp::Named("varD")=eff.varD,
                            Rcpp::Named("varG")=accu(arma::cov(gvMat,1)));
}
