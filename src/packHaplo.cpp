#include "alphasimr.h"

// [[Rcpp::export]]
arma::Cube<unsigned char> packHaplo(arma::Mat<unsigned char>& haplo,
                                    arma::uword ploidy, bool inbred){
  arma::uword nHap = haplo.n_rows;
  if(nHap==0){
    Rcpp::stop("packHaplo was given no genotype data");
  }
  
  arma::uword nInd;
  if(inbred){
    nInd = haplo.n_rows;
  }else{
    if(haplo.n_rows%ploidy != 0){
      Rcpp::stop("Number of rows not a factor of ploidy");
    }
    nInd = haplo.n_rows/ploidy;
  }
  arma::uword nLoci = haplo.n_cols;
  arma::uword nBins = nLoci/8;
  if((nLoci%8) > 0){
    ++nBins;
  }
  arma::Cube<unsigned char> output(nBins,ploidy,nInd);
  // Packs row i of haplo into chromosome copy chr of individual ind
  auto packRow = [&](arma::uword i, arma::uword ind, arma::uword chr){
    std::bitset<8> workBits;
    arma::uword locus = 0;

    // Fill in bins known to be complete
    if(nBins > 1){
      for(arma::uword j=0; j<(nBins-1); ++j){
        for(arma::uword k=0; k<8; ++k){
          workBits[k] = haplo(i,locus);
          ++locus;
        }
        output.slice(ind).col(chr).row(j) =
          toByte(workBits);
      }
    }

    // Fill in potentially incomplete bins
    for(arma::uword k=0; k<8; ++k){
      if(locus<nLoci){
        workBits[k] = haplo(i,locus);
        ++locus;
      }else{
        workBits[k] = 0;
      }
    }
    output.slice(ind).col(chr).row(nBins-1) =
      toByte(workBits);
  };
  for(arma::uword i=0; i<nHap; ++i){
    if(inbred){
      // Every chromosome copy of an inbred individual is the same
      for(arma::uword chr=0; chr<ploidy; ++chr){
        packRow(i, i, chr);
      }
    }else{
      packRow(i, i/ploidy, i%ploidy);
    }
  }
  return output;
}
