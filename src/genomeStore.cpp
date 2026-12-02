#include "alphasimr.h"
#include <algorithm>
#include <chrono>
#include <climits>
#include <cstdint>
#include <random>
#include <vector>

// Helpers for the genome store that a SimParam keeps when its genotypes are
// stored by reference to founder haplotypes (genoStorage = "founder"). A
// population then holds a key for each individual, and the SimParam holds a
// packed record for each key listing, for every chromosome copy, the founder
// haplotypes it is made of and the sites at which each one starts. The
// records use the layout described in ibd.h.

// Mixes the bits of a 64-bit integer (the splitmix64 finalizer), so that
// inputs which differ in a few bits give outputs that differ in about half
// of them.
static std::uint64_t mixBits(std::uint64_t x){
  x += 0x9E3779B97F4A7C15ULL;
  x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ULL;
  x = (x ^ (x >> 27)) * 0x94D049BB133111EBULL;
  return x ^ (x >> 31);
}

// Returns a tag for a batch of new genome keys. Every key carries the tag of
// the batch that made it, and so does every population holding the key, so
// that a population read with a SimParam other than the one that made it is
// caught rather than decoded into another individual's genotypes. That
// includes two copies of one SimParam, such as replicates run in parallel
// from a saved simulation, which go on to hand out the same keys.
//
// The tag must not come from R's random number stream or from the package's
// own generator: drawing from either would make a simulation's results
// depend on how its genotypes are stored. It mixes the system's entropy
// source with the clock and a counter instead, so that it differs between
// batches even where the entropy source is weak or deterministic.
// [[Rcpp::export]]
int newGenomeTag(){
  static std::uint64_t counter = 0;
  ++counter;
  std::random_device rd;
  std::uint64_t x = (std::uint64_t(rd()) << 32) ^ std::uint64_t(rd());
  x ^= mixBits(std::uint64_t(
    std::chrono::high_resolution_clock::now().time_since_epoch().count()));
  x ^= mixBits(counter);
  x = mixBits(x);
  // A positive integer, since R reserves INT_MIN for NA
  int tag = int(x % std::uint64_t(INT_MAX)) + 1;
  return tag;
}

// Returns the packed records of new founder individuals. Founder haplotypes
// are numbered from firstHap, by individual and then by chromosome copy, so
// copy k of individual i is haplotype firstHap + i*ploidy + k (counting from
// zero). Each chromosome copy is that one haplotype from its first site.
// [[Rcpp::export]]
Rcpp::List founderGenomes(int firstHap, int nInd, int ploidy, int nChr){
  if((firstHap<1) || (nInd<0) || (ploidy<1) || (nChr<1)){
    Rcpp::stop("Invalid arguments to founderGenomes");
  }
  // Checked against INT_MAX so the haplotype numbers cannot overflow
  if((double(firstHap) + double(nInd)*double(ploidy)) > double(INT_MAX)){
    Rcpp::stop("Too many founder haplotypes");
  }
  R_xlen_t nBlock = R_xlen_t(nChr)*ploidy;
  R_xlen_t len = 2 + 3*nBlock;
  Rcpp::List out(nInd);
  for(int i=0; i<nInd; ++i){
    Rcpp::IntegerVector rec(Rcpp::no_init(len));
    int* o = rec.begin();
    *o++ = -nChr;
    *o++ = ploidy;
    // One segment in every chromosome copy
    for(R_xlen_t b=0; b<nBlock; ++b){
      *o++ = 1;
    }
    int hap0 = firstHap + i*ploidy;
    for(int chr=0; chr<nChr; ++chr){
      for(int k=0; k<ploidy; ++k){
        *o++ = hap0 + k; // Source haplotype
        *o++ = 1;        // Starting at the first site
      }
    }
    out[i] = rec;
  }
  return out;
}

// Returns, sorted and without repeats, the founder haplotypes named in a
// list of packed records. Pruning the genome store uses it to find the
// haplotypes still needed.
// [[Rcpp::export]]
Rcpp::IntegerVector genomeHaps(const Rcpp::List& records){
  std::vector<int> haps;
  R_xlen_t n = records.size();
  for(R_xlen_t i=0; i<n; ++i){
    SEXP e = records[i];
    R_xlen_t len = Rf_xlength(e);
    if((TYPEOF(e)!=INTSXP) || (len<2)){
      Rcpp::stop("Invalid genome record");
    }
    const int* data = INTEGER(e);
    if((data[0]>=0) || (data[1]<1)){
      Rcpp::stop("Invalid genome record");
    }
    R_xlen_t nBlock = R_xlen_t(-data[0])*data[1];
    if(len<(2+nBlock)){
      Rcpp::stop("Invalid genome record");
    }
    R_xlen_t pos = 2+nBlock;
    for(R_xlen_t b=0; b<nBlock; ++b){
      int nSeg = data[2+b];
      if((nSeg<1) || ((pos+2*R_xlen_t(nSeg))>len)){
        Rcpp::stop("Invalid genome record");
      }
      // The source column comes first in each block
      haps.insert(haps.end(), data+pos, data+pos+nSeg);
      pos += 2*R_xlen_t(nSeg);
    }
    if(pos!=len){
      Rcpp::stop("Invalid genome record");
    }
  }
  std::sort(haps.begin(), haps.end());
  haps.erase(std::unique(haps.begin(), haps.end()), haps.end());
  return Rcpp::IntegerVector(haps.begin(), haps.end());
}
