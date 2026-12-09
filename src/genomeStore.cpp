#include "alphasimr.h"
#include "genoView.h"
#include <algorithm>
#include <chrono>
#include <climits>
#include <cstring>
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

// Builds packed genotypes, in the layout of a population's geno slot, from
// genome records. records holds one packed record per individual, all with
// the given ploidy. A founder haplotype h is column hapCol[h] of chromosome
// chr of chunk hapChunk[h] of hapChunks, each chunk being a list of one raw
// array per chromosome whose first dimension is the number of bytes in a
// haplotype; see the SimParam's private fields. nLoci gives the number of
// loci on each chromosome.
//
// bytes, when it is not empty, holds for each chromosome the bytes of its
// packed genotypes to decode, counted from one, sorted and without repeats,
// and only those are decoded: chromosome chr of the output then holds
// length(bytes[[chr]]) bytes, which are bytes[[chr]] of the full genotypes
// in that order. Most reads need only the QTL or a SNP chip, and decoding
// every site would cost as much memory as storing the genotypes densely.
// Whole bytes are decoded, rather than just the wanted sites, so that every
// locus keeps its bit within its byte and shares that byte with the same
// loci as in the full genotypes. Genetic values and other quantities are
// worked out from the packed bytes in groups of loci that share a byte, so
// a different packing would change the order of their sums, and with it
// the last few bits of the results.
//
// The individuals are split into a fixed number of work blocks, as in
// meiosis, so that the work is divided the same way whatever the thread
// count. Nothing here is random and every byte of the output is written by
// exactly one work item, so the result cannot depend on the thread count
// either way, but the convention is kept.
// [[Rcpp::export]]
Rcpp::List decodeGenomes(const Rcpp::List& records,
                         int ploidy,
                         const Rcpp::List& hapChunks,
                         const Rcpp::IntegerVector& hapChunk,
                         const Rcpp::IntegerVector& hapCol,
                         const Rcpp::IntegerVector& nLoci,
                         const Rcpp::List& bytes,
                         int nThreads){
  arma::uword nInd = records.size();
  arma::uword nChr = nLoci.size();
  if((nChr==0) || (ploidy<1)){
    Rcpp::stop("Invalid arguments to decodeGenomes");
  }
  if(hapChunk.size()!=hapCol.size()){
    Rcpp::stop("hapChunk and hapCol must have the same length");
  }
  std::vector<arma::uword> nBins(nChr);
  for(arma::uword chr=0; chr<nChr; ++chr){
    if(nLoci[chr]<1){
      Rcpp::stop("Every chromosome needs at least one locus");
    }
    nBins[chr] = arma::uword(nLoci[chr]/8 + (nLoci[chr]%8 > 0));
  }

  // The bytes to decode, when only some are wanted, and the size of each
  // chromosome of the output
  const bool subset = (bytes.size()>0);
  std::vector<const int*> bytePtr(nChr, nullptr);
  std::vector<arma::uword> outBins(nBins);
  if(subset){
    if(arma::uword(bytes.size())!=nChr){
      Rcpp::stop("bytes must have one element per chromosome");
    }
    for(arma::uword chr=0; chr<nChr; ++chr){
      SEXP x = bytes[chr];
      if(TYPEOF(x)!=INTSXP){
        Rcpp::stop("bytes must be integer vectors");
      }
      int n = int(Rf_xlength(x));
      const int* b = INTEGER(x);
      for(int k=0; k<n; ++k){
        if((b[k]<1) || (arma::uword(b[k])>nBins[chr]) ||
           ((k>0) && (b[k]<=b[k-1]))){
          Rcpp::stop("bytes must be sorted, unique and on the chromosome");
        }
      }
      bytePtr[chr] = b;
      outBins[chr] = arma::uword(n);
    }
  }

  // The chunks' genotypes, looked up once here because R objects cannot be
  // read inside the parallel region. chunkPtr[c][chr] is the start of
  // chromosome chr of chunk c and chunkCols[c][chr] its number of
  // haplotypes, both left empty for chunks removed by pruning.
  R_xlen_t nChunk = hapChunks.size();
  std::vector<std::vector<const unsigned char*> > chunkPtr(nChunk);
  std::vector<std::vector<R_xlen_t> > chunkCols(nChunk);
  for(R_xlen_t c=0; c<nChunk; ++c){
    SEXP chunk = hapChunks[c];
    if(Rf_isNull(chunk)){
      continue;
    }
    if((TYPEOF(chunk)!=VECSXP) || (arma::uword(Rf_xlength(chunk))!=nChr)){
      Rcpp::stop("Invalid founder haplotype chunk");
    }
    chunkPtr[c].resize(nChr);
    chunkCols[c].resize(nChr);
    for(arma::uword chr=0; chr<nChr; ++chr){
      SEXP x = VECTOR_ELT(chunk, chr);
      if((TYPEOF(x)!=RAWSXP) || ((Rf_xlength(x) % R_xlen_t(nBins[chr]))!=0)){
        Rcpp::stop("Invalid founder haplotype chunk");
      }
      chunkPtr[c][chr] = RAW(x);
      chunkCols[c][chr] = Rf_xlength(x) / R_xlen_t(nBins[chr]);
    }
  }

  // The founder haplotypes' chunk and column, read through plain pointers in
  // the parallel region
  const int* hapChunkPtr = hapChunk.begin();
  const int* hapColPtr = hapCol.begin();
  const R_xlen_t nHap = hapChunk.size();

  // The records are checked in full before the parallel region, which then
  // reads them through plain pointers. The check walks each record in the
  // order the parallel region does, and allocates nothing, because the
  // records of a long simulation have many segments.
  arma::uword nBlock = nChr*arma::uword(ploidy);
  std::vector<const int*> recData(nInd);
  for(arma::uword i=0; i<nInd; ++i){
    SEXP e = records[i];
    R_xlen_t len = Rf_xlength(e);
    if((TYPEOF(e)!=INTSXP) || (len<2)){
      Rcpp::stop("Invalid genome record");
    }
    const int* data = INTEGER(e);
    if((data[0]!=-int(nChr)) || (data[1]!=ploidy) ||
       (len<R_xlen_t(2+nBlock))){
      Rcpp::stop("A genome record does not match the chromosomes or ploidy");
    }
    R_xlen_t pos = 2+R_xlen_t(nBlock);
    for(arma::uword b=0; b<nBlock; ++b){
      int n = data[2+b];
      if((n<1) || ((pos+2*R_xlen_t(n))>len)){
        Rcpp::stop("Invalid genome record");
      }
      arma::uword chr = b/arma::uword(ploidy);
      const int* src = data+pos;
      const int* site = data+pos+n;
      // The first segment starts at the first site, and the rest follow
      // in order within the chromosome, so every site is written once
      if(site[0]!=1){
        Rcpp::stop("Invalid genome record");
      }
      for(int k=0; k<n; ++k){
        if((k>0) && (site[k]<=site[k-1])){
          Rcpp::stop("Invalid genome record");
        }
        if(site[k]>nLoci[chr]){
          Rcpp::stop("Invalid genome record");
        }
        int h = src[k];
        if((h<1) || (h>nHap)){
          Rcpp::stop("A genome names a founder haplotype that does not exist");
        }
        int ch = hapChunkPtr[h-1];
        int col = hapColPtr[h-1];
        if((ch==NA_INTEGER) || (col==NA_INTEGER) || (ch<1) || (ch>nChunk) ||
           chunkPtr[ch-1].empty() || (col<1) || (col>chunkCols[ch-1][chr])){
          Rcpp::stop("A genome names a founder haplotype that was removed");
        }
      }
      pos += 2*R_xlen_t(n);
    }
    if(pos!=len){
      Rcpp::stop("Invalid genome record");
    }
    recData[i] = data;
  }

  NewGeno output(outBins, arma::uword(ploidy), nInd);
  arma::uword nIndBlocks = countBlocks(nInd);
  arma::uword nWork = nChr*nIndBlocks;
  if(nWork < static_cast<arma::uword>(nThreads)){
    nThreads = static_cast<int>(nWork);
  }
  if(nThreads < 1){
    nThreads = 1;
  }
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nThreads)
#endif
  for(arma::uword work=0; work<nWork; ++work){
    arma::uword chr = work/nIndBlocks;
    arma::uword wb = work%nIndBlocks;
    arma::uword indStart = blockStart(nInd, nIndBlocks, wb);
    arma::uword indEnd = blockStart(nInd, nIndBlocks, wb+1);
    arma::Cube<unsigned char>& out = output(chr);
    int endSite = int(nBins[chr])*8+1;
    // The alleles of founder haplotype h on this chromosome
    auto hapOf = [&](int h) -> const unsigned char* {
      return chunkPtr[hapChunkPtr[h-1]-1][chr] +
        R_xlen_t(hapColPtr[h-1]-1)*R_xlen_t(nBins[chr]);
    };
    for(arma::uword ind=indStart; ind<indEnd; ++ind){
      // Find the first of this chromosome's blocks in the record
      const int* data = recData[ind];
      R_xlen_t pos = 2+R_xlen_t(nBlock);
      for(arma::uword b=0; b<chr*arma::uword(ploidy); ++b){
        pos += 2*R_xlen_t(data[2+b]);
      }
      for(int k=0; k<ploidy; ++k){
        int n = data[2+chr*arma::uword(ploidy)+k];
        const int* src = data+pos;
        const int* site = data+pos+n;
        pos += 2*R_xlen_t(n);
        unsigned char* o = out.slice_colptr(ind, k);
        if(!subset){
          for(int s=0; s<n; ++s){
            int stop = (s+1<n) ? site[s+1] : endSite;
            transferGeno(hapOf(src[s]), o, site[s], stop);
          }
        }else{
          // Copy the wanted bytes, walking the segments alongside them since
          // both are in order. Byte b holds sites 8*(b-1)+1 to 8*b. A byte
          // that one segment covers is copied whole, and one where segments
          // meet is put together from the bits each segment covers, site i
          // (counting from zero) being bit i%8 of byte i/8, as transferGeno
          // packs them. Bits past the last locus are read from the last
          // segment, as they are when every site is decoded.
          const int* want = bytePtr[chr];
          int seg = 0;
          for(arma::uword w=0; w<outBins[chr]; ++w){
            int byte = want[w]-1;
            int first = 8*byte+1; // First site of the byte
            while((seg+1<n) && (site[seg+1]<=first)){
              ++seg;
            }
            if((seg+1>=n) || (site[seg+1]>first+7)){
              o[w] = hapOf(src[seg])[byte];
            }else{
              unsigned int bits = 0;
              int s = seg;
              int lo = 0; // First bit of the byte that segment s covers
              while(lo<8){
                // Bits [lo, hi) of the byte are in segment s
                int hi = (s+1<n) ? std::min(site[s+1]-first, 8) : 8;
                unsigned int mask = ((1u << hi)-1u) & ~((1u << lo)-1u);
                bits |= hapOf(src[s])[byte] & mask;
                lo = hi;
                ++s;
              }
              o[w] = static_cast<unsigned char>(bits);
            }
          }
        }
      }
    }
  }
  return output.list();
}
