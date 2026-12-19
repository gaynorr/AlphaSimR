#include "alphasimr.h"
#include "genoView.h"
#include "ibd.h"
#include <algorithm>
#include <cstring>
#include <memory>
#include <vector>

namespace {

// Samples the position of the first chiasma at or after position 0 for a
// stationary gamma renewal process, and optionally the position of the
// chiasma preceding position 0.
//
// A stationary renewal process is not started by burning in from a position
// several Morgans upstream. The renewal interval that covers position 0 is
// length biased, which for Gamma(shape, scale) spacings is exactly
// Gamma(shape+1, scale), and position 0 falls uniformly within that
// interval. Splitting the interval at a uniform point therefore gives the
// backward and forward recurrence times directly, using two random deviates
// instead of the twenty or so consumed by a burn-in.
//
// backward, when not null, receives the position of the preceding chiasma.
// It is zero or negative.
double sampleFirstChiasma(double shape, double scale,
                          alphasimrRng::rngEngine& rng,
                          double* backward=nullptr){
  double interval = alphasimrRng::gammaSampler(shape+1.0, scale)(rng);
  double u = alphasimrRng::runif(rng);
  if(backward != nullptr){
    *backward = -u*interval;
  }
  return (1.0-u)*interval;
}

// Creates one stable dqrng substream for each work item of the current call.
//
// Streams are built by walking: each one is a single long jump on from the
// last. dqrng applies clone(stream) as a loop of stream long jumps, so
// asking for stream k costs k jumps and building n streams by index would
// cost O(n^2). Walking costs one jump per stream and reaches the same
// states. A long jump is 2^192 draws, far more than a work item consumes,
// so the streams do not overlap.
//
// Stream ids follow work item order, which is fixed by the chromosome and
// block indices, so results stay reproducible if the OpenMP thread count
// changes.
std::vector<alphasimrRng::rngPtr> makeWorkRngs(arma::uword nWork) {
  std::vector<alphasimrRng::rngPtr> workRngs;
  if (nWork == 0) {
    return workRngs;
  }
  dqrng::rng64_t baseRng = alphasimrRng::createRng();
  workRngs.reserve(nWork);
  workRngs.push_back(baseRng->clone(1));
  for (arma::uword i = 1; i < nWork; ++i) {
    workRngs.push_back(workRngs[i - 1]->clone(1));
  }
  return workRngs;
}

} // namespace

// Stores the recombination histories of new individuals until they are
// packed for R.
//
// Each work item of a parallel loop adds its histories to the end of a
// buffer of its own, and a slot for each chromosome copy of each individual
// says where its history is. Giving each history a matrix of its own meant
// several memory allocations per chromosome copy, which took longer than
// meiosis itself.
class RecHist{
public:
  // Allocates space for history
  // nInd, number of new individuals
  // nWork, number of work items that will add histories
  void setSize(arma::uword nInd, arma::uword nChr, arma::uword ploidy,
               arma::uword nWork);

  // Adds the history of one chromosome copy of one individual. It can be
  // called inside a parallel region, as long as no two threads add to the
  // same work item or to the same chromosome copy.
  void addHist(const arma::Mat<int>& input, arma::uword ind,
               arma::uword chr, arma::uword copy, arma::uword work);

  // Packs each individual's history into one integer vector for R, in the
  // layout described in ibd.h
  Rcpp::List pack() const;

private:
  // Where a history is: its buffer, its start there, and its number of rows
  struct Slot{
    std::size_t start;
    arma::uword work;
    int nRow;
  };
  arma::uword nInd_ = 0;
  arma::uword nChr_ = 0;
  arma::uword ploidy_ = 0;
  std::vector<Slot> slots; // By individual, then chromosome, then copy
  std::vector<std::vector<int> > buffers; // One for each work item
};

void RecHist::setSize(arma::uword nInd, arma::uword nChr, arma::uword ploidy,
                      arma::uword nWork){
  nInd_ = nInd;
  nChr_ = nChr;
  ploidy_ = ploidy;
  slots.resize(std::size_t(nInd)*nChr*ploidy);
  buffers.resize(nWork);
}

void RecHist::addHist(const arma::Mat<int>& input, arma::uword ind,
                      arma::uword chr, arma::uword copy, arma::uword work){
  std::vector<int>& buffer = buffers[work];
  Slot& slot = slots[(std::size_t(ind)*nChr_+chr)*ploidy_+copy];
  slot.start = buffer.size();
  slot.work = work;
  slot.nRow = int(input.n_rows);
  // Armadillo is column major, so the source column comes first, as it does
  // in a packed record
  buffer.insert(buffer.end(), input.begin(), input.end());
}

Rcpp::List RecHist::pack() const{
  Rcpp::List output(nInd_);
  const std::size_t nSlot = std::size_t(nChr_)*ploidy_;
  for(arma::uword ind=0; ind<nInd_; ++ind){
    const Slot* slot = slots.data() + ind*nSlot;
    R_xlen_t len = 2 + R_xlen_t(nSlot);
    for(std::size_t i=0; i<nSlot; ++i){
      len += 2*R_xlen_t(slot[i].nRow);
    }
    Rcpp::IntegerVector record(Rcpp::no_init(len));
    int* o = record.begin();
    *o++ = -int(nChr_);
    *o++ = int(ploidy_);
    for(std::size_t i=0; i<nSlot; ++i){
      *o++ = slot[i].nRow;
    }
    for(std::size_t i=0; i<nSlot; ++i){
      const int* from = buffers[slot[i].work].data() + slot[i].start;
      o = std::copy(from, from+2*slot[i].nRow, o);
    }
    output[ind] = record;
  }
  return output;
}

// Positions along a chromosome, held on the stack unless there are unusually
// many of them. Meiosis fills one for every gamete, and allocating memory
// each time is a noticeable part of its cost.
class PosBuffer{
public:
  void push_back(double x){
    if(n<kStack){
      small[n] = x;
    }else{
      if(n==kStack){
        large.assign(small, small+kStack);
      }
      large.push_back(x);
    }
    ++n;
  }
  std::size_t size() const { return n; }
  double* begin(){ return (n<=kStack) ? small : large.data(); }
  double* end(){ return begin()+n; }
private:
  static const std::size_t kStack = 64;
  double small[kStack];
  std::vector<double> large;
  std::size_t n = 0;
};

// Samples the locations for chiasmata via a gamma process
// end, the length of the interval used to sample
// v, the interference parameter
// p, the proportion of non-interfering crossovers
// rng, the explicit dqrng stream used for all random draws in this call
//
// The type 1 (interfering) chiasmata come from a stationary gamma renewal
// process. The first one is drawn from the equilibrium distribution by
// sampleFirstChiasma, so only the deviates that fall on the chromosome are
// sampled. The type 2 (non-interfering) chiasmata come from a Poisson
// process, which is memoryless and so needs no equilibrium start.
void sampleChiasmata(double end, double v, double p, PosBuffer& pos,
                     alphasimrRng::rngEngine& rng){
  if((1.0-p)<1.0e-6){
    // No crossover interference
    // Switching to count-location model
    arma::uword n = alphasimrRng::samplePoisson(2.0*end, rng);
    // Positions are uniform over the chromosome, so the deviates have to be
    // scaled by its genetic length. Without the scale every chiasma lands in
    // the first Morgan.
    for(arma::uword i=0; i<n; ++i){
      pos.push_back(alphasimrRng::runif(rng)*end);
    }
    std::sort(pos.begin(), pos.end());
    return;
  }
  // Using gamma or gamma-sprinkling model
  // Sample type 1 chiasmata
  double scale;
  if(p<1.0e-6){ // Gamma model
    scale = 1.0/(2.0*v);
  }else{ // Gamma sprinkling model
    scale = 1.0/(2.0*v*(1.0-p));
  }
  double x = sampleFirstChiasma(v, scale, rng);
  if(x<end){
    alphasimrRng::gammaSampler sampleGap(v, scale);
    do{
      pos.push_back(x);
      x += sampleGap(rng);
    }while(x<end);
  }

  if(!(p<1.0e-6)){ // Gamma sprinkling model
    // Sample type 2 chiasmata from a Poisson process
    alphasimrRng::gammaSampler sampleSprinkle(1.0, 1.0/(2.0*p));
    x = sampleSprinkle(rng);
    while(x<end){
      pos.push_back(x);
      x += sampleSprinkle(rng);
    }

    // Combine type 1 and type 2 crossovers in order
    std::sort(pos.begin(), pos.end());
  }
}

// Samples a gap between chiasmata that is known to be longer than gone, and
// returns the part of it beyond gone. Gaps are Gamma(shape, scale), drawn by
// sampleGap. This is how far the next chiasma lies past a point when the last
// one lies a distance gone before it.
//
// The gap is drawn by rejection, which needs no cumulative distribution
// function or its inverse, and so no call to R. When gone is at most the mean
// gap, gaps are drawn until one is longer than gone, which takes at most
// three draws on average for shapes of one or more. Beyond the mean that could
// take many draws, so the part beyond gone is drawn instead from an
// exponential distribution that bounds its density, and accepted with the
// ratio of the two. Its density is proportional to (gone+r)^(shape-1)
// times exp(-r/scale), for r>0. With a shape of one or more and an exponential
// rate of 1/scale-(shape-1)/gone, which is positive beyond the mean, the
// ratio is ((1+x)*exp(-x))^(shape-1) for x=r/gone. With a smaller shape and a
// rate of 1/scale, it is (1+x)^(shape-1). Both are at most one, and close to
// one for most draws.
double sampleGapBeyond(double gone, double shape, double scale,
                       alphasimrRng::gammaSampler& sampleGap,
                       alphasimrRng::rngEngine& rng){
  if(gone<=shape*scale){
    while(true){
      double gap = sampleGap(rng);
      if(gap>gone){
        return gap-gone;
      }
    }
  }
  bool atLeastOne = shape>=1.0;
  double rate = atLeastOne ? 1.0/scale-(shape-1.0)/gone : 1.0/scale;
  while(true){
    // 1-uniform01 lies in (0,1], so its logarithm is finite
    double r = -std::log(1.0-alphasimrRng::runif(rng))/rate;
    double x = r/gone;
    double logRatio = atLeastOne ? (shape-1.0)*(std::log1p(x)-x) :
      (shape-1.0)*std::log1p(x);
    if(std::log(1.0-alphasimrRng::runif(rng))<logRatio){
      return r;
    }
  }
}

// Draws n values of sampleGapBeyond, for testing it against the distribution
// it should follow
// [[Rcpp::export]]
arma::vec sampleGapBeyondTest(arma::uword n, double gone, double shape,
                              double scale){
  dqrng::rng64_t rng = alphasimrRng::createRng();
  alphasimrRng::gammaSampler sampleGap(shape, scale);
  arma::vec output(n);
  for(arma::uword i=0; i<n; ++i){
    output(i) = sampleGapBeyond(gone, shape, scale, sampleGap, *rng);
  }
  return output;
}

// Positions of the chiasmata on each arm of a quadrivalent. The vectors keep
// their memory between quadrivalents, because allocating it again for every
// gamete took longer than sampling the chiasmata.
typedef std::vector<double> QuadArms[4];

// Appends to pos the running sums of n gamma deviates, each added to start,
// and returns the last of them. Summing a block of deviates and then adding
// start, rather than adding each deviate to the last position, is the order
// the positions have always been worked out in, which seeded results depend on.
double appendGammaSums(std::vector<double>& pos, double start, arma::uword n,
                       double shape, double scale,
                       alphasimrRng::rngEngine& rng){
  alphasimrRng::gammaSampler sampleGap(shape, scale);
  double sum = 0.0;
  for(arma::uword k=0; k<n; ++k){
    sum += sampleGap(rng);
    pos.push_back(sum+start);
  }
  return pos.back();
}

// Samples the locations for chiasmata via a gamma process for a quadrivalent
// CO interference is assumed to occur between all arms
// The first arm is sampled at random
// exchange, the positions where chromosomes switch
// end, the length of the interval used to sample
// v, the interference parameter
// p, the proportion of non-interfering crossovers
// rng, the explicit dqrng stream used for all random draws in this call
// output, receives the positions on each arm, in increasing order
// n2, the number of gamma deviates sampled at a time for all other arms
//
// quadrivalent.cpp calculates the expected gametes of this model exactly for
// gca and sca, including how the first chiasma of each arm depends on the
// arms sampled before it. A change here to the arms' order or to how they are
// coupled needs a matching change there.
void sampleQuadChiasmata(double exchange, double end, double v, double p,
                         alphasimrRng::rngEngine& rng, QuadArms& output,
                         arma::uword n2=8){
  // Randomly set order of chromosome arms
  arma::uvec arm = {0, 1, 2, 3};
  alphasimrRng::shuffle(arm, rng);
  double nearest, terminator;
  
  if((1.0-p)<1.0e-6){
    // All chiasmata from type 2 pathway
    // Changing v and p to model type 2 with type 1 pathway
    p = 0.0;
    v = 1.0;
  }
  double scale = 1.0/(2.0*v*(1.0-p));
  
  // First arm
  // Sampled from a stationary gamma renewal process. The chiasma preceding
  // position 0 is retained so that nearest still measures the true distance
  // back to the last chiasma when the arm itself contains none.
  if(arm(0)%2){ // Tail
    terminator = end - exchange;
  }else{ // Head
    terminator = exchange;
  }
  {
    std::vector<double>& pos = output[arm(0)];
    alphasimrRng::gammaSampler sampleGap(v, scale);
    double previous;
    double x = sampleFirstChiasma(v, scale, rng, &previous);
    pos.clear();
    pos.push_back(previous);
    while(x<terminator){
      pos.push_back(x);
      x += sampleGap(rng);
    }
    nearest = terminator - pos.back();
    pos.erase(std::remove_if(pos.begin(), pos.end(),
                             [](double y){ return !(y>0.0); }),
              pos.end());
    if(arm(0)%2){ // Tail
      for(double& y : pos){
        y = end-y;
      }
      std::sort(pos.begin(), pos.end());
    }
  }
  
  // All other arms. Each starts where the last chiasma of the arms so far is
  // nearest, so its first chiasma lies a gap beyond that one.
  alphasimrRng::gammaSampler sampleGap(v, scale);
  for(arma::uword i=1; i<4; ++i){
    std::vector<double>& pos = output[arm(i)];
    pos.clear();
    double first = sampleGapBeyond(nearest, v, scale, sampleGap, rng);
    if(first < nearest){
      nearest = first;
    }
    // The first block of gaps is added on to first one at a time, and later
    // blocks are summed before they are added, as always
    pos.push_back(first);
    double last = first;
    {
      alphasimrRng::gammaSampler sampleBlock(v, scale);
      for(arma::uword k=0; k<n2; ++k){
        last += sampleBlock(rng);
        pos.push_back(last);
      }
    }
    if(arm(i)%2){ // Tail
      terminator = end - exchange;
    }else{ // Head
      terminator = exchange;
    }
    while(last < terminator){
      last = appendGammaSums(pos, last, n2, v, scale, rng);
    }
    pos.erase(std::remove_if(pos.begin(), pos.end(),
                             [&](double y){ return !(y<terminator); }),
              pos.end());
    if(arm(i)%2){ // Tail
      for(double& y : pos){
        y += exchange;
      }
    }else{ // Head
      for(double& y : pos){
        y = exchange-y;
      }
      std::sort(pos.begin(), pos.end());
    }
  }
  
  if(p>1.0e-6){ // Sprinkle recombinations
    std::vector<double> type2;
    for(arma::uword i=0; i<4; ++i){
      if(arm(i)%2){ // Tail
        terminator = end - exchange;
      }else{ // Head
        terminator = exchange;
      }
      
      // Sample type 2 deviates from a gamma distribution, and find their
      // locations on the genetic map, until they pass the terminator
      type2.clear();
      double last = appendGammaSums(type2, 0.0, n2, 1.0, 1.0/(2.0*p), rng);
      while(last<terminator){
        last = appendGammaSums(type2, last, n2, 1.0, 1.0/(2.0*p), rng);
      }
      
      // Combine the type 2 crossovers before the terminator with type 1,
      // adding exchange to their positions if in the tail
      std::vector<double>& pos = output[arm(i)];
      for(double y : type2){
        if(y<terminator){
          pos.push_back((arm(i)%2) ? y+exchange : y);
        }
      }
      std::sort(pos.begin(), pos.end());
    }
  }
}

// Counts the loci in genMap whose positions are at or before value. The
// search begins at start, which must not exceed the count, so a caller
// resolving crossovers in increasing order can pass the previous result.
//
// Genetic map positions are absolute, so a crossover can fall before the
// first locus, giving a count of zero, or after the last, giving the number
// of loci. Neither is an error. The count plus one is the 1-indexed site at
// which the segment following the crossover begins, which is the form a
// recombination history records.
arma::uword countLociBefore(const arma::vec& genMap, double value,
                            arma::uword start=0){
  return static_cast<arma::uword>(
    std::upper_bound(genMap.begin()+start, genMap.end(), value) -
      genMap.begin());
}

// Removes hidden crossovers from recombination map
// Assumes the first row is site 1 and that sites never decrease. Several
// rows can share site 1, because every crossover before the first locus is
// recorded there, and the last of them sets the starting chromosome.
arma::Mat<int> removeDoubleCO(const arma::Mat<int>& X){
  if(X.n_rows<2){
    return X;
  }

  // Initially assume all rows are useful
  arma::Col<int> take(X.n_rows,arma::fill::ones);

  // Remove unobserved crossovers (site doesn't change)
  // Works backward, because the last crossover is observed. Row 0 is
  // included so that crossovers before the first locus collapse into it.
  for(arma::uword i=(X.n_rows-1); i>0; --i){
    if(X(i-1,1) == X(i,1)){
      take(i-1) = 0;
    }
  }
  
  // Remove redundant records (chromosome doesn't change)
  // Starts from the first row kept, which is the last row at site 1
  arma::uword first = 0;
  while(take(first) == 0){
    ++first;
  }
  int lastChr = X(first,0);
  for(arma::uword i=first+1; i<X.n_rows; ++i){
    if(take(i) == 1){
      if(X(i,0) == lastChr){
        take(i) = 0;
      }else{
        lastChr = X(i,0);
      }
    }
  }
  return X.rows(find(take>0));
}

// Finds recombination map for a bivalent pair
// genMap, chromosome genetic map
// genLen, genetic length of the chromosome
// v, the interference parameter
// p, the proportion of non-interfering crossovers
// rng, the explicit dqrng stream used for all random draws in this call
//
// Map positions are absolute, so the chromosome runs from position 0 to
// genLen, which can lie past the last locus, and chiasmata are sampled over
// all of it. Those falling before the first locus are resolved to site 1,
// and those after the last locus affect no locus and are not recorded.
//
// The result is written to hist, whose memory is reused between gametes.
void findBivalentCO(const arma::vec& genMap, double genLen,
                    double v, double p, arma::Mat<int>& hist,
                    alphasimrRng::rngEngine& rng){
  // Find crossover positions
  PosBuffer pos;
  sampleChiasmata(genLen, v, p, pos, rng);

  // Thin chiasmata, keeping those that involve this gamete, and find their
  // sites. Each one switches chromosome, so two at the same site cancel and
  // neither is observed, and any at site 1 only change the chromosome the
  // gamete starts on. The sites left therefore increase, and the chromosome
  // alternates between them. Sites overwrite the positions already read.
  double* site = pos.begin();
  std::size_t nSite = 0;
  int startChr = 1;
  arma::uword nBefore = 0;
  bool pastEnd = false;
  for(std::size_t i=0; i<pos.size(); ++i){
    // A number is drawn for every chiasma, needed or not
    bool keep = alphasimrRng::runif(rng)>0.5;
    if(!keep || pastEnd) continue;
    nBefore = countLociBefore(genMap, site[i], nBefore);
    if(nBefore==genMap.n_elem){
      // Chiasmata are sorted, so later ones are past the last locus too
      pastEnd = true;
    }else if(nBefore==0){
      startChr = 3-startChr;
    }else if(nSite>0 && site[nSite-1]==double(nBefore+1)){
      --nSite;
    }else{
      site[nSite] = double(nBefore+1);
      ++nSite;
    }
  }

  hist.set_size(nSite+1, 2);
  hist(0,0) = startChr;
  hist(0,1) = 1;
  for(std::size_t i=0; i<nSite; ++i){
    hist(i+1,0) = 3-hist(i,0);
    hist(i+1,1) = int(site[i]);
  }
}

/*
 * Finds recombination maps for a quadrivalent "cross-type" configuration
 * The configuration for chromosome pairing is as follows:
 *  Arm 0: chromosome heads 1 and 2
 *  Arm 1: chromosome tail 2 and 3
 *  Arm 2: chromosome heads 3 and 4
 *  Arm 3: chromosome tails 1 and 4
 * The exchange point between pairings is sampled at random
 * A centromere from the first chromosome is always selected
 * The second centromere is sampled at random
 * rng is the explicit dqrng stream used for all random draws in this call
 */
// hist1 and hist2 receive the histories of the two gametes
void findQuadrivalentCO(const arma::vec& genMap, double genLen,
                        double centromere, double v, double p,
                        alphasimrRng::rngEngine& rng,
                        arma::Mat<int>& hist1, arma::Mat<int>& hist2){
  arma::Mat<int>* output[2] = {&hist1, &hist2};
  
  // Sample the exchange point
  double exchange = alphasimrRng::runif(rng) * genLen;
  
  // Determine crossover positions
  // Crossover positions in each arm of the quadrivalent, in memory kept by
  // each thread between calls
  static thread_local QuadArms posCO;
  sampleQuadChiasmata(exchange, genLen, v, p, rng, posCO);
  
  // Set chromatid configuration for each chiasmata
  arma::umat chromatidPairs[4]; // matches posCO
  for(arma::uword i=0; i<4; ++i){
    // Create table for chromatid pairs on an arm
    chromatidPairs[i].set_size(posCO[i].size(),2);
    
    // Assign pairs if there are chiasmata
    if(chromatidPairs[i].n_rows>0){
      // Initializing with "0" chromatid
      chromatidPairs[i].zeros();
      
      // Randomly switch to "1" chromatid
      for(arma::uword j=0; j<chromatidPairs[i].n_elem; ++j){
        if(alphasimrRng::runif(rng)>0.5){
          chromatidPairs[i].at(j) = 1;
        }
      }
    }
    
  }
  
  // Allocate output with a naive maximum number of COs
  arma::uword maxCO=0;
  for(arma::uword i=0; i<4; ++i){
    maxCO = std::max(maxCO, arma::uword(posCO[i].size()));
  }
  maxCO *= 2;
  output[0]->set_size(maxCO+1,2);
  output[1]->set_size(maxCO+1,2);
  
  // Select centromeres (which chromosome and chromatid)
  // Always taking chromosome 1 (1-4) and chromatid 1 (0-1) 
  arma::uvec chromosome(2, arma::fill::ones);
  arma::uvec chromatid(2, arma::fill::ones);
  chromosome(1) = alphasimrRng::sampleInt(1,3, rng)(0) + 2; // 2-4
  chromatid(1) = alphasimrRng::sampleInt(1,2, rng)(0); // 0-1
  
  // Find starting chromosomes and chromatids by working backward
  // from selected centromeres to start of chromosome (head)
  arma::uword currentChromosome, currentChromatid;
  for(arma::uword i=0; i<2; ++i){
    // Identify starting chromosome and chromatid
    currentChromosome = chromosome(i);
    currentChromatid = chromatid(i);
    
    if(exchange>centromere){ // Centromere is in the head 
      
      if(currentChromosome<3){ // currentChromosome is 1 or 2
        
        // Loop through all chiasmata on arm 0
        for(arma::uword j=posCO[0].size(); j>0; --j){
          
          // Check if chiasmata is before centromere, ignore if not
          if(posCO[0][j-1]<centromere){
            
            switch(currentChromosome){
            case 1: // Check if there's a switch between chr 1 and 2
              if(chromatidPairs[0](j-1,0) == currentChromatid){
                currentChromosome = 2;
                currentChromatid = chromatidPairs[0](j-1,1);
              }
              break;
            case 2: // Check if there is a switch between chr 2 and 1
              if(chromatidPairs[0](j-1,1) == currentChromatid){
                currentChromosome = 1;
                currentChromatid = chromatidPairs[0](j-1,0);
              }
            }
          }
        }
        
      }else{ // currentChromosome is 3 or 4
        
        // Loop through all chiasmata on arm 2
        for(arma::uword j=posCO[2].size(); j>0; --j){
          
          // Check if chiasmata is before centromere, ignore if not
          if(posCO[2][j-1]<centromere){
            
            switch(currentChromosome){
            case 3: // Check if there's a switch between chr 3 and 4
              if(chromatidPairs[2](j-1,0) == currentChromatid){
                currentChromosome = 4;
                currentChromatid = chromatidPairs[2](j-1,1);
              }
              break;
            case 4: // Check if there's a switch between chr 4 and 3
              if(chromatidPairs[2](j-1,1) == currentChromatid){
                currentChromosome = 3;
                currentChromatid = chromatidPairs[2](j-1,0);
              }
            }
          }
        }
      }
      
    }else{ // Centromere is in the tail
      
      if((currentChromosome==1) | (currentChromosome==4)){ // Working on arm 3
        
        // Find chromosome and chromatid before transition by looping 
        // through chiasmata on arm 3
        for(arma::uword j=posCO[3].size(); j>0; --j){
          
          // Check if chiasmata is before centromere, ignore if not
          if(posCO[3][j-1]<centromere){
            switch(currentChromosome){
            case 1: // Check if there's a switch between chr 1 and 4
              if(chromatidPairs[3](j-1,0) == currentChromatid){
                currentChromosome = 4;
                currentChromatid = chromatidPairs[3](j-1,1);
              }
              break;
            case 4: // Check if there's a switch between chr 4 and 1
              if(chromatidPairs[3](j-1,1) == currentChromatid){
                currentChromosome = 1;
                currentChromatid = chromatidPairs[3](j-1,0);
              }
            }
          }
        }
        
        // Find starting chromosome and chromatid by working back through head
        switch(currentChromosome){
        case 1: // Work through arm 0
          for(arma::uword j=posCO[0].size(); j>0; --j){
            switch(currentChromosome){
            case 1: // Check if there's a switch between chr 1 and 2
              if(chromatidPairs[0](j-1,0) == currentChromatid){
                currentChromosome = 2;
                currentChromatid = chromatidPairs[0](j-1,1);
              }
              break;
            case 2: // Check if there's a switch between chr 2 and 1
              if(chromatidPairs[0](j-1,1) == currentChromatid){
                currentChromosome = 1;
                currentChromatid = chromatidPairs[0](j-1,0);
              }
            }
          }
          break;
        case 4: // Work through arm 2
          for(arma::uword j=posCO[2].size(); j>0; --j){
            switch(currentChromosome){
            case 3: // Check if there's a switch between chr 3 and 4
              if(chromatidPairs[2](j-1,0) == currentChromatid){
                currentChromosome = 4;
                currentChromatid = chromatidPairs[2](j-1,1);
              }
              break;
            case 4: // Check if there's a switch between chr 4 and 3
              if(chromatidPairs[2](j-1,1) == currentChromatid){
                currentChromosome = 3;
                currentChromatid = chromatidPairs[2](j-1,0);
              }
            }
          }
        }
        
      }else{ // Working on arm 1
        
        // Find chromosome and chromatid before transition by looping 
        // through chiasmata on arm 1
        for(arma::uword j=posCO[1].size(); j>0; --j){
          
          // Check if chiasmata is before centromere, ignore if not
          if(posCO[1][j-1]<centromere){
            switch(currentChromosome){
            case 2: // Check if there's a switch between chr 2 and 3
              if(chromatidPairs[1](j-1,0) == currentChromatid){
                currentChromosome = 3;
                currentChromatid = chromatidPairs[1](j-1,1);
              }
              break;
            case 3: // Check if there's a switch between chr 3 and 2
              if(chromatidPairs[1](j-1,1) == currentChromatid){
                currentChromosome = 2;
                currentChromatid = chromatidPairs[1](j-1,0);
              }
            }
          }
        }
        
        // Find starting chromosome and chromatid by working back through head
        switch(currentChromosome){
        case 2: // Work through arm 0
          for(arma::uword j=posCO[0].size(); j>0; --j){
            switch(currentChromosome){
            case 1: // Check if there's a switch between chr 1 and 2
              if(chromatidPairs[0](j-1,0) == currentChromatid){
                currentChromosome = 2;
                currentChromatid = chromatidPairs[0](j-1,1);
              }
              break;
            case 2: // Check if there's a switch between chr 2 and 1
              if(chromatidPairs[0](j-1,1) == currentChromatid){
                currentChromosome = 1;
                currentChromatid = chromatidPairs[0](j-1,0);
              }
            }
          }
          break;
        case 3: // Work through arm 2
          for(arma::uword j=posCO[2].size(); j>0; --j){
            switch(currentChromosome){
            case 3: // Check if there's a switch between chr 3 and 4
              if(chromatidPairs[2](j-1,0) == currentChromatid){
                currentChromosome = 4;
                currentChromatid = chromatidPairs[2](j-1,1);
              }
              break;
            case 4: // Check if there's a switch between chr 4 and 3
              if(chromatidPairs[2](j-1,1) == currentChromatid){
                currentChromosome = 3;
                currentChromatid = chromatidPairs[2](j-1,0);
              }
            }
          }
        }
      }
    }
    
    // Fill in crossover map by working from head to tail
    arma::uword nBefore=0, nCO=0;
    (*output[i])(0,0) = currentChromosome;
    (*output[i])(0,1) = 1;
    
    // Records a crossover onto the chromosome now being read. The arms are
    // read from head to tail, so crossovers arrive in increasing order. One
    // past the last locus affects no locus and is not recorded, and neither
    // is any after it, which keeps every site in the history within the
    // chromosome's loci.
    auto recordCO = [&](double pos){
      nBefore = countLociBefore(genMap,pos,nBefore);
      if(nBefore<genMap.n_elem){
        ++nCO;
        (*output[i])(nCO,0) = currentChromosome;
        (*output[i])(nCO,1) = nBefore+1;
      }
    };
    
    if(currentChromosome<3){ // Start in arm 0
      
      // Fill crossovers in the head
      for(arma::uword j=0; j<posCO[0].size(); ++j){
        
        // Check if chiasmata involves current chromatid
        switch(currentChromosome){
        case 1: 
          if(chromatidPairs[0](j,0) == currentChromatid){
            currentChromosome = 2;
            currentChromatid = chromatidPairs[0](j,1);
            recordCO(posCO[0][j]);
          }
          break;
        case 2:
          if(chromatidPairs[0](j,1) == currentChromatid){
            currentChromosome = 1;
            currentChromatid = chromatidPairs[0](j,0);
            recordCO(posCO[0][j]);
          }
        }
      }
      
      // Fill crossovers in the tail
      if(currentChromosome==1){ // Move to arm 3
        for(arma::uword j=0; j<posCO[3].size(); ++j){
          switch(currentChromosome){
          case 1:
            if(chromatidPairs[3](j,0) == currentChromatid){
              currentChromosome = 4;
              currentChromatid = chromatidPairs[3](j,1);
              recordCO(posCO[3][j]);
            }
            break;
          case 4:
            if(chromatidPairs[3](j,1) == currentChromatid){
              currentChromosome = 1;
              currentChromatid = chromatidPairs[3](j,0);
              recordCO(posCO[3][j]);
            }
          }
        }
      }else{ // currentChromosome = 2, move to arm 1
        for(arma::uword j=0; j<posCO[1].size(); ++j){
          switch(currentChromosome){
          case 2:
            if(chromatidPairs[1](j,0) == currentChromatid){
              currentChromosome = 3;
              currentChromatid = chromatidPairs[1](j,1);
              recordCO(posCO[1][j]);
            }
            break;
          case 3:
            if(chromatidPairs[1](j,1) == currentChromatid){
              currentChromosome = 2;
              currentChromatid = chromatidPairs[1](j,0);
              recordCO(posCO[1][j]);
            }
          }
        }
      }
    }else{ // currentChromosome>2, start in arm 2
      
      // Fill crossovers in the head
      for(arma::uword j=0; j<posCO[2].size(); ++j){
        switch(currentChromosome){
        case 3:
          if(chromatidPairs[2](j,0) == currentChromatid){
            currentChromosome = 4;
            currentChromatid = chromatidPairs[2](j,1);
            recordCO(posCO[2][j]);
          }
          break;
        case 4:
          if(chromatidPairs[2](j,1) == currentChromatid){
            currentChromosome = 3;
            currentChromatid = chromatidPairs[2](j,0);
            recordCO(posCO[2][j]);
          }
        }
      }
      
      // Fill crossovers in the tail
      if(currentChromosome==4){ // Move to arm 3
        for(arma::uword j=0; j<posCO[3].size(); ++j){
          switch(currentChromosome){
          case 1:
            if(chromatidPairs[3](j,0) == currentChromatid){
              currentChromosome = 4;
              currentChromatid = chromatidPairs[3](j,1);
              recordCO(posCO[3][j]);
            }
            break;
          case 4:
            if(chromatidPairs[3](j,1) == currentChromatid){
              currentChromosome = 1;
              currentChromatid = chromatidPairs[3](j,0);
              recordCO(posCO[3][j]);
            }
          }
        }
      }else{ // currentChromosome = 3, move to arm 1
        for(arma::uword j=0; j<posCO[1].size(); ++j){
          switch(currentChromosome){
          case 2:
            if(chromatidPairs[1](j,0) == currentChromatid){
              currentChromosome = 3;
              currentChromatid = chromatidPairs[1](j,1);
              recordCO(posCO[1][j]);
            }
            break;
          case 3:
            if(chromatidPairs[1](j,1) == currentChromatid){
              currentChromosome = 2;
              currentChromatid = chromatidPairs[1](j,0);
              recordCO(posCO[1][j]);
            }
          }
        }
      }
    }
    *output[i] = removeDoubleCO(output[i]->rows(arma::span(0,nCO)));
  }
  
}

// Copies packed genotypes for sites [start, stop) from inChr to outChr.
// start and stop are 1-indexed site numbers, as recorded in a recombination
// history.
//
// A haplotype is written as a series of these calls, one per segment, in
// order of site from site 1, so that each covers the sites the one before it
// stopped at. Bits after stop in its byte may therefore be set to zero,
// because the next segment writes them, and bits before start in its byte
// are kept, because the segment before wrote them. A byte is only merged
// with what outChr holds when an earlier segment has written part of it.
// The new genotypes are not initialized, and a merge with an unwritten byte
// gives the right bits but reads the others, which valgrind reports as use
// of uninitialized memory in everything later computed from the genotypes:
// compilers may compute the merge with an exclusive or, which valgrind
// cannot see does not depend on the bits that are kept.
//
// The haplotypes are passed as pointers rather than as arma::Col so that a
// caller can hand over a column of a cube without Armadillo materializing a
// temporary copy of it.
void transferGeno(const unsigned char* inChr,
                  unsigned char* outChr,
                  int start,
                  int stop){
  start -= 1; // R to C++
  stop -= 1; // R to C++
  int startByte = start / 8;
  int stopByte = stop / 8;
  // Bits of the first byte from start on, and of the last byte before stop
  unsigned int first = (0xFFu << (start % 8)) & 0xFFu;
  unsigned int last = (1u << (stop % 8)) - 1u;
  // Takes the bits in mask from inChr and leaves the others as they are
  auto merge = [&](int byte, unsigned int mask){
    outChr[byte] = static_cast<unsigned char>(
      (inChr[byte] & mask) | (outChr[byte] & ~mask));
  };
  // Takes the bits in mask from inChr and sets the others to zero, for a
  // byte that no earlier segment has written
  auto put = [&](int byte, unsigned int mask){
    outChr[byte] = static_cast<unsigned char>(inChr[byte] & mask);
  };
  if(startByte == stopByte){
    // A byte past the end is never read, because its mask is zero
    if(first & last){
      if(first == 0xFFu){
        put(startByte, last);
      }else{
        merge(startByte, first & last);
      }
    }
    return;
  }
  if(first != 0xFFu){
    merge(startByte, first);
    ++startByte;
  }
  std::memcpy(outChr+startByte, inChr+startByte,
              static_cast<std::size_t>(stopByte-startByte));
  if(last != 0u){
    put(stopByte, last);
  }
}

// Simulates a gamete using a count-location model for recombination
// rng is the explicit dqrng stream used for crossover sampling and thinning.
//
// The parental haplotypes and the gamete are passed as pointers to nBins
// bytes of packed genotypes. Passing pointers lets the caller read parents
// straight out of a genotype cube and write the gamete straight into the
// progeny cube, with no intermediate copies of either.
void bivalent(const unsigned char* chr1,
              const unsigned char* chr2,
              arma::uword nBins,
              const arma::vec& genMap,
              double genLen,
              double v,
              double p,
              unsigned char* output,
              arma::Mat<int>& hist,
              alphasimrRng::rngEngine& rng){
  findBivalentCO(genMap, genLen, v, p, hist, rng);
  if(output==nullptr){
    // Only the recombination history is wanted, as when genotypes are
    // stored by founder haplotype. The random draws are those above, so
    // they are the same whether or not the gamete is written.
    return;
  }
  if(hist.n_rows==1){
    // No crossovers between loci, so the gamete is a copy of one chromosome.
    // It is not always chromosome 1, because crossovers before the first
    // locus change which chromosome the gamete starts on.
    std::memcpy(output, (hist(0,0)==1) ? chr1 : chr2, nBins);
  }else{
    int nSites = int(nBins)*8+1;

    // Fill-in based on recombination history
    for(arma::uword i=0; i<(hist.n_rows-1); ++i){
      switch(hist(i,0)){
      case 1: //Chromosome 1
        transferGeno(chr1, output,
                     hist(i,1), hist(i+1,1));
        break;
      case 2: //Chromosome 2
        transferGeno(chr2, output,
                     hist(i,1), hist(i+1,1));
      }
    }

    // Fill-in last sites
    switch(hist(hist.n_rows-1,0)){
    case 1:
      transferGeno(chr1, output,
                   hist(hist.n_rows-1,1),
                   nSites);
      break;
    case 2:
      transferGeno(chr2, output,
                   hist(hist.n_rows-1,1),
                   nSites);
    }
  }
}

// Resolves one gamete of a quadrivalent from its recombination history.
// chr holds pointers to the four parental haplotypes, each of nBins bytes,
// indexed by the chromosome numbers (1-4) recorded in the history.
void resolveQuadGamete(const unsigned char* const chr[4],
                       arma::uword nBins,
                       const arma::Mat<int>& hist,
                       unsigned char* output){
  if(hist.n_rows==1){
    // No crossovers, so the gamete is a copy of a single chromosome
    std::memcpy(output, chr[hist(0,0)-1], nBins);
    return;
  }

  // Fill-in based on recombination history
  for(arma::uword i=0; i<(hist.n_rows-1); ++i){
    transferGeno(chr[hist(i,0)-1], output,
                 hist(i,1), hist(i+1,1));
  }

  // Fill-in last sites
  transferGeno(chr[hist(hist.n_rows-1,0)-1], output,
               hist(hist.n_rows-1,1),
               int(nBins)*8+1);
}

// Simulates a pair of gametes using a count-location model for recombination
// rng is the explicit dqrng stream used for crossover sampling and thinning.
//
// As in bivalent, the parental haplotypes and the gametes are passed as
// pointers to nBins bytes of packed genotypes so that no copies are made on
// the way in or out.
void quadrivalent(const unsigned char* chr1,
                  const unsigned char* chr2,
                  const unsigned char* chr3,
                  const unsigned char* chr4,
                  arma::uword nBins,
                  const arma::vec& genMap,
                  double genLen,
                  double centromere,
                  double v,
                  double p,
                  unsigned char* output1,
                  unsigned char* output2,
                  arma::Mat<int>& hist1,
                  arma::Mat<int>& hist2,
                  alphasimrRng::rngEngine& rng){
  const unsigned char* const chr[4] = {chr1, chr2, chr3, chr4};

  findQuadrivalentCO(genMap, genLen, centromere, v, p, rng, hist1, hist2);

  if(output1==nullptr){
    // Only the recombination histories are wanted; see bivalent
    return;
  }
  resolveQuadGamete(chr, nBins, hist1, output1);
  resolveQuadGamete(chr, nBins, hist2, output2);
}

// Checks one parent's genetic map against its genotypes before a parallel
// region reads them. Meiosis reads and writes haplotypes through raw
// pointers, so a map or centromere vector of the wrong length would be read
// out of bounds on a worker thread rather than reported. Every chromosome
// needs a map and a genetic length, and its map can have no more loci than
// its packed genotypes hold, because a crossover is placed at a locus of the
// map and copied from that locus's byte. Centromeres are read only when
// quadrivalents can form, so they are only checked then.
void checkMeiosisMap(const ConstGenoView& geno,
                     const arma::field<arma::vec>& genMap,
                     const arma::vec& genLen,
                     const arma::vec& centromere,
                     bool useCentromere){
  arma::uword nChr = geno.n_elem;
  if(genMap.n_elem != nChr){
    Rcpp::stop("genMap must have one map per chromosome");
  }
  if(genLen.n_elem != nChr){
    Rcpp::stop("genLen must have one value per chromosome");
  }
  if(useCentromere && (centromere.n_elem != nChr)){
    Rcpp::stop("centromere must have one value per chromosome");
  }
  for(arma::uword chr=0; chr<nChr; ++chr){
    if(genMap(chr).n_elem > 8*geno(chr).n_rows){
      Rcpp::stop("genMap has more loci than the genotypes on a chromosome");
    }
  }
}

// Makes crosses between diploid individuals.
// motherGeno: female genotypes
// mother: female parents
// fatherGeno: male genotypes
// father: male parents
// femaleMap: chromosome genetic maps
// maleMap: chromosome genetic maps
// femaleGenLen: chromosome genetic lengths for the female map
// maleGenLen: chromosome genetic lengths for the male map
// trackRec: track recombination
// motherPloidy: ploidy level of mother 
// fatherPloidy: ploidy level of father
// v: interference parameter for gamma model
// p: proportion of non-interfering crossovers
// quadProb: probability of quadrivalent formation
// nThreads: number of threads for parallel computing
// nGen: number of generations, where those after the first are selfing
//
// The work is done by crossImpl, which cross and crossHist share. With the
// parents' genotypes, it writes the progeny's genotypes. Without them, as
// when genotypes are stored by founder haplotype, it writes only the
// recombination histories. Both make exactly the same random draws in the
// same order, because the draws are made in finding the crossovers and
// never in copying alleles, so the two give the same progeny from a seed.
namespace {

// Checks the maps that meiosis reads when there are no genotypes to check
// them against. See checkMeiosisMap.
void checkMeiosisMapOnly(arma::uword nChr,
                         const arma::field<arma::vec>& genMap,
                         const arma::vec& genLen,
                         const arma::vec& centromere,
                         bool useCentromere){
  if(nChr == 0){
    Rcpp::stop("the genetic map must have at least one chromosome");
  }
  if(genMap.n_elem != nChr){
    Rcpp::stop("genMap must have one map per chromosome");
  }
  if(genLen.n_elem != nChr){
    Rcpp::stop("genLen must have one value per chromosome");
  }
  if(useCentromere && (centromere.n_elem != nChr)){
    Rcpp::stop("centromere must have one value per chromosome");
  }
}

// Makes one parent's gametes for one chromosome of one progeny.
//
// x, the order the parent's chromosomes pair in, which is shuffled here. It
//   is carried from one progeny to the next.
// parPtr(h), the parent's haplotype h
// outPtr(h), where to write haplotype h of the progeny. Both return null
//   when only histories are made, which tells bivalent and quadrivalent to
//   skip copying alleles.
// useHist, are the recombination histories wanted
// addHist(hist, h), receives the history of haplotype h of the progeny,
//   whose sources are the parent's chromosome copies
// progenyChr, the progeny's next haplotype, advanced past those made
// hist1 and hist2, working memory reused between gametes
template<class ParPtr, class OutPtr, class AddHist>
void makeGametes(arma::uvec& x,
                 const ParPtr& parPtr,
                 const OutPtr& outPtr,
                 bool useHist,
                 const AddHist& addHist,
                 arma::uword& progenyChr,
                 arma::uword nBins,
                 arma::uword chr,
                 const arma::field<arma::vec>& genMap,
                 const arma::vec& genLen,
                 const arma::vec& centromere,
                 double v,
                 double p,
                 double quadProb,
                 arma::Mat<int>& hist1,
                 arma::Mat<int>& hist2,
                 alphasimrRng::rngEngine& rng){
  const arma::uword ploidy = x.n_elem;
  alphasimrRng::shuffle(x, rng);

  // Maps the n chromosomes a history names, counted from one in pairing
  // order from position i, back to the parent's chromosome copies
  auto label = [&](arma::Mat<int>& hist, arma::uword i, int n){
    hist.col(0) *= 100; //To avoid conflicts
    for(int k=0; k<n; ++k){
      hist.col(0).replace(100*(k+1), int(x(i+k))+1);
    }
  };

  // Pairs the chromosomes at positions i and i+1
  auto pair = [&](arma::uword i){
    bivalent(parPtr(x(i)), parPtr(x(i+1)), nBins, genMap(chr), genLen(chr),
             v, p, outPtr(progenyChr), hist1, rng);
    if(useHist){
      label(hist1, i, 2);
      addHist(hist1, progenyChr);
    }
    ++progenyChr;
  };

  for(arma::uword i=0; i<ploidy; i+=4){
    if((ploidy-i)>2){
      if(alphasimrRng::runif(rng)>quadProb){
        pair(i);
        pair(i+2);
      }else{
        //Quadrivalent
        quadrivalent(parPtr(x(i)), parPtr(x(i+1)),
                     parPtr(x(i+2)), parPtr(x(i+3)),
                     nBins, genMap(chr), genLen(chr), centromere(chr),
                     v, p, outPtr(progenyChr), outPtr(progenyChr+1),
                     hist1, hist2, rng);
        if(useHist){
          // Both quadrivalent gametes are labeled 1-4 across all four
          // chromosomes, so each history needs all four mapped back
          label(hist1, i, 4);
          addHist(hist1, progenyChr);
          label(hist2, i, 4);
          addHist(hist2, progenyChr+1);
        }
        progenyChr += 2;
      }
    }else{
      pair(i);
    }
  }
}

// Expresses a gamete in terms of an earlier ancestor. hist is the gamete's
// history, whose sources are the chromosome copies of an individual, and
// copies holds one history for each of those copies, whose sources are the
// ancestor's copies. Neighboring segments from the same source are joined.
arma::Mat<int> traceHist(const arma::Mat<int>& hist,
                         const std::vector<arma::Mat<int> >& copies){
  std::vector<int> src, site;
  for(arma::uword i=0; i<hist.n_rows; ++i){
    // The gamete follows this copy from start up to, but not including, stop
    const arma::Mat<int>& copy = copies[hist(i,0)-1];
    const int start = hist(i,1);
    const bool isLast = (i+1)==hist.n_rows;
    const int stop = isLast ? 0 : hist(i+1,1);
    for(arma::uword j=0; j<copy.n_rows; ++j){
      if(!isLast && (copy(j,1)>=stop)){
        break;
      }
      if(((j+1)<copy.n_rows) && (copy(j+1,1)<=start)){
        continue; // Ends before the gamete joins this copy
      }
      if(src.empty() || (src.back()!=copy(j,0))){
        src.push_back(copy(j,0));
        site.push_back(std::max(start, copy(j,1)));
      }
    }
  }
  arma::Mat<int> output(src.size(), 2);
  std::copy(src.begin(), src.end(), output.begin());
  std::copy(site.begin(), site.end(), output.begin()+src.size());
  return output;
}

// motherGeno and fatherGeno are both null when only histories are wanted,
// and nMother and nFather are then the numbers of parents.
//
// With nGen above one, each progeny of the cross is followed by nGen-1
// generations of selfing with one offspring each, and only the last
// generation's genotypes are returned. Each work item takes an individual
// through all of its generations before starting the next, so the
// genotypes in between only ever need room for one individual. The
// recombination histories, when tracked, are those of every generation, one
// generation after another.
//
// Without genotypes, the output is instead what the progeny's genomes are
// composed from: the histories from the cross's parents straight to the
// last generation, as traced. With one generation these are the tracked
// histories themselves, so trackRec must be true.
Rcpp::List crossImpl(
    const ConstGenoView* motherGeno,
    arma::uword nMother,
    arma::uvec mother,
    const ConstGenoView* fatherGeno,
    arma::uword nFather,
    arma::uvec father,
    const arma::field<arma::vec>& femaleMap,
    const arma::field<arma::vec>& maleMap,
    const arma::vec& femaleGenLen,
    const arma::vec& maleGenLen,
    bool trackRec,
    arma::uword motherPloidy,
    arma::uword fatherPloidy,
    double v,
    double p,
    const arma::vec& motherCentromere,
    const arma::vec& fatherCentromere,
    double quadProb,
    int nThreads,
    int nGen){
  const bool copyGeno = (motherGeno!=nullptr);
  if(copyGeno != (fatherGeno!=nullptr)){
    Rcpp::stop("both parents' genotypes or neither must be given");
  }
  if(nGen<1){
    Rcpp::stop("nGen must be at least one");
  }
  if((nGen>1) && (motherPloidy!=fatherPloidy)){
    Rcpp::stop("selfing needs parents of the same ploidy");
  }
  // Is ancestry traced back through several generations
  const bool trace = !copyGeno && (nGen>1);
  if(!copyGeno && !trackRec && !trace){
    Rcpp::stop("recombination must be tracked when genotypes are not made");
  }
  // The parents pick the genotype slices that meiosis reads through raw
  // pointers, so they are checked here, before the parallel region. The
  // indexes are still one based, and a zero or negative index from R has
  // become 0 or a very large value.
  if(mother.n_elem!=father.n_elem){
    Rcpp::stop("mother and father must have the same length");
  }
  arma::uword nChr;
  if(copyGeno){
    if((motherGeno->n_elem==0) ||
       (fatherGeno->n_elem!=motherGeno->n_elem)){
      Rcpp::stop("mother and father genotypes must have the same chromosomes");
    }
    nChr = motherGeno->n_elem;
    // Each chromosome's genetic length is read inside the parallel region
    if((femaleGenLen.n_elem!=nChr) || (maleGenLen.n_elem!=nChr)){
      Rcpp::stop("genLen must have one value per chromosome");
    }
    // So are its map and centromere, and the father's gametes are copied
    // with the mother's number of bytes per chromosome into progeny laid
    // out like the mother, so the parents must match chromosome by
    // chromosome
    checkMeiosisMap(*motherGeno, femaleMap, femaleGenLen, motherCentromere,
                    motherPloidy>2);
    checkMeiosisMap(*fatherGeno, maleMap, maleGenLen, fatherCentromere,
                    fatherPloidy>2);
    for(arma::uword chr=0; chr<nChr; ++chr){
      if((*fatherGeno)(chr).n_rows!=(*motherGeno)(chr).n_rows){
        Rcpp::stop("mother and father genotypes must have the same loci");
      }
    }
    if(((*motherGeno)(0).n_cols!=motherPloidy) ||
       ((*fatherGeno)(0).n_cols!=fatherPloidy)){
      Rcpp::stop("ploidy does not match the parents' genotypes");
    }
    nMother = (*motherGeno)(0).n_slices;
    nFather = (*fatherGeno)(0).n_slices;
  }else{
    nChr = femaleMap.n_elem;
    checkMeiosisMapOnly(nChr, femaleMap, femaleGenLen, motherCentromere,
                        motherPloidy>2);
    checkMeiosisMapOnly(nChr, maleMap, maleGenLen, fatherCentromere,
                        fatherPloidy>2);
  }
  if(mother.n_elem>0){
    if((mother.min()<1) || (mother.max()>nMother) ||
       (father.min()<1) || (father.max()>nFather)){
      Rcpp::stop("Invalid parent index");
    }
  }
  mother -= 1; // R to C++
  father -= 1; // R to C++
  arma::uword ploidy = (motherPloidy+fatherPloidy)/2;
  arma::uword nInd = mother.n_elem;
  //Output data
  // Sized up front so that gametes are written straight into the output,
  // which is allocated in R so that it can be returned without a copy
  std::unique_ptr<NewGeno> geno;
  if(copyGeno){
    geno.reset(new NewGeno(viewBins(*motherGeno),ploidy,nInd));
  }
  RecHist hist;
  RecHist traced;
  arma::uword nBlocks = countBlocks(nInd);
  arma::uword nWork = nChr*nBlocks;
  if(nWork < static_cast<arma::uword>(nThreads) ){
    nThreads = static_cast<int>(nWork);
  }
  if(nThreads < 1){
    nThreads = 1;
  }
  if(trace){
    traced.setSize(nInd,nChr,ploidy,nWork);
  }
  if(trackRec){
    hist.setSize(nInd*arma::uword(nGen),nChr,ploidy,nWork);
  }
  std::vector<alphasimrRng::rngPtr> workRngs = makeWorkRngs(nWork);
  //Loop through chromosome by individual block pairs
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nThreads)
#endif
  for(arma::uword work=0; work<nWork; ++work){
    arma::uword chr = work/nBlocks;
    arma::uword block = work%nBlocks;
    arma::uword indStart = blockStart(nInd, nBlocks, block);
    arma::uword indEnd = blockStart(nInd, nBlocks, block+1);
    alphasimrRng::rngEngine& rng = *workRngs[work];
    arma::Mat<int> hist1, hist2;
    arma::uvec xm(motherPloidy); // Indicator for mother chromosomes
    for(arma::uword i=0; i<motherPloidy; ++i)
      xm(i) = i;
    arma::uvec xf(fatherPloidy); // Indicator for father chromosomes
    for(arma::uword i=0; i<fatherPloidy; ++i)
      xf(i) = i;
    arma::uword nBins = copyGeno ? (*motherGeno)(chr).n_rows : 0;
    // Haplotypes of the generations before the last. Each is written to one
    // of the two and read from it by the next, which writes to the other.
    std::vector<unsigned char> between[2];
    if(copyGeno && (nGen>1)){
      between[0].resize(nBins*ploidy);
      between[1].resize(nBins*ploidy);
    }
    // Traced histories of the last generation made and the one being made
    std::vector<arma::Mat<int> > prevTrace, nextTrace;
    if(trace){
      prevTrace.resize(ploidy);
      nextTrace.resize(ploidy);
    }

    //Loop through the individuals of this block
    for(arma::uword ind=indStart; ind<indEnd; ++ind){
      for(int gen=0; gen<nGen; ++gen){
        // After the first generation, both parents are the individual made
        // by the one before
        auto parPtr = [&](const ConstGenoView* parGeno, arma::uword par,
                          arma::uword h) -> const unsigned char* {
          if(!copyGeno){
            return nullptr;
          }
          if(gen==0){
            return (*parGeno)(chr).slice_colptr(par, h);
          }
          return between[(gen-1)%2].data() + h*nBins;
        };
        auto mPtr = [&](arma::uword h){
          return parPtr(motherGeno, mother(ind), h);
        };
        auto fPtr = [&](arma::uword h){
          return parPtr(fatherGeno, father(ind), h);
        };
        auto oPtr = [&](arma::uword h) -> unsigned char* {
          if(!copyGeno){
            return nullptr;
          }
          if(gen==(nGen-1)){
            return (*geno)(chr).slice_colptr(ind, h);
          }
          return between[gen%2].data() + h*nBins;
        };
        auto addHist = [&](arma::Mat<int>& x, arma::uword h){
          if(trackRec){
            hist.addHist(x, arma::uword(gen)*nInd+ind, chr, h, work);
          }
          if(trace){
            nextTrace[h] = (gen==0) ? x : traceHist(x, prevTrace);
          }
        };

        arma::uword progenyChr = 0;
        //Female gamete
        makeGametes(xm, mPtr, oPtr, trackRec || trace, addHist, progenyChr,
                    nBins, chr, femaleMap, femaleGenLen, motherCentromere,
                    v, p, quadProb, hist1, hist2, rng);
        //Male gamete
        makeGametes(xf, fPtr, oPtr, trackRec || trace, addHist, progenyChr,
                    nBins, chr, maleMap, maleGenLen, fatherCentromere,
                    v, p, quadProb, hist1, hist2, rng);
        prevTrace.swap(nextTrace);
      } //End generation loop
      if(trace){
        for(arma::uword h=0; h<ploidy; ++h){
          traced.addHist(prevTrace[h], ind, chr, h, work);
        }
      }
    } //End individual loop
  } //End work loop
  Rcpp::List output;
  if(copyGeno){
    output["geno"] = geno->list();
  }
  if(trackRec){
    output["recHist"] = hist.pack();
  }
  if(!copyGeno){
    if(trace){
      output["traced"] = traced.pack();
    }else{
      output["traced"] = output["recHist"];
    }
  }
  return output;
}

} // namespace

// [[Rcpp::export]]
Rcpp::List cross(
    const Rcpp::List& motherGenoList,
    arma::uvec mother,
    const Rcpp::List& fatherGenoList,
    arma::uvec father,
    const arma::field<arma::vec>& femaleMap,
    const arma::field<arma::vec>& maleMap,
    const arma::vec& femaleGenLen,
    const arma::vec& maleGenLen,
    bool trackRec,
    arma::uword motherPloidy,
    arma::uword fatherPloidy,
    double v,
    double p,
    const arma::vec& motherCentromere,
    const arma::vec& fatherCentromere,
    double quadProb,
    int nThreads,
    int nGen=1){
  // The parents' genotypes are read in place. See genoView.h.
  ConstGenoView motherGeno(motherGenoList);
  ConstGenoView fatherGeno(fatherGenoList);
  return crossImpl(&motherGeno, 0, mother, &fatherGeno, 0, father,
                   femaleMap, maleMap, femaleGenLen, maleGenLen, trackRec,
                   motherPloidy, fatherPloidy, v, p, motherCentromere,
                   fatherCentromere, quadProb, nThreads, nGen);
}

// Makes the recombination histories of crosses without their genotypes,
// for populations whose genotypes are stored by founder haplotype. The
// arguments are those of cross, with the numbers of potential mothers and
// fathers in place of their genotypes. It returns a list holding traced,
// the histories from the parents to the progeny, whose sources are the
// parents' chromosome copies, and recHist, as in cross, when trackRec is
// true. The two differ only when nGen is above one.
// [[Rcpp::export]]
Rcpp::List crossHist(
    arma::uword nMother,
    arma::uvec mother,
    arma::uword nFather,
    arma::uvec father,
    const arma::field<arma::vec>& femaleMap,
    const arma::field<arma::vec>& maleMap,
    const arma::vec& femaleGenLen,
    const arma::vec& maleGenLen,
    arma::uword motherPloidy,
    arma::uword fatherPloidy,
    double v,
    double p,
    const arma::vec& motherCentromere,
    const arma::vec& fatherCentromere,
    double quadProb,
    int nThreads,
    int nGen=1,
    bool trackRec=true){
  return crossImpl(nullptr, nMother, mother, nullptr, nFather, father,
                   femaleMap, maleMap, femaleGenLen, maleGenLen, trackRec,
                   motherPloidy, fatherPloidy, v, p, motherCentromere,
                   fatherCentromere, quadProb, nThreads, nGen);
}


// Creates DH lines from diploid individuals. As with cross, the work is
// done by an implementation shared with a version that makes only the
// recombination histories: createDH2Impl, with geno null and the number
// and ploidy of the parents given instead.
namespace {

Rcpp::List createDH2Impl(
    const ConstGenoView* genoPtr, arma::uword nInd, arma::uword parPloidy,
    const arma::uvec& nDH, const arma::field<arma::vec>& genMap,
    const arma::vec& genLen, double v, double p, bool trackRec,
    int nThreads){
  const bool copyGeno = (genoPtr!=nullptr);
  if(!copyGeno && !trackRec){
    Rcpp::stop("recombination must be tracked when genotypes are not made");
  }
  arma::uword nChr;
  if(copyGeno){
    const ConstGenoView& geno = *genoPtr;
    nChr = geno.n_elem;
    // The view, unlike arma::field, does not check its indexes
    if(nChr == 0){
      Rcpp::stop("geno must have at least one chromosome");
    }
    nInd = geno(0).n_slices;
    // Each chromosome's genetic length is read inside the parallel region
    if(genLen.n_elem != nChr){
      Rcpp::stop("genLen must have one value per chromosome");
    }
    // So is its map, and both of the first two haplotypes are read
    checkMeiosisMap(geno, genMap, genLen, arma::vec(), false);
    parPloidy = geno(0).n_cols;
  }else{
    nChr = genMap.n_elem;
    checkMeiosisMapOnly(nChr, genMap, genLen, arma::vec(), false);
  }
  if(parPloidy < 2){
    Rcpp::stop("doubled haploids need at least two haplotypes");
  }
  // nDH holds one value per individual, so an individual's output slices
  // no longer sit at a fixed stride. They start at the running total of
  // the individuals before it. The offsets are built once, before the
  // parallel region, so that every thread can work out its own write
  // positions without coordinating with any other. Accumulating them as
  // the loop ran would make the result depend on the thread count.
  if(nDH.n_elem != nInd){
    Rcpp::stop("nDH must have one value per individual");
  }
  arma::uword nOut = arma::accu(nDH);
  arma::uvec offset = arma::cumsum(nDH) - nDH;
  //Output data
  // Sized up front so that gametes are written straight into the output,
  // which is allocated in R so that it can be returned without a copy
  std::unique_ptr<NewGeno> output;
  if(copyGeno){
    output.reset(new NewGeno(viewBins(*genoPtr),2,nOut));
  }
  RecHist hist;
  arma::uword nBlocks = countBlocks(nInd);
  arma::uword nWork = nChr*nBlocks;
  if(nWork < static_cast<arma::uword>(nThreads) ){
    nThreads = static_cast<int>(nWork);
  }
  if(nThreads < 1){
    nThreads = 1;
  }
  if(trackRec){
    hist.setSize(nOut,nChr,2,nWork);
  }
  std::vector<alphasimrRng::rngPtr> workRngs = makeWorkRngs(nWork);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nThreads)
#endif
  for(arma::uword work=0; work<nWork; ++work){ //Work loop
    arma::uword chr = work/nBlocks;
    arma::uword block = work%nBlocks;
    arma::uword indStart = blockStart(nInd, nBlocks, block);
    arma::uword indEnd = blockStart(nInd, nBlocks, block+1);
    alphasimrRng::rngEngine& rng = *workRngs[work];
    arma::Mat<int> histMat;
    arma::uword nBins = copyGeno ? (*genoPtr)(chr).n_rows : 0;
    arma::Cube<unsigned char>* tmp = copyGeno ? &(*output)(chr) : nullptr;
    // Null when only the histories are made; see crossImpl
    auto gPtr = [&](arma::uword i, arma::uword h) -> const unsigned char* {
      return copyGeno ? (*genoPtr)(chr).slice_colptr(i, h) : nullptr;
    };
    auto oPtr = [&](arma::uword i, arma::uword h) -> unsigned char* {
      return copyGeno ? tmp->slice_colptr(i, h) : nullptr;
    };
    arma::uvec x = {0,1};
    for(arma::uword ind=indStart; ind<indEnd; ++ind){ //Individual loop
      for(arma::uword i=0; i<nDH(ind); ++i){ //nDH loop
        arma::uword out = offset(ind)+i;
        alphasimrRng::shuffle(x, rng);
        bivalent(gPtr(ind, x(0)),
                 gPtr(ind, x(1)),
                 nBins,
                 genMap(chr),
                 genLen(chr),
                 v,
                 p,
                 oPtr(out, 0),
                 histMat,
                 rng);
        // Both haplotypes of a doubled haploid are the same gamete
        if(copyGeno){
          std::memcpy(oPtr(out, 1), oPtr(out, 0), nBins);
        }
        for(arma::uword j=0; j<2; ++j){ //ploidy loop
          if(trackRec){
            if((x(0)==1) & (j==0)){
              histMat.col(0).transform([](int val){return val%2+1;});
            }
            hist.addHist(histMat,out,chr,j,work);
          }
        } //End ploidy loop
      } //End nDH loop
    } //End individual loop
  } //End work loop
  if(!copyGeno){
    return Rcpp::List::create(Rcpp::Named("recHist")=hist.pack());
  }
  if(trackRec){
    return Rcpp::List::create(Rcpp::Named("geno")=output->list(),
                              Rcpp::Named("recHist")=hist.pack());
  }
  return Rcpp::List::create(Rcpp::Named("geno")=output->list());
}

} // namespace

// [[Rcpp::export]]
Rcpp::List createDH2(
    const Rcpp::List& genoList,
    const arma::uvec& nDH, const arma::field<arma::vec>& genMap,
    const arma::vec& genLen, double v, double p, bool trackRec,
    int nThreads){
  // The parents' genotypes are read in place. See genoView.h.
  ConstGenoView geno(genoList);
  return createDH2Impl(&geno, 0, 0, nDH, genMap, genLen, v, p, trackRec,
                       nThreads);
}

// Makes the recombination histories of doubled haploids without their
// genotypes; see crossHist. nDH has one value for each of the parents,
// which have parPloidy chromosome copies.
// [[Rcpp::export]]
Rcpp::List createDH2Hist(
    arma::uword parPloidy,
    const arma::uvec& nDH, const arma::field<arma::vec>& genMap,
    const arma::vec& genLen, double v, double p, int nThreads){
  return createDH2Impl(nullptr, nDH.n_elem, parPloidy, nDH, genMap, genLen,
                       v, p, true, nThreads);
}

// Samples gametes from individuals. As with cross, the work is done by an
// implementation shared with a version that makes only the recombination
// histories: createReducedGenomeImpl, with geno null and the number of
// parents given instead.
namespace {

Rcpp::List createReducedGenomeImpl(
    const ConstGenoView* genoPtr, arma::uword nInd,
    const arma::uvec& nProgeny, const arma::field<arma::vec>& genMap,
    const arma::vec& genLen, double v, double p, bool trackRec,
    arma::uword ploidy, const arma::vec& centromere, double quadProb,
    int nThreads){
  const bool copyGeno = (genoPtr!=nullptr);
  if(!copyGeno && !trackRec){
    Rcpp::stop("recombination must be tracked when genotypes are not made");
  }
  arma::uword nChr;
  if(copyGeno){
    const ConstGenoView& geno = *genoPtr;
    nChr = geno.n_elem;
    // The view, unlike arma::field, does not check its indexes
    if(nChr == 0){
      Rcpp::stop("geno must have at least one chromosome");
    }
    nInd = geno(0).n_slices;
    // Each chromosome's genetic length is read inside the parallel region
    if(genLen.n_elem != nChr){
      Rcpp::stop("genLen must have one value per chromosome");
    }
    // So are its map and, with quadrivalents, its centromeres
    checkMeiosisMap(geno, genMap, genLen, centromere, ploidy>2);
    if(geno(0).n_cols != ploidy){
      Rcpp::stop("ploidy does not match the genotypes");
    }
  }else{
    nChr = genMap.n_elem;
    checkMeiosisMapOnly(nChr, genMap, genLen, centromere, ploidy>2);
  }
  // nProgeny holds one value per individual. Unlike createDH2 the work
  // loop below is partitioned over progeny rather than over individuals,
  // so each output slice has to be able to name its own parent. With a
  // single value that was ind/nProgeny; with a vector it is a lookup
  // table, built once before the parallel region so that the answer does
  // not depend on how the work was divided.
  if(nProgeny.n_elem != nInd){
    Rcpp::stop("nProgeny must have one value per individual");
  }
  arma::uword nOut = arma::accu(nProgeny);
  arma::uvec parentOf(nOut);
  {
    arma::uword k=0;
    for(arma::uword i=0; i<nInd; ++i){
      for(arma::uword j=0; j<nProgeny(i); ++j){
        parentOf(k) = i;
        ++k;
      }
    }
  }
  //Output data
  // Sized up front so that gametes are written straight into the output,
  // which is allocated in R so that it can be returned without a copy
  std::unique_ptr<NewGeno> output;
  if(copyGeno){
    output.reset(new NewGeno(viewBins(*genoPtr),ploidy/2,nOut));
  }
  RecHist hist;
  arma::uword nBlocks = countBlocks(nOut);
  arma::uword nWork = nChr*nBlocks;
  if(nWork < static_cast<arma::uword>(nThreads) ){
    nThreads = static_cast<int>(nWork);
  }
  if(nThreads < 1){
    nThreads = 1;
  }
  if(trackRec){
    hist.setSize(nOut,nChr,ploidy/2,nWork);
  }
  std::vector<alphasimrRng::rngPtr> workRngs = makeWorkRngs(nWork);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nThreads)
#endif
  for(arma::uword work=0; work<nWork; ++work){ //Work loop
    arma::uword chr = work/nBlocks;
    arma::uword block = work%nBlocks;
    arma::uword indStart = blockStart(nOut, nBlocks, block);
    arma::uword indEnd = blockStart(nOut, nBlocks, block+1);
    alphasimrRng::rngEngine& rng = *workRngs[work];
    arma::Mat<int> hist1, hist2;
    arma::uword nBins = copyGeno ? (*genoPtr)(chr).n_rows : 0;
    arma::Cube<unsigned char>* tmpGeno = copyGeno ? &(*output)(chr) : nullptr;
    // Null when only the histories are made; see crossImpl
    auto gPtr = [&](arma::uword i, arma::uword h) -> const unsigned char* {
      return copyGeno ? (*genoPtr)(chr).slice_colptr(i, h) : nullptr;
    };
    auto oPtr = [&](arma::uword i, arma::uword h) -> unsigned char* {
      return copyGeno ? tmpGeno->slice_colptr(i, h) : nullptr;
    };
    arma::uvec x(ploidy);
    for(arma::uword i=0; i<ploidy; ++i) 
      x(i) = i;
    for(arma::uword ind=indStart; ind<indEnd; ++ind){ //Individual loop
      alphasimrRng::shuffle(x, rng);
      arma::uword progenyChr=0;
      arma::uword par = parentOf(ind);
      for(arma::uword y=0; y<ploidy; y+=4){
        if((ploidy-y)>2){
          if(alphasimrRng::runif(rng)>quadProb){
            //Bivalent 1
            bivalent(gPtr(par, x(y)),
                     gPtr(par, x(y+1)),
                     nBins,
                     genMap(chr),
                     genLen(chr),
                     v,
                     p,
                     oPtr(ind, progenyChr),
                     hist1,
                     rng);
            if(trackRec){
              hist1.col(0) *= 100; //To avoid conflicts
              hist1.col(0).replace(100,int(x(y))+1);
              hist1.col(0).replace(200,int(x(y+1))+1);
              hist.addHist(hist1,ind,chr,progenyChr,work);
            }
            ++progenyChr;
            
            //Bivalent 2
            bivalent(gPtr(par, x(y+2)),
                     gPtr(par, x(y+3)),
                     nBins,
                     genMap(chr),
                     genLen(chr),
                     v,
                     p,
                     oPtr(ind, progenyChr),
                     hist1,
                     rng);
            if(trackRec){
              hist1.col(0) *= 100; //To avoid conflicts
              hist1.col(0).replace(100,int(x(y+2))+1);
              hist1.col(0).replace(200,int(x(y+3))+1);
              hist.addHist(hist1,ind,chr,progenyChr,work);
            }
            ++progenyChr;
          }else{
            //Quadrivalent
            quadrivalent(gPtr(par, x(y)),
                         gPtr(par, x(y+1)),
                         gPtr(par, x(y+2)),
                         gPtr(par, x(y+3)),
                         nBins,
                         genMap(chr),
                         genLen(chr),
                         centromere(chr),
                         v,
                         p,
                         oPtr(ind, progenyChr),
                         oPtr(ind, progenyChr+1),
                         hist1,
                         hist2,
                         rng);
            if(trackRec){
              // Both quadrivalent gametes are labeled 1-4 across all four
              // chromosomes, so each history needs all four mapped back
              hist1.col(0) *= 100; //To avoid conflicts
              hist1.col(0).replace(100,int(x(y))+1);
              hist1.col(0).replace(200,int(x(y+1))+1);
              hist1.col(0).replace(300,int(x(y+2))+1);
              hist1.col(0).replace(400,int(x(y+3))+1);
              hist.addHist(hist1,ind,chr,progenyChr,work);
              hist2.col(0) *= 100; //To avoid conflicts
              hist2.col(0).replace(100,int(x(y))+1);
              hist2.col(0).replace(200,int(x(y+1))+1);
              hist2.col(0).replace(300,int(x(y+2))+1);
              hist2.col(0).replace(400,int(x(y+3))+1);
              hist.addHist(hist2,ind,chr,progenyChr+1,work);
            }
            progenyChr += 2;
          }
        }else{
          //Bivalent
          bivalent(gPtr(par, x(y)),
                   gPtr(par, x(y+1)),
                   nBins,
                   genMap(chr),
                   genLen(chr),
                   v,
                   p,
                   oPtr(ind, progenyChr),
                   hist1,
                   rng);
          if(trackRec){
            hist1.col(0) *= 100; //To avoid conflicts
            hist1.col(0).replace(100,int(x(y))+1);
            hist1.col(0).replace(200,int(x(y+1))+1);
            hist.addHist(hist1,ind,chr,progenyChr,work);
          }
          ++progenyChr;
        }
      } // End ploidy loop
    } // End individual loop
  } //End work loop
  if(!copyGeno){
    return Rcpp::List::create(Rcpp::Named("recHist")=hist.pack());
  }
  if(trackRec){
    return Rcpp::List::create(Rcpp::Named("geno")=output->list(),
                              Rcpp::Named("recHist")=hist.pack());
  }
  return Rcpp::List::create(Rcpp::Named("geno")=output->list());
}

} // namespace

// [[Rcpp::export]]
Rcpp::List createReducedGenome(
    const Rcpp::List& genoList,
    const arma::uvec& nProgeny, const arma::field<arma::vec>& genMap,
    const arma::vec& genLen, double v, double p, bool trackRec,
    arma::uword ploidy, arma::vec& centromere, double quadProb,
    int nThreads){
  // The parents' genotypes are read in place. See genoView.h.
  ConstGenoView geno(genoList);
  return createReducedGenomeImpl(&geno, 0, nProgeny, genMap, genLen, v, p,
                                 trackRec, ploidy, centromere, quadProb,
                                 nThreads);
}

// Makes the recombination histories of reduced genomes without their
// genotypes; see crossHist. nProgeny has one value for each of the
// parents, which have ploidy chromosome copies.
// [[Rcpp::export]]
Rcpp::List createReducedGenomeHist(
    const arma::uvec& nProgeny, const arma::field<arma::vec>& genMap,
    const arma::vec& genLen, double v, double p,
    arma::uword ploidy, const arma::vec& centromere, double quadProb,
    int nThreads){
  return createReducedGenomeImpl(nullptr, nProgeny.n_elem, nProgeny, genMap,
                                 genLen, v, p, true, ploidy, centromere,
                                 quadProb, nThreads);
}
