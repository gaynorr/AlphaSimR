#include "alphasimr.h"
#include "packedGv.h"

namespace {

// The genotypes a locus can have, and the codings of each. Without parental
// origin there is one for each dosage. With it there is one for each pair of
// maternal and paternal dosages, xm and xp, numbered xm+xp*(P/2+1), so that
// the reciprocal heterozygotes are told apart.
struct GenoClasses{
  arma::uword nGeno;
  double dP;
  arma::vec x;    // Dosage
  arma::vec xa;   // Additive coding
  arma::vec xd;   // Dominance coding
  arma::vec xi;   // Imprinting coding, (xp-xm)*(2/P), or zero without origin
  arma::vec coef; // Ways to arrange the alleles of each genotype

  GenoClasses(arma::uword ploidy, bool ordered){
    dP = double(ploidy);
    if(ordered){
      arma::uword h = ploidy/2;
      double dH = double(h);
      nGeno = (h+1)*(h+1);
      x.set_size(nGeno);
      xi.set_size(nGeno);
      coef.set_size(nGeno);
      for(arma::uword p=0; p<=h; ++p){
        for(arma::uword m=0; m<=h; ++m){
          arma::uword k = m+p*(h+1);
          x(k) = double(m+p);
          xi(k) = (double(p)-double(m))*(2.0/dP);
          coef(k) = choose(dH,double(m))*choose(dH,double(p));
        }
      }
    }else{
      nGeno = ploidy+1;
      x.set_size(nGeno);
      xi.zeros(nGeno);
      coef.set_size(nGeno);
      for(arma::uword k=0; k<nGeno; ++k){
        x(k) = double(k);
        coef(k) = choose(dP,double(k));
      }
    }
    xa = (x-dP/2.0)*(2.0/dP);
    xd = x%(dP-x)*(2.0/dP)*(2.0/dP);
  }

  // Frequencies under Hardy-Weinberg equilibrium at allele frequency p. They
  // use one allele frequency for both parents, so reciprocal heterozygotes
  // are equally frequent.
  arma::vec hwe(double p) const{
    double q = 1-p;
    arma::vec freqE(nGeno);
    for(arma::uword k=0; k<nGeno; ++k){
      freqE(k) = coef(k)*std::pow(p,x(k))*std::pow(q,dP-x(k));
    }
    return freqE;
  }
};

// A variance of a coding at or below this is rounding. The codings lie between
// -1 and 1, or between 0 and the ploidy level for dosages, so one individual
// that differs from the rest gives a variance of about 1/nInd.
const double kNoVariance = 1e-14;

// A locus's average effect, the regression of genetic value on dosage, or
// zero when every individual has the same dosage. The frequencies of several
// genotypes may then not add up to exactly one, which leaves the variance of
// dosage just above zero and would make the slope a ratio of rounding errors.
double averageEffect(const arma::vec& freq, const arma::vec& gv, double gvMu,
                     const arma::vec& x, double genoMu){
  double varX = accu(freq%(x-genoMu)%(x-genoMu));
  if(!(varX>kNoVariance)){
    return 0.0;
  }
  return accu(freq%(gv-gvMu)%(x-genoMu))/varX;
}

// A locus's imprinting deviations. Genetic values are regressed on dosage
// first, which gives the additive genetic values, and then on what dosage
// leaves unexplained of the imprinting coding. What remains after both is the
// dominance deviation. An individual's deviation is
// gamma*(xi-xiMu-slope*(x-genoMu)).
struct ImpDeviation{
  double gamma, slope, xiMu;
  arma::vec id;

  ImpDeviation() : gamma(0.0), slope(0.0), xiMu(0.0) {}

  ImpDeviation(const GenoClasses& gc, const arma::vec& freq,
               const arma::vec& gv, double gvMu, double genoMu){
    arma::vec xc = gc.x-genoMu;
    xiMu = accu(freq%gc.xi);
    arma::vec s = gc.xi-xiMu;
    double varX = accu(freq%xc%xc);
    slope = varX>kNoVariance ? accu(freq%s%xc)/varX : 0.0;
    s -= slope*xc;
    // Zero when dosage already says all there is to know about origin, as in
    // a testcross to one inbred male, or when no individual is heterozygous
    double varS = accu(freq%s%s);
    gamma = varS>kNoVariance ? accu(freq%(gv-gvMu)%s)/varS : 0.0;
    id = gamma*s;
  }

  // The constant left when the deviation is written as effects on the
  // additive and imprinting codings
  double constant(double genoMu, double dP) const{
    return gamma*(slope*(genoMu-dP/2.0)-xiMu);
  }
};

} // namespace

// Calculates genetic parameters for traits with epistasis
//
// Genotypes are not decoded into a matrix. One pass over tiles of
// individuals counts the joint genotypes of every pair of loci and adds up
// each individual's epistatic genetic value, gv_aa. The statistics for each
// pair follow from its counts. Every locus belongs to exactly one pair, and
// once a pair's frequencies are known a locus's additive genetic value and
// dominance deviation are functions of its own dosage with the same form as
// a trait's additive and dominance effects plus a constant, so gv_a, gv_d,
// agv and dd are sets of effects on the trait's loci and are worked out by
// gvGroupEffects. The epistatic deviation is what is left of an
// individual's genetic value: gv_a+gv_d+gv_aa-agv-dd less the sum of each
// pair's mean genetic value.
//
// The effects are least squares effects in a reference population that has
// the observed genotype frequencies at each locus but independent loci. A
// locus's average effect is the regression of its marginal genetic value on
// its own dosage, and a pair's epistatic value is averaged over each
// partner's marginal frequencies. Linkage disequilibrium, including within
// a pair, appears in the variances and covariances, which are taken over
// the observed individuals, rather than in the effects. See the header of
// calcGenParamGroup for when this differs from a least squares fit to the
// observed population.
//
// With locusTables, the genotype frequencies and statistical values at each
// locus, and the epistatic deviations of each pair, are also returned, so
// that genParam can form genic covariances between traits.
//
// See calcGenParamGroup for ordered and splitImp.
Rcpp::List calcGenParamE(const Rcpp::S4& trait,
                         const Rcpp::S4& pop,
                         int nThreads,
                         bool locusTables=false,
                         bool ordered=false,
                         bool splitImp=false){
  //Information from pop
  bool hasD = hasEffect(trait, "domEff");
  PackedGeno g(pop);
  arma::uword nInd = g.nInd;
  arma::uword ploidy = g.ploidy;
  double dP = double(ploidy);
  bool hasI = usesImprinting(trait, ploidy);
  GenoClasses gc(ploidy, ordered);
  arma::uword nGeno = gc.nGeno;
  //Information from trait
  const arma::Col<int>& lociPerChr = trait.slot("lociPerChr");
  arma::uvec lociLoc = trait.slot("lociLoc");
  arma::vec a = trait.slot("addEff");
  arma::mat E;
  E = Rcpp::as<arma::mat>(trait.slot("epiEff"));
  E.col(0) -= 1; //R to C++
  E.col(1) -= 1; //R to C++
  arma::vec d, im;
  if(hasD){
    d = Rcpp::as<arma::vec>(trait.slot("domEff"));
  }
  if(hasI){
    im = Rcpp::as<arma::vec>(trait.slot("impEff"));
  }
  // Without dominance or imprinting a locus has nothing left over after its
  // regression on dosage
  bool hasDev = hasD || hasI;
  splitImp = splitImp && hasDev;
  double intercept = trait.slot("intercept");
  arma::uword nLoci = a.n_elem;
  arma::uword nPair = E.n_rows;
  LociPos pos = findLoci(g, lociPerChr, lociLoc);
  if(pos.base.size()!=nLoci){
    Rcpp::stop("number of loci does not match the number of effects");
  }
  arma::uvec loc1(nPair), loc2(nPair);
  for(arma::uword i=0; i<nPair; ++i){
    if(E(i,0)<0 || E(i,1)<0 || E(i,0)>=nLoci || E(i,1)>=nLoci){
      Rcpp::stop("epiEff refers to a locus the trait does not have");
    }
    loc1(i) = arma::uword(E(i,0));
    loc2(i) = arma::uword(E(i,1));
  }
  const arma::vec& x = gc.x; // Genotype dosage
  const arma::vec& xa = gc.xa;
  const arma::vec& xd = gc.xd;
  const arma::vec& xi = gc.xi;

  // Each pair's epistatic genetic value over its two dosages
  arma::mat aaTab(nGeno*nGeno, nPair);
  for(arma::uword i=0; i<nPair; ++i){
    arma::mat aaEff = xa*xa.t()*E(i,2);
    aaTab.col(i) = arma::vectorise(aaEff);
  }

  // Joint genotype counts and gv_aa. Individuals are split into blocks that
  // own their part of gv_aa, and each individual sums its pairs in order,
  // so gv_aa does not depend on the thread count. Counts are integers kept
  // by each thread and added afterward, which is exact in any order.
  arma::vec gvAA(nInd, arma::fill::zeros);
  arma::uword nIndBlocks = countBlocks(nInd);
  int nThreadsInd = nThreads;
  if(nIndBlocks < static_cast<arma::uword>(nThreadsInd)){
    nThreadsInd = static_cast<int>(nIndBlocks);
  }
  if(nThreadsInd<1){
    nThreadsInd = 1;
  }
  arma::uword nCell = nGeno*nGeno;
  std::vector<std::vector<uint32_t> > threadCounts(nThreadsInd,
                                                   std::vector<uint32_t>(nCell*nPair, 0));
  DosageTiles tiles(g, pos, ordered);
  const arma::uword kTile = 32;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nThreadsInd)
#endif
  for(arma::uword block=0; block<nIndBlocks; ++block){
#ifdef _OPENMP
    uint32_t* cnt = threadCounts[omp_get_thread_num()].data();
#else
    uint32_t* cnt = threadCounts[0].data();
#endif
    arma::uword indStart = blockStart(nInd, nIndBlocks, block);
    arma::uword indEnd = blockStart(nInd, nIndBlocks, block+1);
    std::vector<unsigned char> buf(nLoci*kTile);
    for(arma::uword t0=indStart; t0<indEnd; t0+=kTile){
      arma::uword nj = std::min(t0+kTile, indEnd)-t0;
      tiles.decode(t0, nj, kTile, buf.data());
      double* aaOut = gvAA.memptr()+t0;
      for(arma::uword i=0; i<nPair; ++i){
        const unsigned char* u = &buf[loc1(i)*kTile];
        const unsigned char* v = &buf[loc2(i)*kTile];
        const double* tab = aaTab.colptr(i);
        uint32_t* c = cnt+i*nCell;
        for(arma::uword j=0; j<nj; ++j){
          arma::uword uv = u[j]+v[j]*nGeno;
          aaOut[j] += tab[uv];
          ++c[uv];
        }
      }
    }
  }
  arma::Mat<arma::uword> pairCounts(nCell, nPair, arma::fill::zeros);
  for(int t=0; t<nThreadsInd; ++t){
    const uint32_t* c = threadCounts[t].data();
    arma::uword* pc = pairCounts.memptr();
    for(arma::uword k=0; k<nCell*nPair; ++k){
      pc[k] += c[k];
    }
  }
  threadCounts.clear();

  // The statistics for each pair. Accumulators are indexed by work block,
  // not by thread, so that their number and the order they are summed in
  // do not depend on how many threads are available
  arma::uword nBlocks = countBlocks(nPair);
  if(nBlocks < static_cast<arma::uword>(nThreads)){
    nThreads = static_cast<int>(nBlocks);
  }
  arma::vec genicA(nBlocks,arma::fill::zeros); // No LD
  arma::vec genicA2(nBlocks,arma::fill::zeros); // No LD and HWE
  arma::vec genicD(nBlocks,arma::fill::zeros); // No LD
  arma::vec genicD2(nBlocks,arma::fill::zeros); // No LD and HWE
  arma::vec genicI(nBlocks,arma::fill::zeros); // No LD
  arma::vec genicI2(nBlocks,arma::fill::zeros); // No LD and HWE
  arma::vec genicAA(nBlocks,arma::fill::zeros); // No LD
  arma::vec genicAA2(nBlocks,arma::fill::zeros); // No LD and HWE
  arma::vec mu(nBlocks,arma::fill::zeros); // Observed mean
  arma::vec eMu(nBlocks,arma::fill::zeros); // Expected mean with HWE
  arma::vec leMu(nBlocks,arma::fill::zeros); // Expected mean with no LD
  arma::vec alpha(a.n_elem);
  arma::vec alphaHW(a.n_elem);
  // For each locus: its mean dosage, the mean of its marginal genetic value,
  // and the mean additive coding and mean value of its partner's effects,
  // which is what the partner adds to the locus's marginal genetic value.
  // For each pair: its mean genetic value.
  arma::vec locGenoMu(nLoci), locGvMu(nLoci), locPartnerXa(nLoci),
    locPartnerVal(nLoci), locEpi(nLoci), pairGvMu(nPair);
  // For each locus, its imprinting deviation as effects on the imprinting
  // and additive codings and a constant
  arma::vec idImp, idAdd, idConst;
  if(splitImp){
    idImp.set_size(nLoci);
    idAdd.set_size(nLoci);
    idConst.set_size(nLoci);
  }
  // Tables for genic covariances between traits: one column per locus, or
  // per pair for the epistatic deviations. Each column is written by the
  // one pair that owns it, so the writes need no synchronization, and none
  // of these values feeds the sums above.
  arma::mat tabFreq, tabFreqE, tabAgv, tabAgvE, tabDd, tabDdE, tabId, tabIdE,
    tabAA, tabAAE;
  if(locusTables){
    tabFreq.set_size(nGeno, nLoci);
    tabFreqE.set_size(nGeno, nLoci);
    tabAgv.set_size(nGeno, nLoci);
    tabAgvE.set_size(nGeno, nLoci);
    if(hasDev){
      tabDd.set_size(nGeno, nLoci);
      tabDdE.set_size(nGeno, nLoci);
    }
    if(splitImp){
      tabId.set_size(nGeno, nLoci);
      tabIdE.set_size(nGeno, nLoci);
    }
    tabAA.set_size(nCell, nPair);
    tabAAE.set_size(nCell, nPair);
  }

#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nThreads)
#endif
  for(arma::uword tid=0; tid<nBlocks; ++tid){
    arma::uword itemStart = blockStart(E.n_rows, nBlocks, tid);
    arma::uword itemEnd = blockStart(E.n_rows, nBlocks, tid+1);
    for(arma::uword i=itemStart; i<itemEnd; ++i){
      double gvMu1, gvMu2, gvEMu1, gvEMu2, 
      genoMu1, genoMu2, p1, p2,
      gvMu, gvEMu, gvNoLDMu;
    
    
      //Observed frequencies
      arma::mat freq(nGeno,nGeno);
      for(arma::uword v=0; v<nGeno; ++v){
        for(arma::uword u=0; u<nGeno; ++u){
          freq(u,v) = double(pairCounts(u+v*nGeno,i));
        }
      }
      freq = freq/accu(freq);
      arma::vec freq1 = sum(freq,1);
      arma::vec freq2 = sum(freq,0).t();
    
      genoMu1 = accu(freq1%x);
      p1 = genoMu1/dP;
    
      genoMu2 = accu(freq2%x);
      p2 = genoMu2/dP;
    
      // Expected frequencies
      arma::vec freqE1 = gc.hwe(p1);
      arma::vec freqE2 = gc.hwe(p2);
    
      // Frequencies with no LD
      arma::mat freqNoLD(nGeno,nGeno);
      arma::mat freqNoLDE(nGeno,nGeno);
      for(arma::uword j=0; j<nGeno; ++j){
        for(arma::uword k=0; k<nGeno; ++k){
          freqNoLDE(j,k) = freqE1(j)*freqE2(k);
          freqNoLD(j,k) = freq1(j)*freq2(k);
        }
      }
    
      //Marginal values (individual loci)
      //Additive effects
      arma::vec aEff1 = xa*a(E(i,0));
      arma::vec aEff2 = xa*a(E(i,1));
      //Additive-by-additive effects
      arma::mat aaEff = xa*xa.t()*E(i,2);
      //Imprinting effects
      arma::vec iEff1, iEff2;
      //Dominance effects
      arma::vec dEff1, dEff2;
      //Genetic value
      arma::vec gv1, gv2, gvE1, gvE2;
      if(hasD){
        dEff1 = xd*d(E(i,0));
        dEff2 = xd*d(E(i,1));
        gv1 = aEff1+dEff1;
        gv2 = aEff2+dEff2;
        gvE1 = gv1;
        gvE2 = gv2;
        for(arma::uword j=0; j<nGeno; ++j){
          gv1(j) += accu(freq2%(aEff2+dEff2+E(i,2)*xa(j)*xa));
          gv2(j) += accu(freq1%(aEff1+dEff1+E(i,2)*xa(j)*xa));
          gvE1(j) += accu(freqE2%(aEff2+dEff2+E(i,2)*xa(j)*xa));
          gvE2(j) += accu(freqE1%(aEff1+dEff1+E(i,2)*xa(j)*xa));
        }
      }else{
        gv1 = aEff1;
        gv2 = aEff2;
        gvE1 = gv1;
        gvE2 = gv2;
        for(arma::uword j=0; j<nGeno; ++j){
          gv1(j) += accu(freq2%(aEff2+E(i,2)*xa(j)*xa));
          gv2(j) += accu(freq1%(aEff1+E(i,2)*xa(j)*xa));
          gvE1(j) += accu(freqE2%(aEff2+E(i,2)*xa(j)*xa));
          gvE2(j) += accu(freqE1%(aEff1+E(i,2)*xa(j)*xa));
        }
      }
    
      if(hasI){
        // Each locus's marginal value gains its own imprinting and the mean
        // of its partner's, which is zero under Hardy-Weinberg equilibrium
        iEff1 = xi*im(E(i,0));
        iEff2 = xi*im(E(i,1));
        gv1 += iEff1+accu(freq2%iEff2);
        gv2 += iEff2+accu(freq1%iEff1);
        gvE1 += iEff1;
        gvE2 += iEff2;
      }
    
      gvMu1 = accu(freq1%gv1);
      gvMu2 = accu(freq2%gv2);
      gvEMu1 = accu(freqE1%gvE1);
      gvEMu2 = accu(freqE2%gvE2);
    
      alpha(E(i,0)) = averageEffect(freq1, gv1, gvMu1, x, genoMu1);
      alphaHW(E(i,0)) = averageEffect(freqE1, gvE1, gvEMu1, x, genoMu1);
      alpha(E(i,1)) = averageEffect(freq2, gv2, gvMu2, x, genoMu2);
      alphaHW(E(i,1)) = averageEffect(freqE2, gvE2, gvEMu2, x, genoMu2);
    
      // Additive genetic values
      arma::vec agv1, agv2, agvE1, agvE2;
      agv1 = (x-genoMu1)*alpha(E(i,0)); // Additive genetic values
      agvE1 = (x-genoMu1)*alphaHW(E(i,0)); // Additive genetic value under HWE
      agv2 = (x-genoMu2)*alpha(E(i,1)); // Additive genetic values
      agvE2 = (x-genoMu2)*alphaHW(E(i,1)); // Additive genetic value under HWE
      genicA(tid) += accu(freq1%agv1%agv1);
      genicA2(tid) += accu(freqE1%agvE1%agvE1);
      genicA(tid) += accu(freq2%agv2%agv2);
      genicA2(tid) += accu(freqE2%agvE2%agvE2);
      //Dominance deviation
      arma::vec dd1, dd2, ddE1, ddE2;
      arma::vec id1, id2, idE1, idE2;
      if(hasDev){
        dd1 = gv1-agv1-gvMu1; //Dominance deviations (lack of fit)
        ddE1 = gvE1-agvE1-gvEMu1; //Random mating dominance deviation
        dd2 = gv2-agv2-gvMu2; //Dominance deviations (lack of fit)
        ddE2 = gvE2-agvE2-gvEMu2; //Random mating dominance deviation
        if(splitImp){
          //Imprinting deviations come out of the lack of fit
          ImpDeviation i1(gc, freq1, gv1, gvMu1, genoMu1);
          ImpDeviation i2(gc, freq2, gv2, gvMu2, genoMu2);
          id1 = i1.id;
          id2 = i2.id;
          idE1 = ImpDeviation(gc, freqE1, gvE1, gvEMu1, genoMu1).id;
          idE2 = ImpDeviation(gc, freqE2, gvE2, gvEMu2, genoMu2).id;
          dd1 -= id1;
          dd2 -= id2;
          ddE1 -= idE1;
          ddE2 -= idE2;
          genicI(tid) += accu(freq1%id1%id1);
          genicI2(tid) += accu(freqE1%idE1%idE1);
          genicI(tid) += accu(freq2%id2%id2);
          genicI2(tid) += accu(freqE2%idE2%idE2);
          arma::uword l1 = loc1(i), l2 = loc2(i);
          idImp(l1) = i1.gamma;
          idImp(l2) = i2.gamma;
          idAdd(l1) = -i1.gamma*i1.slope*(dP/2.0);
          idAdd(l2) = -i2.gamma*i2.slope*(dP/2.0);
          idConst(l1) = i1.constant(genoMu1, dP);
          idConst(l2) = i2.constant(genoMu2, dP);
        }
        genicD(tid) += accu(freq1%dd1%dd1);
        genicD2(tid) += accu(freqE1%ddE1%ddE1);
        genicD(tid) += accu(freq2%dd2%dd2);
        genicD2(tid) += accu(freqE2%ddE2%ddE2);
      }
    
      //Joint values (both loci)
      //Genetic value matrix
      arma::mat GV(nGeno,nGeno);
      // Additive genetic value matrix
      arma::mat AGV(nGeno,nGeno);
      arma::mat AGVE(nGeno,nGeno);
      //Dominance deviation matrix, including any imprinting deviations
      arma::mat DD(nGeno,nGeno);
      arma::mat DDE(nGeno,nGeno);
      //Epistasis matrix (lack of fit)
      arma::mat AA(nGeno,nGeno);
      arma::mat AANoLD(nGeno,nGeno);
      arma::mat AAE(nGeno,nGeno);
      for(arma::uword j=0; j<nGeno; ++j){
        for(arma::uword k=0; k<nGeno; ++k){
          AGV(j,k) = agv1(j)+agv2(k);
          AGVE(j,k) = agvE1(j)+agvE2(k);
          if(hasD){
            GV(j,k) = xa(j)*a(E(i,0)) + xa(k)*a(E(i,1)) +
              xd(j)*d(E(i,0)) + xd(k)*d(E(i,1)) + 
              xa(j)*xa(k)*E(i,2);
          }else{
            GV(j,k) = xa(j)*a(E(i,0)) + xa(k)*a(E(i,1)) +
              xa(j)*xa(k)*E(i,2);
          }
          if(hasI){
            GV(j,k) += iEff1(j)+iEff2(k);
          }
          if(hasDev){
            DD(j,k) = dd1(j)+dd2(k);
            DDE(j,k) = ddE1(j)+ddE2(k);
          }
          if(splitImp){
            DD(j,k) += id1(j)+id2(k);
            DDE(j,k) += idE1(j)+idE2(k);
          }
        }
      }
      gvMu = accu(freq%GV);
      gvNoLDMu = accu(freqNoLD%GV);
      gvEMu = accu(freqNoLDE%GV);
      mu(tid) += gvMu;
      eMu(tid) += gvEMu;
      leMu(tid) += gvNoLDMu;
      if(hasDev){
        AA = GV-AGV-DD-gvMu;
        AANoLD = GV-AGV-DD-gvNoLDMu;
        AAE = GV-AGVE-DDE-gvEMu;
      }else{
        AA = GV-AGV-gvMu;
        AANoLD = GV-AGV-gvNoLDMu;
        AAE = GV-AGVE-gvEMu;
      }
      genicAA(tid) += accu(freqNoLD%AANoLD%AANoLD);
      genicAA2(tid) += accu(freqNoLDE%AAE%AAE);

      if(locusTables){
        arma::uword t1 = loc1(i), t2 = loc2(i);
        tabFreq.col(t1) = freq1;
        tabFreq.col(t2) = freq2;
        tabFreqE.col(t1) = freqE1;
        tabFreqE.col(t2) = freqE2;
        tabAgv.col(t1) = agv1;
        tabAgv.col(t2) = agv2;
        tabAgvE.col(t1) = agvE1;
        tabAgvE.col(t2) = agvE2;
        if(hasDev){
          tabDd.col(t1) = dd1;
          tabDd.col(t2) = dd2;
          tabDdE.col(t1) = ddE1;
          tabDdE.col(t2) = ddE2;
        }
        if(splitImp){
          tabId.col(t1) = id1;
          tabId.col(t2) = id2;
          tabIdE.col(t1) = idE1;
          tabIdE.col(t2) = idE2;
        }
        // Column major, so the dosage at the pair's first locus varies
        // fastest
        tabAA.col(i) = arma::vectorise(AANoLD);
        tabAAE.col(i) = arma::vectorise(AAE);
      }
    
      // Values needed for individuals
      arma::uword l1 = loc1(i), l2 = loc2(i);
      locGenoMu(l1) = genoMu1;
      locGenoMu(l2) = genoMu2;
      locGvMu(l1) = gvMu1;
      locGvMu(l2) = gvMu2;
      locPartnerXa(l1) = accu(freq2%xa);
      locPartnerXa(l2) = accu(freq1%xa);
      if(hasD){
        locPartnerVal(l1) = accu(freq2%(aEff2+dEff2));
        locPartnerVal(l2) = accu(freq1%(aEff1+dEff1));
      }else{
        locPartnerVal(l1) = accu(freq2%aEff2);
        locPartnerVal(l2) = accu(freq1%aEff1);
      }
      if(hasI){
        locPartnerVal(l1) += accu(freq2%iEff2);
        locPartnerVal(l2) += accu(freq1%iEff1);
      }
      locEpi(l1) = E(i,2);
      locEpi(l2) = E(i,2);
      pairGvMu(i) = gvMu;
    }
  }

  // Values for individuals. A locus's marginal genetic value is
  // xa*(a+e*m)+xd*d+c, where e is its pair's epistatic effect and m and c
  // are its partner's mean additive coding and mean value. Its additive
  // genetic value is alpha*(x-genoMu), an effect of alpha*P/2 on the additive
  // coding plus the constant alpha*(P/2-genoMu), and its dominance deviation
  // is the marginal genetic value less the additive genetic value and its
  // mean. Imprinting adds xi*im to the marginal genetic value, and its
  // deviation, when it is asked for, is taken out of the dominance deviation.
  std::vector<GvEffects> effs;
  GvEffects eGvA, eAgv, eGvD, eDd, eGvI, eId;
  arma::uword gvDIdx = 0, ddIdx = 0, gvIIdx = 0, idIdx = 0;
  eGvA.add = a;
  eGvA.hasA = true;
  eAgv = eGvA;
  eAgv.add = alpha*(dP/2.0);
  double agvConst = 0.0, ddConst = 0.0, pairMuSum = 0.0;
  for(arma::uword l=0; l<nLoci; ++l){
    double c = alpha(l)*(dP/2.0-locGenoMu(l));
    agvConst += c;
    ddConst += locPartnerVal(l)-c-locGvMu(l);
  }
  for(arma::uword i=0; i<nPair; ++i){
    pairMuSum += pairGvMu(i);
  }
  eAgv.intercept = agvConst;
  effs.push_back(eGvA);
  effs.push_back(eAgv);
  if(hasD){
    eGvD.dom = d;
    eGvD.hasD = true;
    gvDIdx = effs.size();
    effs.push_back(eGvD);
  }
  if(hasDev){
    eDd = eGvD;
    eDd.hasA = true;
    eDd.add = a+locEpi%locPartnerXa-alpha*(dP/2.0);
    if(hasI){
      eDd.hasI = true;
      eDd.imp = im;
    }
    eDd.intercept = ddConst;
    ddIdx = effs.size();
    effs.push_back(eDd);
  }
  if(hasI){
    eGvI.hasI = true;
    eGvI.imp = im;
    gvIIdx = effs.size();
    effs.push_back(eGvI);
  }
  if(splitImp){
    eId.hasA = true;
    eId.add = idAdd;
    eId.hasI = true;
    eId.imp = idImp;
    eId.intercept = accu(idConst);
    idIdx = effs.size();
    effs.push_back(eId);
  }
  std::vector<arma::field<arma::vec> > ind = gvGroupEffects(effs, g, pos,
                                                            nThreads);
  const arma::vec& gvA = ind[0](0);
  const arma::vec& agvInd = ind[1](0);

  // Everything left at each locus after its regression on dosage
  arma::vec devInd;
  arma::vec gvAll = gvA;
  if(hasD){
    gvAll += ind[gvDIdx](0);
  }
  if(hasI){
    gvAll += ind[gvIIdx](0);
  }
  gvAll += gvAA;
  arma::vec aaInd = gvAll-agvInd;
  if(hasDev){
    devInd = ind[ddIdx](0);
    aaInd -= devInd;
  }
  aaInd -= pairMuSum;

  // Left empty unless requested
  Rcpp::List tables;
  if(locusTables){
    arma::uvec pair1 = loc1+1, pair2 = loc2+1; // C++ to R
    tables = Rcpp::List::create(Rcpp::Named("freq")=tabFreq,
                                Rcpp::Named("freqE")=tabFreqE,
                                Rcpp::Named("agv")=tabAgv,
                                Rcpp::Named("agvE")=tabAgvE);
    if(hasDev){
      tables["dd"] = tabDd;
      tables["ddE"] = tabDdE;
    }
    if(splitImp){
      tables["id"] = tabId;
      tables["idE"] = tabIdE;
    }
    tables["aa"] = tabAA;
    tables["aaE"] = tabAAE;
    tables["pair1"] = pair1;
    tables["pair2"] = pair2;
  }

  Rcpp::List output =
    Rcpp::List::create(Rcpp::Named("gv")=gvAll+intercept,
                       Rcpp::Named("agv")=agvInd,
                       Rcpp::Named("aa")=aaInd,
                       Rcpp::Named("genicVarA")=accu(genicA),
                       Rcpp::Named("genicVarAA")=accu(genicAA),
                       Rcpp::Named("genicVarA2")=accu(genicA2),
                       Rcpp::Named("genicVarAA2")=accu(genicAA2),
                       Rcpp::Named("mu")=accu(mu)+intercept,
                       Rcpp::Named("mu_HWE")=accu(eMu)+intercept,
                       Rcpp::Named("mu_LE")=accu(leMu)+intercept,
                       Rcpp::Named("gv_a")=gvA,
                       Rcpp::Named("gv_aa")=gvAA,
                       Rcpp::Named("gv_mu")=intercept,
                       Rcpp::Named("alpha")=alpha,
                       Rcpp::Named("alpha_HW")=alphaHW,
                       Rcpp::Named("tables")=tables);
  if(hasD){
    output["gv_d"] = ind[gvDIdx](0);
  }
  if(hasI){
    output["gv_i"] = ind[gvIIdx](0);
  }
  if(splitImp){
    const arma::vec& idInd = ind[idIdx](0);
    devInd -= idInd;
    output["id"] = idInd;
    output["genicVarI"] = accu(genicI);
    output["genicVarI2"] = accu(genicI2);
  }
  if(hasDev){
    output["dd"] = devInd;
    output["genicVarD"] = accu(genicD);
    output["genicVarD2"] = accu(genicD2);
  }
  return output;
}

// Counts the genotypes at each locus: counts(x,i) is the number of
// individuals with dosage x at locus i or, with ordered, with genotype x as
// GenoClasses numbers them by parental origin. Loci sharing a byte are counted
// together, so each byte of each haplotype is read once per individual.
// Counts are integers, so they are exact whichever thread adds them.
arma::Mat<arma::uword> countGenotypes(const PackedGeno& g, const LociPos& pos,
                                      int nThreads, bool ordered){
  arma::uword nInd = g.nInd;
  arma::uword ploidy = g.ploidy;
  arma::uword half = ploidy/2;
  arma::uword nGeno = ordered ? (half+1)*(half+1) : ploidy+1;
  arma::uword nLoci = pos.base.size();
  arma::Mat<arma::uword> counts(nGeno, nLoci, arma::fill::zeros);
  if(nLoci==0 || nInd==0){
    return counts;
  }

  // Loci in order of chromosome and byte, with the first locus of each
  // byte marked
  std::vector<arma::uword> cumBins(g.chrPtr.size()+1, 0);
  for(arma::uword c=0; c<g.chrPtr.size(); ++c){
    cumBins[c+1] = cumBins[c]+g.nBins[c];
  }
  std::vector<std::pair<arma::uword,arma::uword> > order(nLoci);
  for(arma::uword i=0; i<nLoci; ++i){
    order[i] = std::make_pair(cumBins[pos.chr(i)]+pos.byte(i), i);
  }
  std::sort(order.begin(), order.end());
  std::vector<arma::uword> keyStart;
  for(arma::uword i=0; i<nLoci; ++i){
    if(i==0 || order[i].first!=order[i-1].first){
      keyStart.push_back(i);
    }
  }
  arma::uword nKey = keyStart.size();
  keyStart.push_back(nLoci);

  // Each block owns the counters of its own loci
  arma::uword nBlocks = countBlocks(nKey);
  if(nBlocks < static_cast<arma::uword>(nThreads)){
    nThreads = static_cast<int>(nBlocks);
  }
  arma::uword* cnt = counts.memptr();
  if(ploidy==2){
    // A diploid's genotype at a locus follows from whether its two bits
    // differ and whether both are set. Those are worked out for a whole
    // byte at once, and spread[b] puts bit k of b into byte k of a 64 bit
    // word, so one addition counts all eight loci of a byte. The byte
    // counters are flushed every 255 individuals, before they can overflow.
    std::vector<uint64_t> spread(256);
    for(arma::uword b=0; b<256; ++b){
      uint64_t w = 0;
      for(arma::uword k=0; k<8; ++k){
        w |= uint64_t((b>>k) & 1u) << (8*k);
      }
      spread[b] = w;
    }
    const arma::uword kTile = 255;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nThreads)
#endif
    for(arma::uword block=0; block<nBlocks; ++block){
      arma::uword kStart = blockStart(nKey, nBlocks, block);
      arma::uword kEnd = blockStart(nKey, nBlocks, block+1);
      for(arma::uword t0=0; t0<nInd; t0+=kTile){
        arma::uword t1 = std::min(t0+kTile, nInd);
        for(arma::uword k=kStart; k<kEnd; ++k){
          arma::uword first = order[keyStart[k]].second;
          const unsigned char* base = pos.base[first];
          arma::uword hs = pos.hapStride(first);
          arma::uword is = pos.indStride(first);
          uint64_t het = 0, hom = 0, mat = 0;
          for(arma::uword j=t0; j<t1; ++j){
            const unsigned char* p = base+is*j;
            unsigned char b0 = p[0], b1 = p[hs];
            het += spread[b0 ^ b1];
            hom += spread[b0 & b1];
          }
          if(ordered){
            // Heterozygotes carrying the allele on the maternal haplotype
            for(arma::uword j=t0; j<t1; ++j){
              const unsigned char* p = base+is*j;
              mat += spread[p[0] & (p[0] ^ p[hs])];
            }
          }
          for(arma::uword m=keyStart[k]; m<keyStart[k+1]; ++m){
            arma::uword i = order[m].second;
            arma::uword shift = 8*pos.bit(i);
            arma::uword nHet = arma::uword((het>>shift) & 0xFFu);
            arma::uword nHom = arma::uword((hom>>shift) & 0xFFu);
            if(ordered){
              arma::uword nMat = arma::uword((mat>>shift) & 0xFFu);
              cnt[i*nGeno+1] += nMat;
              cnt[i*nGeno+2] += nHet-nMat;
              cnt[i*nGeno+3] += nHom;
            }else{
              cnt[i*nGeno+1] += nHet;
              cnt[i*nGeno+2] += nHom;
            }
          }
        }
      }
    }
    for(arma::uword i=0; i<nLoci; ++i){
      cnt[i*nGeno] = nInd;
      for(arma::uword x=1; x<nGeno; ++x){
        cnt[i*nGeno] -= cnt[i*nGeno+x];
      }
    }
    return counts;
  }

  // Any other ploidy counts each locus's dosage directly. An allele on a
  // paternal haplotype counts half+1 times toward an ordered genotype.
  std::vector<unsigned int> weight(ploidy, 1);
  if(ordered){
    for(arma::uword h=half; h<ploidy; ++h){
      weight[h] = (unsigned int) (half+1);
    }
  }
  const arma::uword kTile = 256;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nThreads)
#endif
  for(arma::uword block=0; block<nBlocks; ++block){
    arma::uword kStart = blockStart(nKey, nBlocks, block);
    arma::uword kEnd = blockStart(nKey, nBlocks, block+1);
    std::vector<unsigned char> hapByte(ploidy);
    for(arma::uword t0=0; t0<nInd; t0+=kTile){
      arma::uword t1 = std::min(t0+kTile, nInd);
      for(arma::uword k=kStart; k<kEnd; ++k){
        arma::uword first = order[keyStart[k]].second;
        const unsigned char* base = pos.base[first];
        arma::uword hs = pos.hapStride(first);
        arma::uword is = pos.indStride(first);
        for(arma::uword j=t0; j<t1; ++j){
          const unsigned char* p = base+is*j;
          for(arma::uword h=0; h<ploidy; ++h){
            hapByte[h] = p[hs*h];
          }
          for(arma::uword m=keyStart[k]; m<keyStart[k+1]; ++m){
            arma::uword i = order[m].second;
            arma::uword bit = pos.bit(i);
            unsigned int dose = 0;
            for(arma::uword h=0; h<ploidy; ++h){
              dose += weight[h]*(unsigned int) ((hapByte[h]>>bit) & 1u);
            }
            ++cnt[i*nGeno+dose];
          }
        }
      }
    }
  }
  return counts;
}

// Calculates additive genetic values, dominance deviations and genic
// variances for traits without epistasis that all have exactly the loci in
// pos, as correlated traits added together do. Additive and dominance genetic
// variances are calculated from additive genetic values and dominance
// deviations.
//
// Genotypes are not decoded. The genotypes at each locus are counted from
// the packed bits once for all the traits, the statistics for each locus
// follow from those counts, and the values for individuals are then worked
// out the way genetic values are. Once a locus's genotype frequencies are
// known, an individual's additive genetic value at that locus is a function
// of its dosage with the same form as a trait's additive effects plus a constant,
// so gv_a, gv_d and agv for every trait are sets of effects on the shared
// loci and are worked out together by gvGroupEffects, which reads the
// genotypes once for all of them. Each trait's statistics for loci are the
// same whichever traits it is worked out with.
//
// A locus's average effect is the regression of its genetic value on its
// own dosage under its own genotype frequencies. These are the least
// squares effects of a reference population with the observed genotype
// frequencies at each locus and independent loci, at any ploidy and level
// of inbreeding. Linkage disequilibrium enters only the variances and
// covariances. For diploids, the sum over loci is also the least squares
// fit of genetic values to all dosages jointly in the observed population
// under random union of gametes, even with linkage disequilibrium, and when
// only two genotypes segregate at each locus. With dominance, linkage
// disequilibrium and departures from Hardy-Weinberg proportions together,
// as after selfing a segregating population, it is not: the joint average
// effects differ by Var(x)^-1 e, where
//   e_j = sum_{i != j} d_i [Cov(h_i, x_j) - b_i Cov(x_i, x_j)],
// h_i is locus i's dominance coding and b_i = Cov(h_i, x_i)/Var(x_i), and
// additive genetic values and dominance deviations are then correlated in
// the observed population. A joint fit is not used because it is only
// meaningful with many more individuals than loci: with at least as many
// segregating loci as individuals it generally reproduces the genetic
// values exactly, making all genetic variance additive.
//
// With locusTables, the genotype frequencies and statistical values at each
// locus are also returned, so that genParam can form genic covariances
// between traits.
//
// With ordered, genotypes are told apart by the parent each allele came from,
// which traits with imprinting need. The reference population then has the
// observed frequencies of these ordered genotypes. Average effects are still
// regressions on dosage, so when imprinting effects are zero everything is
// the same as without ordered. Imprinting is otherwise part of the lack of
// fit, and so of the dominance deviations. With splitImp, which needs
// ordered, the imprinting deviations are separated from that lack of fit by
// regression on the imprinting coding, before dominance, and returned on
// their own. They can then differ from zero without any imprinting effects,
// when there is dominance and reciprocal heterozygotes differ in frequency.
std::vector<Rcpp::List> calcGenParamGroup(const std::vector<Rcpp::S4>& traits,
                                          const PackedGeno& g,
                                          const LociPos& pos,
                                          int nThreads,
                                          bool locusTables=false,
                                          bool ordered=false,
                                          bool splitImp=false){
  arma::uword nTrait = traits.size();
  arma::uword ploidy = g.ploidy;
  double dP = double(ploidy);
  arma::uword nLoci = pos.base.size();
  GenoClasses gc(ploidy, ordered);
  const arma::vec& x = gc.x; // Genotype dosage
  const arma::vec& xa = gc.xa;
  const arma::vec& xd = gc.xd;
  const arma::vec& xi = gc.xi;

  arma::Mat<arma::uword> counts = countGenotypes(g, pos, nThreads, ordered);

  // Sums over loci are accumulated by block of loci, so that their order
  // does not depend on the thread count
  arma::uword nBlocks = countBlocks(nLoci);
  int nThreadsLoci = nThreads;
  if(nBlocks < static_cast<arma::uword>(nThreadsLoci)){
    nThreadsLoci = static_cast<int>(nBlocks);
  }

  // Per trait results that do not depend on individuals
  std::vector<bool> hasD(nTrait), hasI(nTrait), split(nTrait);
  std::vector<double> intercept(nTrait), gvMuSum(nTrait);
  std::vector<arma::vec> genicA(nTrait), genicA2(nTrait), genicD(nTrait),
    genicD2(nTrait), genicI(nTrait), genicI2(nTrait), mu(nTrait), eMu(nTrait),
    alpha(nTrait), alphaHW(nTrait);
  std::vector<GvEffects> effs;
  std::vector<arma::uword> gvAIdx(nTrait), agvIdx(nTrait), gvDIdx(nTrait),
    gvIIdx(nTrait), idIdx(nTrait);
  // Tables for genic covariances between traits, one column per locus.
  // Genotype frequencies belong to the loci, not the traits, so they are
  // written while the first trait is worked out and shared by the rest.
  // Each column is written by the one work item that owns the locus, and
  // none of these values feeds the sums.
  arma::uword nGeno = gc.nGeno;
  arma::mat tabFreq, tabFreqE;
  std::vector<arma::mat> tabAgv(nTrait), tabAgvE(nTrait), tabDd(nTrait),
    tabDdE(nTrait), tabId(nTrait), tabIdE(nTrait);
  if(locusTables){
    tabFreq.set_size(nGeno, nLoci);
    tabFreqE.set_size(nGeno, nLoci);
  }

  for(arma::uword t=0; t<nTrait; ++t){
    const Rcpp::S4& trait = traits[t];
    hasD[t] = hasEffect(trait, "domEff");
    arma::vec a = trait.slot("addEff");
    arma::vec d;
    if(hasD[t]){
      d = Rcpp::as<arma::vec>(trait.slot("domEff"));
    }
    hasI[t] = usesImprinting(trait, ploidy);
    arma::vec im;
    if(hasI[t]){
      im = Rcpp::as<arma::vec>(trait.slot("impEff"));
    }
    if(a.n_elem!=nLoci || (hasI[t] && im.n_elem!=nLoci)){
      Rcpp::stop("number of loci does not match the number of effects");
    }
    intercept[t] = trait.slot("intercept");
    genicA[t].zeros(nBlocks); // No LD
    genicA2[t].zeros(nBlocks); // No LD and HWE
    genicD[t].zeros(nBlocks); // No LD
    genicD2[t].zeros(nBlocks); // No LD and HWE
    genicI[t].zeros(nBlocks); // No LD
    genicI2[t].zeros(nBlocks); // No LD and HWE
    mu[t].zeros(nBlocks); // Observed mean
    eMu[t].zeros(nBlocks); // Expected mean with HWE
    alpha[t].set_size(nLoci);
    alphaHW[t].set_size(nLoci);
    arma::vec locusGenoMu(nLoci), locusGvMu(nLoci);
    bool hasDt = hasD[t];
    bool hasIt = hasI[t];
    // Without dominance or imprinting a locus has nothing left over after
    // its regression on dosage
    bool hasDevt = hasDt || hasIt;
    split[t] = splitImp && hasDevt;
    bool splitt = split[t];
    arma::vec idImp, idAdd, idConst;
    if(splitt){
      idImp.set_size(nLoci);
      idAdd.set_size(nLoci);
      idConst.set_size(nLoci);
    }
    arma::vec& genicIt = genicI[t];
    arma::vec& genicI2t = genicI2[t];
    arma::vec& genicAt = genicA[t];
    arma::vec& genicA2t = genicA2[t];
    arma::vec& genicDt = genicD[t];
    arma::vec& genicD2t = genicD2[t];
    arma::vec& mut = mu[t];
    arma::vec& eMut = eMu[t];
    arma::vec& alphat = alpha[t];
    arma::vec& alphaHWt = alphaHW[t];
    if(locusTables){
      tabAgv[t].set_size(nGeno, nLoci);
      tabAgvE[t].set_size(nGeno, nLoci);
      if(hasDevt){
        tabDd[t].set_size(nGeno, nLoci);
        tabDdE[t].set_size(nGeno, nLoci);
      }
      if(splitt){
        tabId[t].set_size(nGeno, nLoci);
        tabIdE[t].set_size(nGeno, nLoci);
      }
    }
    arma::mat& tabAgvt = tabAgv[t];
    arma::mat& tabAgvEt = tabAgvE[t];
    arma::mat& tabDdt = tabDd[t];
    arma::mat& tabDdEt = tabDdE[t];
    arma::mat& tabIdt = tabId[t];
    arma::mat& tabIdEt = tabIdE[t];
    bool writeFreq = locusTables && t==0;

#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nThreadsLoci)
#endif
    for(arma::uword tid=0; tid<nBlocks; ++tid){
      arma::uword itemStart = blockStart(nLoci, nBlocks, tid);
      arma::uword itemEnd = blockStart(nLoci, nBlocks, tid+1);
      arma::vec freq(nGeno), freqE(nGeno); // Genotype frequencies, observed and HWE
      arma::vec aEff(nGeno), dEff(nGeno), gv(nGeno); // Genetic values, additive and dominance
      arma::vec agv(nGeno), dd(nGeno); // Statistical values, additive and dominance
      arma::vec agvE(nGeno), ddE(nGeno); //Expected for random mating
      for(arma::uword i=itemStart; i<itemEnd; ++i){
        double gvMu, gvEMu, genoMu;

        // Genotype frequencies
        for(arma::uword k=0; k<nGeno; ++k){
          freq(k) = double(counts(k,i));
        }
        freq = freq/accu(freq);
        genoMu = accu(freq%x);

        // Expected genotype frequencies
        freqE = gc.hwe(genoMu/dP);

        // Set genetic values. The two parts are worked out separately, as
        // before, so that the compiler cannot fuse them into one rounding.
        aEff = xa*a(i);
        if(hasDt){
          dEff = xd*d(i);
          gv = aEff+dEff;
        }else{
          gv = aEff;
        }
        if(hasIt){
          gv += xi*im(i);
        }

        // Mean genetic values
        gvMu = accu(freq%gv);
        gvEMu =  accu(freqE%gv);
        mut(tid) += gvMu;
        eMut(tid) += gvEMu;

        // Average effect
        alphat(i) = averageEffect(freq, gv, gvMu, x, genoMu);
        alphaHWt(i) = averageEffect(freqE, gv, gvEMu, x, genoMu);

        // Set additive genic variances
        agv = (x-genoMu)*alphat(i); // Additive genetic values
        agvE = (x-genoMu)*alphaHWt(i); // Additive genetic value under HWE
        genicAt(tid) += accu(freq%agv%agv);
        genicA2t(tid) += accu(freqE%agvE%agvE);

        // Set dominance genic variances
        ImpDeviation idObs, idHW;
        if(hasDevt){
          dd = gv-agv-gvMu; //Dominance deviations (lack of fit)
          ddE = gv-agvE-gvEMu; //Random mating dominance deviation
          if(splitt){
            // Imprinting deviations come out of the lack of fit
            idObs = ImpDeviation(gc, freq, gv, gvMu, genoMu);
            idHW = ImpDeviation(gc, freqE, gv, gvEMu, genoMu);
            dd -= idObs.id;
            ddE -= idHW.id;
            genicIt(tid) += accu(freq%idObs.id%idObs.id);
            genicI2t(tid) += accu(freqE%idHW.id%idHW.id);
            idImp(i) = idObs.gamma;
            idAdd(i) = -idObs.gamma*idObs.slope*(dP/2.0);
            idConst(i) = idObs.constant(genoMu, dP);
          }
          genicDt(tid) += accu(freq%dd%dd);
          genicD2t(tid) += accu(freqE%ddE%ddE);
        }

        locusGenoMu(i) = genoMu;
        locusGvMu(i) = gvMu;

        if(locusTables){
          tabAgvt.col(i) = agv;
          tabAgvEt.col(i) = agvE;
          if(hasDevt){
            tabDdt.col(i) = dd;
            tabDdEt.col(i) = ddE;
          }
          if(splitt){
            tabIdt.col(i) = idObs.id;
            tabIdEt.col(i) = idHW.id;
          }
          if(writeFreq){
            tabFreq.col(i) = freq;
            tabFreqE.col(i) = freqE;
          }
        }
      }
    }

    // Values for individuals. The additive genetic value at a locus is
    // alpha*(x-genoMu), which on the additive coding is an effect of
    // alpha*P/2 plus the constant alpha*(P/2-genoMu). The constants are
    // summed over loci into the intercept. The dominance deviation at a
    // locus is gv-agv-gvMu, so an individual's dominance deviation is
    // gv_a+gv_d-agv less the sum of gvMu, and does not need a pass of its own.
    // With imprinting, gv_i is part of the sum as well.
    GvEffects eGvA, eAgv, eGvD, eGvI, eId;
    eGvA.add = a;
    eGvA.hasA = true;
    eAgv = eGvA;
    eAgv.add = alphat*(dP/2.0);
    double agvConst = 0.0;
    gvMuSum[t] = 0.0;
    for(arma::uword i=0; i<nLoci; ++i){
      agvConst += alphat(i)*(dP/2.0-locusGenoMu(i));
      gvMuSum[t] += locusGvMu(i);
    }
    eAgv.intercept = agvConst;
    gvAIdx[t] = effs.size();
    effs.push_back(eGvA);
    agvIdx[t] = effs.size();
    effs.push_back(eAgv);
    if(hasDt){
      eGvD.dom = d;
      eGvD.hasD = true;
      gvDIdx[t] = effs.size();
      effs.push_back(eGvD);
    }
    if(hasIt){
      eGvI.imp = im;
      eGvI.hasI = true;
      gvIIdx[t] = effs.size();
      effs.push_back(eGvI);
    }
    if(splitt){
      eId.add = idAdd;
      eId.hasA = true;
      eId.imp = idImp;
      eId.hasI = true;
      eId.intercept = accu(idConst);
      idIdx[t] = effs.size();
      effs.push_back(eId);
    }
  }

  std::vector<arma::field<arma::vec> > ind = gvGroupEffects(effs, g, pos,
                                                            nThreads);

  std::vector<Rcpp::List> output(nTrait);
  for(arma::uword t=0; t<nTrait; ++t){
    const arma::vec& gvA = ind[gvAIdx[t]](0);
    const arma::vec& agvInd = ind[agvIdx[t]](0);
    bool hasDev = hasD[t] || hasI[t];
    // Left empty unless requested
    Rcpp::List tables;
    if(locusTables){
      tables = Rcpp::List::create(Rcpp::Named("freq")=tabFreq,
                                  Rcpp::Named("freqE")=tabFreqE,
                                  Rcpp::Named("agv")=tabAgv[t],
                                  Rcpp::Named("agvE")=tabAgvE[t]);
      if(hasDev){
        tables["dd"] = tabDd[t];
        tables["ddE"] = tabDdE[t];
      }
      if(split[t]){
        tables["id"] = tabId[t];
        tables["idE"] = tabIdE[t];
      }
    }
    arma::vec gvAll = gvA;
    if(hasD[t]){
      gvAll += ind[gvDIdx[t]](0);
    }
    if(hasI[t]){
      gvAll += ind[gvIIdx[t]](0);
    }
    // Without epistasis the genetic value is a sum of functions of single
    // loci, so its mean does not depend on linkage disequilibrium and the
    // mean with no LD, mu_LE, is the observed mean
    Rcpp::List res =
      Rcpp::List::create(Rcpp::Named("gv")=gvAll+intercept[t],
                         Rcpp::Named("agv")=agvInd,
                         Rcpp::Named("genicVarA")=accu(genicA[t]),
                         Rcpp::Named("genicVarA2")=accu(genicA2[t]),
                         Rcpp::Named("mu")=accu(mu[t])+intercept[t],
                         Rcpp::Named("mu_HWE")=accu(eMu[t])+intercept[t],
                         Rcpp::Named("mu_LE")=accu(mu[t])+intercept[t],
                         Rcpp::Named("gv_a")=gvA,
                         Rcpp::Named("gv_mu")=intercept[t],
                         Rcpp::Named("alpha")=alpha[t],
                         Rcpp::Named("alpha_HW")=alphaHW[t],
                         Rcpp::Named("tables")=tables);
    if(hasD[t]){
      res["gv_d"] = ind[gvDIdx[t]](0);
    }
    if(hasI[t]){
      res["gv_i"] = ind[gvIIdx[t]](0);
    }
    if(hasDev){
      // Everything left at each locus after its regression on dosage
      arma::vec devInd = gvAll-agvInd-gvMuSum[t];
      if(split[t]){
        const arma::vec& idInd = ind[idIdx[t]](0);
        devInd -= idInd;
        res["id"] = idInd;
        res["genicVarI"] = accu(genicI[t]);
        res["genicVarI2"] = accu(genicI2[t]);
      }
      res["dd"] = devInd;
      res["genicVarD"] = accu(genicD[t]);
      res["genicVarD2"] = accu(genicD2[t]);
    }
    output[t] = res;
  }
  return output;
}

// Calculates additive genetic values, dominance deviations and genic
// variances for one trait. Additive and dominance genetic variances are
// calculated from additive genetic values and dominance deviations.
// [[Rcpp::export]]
Rcpp::List calcGenParam(const Rcpp::S4& trait,
                        const Rcpp::S4& pop,
                        int nThreads){
  PackedGeno g(pop);
  bool ordered = usesImprinting(trait, g.ploidy);
  if(hasEffect(trait, "epiEff")){
    return calcGenParamE(trait, pop, nThreads, false, ordered);
  }
  LociPos pos = findLoci(g, Rcpp::as<arma::Col<int> >(trait.slot("lociPerChr")),
                         Rcpp::as<arma::uvec>(trait.slot("lociLoc")));
  return calcGenParamGroup(std::vector<Rcpp::S4>(1, trait), g, pos,
                           nThreads, false, ordered)[0];
}

// calcGenParam for every trait in traitList, returned in a list in the same
// order. Traits without epistasis that have exactly the same loci, as
// correlated traits added together do, are worked out together, so their
// genotypes are counted and read once for all of them. With locusTables,
// each trait's result also holds the tables genParam uses to form genic
// covariances between traits. When any trait has imprinting or splitImp asks
// for imprinting deviations, every trait is worked out with genotypes told
// apart by parental origin, so that the tables of all traits match.
// [[Rcpp::export]]
Rcpp::List calcGenParamMulti(const Rcpp::List& traitList,
                             const Rcpp::S4& pop,
                             int nThreads,
                             bool locusTables=false,
                             bool splitImp=false){
  R_xlen_t nTraits = traitList.size();
  Rcpp::List output(nTraits);
  PackedGeno g(pop);
  // A haploid has no heterozygotes, so there is nothing to split
  splitImp = splitImp && g.ploidy!=1;
  if(splitImp && g.ploidy%2!=0){
    Rcpp::stop("splitImp=TRUE needs an even ploidy level");
  }
  bool ordered = splitImp;
  for(R_xlen_t i=0; i<nTraits; ++i){
    Rcpp::S4 trait = traitList[i];
    if(usesImprinting(trait, g.ploidy)){
      ordered = true;
    }
  }
  std::vector<std::vector<R_xlen_t> > groups;
  std::vector<arma::Col<int> > groupPerChr;
  std::vector<arma::uvec> groupLoc;
  for(R_xlen_t i=0; i<nTraits; ++i){
    Rcpp::S4 trait = traitList[i];
    if(hasEffect(trait, "epiEff")){
      output[i] = calcGenParamE(trait, pop, nThreads, locusTables, ordered,
                                splitImp);
      continue;
    }
    arma::Col<int> perChr = Rcpp::as<arma::Col<int> >(trait.slot("lociPerChr"));
    arma::uvec loc = Rcpp::as<arma::uvec>(trait.slot("lociLoc"));
    bool placed = false;
    for(arma::uword k=0; k<groups.size() && !placed; ++k){
      if(groupPerChr[k].n_elem==perChr.n_elem &&
         arma::all(groupPerChr[k]==perChr) &&
         groupLoc[k].n_elem==loc.n_elem &&
         arma::all(groupLoc[k]==loc)){
        groups[k].push_back(i);
        placed = true;
      }
    }
    if(!placed){
      groups.push_back(std::vector<R_xlen_t>(1, i));
      groupPerChr.push_back(perChr);
      groupLoc.push_back(loc);
    }
  }
  for(arma::uword k=0; k<groups.size(); ++k){
    std::vector<Rcpp::S4> members;
    for(arma::uword t=0; t<groups[k].size(); ++t){
      members.push_back(traitList[groups[k][t]]);
    }
    LociPos pos = findLoci(g, groupPerChr[k], groupLoc[k]);
    std::vector<Rcpp::List> res = calcGenParamGroup(members, g, pos, nThreads,
                                                    locusTables, ordered,
                                                    splitImp);
    for(arma::uword t=0; t<groups[k].size(); ++t){
      output[groups[k][t]] = res[t];
    }
  }
  return output;
}
