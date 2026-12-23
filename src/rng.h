#ifndef ALPHASIMR_RNG_H
#define ALPHASIMR_RNG_H

#include <RcppArmadillo.h>
#include <algorithm>
#include <boost/random/gamma_distribution.hpp>
#include <cstdint>
#include <dqrng_generator.h>
#include <memory>

// Do not include dqrng_distribution.h, or a dqrng header that includes it.
// In dqrng 0.4.1 it overrides how Boost's normal distribution draws from
// dqrng's generators, and later versions replace it with distributions of
// their own. Using only the generators, with the distributions from Boost,
// keeps seeded results the same whichever version of dqrng is installed.

// AlphaSimR's RNG interface declarations live here.
// Non-template implementations live in rng.cpp.
namespace alphasimrRng {

using rngEngine = dqrng::random_64bit_generator;
using rngPtr = std::unique_ptr<rngEngine>;

dqrng::rng64_t createRng();
dqrng::rng64_t createRng(uint64_t seed);
rngPtr cloneStream(const dqrng::rng64_t &baseRng, uint64_t stream);

template <typename T> inline void shuffle(arma::Col<T> &x, rngEngine &rng) {
  std::shuffle(x.begin(), x.end(), rng);
}

// A reusable Gamma(shape, scale) sampler.
//
// rgammaVec builds one boost distribution and draws from it n times. Callers
// that draw gamma deviates one at a time, such as the renewal processes in
// meiosis.cpp, want the same thing without the intermediate vector, so they
// hold a gammaSampler for the duration of the loop instead of rebuilding the
// distribution on every draw.
class gammaSampler {
public:
  gammaSampler(double shape, double scale) : dist(shape, scale) {}
  double operator()(rngEngine &rng) { return dist(rng); }

private:
  boost::random::gamma_distribution<double> dist;
};

double runif(rngEngine &rng);
arma::vec runifVec(arma::uword n, rngEngine &rng);
arma::vec rnormVec(arma::uword n, double mean, double sd, rngEngine &rng);
arma::vec rgammaVec(arma::uword n, double shape, double scale, rngEngine &rng);
arma::uvec sampleInt(arma::uword n, arma::uword N);
arma::uvec sampleInt(arma::uword n, arma::uword N, rngEngine &rng);
arma::uvec sampleInt(arma::uword n, arma::uword N, arma::uword seed);
arma::uword samplePoisson(double lambda, rngEngine &rng);

} // namespace alphasimrRng

#endif
