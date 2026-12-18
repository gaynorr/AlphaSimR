#ifndef ALPHASIMR_RNG_H
#define ALPHASIMR_RNG_H

#include <RcppArmadillo.h>
#include <algorithm>
#include <boost/random/normal_distribution.hpp>
#include <cmath>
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
// Uses the method of Marsaglia and Tsang (2000), ACM Transactions on
// Mathematical Software 26(3):363-372. It transforms a normal deviate and
// accepts nearly every one, usually without taking a logarithm. Gamma
// deviates are most of the cost of meiosis, and Boost's sampler, which
// evaluates a tangent, an exponential and a logarithm for each one, made
// the random draws of meiosis several times slower.
//
// The method needs a shape of at least one. For a smaller shape, a deviate
// with the shape increased by one is multiplied by a uniform deviate raised
// to the power 1/shape, as they also describe.
//
// Hold a gammaSampler for the duration of a loop rather than rebuilding it
// on every draw.
class gammaSampler {
public:
  gammaSampler(double shape, double scale)
      : d((shape < 1.0 ? shape + 1.0 : shape) - 1.0 / 3.0),
        c(1.0 / std::sqrt(9.0 * d)), scale(scale),
        invShape(shape < 1.0 ? 1.0 / shape : 0.0) {}

  double operator()(rngEngine &rng) {
    double x = sampleCore(rng);
    if (invShape > 0.0) {
      x *= std::pow(rng.uniform01(), invShape);
    }
    return x * scale;
  }

private:
  // Order matters, because c is initialized from d
  double d, c, scale, invShape;
  boost::random::normal_distribution<double> normal;

  // Samples a Gamma deviate with a scale of one and a shape of d + 1/3
  double sampleCore(rngEngine &rng) {
    while (true) {
      double x = normal(rng);
      double v = 1.0 + c * x;
      if (v <= 0.0) {
        continue;
      }
      v = v * v * v;
      double u = rng.uniform01();
      double x2 = x * x;
      // The first test is cheap and accepts nearly every deviate the exact
      // second test would
      if (u < 1.0 - 0.0331 * x2 * x2 ||
          std::log(u) < 0.5 * x2 + d * (1.0 - v + std::log(v))) {
        return d * v;
      }
    }
  }
};

double runif(rngEngine &rng);
arma::vec rnormVec(arma::uword n, double mean, double sd, rngEngine &rng);
arma::vec rsignVec(arma::uword n, rngEngine &rng);
arma::vec rgammaVec(arma::uword n, double shape, double scale, rngEngine &rng);
arma::uvec sampleInt(arma::uword n, arma::uword N);
arma::uvec sampleInt(arma::uword n, arma::uword N, rngEngine &rng);
arma::uvec sampleInt(arma::uword n, arma::uword N, arma::uword seed);
arma::uword samplePoisson(double lambda, rngEngine &rng);

} // namespace alphasimrRng

#endif
