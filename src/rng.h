#ifndef ALPHASIMR_RNG_H
#define ALPHASIMR_RNG_H

#include <RcppArmadillo.h>
#include <algorithm>
#include <boost/random/normal_distribution.hpp>
#include <cmath>
#include <cstdint>
#include <dqrng_generator.h>
#include <memory>
#include <utility>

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

// Samples one integer from 0..range-1 without bias.
//
// The high 64 bits of the product of a draw and range are the sample, and the
// low 64 bits say when a draw has to be rejected, as described by Lemire
// (2019), ACM Transactions on Modeling and Computer Simulation 29(1):3. The
// product is made from two 32-bit halves because standard C++ has no 128-bit
// integer, so range must be from 1 to 2^32-1.
inline uint64_t sampleBelow(uint64_t range, rngEngine &rng) {
  uint64_t high, low;
  auto multiply = [&]() {
    const uint64_t draw = rng();
    const uint64_t bottom = (draw & 0xffffffffULL) * range;
    const uint64_t top = (draw >> 32) * range + (bottom >> 32);
    high = top >> 32;
    low = (top << 32) | (bottom & 0xffffffffULL);
  };
  multiply();
  if (low < range) {
    // 2^64 modulo range
    const uint64_t threshold = (0 - range) % range;
    while (low < threshold) {
      multiply();
    }
  }
  return high;
}

// Randomly permutes x, which must have fewer than 65,536 elements.
//
// std::shuffle is not used because the C++ standard does not say how it turns
// random numbers into a permutation. The library used on macOS gives another
// order than the one used on Windows and Linux, and takes a different number
// of draws, so every simulation with meiosis gave different results there.
// This function gives the order that Windows and Linux gave before, so their
// seeded results did not change. Changing how it draws moves every seeded
// result.
//
// It is a Fisher-Yates shuffle that takes the positions of two elements from
// each draw. An even number of elements leaves one over, which is placed
// first with a draw of its own.
template <typename T> inline void shuffle(arma::Col<T> &x, rngEngine &rng) {
  const arma::uword n = x.n_elem;
  if (n < 2) {
    return;
  }
  arma::uword i = 1;
  if ((n % 2) == 0) {
    std::swap(x[i], x[sampleBelow(2, rng)]);
    ++i;
  }
  for (; i < n; i += 2) {
    // Element i goes to one of i+1 positions and the next to one of i+2
    const uint64_t both = sampleBelow(uint64_t(i + 1) * uint64_t(i + 2), rng);
    std::swap(x[i], x[both / (i + 2)]);
    std::swap(x[i + 1], x[both % (i + 2)]);
  }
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
