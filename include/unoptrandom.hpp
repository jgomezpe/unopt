#ifndef UNOPTRANDOM_HPP
#define UNOPTRANDOM_HPP

#include <random>
#include <algorithm>
#include <iterator>
#include <cstdint>
#include <stdexcept>

#include "unopttypes.hpp"

/**
 * Global random number generator for UNOpt.
 *
 * All algorithms should use this class instead
 * of directly accessing std::random facilities.
 *
 * Research first, engineering always.
 */
class RNG{
  public:
    /**
     * Seed the generator.
     */
    static void seed(std::uint64_t value){ engine_.seed(value); }

    /**
     * Seed using std::random_device.
     */
    static void randomize(){ engine_.seed(std::random_device{}()); }

    /**
     * Uniform boolean.
     */
    static bool bit(double p=0.5){
      static std::bernoulli_distribution dist(p);
      return dist(engine_);
    }

    /**
     * Uniform integer in [min,max].
     */
    static int integer( int min, int max ){
      std::uniform_int_distribution<int> dist(min, max);
      return dist(engine_);
    }

    /**
     * Uniform uint64_t.
     */
    static uint64_t uint64(){
      std::uniform_int_distribution<uint64_t> dist(0, std::numeric_limits<uint64_t>::max());
      return dist(engine_);
    }

    /**
     * Uniform size_t in [0,max-1].
     */
    static std::size_t index( std::size_t max ){
      if(max == 0)
        throw std::invalid_argument( "RNG::index(): max must be greater than zero." );
      std::uniform_int_distribution<std::size_t> dist(0, max - 1);
      return dist(engine_);
    }

    /**
     * Uniform real in [0,1).
     */
    static double uniform(){
      static std::uniform_real_distribution<double> dist(0.0, 1.0);
      return dist(engine_);
    }

    /**
     * Uniform real in [min,max).
     */
    static double uniform( double min, double max ){
      std::uniform_real_distribution<double> dist(min, max);
      return dist(engine_);
    }

    /**
     * Gaussian distribution.
     */
    static double normal( double mean = 0.0, double sigma = 1.0 ){
      std::normal_distribution<double> dist(mean, sigma);
      return dist(engine_);
    }

    /**
     * Cauchy distribution.
     */
    static double cauchy( double location = 0.0, double scale = 1.0 ){
      std::cauchy_distribution<double> dist(location, scale);
      return dist(engine_);
    }

    /**
     * Poisson
     */
    static size_t poisson(double lambda = 1.0){
      std::poisson_distribution<size_t> dist(lambda);
       return dist(engine_);
    }

    static void poisson_idxs(size_t n, std::vector<size_t> & idxs){
      idxs.clear();

      size_t k = RNG::poisson(); // Poisson distribution with lambda = 1.0 (p = 1/D)

      for (size_t i = 0; i < k; ++i) {
        size_t idx = RNG::index(n);
        if (std::find(idxs.begin(), idxs.end(), idx) == idxs.end()) {
            idxs.push_back(idx);
        }
      }
    }

    static size_t weighted(real & probabilities){
      double y = uniform();
      size_t k=0;
      while(k<probabilities.size() && y>=probabilities[k]){
        y -= probabilities[k];
        k+=1;
      }
      return k;
    };

    /**
     * Shuffle range.
     */
    template<typename Iterator>
    static void shuffle( Iterator first, Iterator last ){
      std::shuffle(first, last, engine_);
    }

    static void fill(binary & x, size_t D) {
      x.resize(D);
      std::generate(x.begin(), x.end(), []() {
        return static_cast<uint8_t>(RNG::bit());
      });
    }

    static binary bits(size_t D) {
      binary x(D);
      fill(x, D);
      return x;
    }

    static std::vector<binary> binaryPop(size_t N, size_t D){
      std::vector<binary> P(N);
      for(size_t i=0; i<N; i++) P[i] = RNG::bits(D);
      return P;
    }

    static void fill01(real &x, size_t D) {
      x.resize(D);
      std::generate(x.begin(), x.end(), []() {
        return RNG::uniform(); });
    }

    static real real01(size_t D) {
      real x(D);
      fill01(x, D);
      return x;
    }

/*
    static void fill(encode &x, size_t D) {
      x.resize(D);
      std::generate(x.begin(), x.end(), []() {
        return RNG::uint64(); });
    }

    static encode enc(size_t D) {
      encode x(D);
      fill(x, D);
      return x;
    }
*/

  private:
    static std::mt19937_64 engine_;
};

std::mt19937_64 RNG::engine_(std::random_device{}());

#endif // UNOPTRANDOM_HPP