/**
 * @file unoptrandom.hpp
 * @brief Centralized random number generation utilities for UNOpt.
 *
 * Provides a single random-number generator and a collection of
 * distribution and sampling utilities used throughout the library.
 *
 * All stochastic components of UNOpt should access random numbers
 * through this class rather than directly using the C++ standard
 * random facilities.
 */
#ifndef UNOPT_RANDOM_HPP
#define UNOPT_RANDOM_HPP

#include <algorithm>
#include <cstdint>
#include <limits>
#include <random>
#include <stdexcept>
#include <vector>

#include "unopttypes.hpp"

/**
 * @brief Global random number generator for UNOpt.
 *
 * All algorithms should use this class instead
 * of directly accessing std::random facilities.
 *
 * Research first, engineering always.
 */
class RNG {
public:

    /**
     * @brief Seed the generator.
     *
     * @param value Seed value.
     */
    static void seed(std::uint64_t value) {
        engine_.seed(value);
    }

    /**
     * @brief Seed using std::random_device.
     *
     * Intended for non-deterministic initialization.
     */
    static void randomize() {
        engine_.seed(std::random_device{}());
    }

    /**
     * @brief Generate a Bernoulli random value.
     *
     * Returns true with probability p and false with
     * probability (1-p).
     *
     * The default p = 0.5 generates an unbiased random bit.
     *
     * The distribution is intentionally constructed for
     * each call so that different values of p are correctly
     * respected.
     *
     * @param p Probability of returning true, in [0,1].
     * @return Bernoulli random value.
     */
    static bool bit(double p = 0.5) {

        if (p < 0.0 || p > 1.0) {
            throw std::invalid_argument(
                "RNG::bit(): probability must be in [0,1]."
            );
        }

        std::bernoulli_distribution dist(p);
        return dist(engine_);
    }

    /**
     * @brief Uniform integer in [min,max].
     *
     * @param min Minimum value.
     * @param max Maximum value.
     * @return Uniformly distributed integer.
     */
    static int integer(int min, int max) {

        if (min > max) {
            throw std::invalid_argument(
                "RNG::integer(): min must not exceed max."
            );
        }

        std::uniform_int_distribution<int> dist(min, max);
        return dist(engine_);
    }

    /**
     * @brief Uniform uint64_t.
     *
     * @return Uniformly distributed uint64_t.
     */
    static std::uint64_t uint64() {

        std::uniform_int_distribution<std::uint64_t> dist(
            0,
            std::numeric_limits<std::uint64_t>::max()
        );

        return dist(engine_);
    }

    /**
     * @brief Uniform size_t in [0,max-1].
     *
     * @param max Number of possible indices.
     * @return Uniformly distributed index.
     *
     * @throws std::invalid_argument if max is zero.
     */
    static std::size_t index(std::size_t max) {

        if (max == 0) {
            throw std::invalid_argument(
                "RNG::index(): max must be greater than zero."
            );
        }

        std::uniform_int_distribution<std::size_t> dist(
            0,
            max - 1
        );

        return dist(engine_);
    }

    /**
     * @brief Uniform real in [0,1).
     *
     * @return Uniformly distributed real value.
     */
    static double uniform() {

        std::uniform_real_distribution<double> dist(0.0, 1.0);
        return dist(engine_);
    }

    /**
     * @brief Uniform real in [min,max).
     *
     * @param min Minimum value.
     * @param max Maximum value.
     * @return Uniformly distributed real value.
     */
    static double uniform(double min, double max) {

        if (min > max) {
            throw std::invalid_argument(
                "RNG::uniform(): min must not exceed max."
            );
        }

        std::uniform_real_distribution<double> dist(min, max);
        return dist(engine_);
    }

    /**
     * @brief Gaussian distribution.
     *
     * @param mean Distribution mean.
     * @param sigma Standard deviation.
     * @return Normally distributed real value.
     */
    static double normal(
        double mean = 0.0,
        double sigma = 1.0
    ) {

        if (sigma <= 0.0) {
            throw std::invalid_argument(
                "RNG::normal(): sigma must be greater than zero."
            );
        }

        std::normal_distribution<double> dist(mean, sigma);
        return dist(engine_);
    }

    /**
     * @brief Cauchy distribution.
     *
     * @param location Distribution location parameter.
     * @param scale Distribution scale parameter.
     * @return Cauchy-distributed real value.
     */
    static double cauchy(
        double location = 0.0,
        double scale = 1.0
    ) {

        if (scale <= 0.0) {
            throw std::invalid_argument(
                "RNG::cauchy(): scale must be greater than zero."
            );
        }

        std::cauchy_distribution<double> dist(location, scale);
        return dist(engine_);
    }

    /**
     * @brief Poisson distribution.
     *
     * @param lambda Poisson distribution parameter.
     * @return Poisson-distributed value.
     */
    static std::size_t poisson(double lambda = 1.0) {

        if (lambda < 0.0) {
            throw std::invalid_argument(
                "RNG::poisson(): lambda must not be negative."
            );
        }

        std::poisson_distribution<std::size_t> dist(lambda);
        return dist(engine_);
    }

    /**
     * @brief Generate a set of distinct random indices.
     *
     * The number of requested indices follows a Poisson
     * distribution with lambda = 1.0.
     *
     * Duplicate indices are discarded.
     *
     * @param n Size of the index domain [0,n-1].
     * @param idxs Output vector containing the selected indices.
     */
    static void poisson_idxs(
        std::size_t n,
        std::vector<std::size_t>& idxs
    ) {

        idxs.clear();

        if (n == 0) {
            return;
        }

        std::size_t k = RNG::poisson();

        for (std::size_t i = 0; i < k; ++i) {

            std::size_t idx = RNG::index(n);

            if (std::find(
                    idxs.begin(),
                    idxs.end(),
                    idx
                ) == idxs.end()) {

                idxs.push_back(idx);
            }
        }
    }

    /**
     * @brief Select an index according to a probability vector.
     *
     * The probabilities are expected to represent a discrete
     * probability distribution.
     *
     * @param probabilities Probability weights.
     * @return Selected index.
     */
    static std::size_t weighted(real& probabilities) {

        double y = uniform();

        std::size_t k = 0;

        while (
            k < probabilities.size() &&
            y >= probabilities[k]
        ) {
            y -= probabilities[k];
            ++k;
        }

        return k;
    }

    /**
     * @brief Shuffle a range.
     *
     * @tparam Iterator Iterator type.
     * @param first Iterator to the first element.
     * @param last Iterator past the last element.
     */
    template <typename Iterator>
    static void shuffle(
        Iterator first,
        Iterator last
    ) {
        std::shuffle(first, last, engine_);
    }

    /**
     * @brief Fill a binary vector with random bits.
     *
     * Each bit is generated independently with probability
     * 0.5 of being one.
     *
     * @param x Binary vector to fill.
     * @param D Number of bits.
     */
    static void fill(binary& x, std::size_t D) {

        x.resize(D);

        std::generate(
            x.begin(),
            x.end(),
            [] {
                return static_cast<std::uint8_t>(RNG::bit());
            }
        );
    }

    /**
     * @brief Generate a random binary vector.
     *
     * @param D Number of bits.
     * @return Random binary vector.
     */
    static binary bits(std::size_t D) {

        binary x(D);
        fill(x, D);

        return x;
    }

    /**
     * @brief Generate a population of random binary vectors.
     *
     * @param N Population size.
     * @param D Number of bits per individual.
     * @return Random binary population.
     */
    static std::vector<binary> binaryPop(
        std::size_t N,
        std::size_t D
    ) {

        std::vector<binary> P(N);

        for (std::size_t i = 0; i < N; ++i) {
            P[i] = RNG::bits(D);
        }

        return P;
    }

    /**
     * @brief Fill a real vector with values in [0,1).
     *
     * @param x Real vector to fill.
     * @param D Number of dimensions.
     */
    static void fill01(real& x, std::size_t D) {

        x.resize(D);

        std::generate(
            x.begin(),
            x.end(),
            [] {
                return RNG::uniform();
            }
        );
    }

    /**
     * @brief Generate a real vector in [0,1).
     *
     * @param D Number of dimensions.
     * @return Random real vector.
     */
    static real real01(std::size_t D) {

        real x(D);
        fill01(x, D);

        return x;
    }

    /*
    static void fill(encode& x, std::size_t D) {

        x.resize(D);

        std::generate(
            x.begin(),
            x.end(),
            [] {
                return RNG::uint64();
            }
        );
    }

    static encode enc(std::size_t D) {

        encode x(D);
        fill(x, D);

        return x;
    }
    */

private:

    /**
     * @brief Global pseudo-random number generator engine.
     *
     * The engine is defined as an inline static member so
     * that the header can be included by multiple translation
     * units under C++17 without violating the one-definition rule.
     */
    inline static std::mt19937_64 engine_{
        std::random_device{}()
    };
};

#endif // UNOPT_RANDOM_HPP