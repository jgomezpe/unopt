/**
 * @file unoptutil.hpp
 * @brief General-purpose utility functions and scaling utilities for UNOpt.
 *
 * Provides common utilities for binary and real-valued representations,
 * statistical computations, linear scaling, and binary encoding of
 * real-valued vectors.
 *
 * These utilities support the core components of UNOpt without
 * introducing algorithm-specific behavior.
 */
#ifndef UNOPTUTIL_HPP
#define UNOPTUTIL_HPP

#include <cmath>
#include <cstdint>
#include <numeric>
#include <sstream>
#include <string>
#include <vector>

#include "unoptrng.hpp"
#include "unopttypes.hpp"

// ################## BINARY UTILITY FUNCTIONS #################

/**
 * @brief Flip the bits at the specified positions.
 *
 * Each selected bit is toggled using an XOR operation.
 *
 * @param x Binary vector to modify.
 * @param indices Positions of the bits to flip.
 */
void multiflip(
    binary& x,
    const std::vector<std::size_t>& indices
) {
    for (std::size_t idx : indices)
        x[idx] ^= 1;
}

/**
 * @brief Convert a binary vector to a string.
 *
 * Each binary element is appended as a decimal digit.
 *
 * @param x Binary vector to convert.
 * @return String representation of the binary vector.
 */
std::string to_str(binary& x) {

    std::stringstream ss;

    for (std::uint8_t b : x)
        ss << static_cast<int>(b);

    return ss.str();
}


// ################## REAL UTILITY FUNCTIONS #################

/**
 * @brief Convert a real vector to a string.
 *
 * The vector is represented using square brackets with
 * comma-separated values.
 *
 * @param x Real vector to convert.
 * @return String representation of the real vector.
 */
std::string to_str(real& x) {

    std::stringstream ss;

    ss << '[';

    std::string c = "";

    for (double v : x) {
        ss << c << v;
        c = ",";
    }

    ss << ']';

    return ss.str();
}

/**
 * @brief Normalize a vector of non-negative values.
 *
 * The elements are scaled so that their sum becomes one.
 * If the vector is empty or its sum is not positive, no
 * modification is performed.
 *
 * @param data Vector to normalize.
 */
void normalize(real& data) {

    if (data.empty())
        return;

    double s = 0.0;

    for (std::size_t i = 0; i < data.size(); ++i)
        s += data[i];

    if (s <= 0.0)
        return;

    double inv_max = 1.0 / s;

    for (std::size_t i = 0; i < data.size(); ++i)
        data[i] *= inv_max;
}

/**
 * @brief Compute the mean and sample standard deviation.
 *
 * @param data Input data.
 * @param avg Output mean.
 * @param std Output sample standard deviation.
 */
void stats(
    real& data,
    double& avg,
    double& std
) {

    std::size_t n = data.size();

    double sum = 0.0;

    for (double value : data)
        sum += value;

    std::accumulate(data.begin(), data.end(), 0.0);

    avg = sum / static_cast<double>(n);

    double squares_dif_sum = 0.0;

    for (double value : data) {

        double dif = value - avg;

        squares_dif_sum += dif * dif;
    }

    double var = squares_dif_sum / (n - 1);

    std = std::sqrt(var);
}


/**
 * @brief Linear scaling between normalized and bounded spaces.
 *
 * LinearScale maps each dimension between a lower and upper
 * bound and the normalized interval [0,1].
 */
class LinearScale {
public:

    /**
     * @brief Construct a uniform scale for all dimensions.
     *
     * @param _D Number of dimensions.
     * @param _min Lower bound for all dimensions.
     * @param _max Upper bound for all dimensions.
     */
    LinearScale(
        std::size_t _D,
        double _min,
        double _max
    )
        : min(_D, _min),
          max(_D, _max),
          length(_D, _max)
    {
        init();
    }

    /**
     * @brief Construct a dimension-wise scale.
     *
     * @param _D Lower bounds for each dimension.
     * @param _max Upper bounds for each dimension.
     */
    LinearScale(
        std::size_t _D,
        real& _min,
        real& _max
    )
        : min(_min),
          max(_max),
          length(_max)
    {
        init();
    }

    /**
     * @brief Initialize the width of each dimension.
     *
     * The width is computed as max - min.
     */
    void init() {
        for (std::size_t i = 0; i < min.size(); i++)
            length[i] -= min[i];
    }

    /**
     * @brief Map a normalized value to the bounded domain.
     *
     * @param index Dimension index.
     * @param x Value in [0,1].
     * @return Value mapped to the corresponding bounded interval.
     */
    double from01(
        std::size_t index,
        double x
    ) {
        return min[index] + x * length[index];
    }

    /**
     * @brief Map a bounded value to the normalized domain.
     *
     * @param index Dimension index.
     * @param x Value in the bounded domain.
     * @return Corresponding normalized value.
     */
    double to01(
        std::size_t index,
        double x
    ) {
        return (x - min[index]) / length[index];
    }

    /**
     * @brief Return the number of dimensions.
     *
     * @return Number of dimensions.
     */
    std::size_t getD() {
        return min.size();
    }

    /**
     * @brief Return the width of a dimension.
     *
     * @param index Dimension index.
     * @return Dimension width.
     */
    double width(std::size_t index) {
        return length[index];
    }

    /**
     * @brief Return the lower bound of a dimension.
     *
     * @param index Dimension index.
     * @return Lower bound.
     */
    double low(std::size_t index) {
        return min[index];
    }

    /**
     * @brief Return the upper bound of a dimension.
     *
     * @param index Dimension index.
     * @return Upper bound.
     */
    double high(std::size_t index) {
        return max[index];
    }

    /**
     * @brief Generate a random point within the scaled domain.
     *
     * A point is first generated uniformly in [0,1)^D and
     * then mapped independently to each dimension.
     *
     * @return Random point in the bounded domain.
     */
    real get() {

        std::size_t n = getD();

        real x = RNG::real01(n);

        for (std::size_t i = 0; i < n; i++)
            x[i] = from01(i, x[i]);

        return x;
    }

    /**
     * @brief Generate a random population within the scaled domain.
     *
     * @param N Population size.
     * @return Random population.
     */
    std::vector<real> getPop(std::size_t N) {

        std::vector<real> P(N);

        for (std::size_t i = 0; i < N; i++)
            P[i] = get();

        return P;
    }

protected:

    real min;
    real max;
    real length;
};


// ##################### REALVECTOR USING BINARY ENCODING #####################

/**
 * @brief Binary encoding of a real-valued vector.
 *
 * RealBE extends BinaryEncode32 by associating each encoded
 * dimension with a LinearScale that maps between the normalized
 * binary representation and the corresponding real-valued domain.
 */
class RealBE : public BinaryEncode32<real> {
public:

    /**
     * @brief Construct a real-valued binary encoder.
     *
     * @param _scale Linear scale defining the real-valued domain.
     */
    RealBE(LinearScale _scale)
        : BinaryEncode32<real>(),
          scale(_scale)
    {}

    /**
     * @brief Decode one binary-encoded dimension.
     *
     * The 32-bit integer representation is mapped from
     * [0,UINT32_MAX] to the corresponding real-valued interval.
     *
     * @param index Dimension to decode.
     */
    virtual void decodeuint(std::size_t index) override {

        (*this->x)[index] =
            scale.from01(
                index,
                static_cast<double>(this->bits[index]) /
                static_cast<double>(UINT32_MAX)
            );
    }

    /**
     * @brief Decode the complete real-valued vector.
     */
    virtual void decode() override {

        for (std::size_t i = 0; i < x->size(); i++)
            this->decodeuint(i);
    }

    /**
     * @brief Encode the complete real-valued vector.
     *
     * Each real-valued dimension is first normalized according
     * to its LinearScale and then represented using a 32-bit
     * unsigned integer.
     */
    virtual void encode() override {

        bits.resize(x->size());

        for (std::size_t i = 0; i < x->size(); i++) {

            // Multiplicamos por el máximo de 32 bits y casteamos a uint32_t
            this->bits[i] =
                (std::uint32_t)(
                    scale.to01(
                        i,
                        (*this->x)[i]
                    ) *
                    static_cast<double>(UINT32_MAX)
                );
        }
    }

protected:

    LinearScale scale;
};

#endif // UNOPTUTIL_HPP