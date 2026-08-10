#ifndef UNOPTFITNESS_HPP
#define UNOPTFITNESS_HPP
#include "unoptutil.hpp"

//########################### FITNESS ###########################
class OptimumCheck{
  public:
    virtual bool isoptimum( double fx ){ return false; }
};

template <typename T>
class Fitness: public OptimumCheck{
  public:
    Fitness<T>(){}

    virtual double eval(T & x)=0;

    virtual real eval(std::vector<T> & P){
      real fP(P.size());
      for(size_t i=0; i<P.size(); i++)
        fP[i] = eval(P[i]);
      return fP;
    }
};

//########################### BINARY ###########################
class BinaryFitness: public Fitness<binary>{
  public:
    BinaryFitness(size_t _D=0): Fitness<binary>(), D(_D){}

    virtual double eval_flip(binary & x, size_t index, double fx){
      x[index] ^= 1;
      double v = eval(x);
      x[index] ^= 1;
      return v;
    }

    virtual double eval_multiflip(binary & x, const std::vector<size_t> & indices, double fx){
      if(indices.empty()) return fx;
      multiflip(x, indices);
      double v = eval(x);
      multiflip(x, indices);
      return v;
    }

    virtual void set(size_t _D){ D = _D; }

    protected:
      size_t D;
};

//########################### REAL ###########################
class RealFitness: public Fitness<real>{
  public:
    RealFitness(): Fitness<real>(){}
};

//############### TEST FUNCTIONS ##################
//########### BINARY ##############
class MaxOnes: public BinaryFitness{
  public:
    MaxOnes(size_t _D=0): BinaryFitness(_D){}

    double eval(binary & x){
      double fx = 0;
      for( uint8_t b : x ){ if(b!=0) fx++; }
      return fx;
    }

    double eval_flip(binary & x, size_t index, double fx){
      return fx + (x[index]==1?-1.0:1.0);
    }

    double eval_multiflip(binary & x, const std::vector<size_t> & indices, double fx) {
        double delta = 0.0;
        for (size_t idx : indices)  delta += (x[idx] == 1) ? -1.0 : 1.0;
        return fx + delta;
    }

    bool isoptimum( double fx ){ return fx==(double)(D); }
};

#include <vector>
#include <cstdint>

// ==========================================
// ORIGINAL DECEPTIVE 3 FUNCTION (Goldberg et al., 1989)
// ==========================================
// Interleaved bits: Block i consists of bits at indices: i, i + (D/3), and i + 2*(D/3).
// Global optimum: all 1s -> evaluations yield 30.0 per block.
// Local deceptive attractor: all 0s -> evaluations yield 28.0 per block.
class Deceptive3 : public BinaryFitness {
private:
    double get_block_score(const binary & x, size_t block_index) const {
        size_t offset = block_index * 3;
        uint8_t b0 = x[offset];
        uint8_t b1 = x[offset+1];
        uint8_t b2 = x[offset+2];

        // Exact original mapping by Goldberg, Korb, and Deb (1989)
        if (b0 == 1 && b1 == 1 && b2 == 1) return 30.0; // f(111)
        if (b0 == 0 && b1 == 0 && b2 == 0) return 28.0; // f(000)

        if (b0 == 0 && b1 == 0 && b2 == 1) return 26.0; // f(001)
        if (b0 == 0 && b1 == 1 && b2 == 0) return 22.0; // f(010)
        if (b0 == 1 && b1 == 0 && b2 == 0) return 14.0; // f(100)

        return 0.0; // f(011) == f(101) == f(110) == 0
    }

    size_t get_block_index_from_bit(size_t bit_index) const {
        return bit_index / 3;
    }

public:
    Deceptive3(size_t number_of_blocks = 10) : BinaryFitness(number_of_blocks * 3) {} // Default D is 30 bits (10 blocks)

    double eval(binary & x) {
        double fx = 0.0;
        size_t num_blocks = D / 3;
        for (size_t i = 0; i < num_blocks; ++i) {
            fx += get_block_score(x, i);
        }
        return fx;
    }

    double eval_flip(binary & x, size_t index, double fx) {
        size_t block_index = get_block_index_from_bit(index);
        double old_score = get_block_score(x, block_index);

        x[index] ^= 1;
        double new_score = get_block_score(x, block_index);
        x[index] ^= 1; // Revert

        return fx - old_score + new_score;
    }

    double eval_multiflip(binary & x, const std::vector<size_t> & indices, double fx) {
        std::vector<size_t> affected_blocks;
        for (size_t idx : indices) {
            size_t b_idx = get_block_index_from_bit(idx);
            bool found = false;
            for (size_t existing : affected_blocks) {
                if (existing == b_idx) { found = true; break; }
            }
            if (!found) affected_blocks.push_back(b_idx);
        }

        double delta = 0.0;
        for (size_t b_idx : affected_blocks) delta -= get_block_score(x, b_idx);
        for (size_t idx : indices) x[idx] = !x[idx];
        for (size_t b_idx : affected_blocks) delta += get_block_score(x, b_idx);
        for (size_t idx : indices) x[idx] = !x[idx]; // Revert

        return fx + delta;
    }

    bool isoptimum(double fx) { return fx == (double)((D / 3) * 30.0); }
};

// ==========================================
// 2. DECEPTIVE 4 FUNCTION (4-bit Trap)
// ==========================================
// Divides the string into independent 4-bit blocks.
// Global optimum: all 1s (4.0). Local deceptive attractor: all 0s (3.0).
class Deceptive4 : public BinaryFitness {
private:
    double get_block_score(const binary & x, size_t block_index) const {
        size_t start = block_index * 4;
        uint8_t ones = x[start] + x[start + 1] + x[start + 2] + x[start + 3];

        if (ones == 4) return 4.0;
        if (ones == 3) return 0.0;
        if (ones == 2) return 1.0;
        if (ones == 1) return 2.0;
        return 3.0; // ones == 0 (Deceptive local attractor)
    }

public:
    Deceptive4(size_t number_of_blocks = 10) : BinaryFitness(number_of_blocks * 4) {}

    double eval(binary & x) {
        double fx = 0.0;
        size_t num_blocks = D / 4;
        for (size_t i = 0; i < num_blocks; ++i) {
            fx += get_block_score(x, i);
        }
        return fx;
    }

    double eval_flip(binary & x, size_t index, double fx) {
        size_t block_index = index / 4;
        double old_score = get_block_score(x, block_index);

        x[index] ^= 1;
        double new_score = get_block_score(x, block_index);
        x[index] ^= 1;

        return fx - old_score + new_score;
    }

    double eval_multiflip(binary & x, const std::vector<size_t> & indices, double fx) {
        std::vector<size_t> affected_blocks;
        for (size_t idx : indices) {
            size_t b_idx = idx / 4;
            bool found = false;
            for (size_t existing : affected_blocks) {
                if (existing == b_idx) { found = true; break; }
            }
            if (!found) affected_blocks.push_back(b_idx);
        }

        double delta = 0.0;
        for (size_t b_idx : affected_blocks) delta -= get_block_score(x, b_idx);
        for (size_t idx : indices) x[idx] ^= 1;
        for (size_t b_idx : affected_blocks) delta += get_block_score(x, b_idx);
        for (size_t idx : indices) x[idx] ^= 1;

        return fx + delta;
    }

    bool isoptimum(double fx) { return fx == (double)((D / 4) * 4.0); }
};

// ==========================================
// 3. ROYAL ROAD 1 FUNCTION (R1)
// ==========================================
// Divides the string into consecutive 8-bit blocks (schemata).
// Each block gives a reward of 8.0 ONLY if every single bit inside is 1.
class RoyalRoad1 : public BinaryFitness {
private:
    double get_block_score(const binary & x, size_t block_index) const {
        size_t start = block_index * 8;
        for (size_t i = 0; i < 8; ++i) {
            if (x[start + i] == 0) return 0.0;
        }
        return 8.0; // Flat coefficient c_k = 8
    }

public:
    RoyalRoad1(size_t number_of_blocks = 1) : BinaryFitness(number_of_blocks * 8) {}

    double eval(binary & x) {
        double fx = 0.0;
        size_t num_blocks = D / 8;
        for (size_t i = 0; i < num_blocks; ++i) {
            fx += get_block_score(x, i);
        }
        return fx;
    }

    double eval_flip(binary & x, size_t index, double fx) {
        size_t block_index = index / 8;
        double old_score = get_block_score(x, block_index);

        x[index] ^= 1;
        double new_score = get_block_score(x, block_index);
        x[index] ^= 1;

        return fx - old_score + new_score;
    }

    double eval_multiflip(binary & x, const std::vector<size_t> & indices, double fx) {
        std::vector<size_t> affected_blocks;
        for (size_t idx : indices) {
            size_t b_idx = idx / 8;
            bool found = false;
            for (size_t existing : affected_blocks) {
                if (existing == b_idx) { found = true; break; }
            }
            if (!found) affected_blocks.push_back(b_idx);
        }

        double delta = 0.0;
        for (size_t b_idx : affected_blocks) delta -= get_block_score(x, b_idx);
        for (size_t idx : indices) x[idx] ^= 1;
        for (size_t b_idx : affected_blocks) delta += get_block_score(x, b_idx);
        for (size_t idx : indices) x[idx] ^= 1;

        return fx + delta;
    }

    bool isoptimum(double fx) { return fx == (double)((D / 8) * 8.0); }
};

// ==========================================
// REPETITIVE MACRO-BLOCK BINARY FITNESS
// ==========================================
// Dimension D is always a multiple of 20 (N * 20 bits).
// Each 20-bit block consists of:
// - Bits 0  to 4  (5 bits): MaxOnes
// - Bits 5  to 7  (3 bits): Deceptive3 (Original Goldberg 30-point style)
// - Bits 8  to 11 (4 bits): Deceptive4
// - Bits 12 to 19 (8 bits): RoyalRoad1
class Mixed : public BinaryFitness {
private:
    // Global maximum score for a single 20-bit macro-block
    // MaxOnes(5) + Deceptive3(30) + Deceptive4(4) + RoyalRoad1(8) = 47.0
    const double SCORE_PER_MACRO_BLOCK = 47.0;

    // Evaluates a single 20-bit macro-block starting at a given bit offset
    double evaluate_macro_block(const binary & x, size_t block_index) const {
        size_t offset = block_index * 20;

        // 1. MaxOnes Segment (5 bits)
        double maxones = 0.0;
        for (size_t i = 0; i < 5; ++i) {
            if (x[offset + i] != 0) maxones += 1.0;
        }

        // 2. Deceptive3 Segment (3 bits - Goldberg's original mapping)
        uint8_t b0 = x[offset + 5];
        uint8_t b1 = x[offset + 6];
        uint8_t b2 = x[offset + 7];
        double deceptive3 = 0.0;
        if (b0 == 1 && b1 == 1 && b2 == 1)      deceptive3 = 30.0;
        else if (b0 == 0 && b1 == 0 && b2 == 0) deceptive3 = 28.0;
        else if (b0 == 0 && b1 == 0 && b2 == 1) deceptive3 = 26.0;
        else if (b0 == 0 && b1 == 1 && b2 == 0) deceptive3 = 22.0;
        else if (b0 == 1 && b1 == 0 && b2 == 0) deceptive3 = 14.0;
        // else combination is 0.0

        // 3. Deceptive4 Segment (4 bits)
        uint8_t ones_d4 = x[offset + 8] + x[offset + 9] + x[offset + 10] + x[offset + 11];
        double deceptive4 = 0.0;
        if (ones_d4 == 4)      deceptive4 = 4.0;
        else if (ones_d4 == 3) deceptive4 = 0.0;
        else if (ones_d4 == 2) deceptive4 = 1.0;
        else if (ones_d4 == 1) deceptive4 = 2.0;
        else                   deceptive4 = 3.0; // ones == 0

        // 4. RoyalRoad1 Segment (8 bits)
        double royalroad = 8.0;
        for (size_t i = 12; i < 20; ++i) {
            if (x[offset + i] == 0) {
                royalroad = 0.0;
                break;
            }
        }

        return maxones + deceptive3 + deceptive4 + royalroad;
    }

public:
    // Constructor receives the number of 20-bit macro-blocks you want
    Mixed(size_t number_of_blocks = 10) : BinaryFitness(number_of_blocks * 20) {}

    double eval(binary & x) {
        double fx = 0.0;
        size_t total_blocks = D / 20;
        for (size_t i = 0; i < total_blocks; ++i) {
            fx += evaluate_macro_block(x, i);
        }
        return fx;
    }

    double eval_flip(binary & x, size_t index, double fx) {
        // Instant O(1) identification of the affected macro-block
        size_t block_index = index / 20;
        double old_score = evaluate_macro_block(x, block_index);

        x[index] ^= 1; // Apply virtual flip
        double new_score = evaluate_macro_block(x, block_index);
        x[index] ^= 1; // Revert virtual flip

        return fx - old_score + new_score;
    }

    double eval_multiflip(binary & x, const std::vector<size_t> & indices, double fx) {
        // Collect unique macro-block indices affected by the multi-mutation
        std::vector<size_t> affected_blocks;
        for (size_t idx : indices) {
            size_t b_idx = idx / 20;
            bool found = false;
            for (size_t existing : affected_blocks) {
                if (existing == b_idx) { found = true; break; }
            }
            if (!found) affected_blocks.push_back(b_idx);
        }

        double delta = 0.0;
        // Subtract old scores from the affected blocks only
        for (size_t b_idx : affected_blocks) {
            delta -= evaluate_macro_block(x, b_idx);
        }

        // Apply all virtual flips simultaneously
        for (size_t idx : indices) x[idx] ^= 1;

        // Add new scores from the mutated blocks
        for (size_t b_idx : affected_blocks) {
            delta += evaluate_macro_block(x, b_idx);
        }

        // Revert all flips to maintain chromosome integrity
        for (size_t idx : indices) x[idx] ^= 1;

        return fx + delta;
    }

    // Maximum score is 47.0 multiplied by the total number of macro-blocks
    bool isoptimum(double fx) {
        return fx == (double)((D / 20) * SCORE_PER_MACRO_BLOCK);
    }
};

//########### REAL ##############
class Sphere: public RealFitness{
  public:
    Sphere(): RealFitness(){}

    double eval(real & x){
      double fx = 0;
      for( double v : x ){
        fx += v*v;
      }
      return fx;
    }

    bool isoptimum( double fx ){ return std::abs(fx) <= 1.42109e-17; }
};

// ==========================================
// 1. RASTRIGIN FUNCTION
// ==========================================
class Rastrigin : public RealFitness {
  public:
    Rastrigin() : RealFitness() {}

    double eval(real & x) {
        double fx = 0.0;
        double a = 10.0;
        for (double v : x) {
            fx += (v * v) - a * std::cos(2.0 * M_PI * v);
        }
        return a * x.size() + fx;
    }

    bool isoptimum(double fx) { return std::abs(fx) <= 1.42109e-17; }
};

// ==========================================
// 2. SCHWEFEL FUNCTION
// ==========================================
class Schwefel : public RealFitness {
  public:
    Schwefel() : RealFitness() {}

    double eval(real & x) {
        double fx = 0.0;
        int d = static_cast<int>(x.size());
        for (double v : x) {
            fx += v * std::sin(std::sqrt(std::abs(v)));
        }
        return 418.9829 * d - fx;
    }

    bool isoptimum(double fx) { return std::abs(fx) <= 1.42109e-17;  }
};

// ==========================================
// 3. ROSENBROCK SADDLE FUNCTION
// ==========================================
class Rosenbrock : public RealFitness {
  public:
    Rosenbrock() : RealFitness() {}

    double eval(real & x) {
        double fx = 0.0;
        for (size_t i = 0; i < x.size() - 1; ++i) {
            double t1 = x[i+1] - (x[i] * x[i]);
            double t2 = 1.0 - x[i];
            fx += 100.0 * (t1 * t1) + (t2 * t2);
        }
        return fx;
    }

    bool isoptimum(double fx) { return fx == 0.0; }
};

// ==========================================
// 4. ACKLEY FUNCTION
// ==========================================
class Ackley : public RealFitness {
  public:
    Ackley() : RealFitness() {}

    double eval(real & x) {
        double sum_squares = 0.0;
        double sum_cosines = 0.0;
        double d = static_cast<double>(x.size());

        for (double v : x) {
            sum_squares += v * v;
            sum_cosines += std::cos(2.0 * M_PI * v);
        }

        double term1 = -20.0 * std::exp(-0.2 * std::sqrt(sum_squares / d));
        double term2 = -std::exp(sum_cosines / d);

        return term1 + term2 + 20.0 + std::exp(1.0);
    }

    bool isoptimum(double fx) {  return std::abs(fx) <= 1.42109e-17; }
};

// ==========================================
// 5. GRIEWANK FUNCTION
// ==========================================
class Griewank : public RealFitness {
  public:
    Griewank() : RealFitness() {}

    double eval(real & x) {
        double sum = 0.0;
        double product = 1.0;

        for (size_t i = 0; i < x.size(); ++i) {
            sum += (x[i] * x[i]);
            product *= std::cos(x[i] / std::sqrt(static_cast<double>(i + 1)));
        }

        return 1.0 + (sum / 4000.0) - product;
    }

    bool isoptimum(double fx) { return std::abs(fx) <= 1.42109e-17; }
};

#endif // UNOPTFITNESS