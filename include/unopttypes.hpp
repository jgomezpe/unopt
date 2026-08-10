/**
 * @file unopttypes.hpp
 * @brief Basic types and binary encoding interfaces used by UNOpt.
 *
 * Provides the common binary representations and interfaces used to
 * manipulate optimization candidates through binary loci. The
 * BinaryEncode32 implementation stores binary variables compactly in
 * 32-bit words while exposing individual bits through the same interface.
 */
#ifndef UNOPTTYPES_HPP
#define UNOPTTYPES_HPP

#include <cstdint>
#include <cmath>
#include <vector>
#include <set>



/// @brief Binary representation of a candidate solution.
using binary = std::vector<uint8_t>;

/// @brief Real-valued representation of a candidate solution.
using real = std::vector<double>;

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/**
 * @brief Interface for optimization candidates with a binary encoding.
 *
 * BinaryEncode separates operations on the high-level candidate type T
 * from operations on its binary representation. Derived classes define
 * how the candidate is encoded and decoded and how individual binary
 * loci are accessed.
 *
 * @tparam T High-level representation of the optimization candidate.
 */
template <typename T>
class BinaryEncode {
public:

  BinaryEncode() {}

  /**
   * @brief Returns the current high-level candidate.
   * @return Pointer to the candidate represented by this object.
   */
  T * value(){ return x; }

  /**
   * @brief Sets the high-level candidate and encodes it.
   * @param _x Candidate to be stored.
   */
  virtual void set(T * _x){
    x = _x;
    encode();
  }

  /**
   * @brief Encodes the high-level candidate into its binary representation.
   */
  virtual void encode() = 0;

  /**
   * @brief Decodes the binary representation into the high-level candidate.
   */
  virtual void decode() = 0;

  /**
   * @brief Returns the number of binary loci.
   * @return Number of available binary positions.
   */
  virtual size_t size() = 0;

  /**
   * @brief Returns the value of a binary locus.
   * @param index Binary locus index.
   * @return Value of the selected bit.
   */
  virtual uint8_t getbit(size_t index) = 0;

  /**
   * @brief Sets the value of a binary locus.
   * @param index Binary locus index.
   * @param value New bit value.
   */
  virtual void setbit(size_t index, uint8_t value) = 0;

  /**
   * @brief Returns the complete binary representation.
   * @return Binary representation of the candidate.
   */
  virtual binary getbinary() = 0;

  /**
   * @brief Replaces the binary representation.
   * @param _x Binary representation to assign.
   */
  virtual void setbinary(binary & _x) = 0;

  /**
   * @brief Flips a single binary locus.
   * @param index Binary locus index.
   */
  virtual void flip(size_t index) = 0;

  /**
   * @brief Flips multiple binary loci.
   * @param indices Indices of the loci to flip.
   */
  virtual void multiflip(const std::vector<size_t> & indices) = 0;

protected:
  T * x;
};

/**
 * @brief Binary encoding for candidates directly represented as bits.
 *
 * The candidate itself stores one binary value per locus. This class
 * provides the basic binary operations directly on the underlying
 * vector.
 */
class Binary : public BinaryEncode<binary> {
public:

  Binary(): BinaryEncode<binary>() {}

  /**
   * @brief Decodes the binary representation.
   *
   * For a binary candidate, decoding is representation-specific and
   * therefore remains abstract.
   */
  virtual void decode() = 0;

  virtual size_t size(){ return x->size(); }

  virtual uint8_t getbit(size_t index){ return (*x)[index]; }

  virtual void setbit(size_t index, uint8_t value){
    (*x)[index] = value;
  }

  virtual binary getbinary(){ return *x; }

  virtual void setbinary(binary & _x){
    (*x) = _x;
  }

  virtual void flip(size_t index){
    (*x)[index] ^= 1;
  }

  virtual void multiflip(const std::vector<size_t> & indices){
    for(size_t idx : indices) (*x)[idx] ^= 1;
  }
};

/**
 * @brief Compact binary encoding using 32-bit storage words.
 *
 * BinaryEncode32 stores binary loci packed into 32-bit unsigned integers,
 * while exposing the same bit-level interface as BinaryEncode.
 *
 * This representation reduces storage requirements and allows individual
 * loci to be modified without expanding the complete binary chromosome.
 *
 * @tparam T High-level representation of the optimization candidate.
 */
template <typename T>
class BinaryEncode32 : public BinaryEncode<T> {
public:

  BinaryEncode32(): BinaryEncode<T>() {}

  /**
   * @brief Returns the number of represented binary loci.
   * @return Number of binary loci.
   */
  virtual size_t size(){
    return bits.size() * BITS;
  }

  /**
   * @brief Returns the value of a binary locus.
   * @param index Binary locus index.
   * @return Value of the selected bit.
   */
  virtual uint8_t getbit(size_t index){
    size_t bit = index%BITS;
    index /= BITS;
    return (uint8_t)((bits[index] >> bit) & 1U);
  }

  /**
   * @brief Sets a binary locus and updates its decoded representation.
   * @param index Binary locus index.
   * @param value New bit value.
   */
  virtual void setbit(size_t index, uint8_t value){
    size_t bit = index%BITS;
    index /= BITS;
    bits[index] = (bits[index] & ~(1U << bit)) |
                  ((uint32_t)value << bit);
    decodeuint(index);
  }

  /**
   * @brief Returns the unpacked binary representation.
   * @return Binary vector containing the represented loci.
   */
  binary getbinary(){
    binary ll(size());
    for(size_t i=0; i<ll.size(); i++){
      ll[i] = getbit(i);
    }
    return ll;
  }

  /**
   * @brief Sets the binary representation from an unpacked vector.
   * @param _x Binary vector to encode.
   */
  virtual void setbinary(binary & _x){
    size_t k;
    size_t j;
    size_t D = (_x.size()+BITS-1)/BITS;
    bits = std::vector<uint32_t>(D,0);

    for(size_t i=0; i<_x.size(); i++){
      k = i/BITS;
      j = i%BITS;
      bits[k] |= ((uint32_t)_x[i] << j);
    }

    this->decode();
  }

  /**
   * @brief Flips a single binary locus.
   *
   * Only the affected 32-bit storage word is decoded.
   *
   * @param index Binary locus index.
   */
  virtual void flip(size_t index){
    size_t bit = index%BITS;
    index = index/BITS;
    bits[index] ^= (1U << bit);
    decodeuint(index);
  }

  /**
   * @brief Flips multiple binary loci.
   *
   * The affected storage words are decoded after all requested flips
   * have been applied.
   *
   * @param indices Indices of the loci to flip.
   */
  virtual void multiflip(const std::vector<size_t> & indices){
    size_t bit, index;

    for(size_t p : indices){
      bit = p%BITS;
      index = p/BITS;
      bits[index] ^= (1U << bit);
    }

    decodeuints(indices);
  }

  /**
   * @brief Decodes a modified 32-bit storage word.
   * @param index Index of the modified storage word.
   */
  virtual void decodeuint(size_t index) = 0;

  /**
   * @brief Decodes all storage words affected by a multi-flip.
   *
   * Repeated indices belonging to the same storage word are decoded only
   * once.
   *
   * @param indices Binary loci modified by the operation.
   */
  virtual void decodeuints(const std::vector<size_t> & indices){
    std::set<size_t> idxs;
    size_t index;

    for(size_t p : indices){
      index = p/BITS;
      if (auto [it, added] = idxs.insert(index); added) {
        decodeuint(index);
      }
    }
  }

protected:
  static constexpr size_t BITS = 32;
  std::vector<uint32_t> bits;
};

#endif // UNOPTTYPES_HPP
#endif // UNOPTTYPES_HPP