#ifndef UNOPTTYPES_HPP
#define UNOPTTYPES_HPP

#include <vector>
#include <cmath>
#include <set>
#include <cstdint>

#include <iostream> // Must be removed after testing

using binary = std::vector<uint8_t>;
using real = std::vector<double>;

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

//##################### T OBJECTS USING BINARY ENCODING #####################
template <typename T>
class BinaryEncode{
  public:
    BinaryEncode(){}

    // ** High level (at Type T) operations **
    T * value(){ return x; }

    virtual void set(T * _x){
      x = _x;
      encode();
    }

    virtual void encode() = 0;
    virtual void decode() = 0;

    // ** Operations from-to binary **
    virtual size_t size() = 0;

    virtual uint8_t getbit(size_t index) = 0;
    virtual void setbit(size_t index, uint8_t value) = 0;

    virtual binary getbinary() = 0;
    virtual void setbinary(binary & _x) = 0;

    // ** Fast flip **
    virtual void flip(size_t index)= 0 ;
    virtual void multiflip(const std::vector<size_t> & indices) = 0;

  protected:
    T * x;
};

class Binary: public BinaryEncode<binary>{
  public:
    Binary(): BinaryEncode<binary>(){}

    // ** High level (at Type T) operations **
    virtual void decode() = 0;

    // ** Operations from-to binary **
    virtual size_t size(){ return x->size(); }

    virtual uint8_t getbit(size_t index){ return (*x)[index]; }
    virtual void setbit(size_t index, uint8_t value){ (*x)[index] = value; }

    virtual binary getbinary(){ return *x; }
    virtual void setbinary(binary & _x){ (*x) = _x; }

    // ** Fast flip **
    virtual void flip(size_t index){ (*x)[index] ^= 1; }
    virtual void multiflip(const std::vector<size_t> & indices){
      for(size_t idx : indices) (*x)[idx] ^= 1;
    }
};

template <typename T>
class BinaryEncode32 : public BinaryEncode<T>{
  public:
    BinaryEncode32(): BinaryEncode<T>(){}

    virtual size_t size(){ return bits.size() * BITS; }

    virtual uint8_t getbit(size_t index){
      size_t bit = index%BITS;
      index /= BITS;
      return (uint8_t)((bits[index] >> bit) & 1U);
    }

    virtual void setbit(size_t index, uint8_t value){
      size_t bit = index%BITS;
      index /= BITS;
      bits[index] = (bits[index] & ~(1U << bit)) | ((uint32_t)value << bit);
      decodeuint(index);
    }

    binary getbinary(){
      binary ll(size());
      for(size_t i=0; i<ll.size(); i++){
        ll[i] = getbit(i);
      }
      return ll;
    }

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

    // ** Fast flip **
    virtual void flip(size_t index){
      size_t bit = index%BITS;
      index = index/BITS;
      bits[index] ^= (1U << bit);
      decodeuint(index);
    }

    virtual void multiflip(const std::vector<size_t> & indices){
      size_t bit, index;
      for(size_t p : indices){
        bit = p%BITS;
        index = p/BITS;
        bits[index] ^= (1U << bit);
      }
      decodeuints(indices);
    }

    virtual void decodeuint(size_t index) = 0;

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