#ifndef UNOPTUTIL_HPP
#define UNOPTUTIL_HPP

#include <algorithm>
#include <sstream>

#include "unoptrandom.hpp"

// ################## BINARY UTILITY FUNCTIONS #################
void multiflip(binary & x, const std::vector<size_t> & indices){
  for (size_t idx : indices) x[idx] ^= 1;
}

std::string to_str(binary & x){
    std::stringstream ss;
    for (uint8_t b : x) ss << (int)b;
    return ss.str();
}

// ################## REAL UTILITY FUNCTIONS #################
std::string to_str(real & x) {
  std::stringstream ss;
  ss << '[';
  std::string c = "";
  for (double v : x) {
      ss << c << v;
      c = ",";
  }
  ss << "]";
  return ss.str();
}

void normalize(real & data){
  if (data.empty()) return;
  double s = 0.0;
  for (size_t i = 0; i < data.size(); ++i) s += data[i];
  if (s <= 0.0) return;

  double inv_max = 1.0 / s;

  for (size_t i = 0; i < data.size(); ++i) data[i] *= inv_max;
}

void stats( real & data, double & avg, double & std ){
  size_t n = data.size();
  double sum = 0.0;
  for(double value : data){ sum += value; }
  std::accumulate(data.begin(), data.end(), 0.0);
  avg = sum / (double)n;
  double squares_dif_sum = 0.0;
  for (double value : data) {
    double dif = value - avg;
    squares_dif_sum += dif * dif;
  }

  double var = squares_dif_sum / (n - 1);
  std = std::sqrt(var);
}

class LinearScale{
  public:
    LinearScale(size_t _D, double _min, double _max): min(_D, _min), max(_D, _max), length(_D, _max){
        init();
    }

    LinearScale(size_t _D, real& _min, real& _max): min(_min), max(_max), length(_max){
      init();
    }

    void init(){ for(size_t i; i<min.size(); i++) length[i] -= min[i]; }

    double from01(size_t index, double x){ return min[index] + x*length[index]; }

    double to01(size_t index, double x){ return (x-min[index])/length[index]; }

    size_t getD(){ return min.size(); }

    double width(size_t index){ return length[index]; }
    double low(size_t index){ return min[index]; }
    double high(size_t index){ return max[index]; }

    real get(){
      size_t n = getD();
      real x = RNG::real01(n);
      for(size_t i=0; i<n; i++) x[i] = from01(i, x[i]);
      return x;
    }

    std::vector<real> getPop(size_t N){
      std::vector<real> P(N);
      for(size_t i=0; i<N; i++) P[i] = get();
      return P;
    }

  protected:
    real min;
    real max;
    real length;
};

//##################### REALVECTOR USING BINARY ENCODING #####################
class RealBE : public BinaryEncode32<real> {
  public:
    RealBE(LinearScale _scale) : BinaryEncode32<real>(), scale(_scale) {}

    virtual void decodeuint(size_t index) override {
      (*this->x)[index] = scale.from01(index, (double)(this->bits[index]) / (double)UINT32_MAX);
    }

    virtual void decode() override {
      for(size_t i = 0; i < x->size(); i++) {
        this->decodeuint(i);
      }
    }

    virtual void encode() override {
      bits.resize(x->size());
      for(size_t i = 0; i < x->size(); i++) {
        // Multiplicamos por el máximo de 32 bits y casteamos a uint32_t
        this->bits[i] = (uint32_t)(scale.to01(i, (*this->x)[i]) * (double)UINT32_MAX);
      }
    }

  protected:
    LinearScale scale;
};

#endif // UNOPTUTIL_HPP