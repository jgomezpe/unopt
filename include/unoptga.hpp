#ifndef UNOPTGA_HPP
#define UNOPTGA_HPP

#include "unoptcore.hpp"
#include <utility>

//########################### OPERATORS ###########################
template <typename T>
class Mutation{
  public:
    virtual void apply(T & x) = 0;
};

template<typename T>
class Transposition: public Mutation<std::vector<T> >{
  public:
    void apply(std::vector<T> & x){
      size_t startIndex = RNG::index(x.size());
      size_t endIndex = RNG::index(x.size());
      if(endIndex < startIndex) std::swap(startIndex, endIndex);
      if (startIndex == endIndex) return;
      std::reverse(x.begin() + startIndex, x.begin() + endIndex);
    }
};

template <typename T>
class XOver{
  public:
    virtual void apply(T & x, T & y) = 0;
};

// ## Simple Point CrossOver ##
template <typename T>
class SPX: public XOver<std::vector<T> >{
  public:
    void apply(std::vector<T> & x, std::vector<T> & y){
      size_t crossover_point = 1 + RNG::index(x.size()-2);
      T* x_start = x.data() + crossover_point;
      T* x_end   = x.data() + x.size();
      T* y_start = y.data() + crossover_point;

      std::swap_ranges(x_start, x_end, y_start);
    }
};

//########################### Genetic Algorithm ###########################
template <typename T>
class GA: public PopSGOAL<T>{
  public:
    GA( Fitness<T> * _f, StopCriteria & _stop, Compare & _compare,
        Select & _select, double _xover_rate,
        Mutation<T> & _mutation, XOver<T> & _xover ):
        PopSGOAL<T>(_f, _stop, _compare), select(_select),
        xover_rate(_xover_rate), mutation(_mutation), xover(_xover), idxs(2) {}

  protected:
    Select & select;
    Mutation<T> & mutation;
    double xover_rate;
    XOver<T> & xover;
    std::vector<size_t> idxs;
};

// ** Generational Genetic Algorithm **
template <typename T>
class GGA: public GA<T>{
  public:
    GGA( Fitness<T> * _f, StopCriteria & _stop, Compare & _compare,
         Select & _select, double _xover_rate,
         Mutation<T> & _mutation, XOver<T> & _xover ):
         GA<T>(_f, _stop, _compare, _select, _xover_rate, _mutation, _xover) {}

    double next(double fx){
      size_t n = this->P.size();
      if(Q.size() != n) Q.resize(n);
      for(size_t i=0; i<n; i+=2){
        this->select.multipick(this->fP, this->idxs);
        Q[i] = this->P[this->idxs[0]];
        Q[i+1] = this->P[this->idxs[1]];
        if(RNG::bit(this->xover_rate)){
          this->xover.apply(Q[i], Q[i+1]);
          this->mutation.apply(Q[i]);
          this->mutation.apply(Q[i+1]);
        }
      }
      this->P.swap(Q);
      fx = this->evalP();
      return fx;
    }
  protected:
    std::vector<T> Q;
};

// ** Steady State Genetic Algorithm **
template <typename T>
class SSGA: public GA<T>{
  public:
    SSGA( Fitness<T> * _f, StopCriteria & _stop, Compare & _compare,
          Select & _select, double _xover_rate,
          Mutation<T> & _mutation, XOver<T> & _xover  ):
          GA<T>(_f, _stop, _compare, _select, _xover_rate, _mutation, _xover){}

    double next(double fx){
      this->select.multipick(this->fP, this->idxs);
      size_t idx1 = this->idxs[0];
      size_t idx2 = this->idxs[1];
      if(this->compare.worst(this->fP[idx1], this->fP[idx2])) std::swap(idx1, idx2);
      if(RNG::bit(this->xover_rate)){
        T a = this->P[idx1];
        T b = this->P[idx2];
        this->xover.apply(a, b);
        this->mutation.apply(a);
        this->mutation.apply(b);
        double fa = this->f->eval(a);
        double fb = this->f->eval(b);
        if(this->compare.worst(fa, fb)){
          std::swap(a, b);
          std::swap(fa, fb);
        }

        if(this->compare.worst(fa, this->fP[idx1])){
          // P[idx1] is worst than the two new individuals and worst than P[idx],
          // so it survives, we need to check the second one, the only candidates
          // are P[idx2] and a
          if(this->compare.worst(this->fP[idx2], fa)){
            this->P[idx2] = a;
            this->fP[idx2] = fa;
          }
        }else{
          // The new pair of individuals are worst so replace previous individuals with new ones
          this->P[idx1] = a;
          this->fP[idx1] = fa;
          this->P[idx2] = b;
          this->fP[idx2] = fb;
          if(this->compare.worst(fx, fa)){
            this->bestIdx = idx1;
            fx = fa;
          };
        };
      }
      return fx;
    }
};

//################ BINARY OPERATORS ###################
class Flip1Mutation: public Mutation<binary>{
  public:
    void apply(binary & x){
      x[RNG::index(x.size())] ^= 1;
    }
};

class FlipPoissonMutation: public Mutation<binary>{
  public:
  void apply(binary & x){
    std::vector<size_t> indices;
    RNG::poisson_idxs(x.size(), indices);
    for (size_t idx : indices) x[idx] ^= 1;
  }
};

//################ REAL OPERATORS ###################
class RealMutation: public Mutation<real>{
  public:
    RealMutation(LinearScale _scale): scale(_scale){}
    double repare(double v, size_t index){
      if(v < scale.low(index) ) return scale.low(index);
      if(v > scale.high(index) ) return scale.high(index);
      return v;
    }
  protected:
    LinearScale scale;
};

class GaussianMutation: public RealMutation{
  public:
    GaussianMutation(LinearScale _scale, double _sigma=0.1): RealMutation(_scale),
        sigma(_sigma){}

    void apply(real & x){
      size_t index = RNG::index(x.size());
      x[index] = repare(x[index] + RNG::normal(0.0, sigma*this->scale.width(index)), index);
    }
  protected:
    double sigma;
};

class CauchyMutation : public RealMutation {
  public:
    CauchyMutation(LinearScale _scale, double _gamma = 0.1) : RealMutation(_scale),
        gamma(_gamma) {}

    void apply(real & x) override {
        size_t index = RNG::index(x.size());

        double scale_width = gamma * this->scale.width(index);

        x[index] = repare(x[index] + RNG::cauchy(0.0, scale_width), index);
    }

  protected:
    double gamma;
};


#endif // UNOPTGA_HPP