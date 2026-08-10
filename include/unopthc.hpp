#ifndef UNOPTHC_HPP
#define UNOPTHC_HPP

#include "unoptcore.hpp"
#include <memory>
#include <type_traits>

//########################### MUTATION ###########################
template <typename T>
class HCMutation{
  public:
    HCMutation(){}
    virtual void init(T * _x){ x = _x; };
    virtual double propose(double fx) = 0;
    virtual void accept() = 0;
    virtual void set(T * _x){ x = _x; }
    virtual void setF(Fitness<T> * _f){ f = _f; }
    virtual double eval(){ return f->eval(*x); }
  protected:
    T * x;
    Fitness<T> * f;
};

//########################### Hill Climbing ###########################
template <typename T>
class HC: public SGOAL1<T>{
  public:
    HC( Fitness<T> * _f, StopCriteria & _stop, Compare & _compare, HCMutation<T> * _mutation ):
        SGOAL1<T>(_f, _stop, _compare), mutation(_mutation) {
      _mutation->setF(_f);
    }

    double init(T * x){
      SGOAL1<T>::init(x);
      mutation->init(x);
      return mutation->eval();
    }

    virtual double next(double fx){
      double fy = mutation->propose(fx);
      if(this->compare.worstequal(fx, fy)){
        mutation->accept();
        fx = fy;
      }
      return fx;
    }

   protected:
    HCMutation<T> * mutation;
};

template <typename T>
class ParallelHC: public PopSGOAL<T>{
  public:
    ParallelHC( Fitness<T> * _f, StopCriteria & _stop, Compare & _compare,
                HCMutation<T> * _mutation ):
        PopSGOAL<T>(_f, _stop, _compare), mutation(_mutation){
      _mutation->setF(_f);
    }

    double init( std::vector<T> & _P ){
      mutation->init(&(_P[0]));
      return PopSGOAL<T>::init(_P);
    }

    virtual void individual(size_t index){
      mutation->set(&(this->P[index]));
    }

    virtual double next(double fx){
      for(size_t i=0; i<this->P.size(); i++){
        this->individual(i);
        double fy = mutation->propose(this->fP[i]);
        if(this->compare.worstequal(this->fP[i], fy)){
          mutation->accept();
          this->fP[i] = fy;
          if(this->compare.worst(fx, fy)){
            fx = fy;
            this->bestIdx = i;
          }
        }
      }
      return fx;
    }

  protected:
    HCMutation<T> * mutation;
};

template <typename T>
class HCTransposition: public HCMutation<std::vector<T> >{
  public:
    HCTransposition(): HCMutation<std::vector<T> >(){}

    double propose(double fx){
      startIndex = RNG::index(this->x->size());
      endIndex = RNG::index(this->x->size());
      if(endIndex < startIndex) std::swap(startIndex, endIndex);
      if (startIndex == endIndex) return fx;
      std::reverse(this->x->begin() + startIndex, this->x->begin() + endIndex);
      fx = this->eval();
      std::reverse(this->x->begin() + startIndex, this->x->begin() + endIndex);
      return fx;
    }

    void accept(){ std::reverse(this->x->begin() + startIndex, this->x->begin() + endIndex); }

   protected:
     size_t startIndex;
     size_t endIndex;
};

// ####### Binary HC mutations #######
class BinaryHCMutation: public HCMutation<binary>{
  public:
    BinaryHCMutation(): HCMutation<binary>(){}

    virtual void setF(Fitness<binary> * _f){
      this->f = _f;
      bf = (BinaryFitness *)_f;
    }

    virtual void set(binary * _x){
      x = _x;
      bf->set(x->size());
    }

   protected:
     BinaryFitness * bf;
};

class Binary1FlipHCMutation: public BinaryHCMutation{
  public:
    Binary1FlipHCMutation(): BinaryHCMutation(){}

    double propose(double fx){
      index = RNG::index(x->size());
      return bf->eval_flip(*x, index, fx);
    }

    void accept(){ (*x)[index] ^= 1; }

  protected:
    size_t index;
};

class BinaryPoissonHCMutation : public BinaryHCMutation {
  public:
    BinaryPoissonHCMutation(): BinaryHCMutation(){}

    double propose(double fx) {
        RNG::poisson_idxs(x->size(), indices);
        return bf->eval_multiflip(*x, indices, fx);
    }

    void accept(){ multiflip(*x, indices); }

  protected:
    std::vector<size_t> indices;
};

// ####### Real HC mutations #######
class RealHCMutation: public HCMutation<real>{
  public:
    RealHCMutation(LinearScale & _scale): HCMutation<real>(),
        scale(_scale){}
    double repare(double v, size_t index){
      if(v < scale.low(index) ) return scale.low(index);
      if(v > scale.high(index) ) return scale.high(index);
      return v;
    }

  protected:
    LinearScale scale;
};

class GaussianHCMutation: public RealHCMutation{
  public:
    GaussianHCMutation(LinearScale & _scale, double _sigma=0.1): RealHCMutation(_scale),
      sigma(_sigma){}

    double propose(double fx){
      index = RNG::index(x->size());
      double v = (*x)[index];
      nv = repare(v + RNG::normal(0.0, sigma*this->scale.width(index)), index);
      (*x)[index] = nv;
      fx = f->eval(*x);
      (*x)[index] = v;
      return fx;
    }

    void accept(){
      (*x)[index] = nv;
    }

  protected:
    double sigma;
    double nv;
    size_t index;
};

class CauchyHCMutation : public RealHCMutation {
  public:
    CauchyHCMutation(LinearScale &  _scale, double _gamma = 0.1) : RealHCMutation(_scale),
      gamma(_gamma) {}

    double propose(double fx) {
      index = RNG::index(x->size());
      double v = (*x)[index];

      nv = repare(v + RNG::cauchy(0.0, gamma * this->scale.width(index)), index);

      (*x)[index] = nv;
      fx = f->eval(*x);

      (*x)[index] = v;
      return fx;
    }

    void accept() { (*x)[index] = nv; }

  protected:
    double gamma;
    double nv;
    size_t index;
};

// ################# BINARYENCODE ##################
template <typename T>
class BEHCMutation: public HCMutation<T>{
  public:
    BEHCMutation(BinaryEncode<T> * _rx):
        HCMutation<T>(), rx(_rx){}

    void init(T * _x){
      HCMutation<T>::init(_x);
      rx->set(_x);
    }

    void set(T * _x){
      HCMutation<T>::set(_x);
      rx->set(_x);
    }

  protected:
    BinaryEncode<T> * rx;
};

template <typename T>
class BE1FlipHCMutation: public BEHCMutation<T>{
  public:
    BE1FlipHCMutation(BinaryEncode<T> * _rx):
        BEHCMutation<T>(_rx){}

    double propose(double fx){
      index = RNG::index(this->rx->size());
      this->rx->flip(index);
      double v = this->eval();
      this->rx->flip(index);
      return v;
    }

    void accept(){ this->rx->flip(index); }

  protected:
    size_t index;
};

template <typename T>
class BEPoissonHCMutation : public BEHCMutation<T> {
  public:
    BEPoissonHCMutation(BinaryEncode<T> * _rx):
        BEHCMutation<T>(_rx){}

    double propose(double fx) {
        RNG::poisson_idxs(this->rx->size(), indices);
        this->rx->multiflip(indices);
        double v = this->eval();
        this->rx->multiflip(indices);
        return v;
    }

    void accept(){ this->rx->multiflip(indices); }

  protected:
    std::vector<size_t> indices;
};

#endif // UNOPTHC_HPP