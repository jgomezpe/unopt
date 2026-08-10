#ifndef UNOPTCORE_HPP
#define UNOPTCORE_HPP

#include "unoptstop.hpp"

//########################### SGOAL ###########################
template <typename T>
class SGOAL{
  public:
    SGOAL<T>( Fitness<T> * _f, StopCriteria & _stop, Compare & _compare): f(_f),
           stop(_stop), compare(_compare) {
      stop.set(_f);
    }

    virtual double run( double fx ){
      while(!stop.reached(fx)) fx =  next(fx);
      return fx;
    }

    virtual double next(double fx) = 0;
    virtual T * best() = 0;
  protected:
    Compare & compare;
    StopCriteria & stop;
    Fitness<T> * f;
};

template <typename T>
class SGOAL1: public SGOAL<T>{
  public:
    SGOAL1<T>( Fitness<T> * _f, StopCriteria & _stop, Compare & _compare):
        SGOAL<T>(_f, _stop, _compare) {}

    double init(T * _x){
      this->stop.start();
      x = _x;
      return this->f->eval(*x);
    }

    T * best(){ return x; }
  protected:
    T * x;
};

template <typename T>
class PopSGOAL: public SGOAL<T>{
  public:
    PopSGOAL( Fitness<T> * _f, StopCriteria & _stop, Compare & _compare):
        SGOAL<T>(_f, _stop, _compare){}

    double pick(){
      bestIdx = this->compare.best(fP);
      return fP[bestIdx];
    }

    double evalP(){
      fP = this->f->eval(P);
      return pick();
    }

    double init( std::vector<T> & _P ){
      this->stop.start();
      P = _P;
      return evalP();
    }

    T * best(){ return &P[bestIdx]; }

  protected:
    std::vector<T> P;
    real fP;
    size_t bestIdx;
};

#endif // UNOPTCORE_HPP