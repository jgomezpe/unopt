#ifndef UNOPTCHAVELA_HPP
#define UNOPTCHAVELA_HPP

#include "unopthc.hpp"
#include "unoptga.hpp"
#include <iostream>

template <typename T>
class CHAVELA1Mutation: public HCMutation<T>{
  public:
    CHAVELA1Mutation(Compare & _compare, std::vector<HCMutation<T> *> & _mutations):
      HCMutation<T>(), mutations(_mutations),
      compare(_compare), localrates(_mutations.size()) {
        rates = &localrates;
    }

    void init(T * _x){
      RNG::fill01(localrates,localrates.size());
      normalize(localrates);
      this->set(_x);
    }

    double propose(double fx){
      index = RNG::weighted(*rates);
      double fy = mutations[index]->propose(fx);
      double delta = RNG::uniform();
      (*rates)[index] += (compare.worst(fx, fy)?delta*(1.0-(*rates)[index]):-delta*(*rates)[index]);
      normalize(*rates);
      return fy;
    }

    void setrates( real * _rates ){ rates = _rates; }

    void accept(){ mutations[index]->accept(); }

    T * get(){ return mutations[0]->get(); }

    void set(T * _x){
      HCMutation<T>::set(_x);
      for(size_t i=0; i<mutations.size(); i++){
        mutations[i]->set(_x);
      }
    }

    void setF(Fitness<T> * _f){
      HCMutation<T>::setF(_f);
      for(size_t i=0; i<mutations.size(); i++){
          mutations[i]->setF(_f);
      }
   }

   size_t nopers(){ return mutations.size(); }

  protected:
    std::vector<HCMutation<T> *> & mutations;
    real * rates;
    real localrates;
    size_t index;
    Compare & compare;
};

template <typename T>
class CHAVELA: public ParallelHC<T>{
  public:
    CHAVELA( Fitness<T> * _f, StopCriteria & _stop, Compare & _compare,
             CHAVELA1Mutation<T> * _mutation ):
       ParallelHC<T>( _f, _stop, _compare, _mutation ), cmut(_mutation){}

    double init( std::vector<T> & _P ){
      rates.resize(_P.size());
      for(size_t i=0; i<rates.size(); i++){
        rates[i] = RNG::real01(cmut->nopers());
        normalize(rates[i]);
      }
      return ParallelHC<T>::init(_P);
    }

    virtual void individual(size_t index){
      ParallelHC<T>::individual(index);
      cmut->setrates(&rates[index]);
    }

  protected:
    CHAVELA1Mutation<T> * cmut;
    std::vector<real> rates;
};

template <typename T>
class CHAVELAXOver: public HCMutation<T>{
  public:
    CHAVELAXOver(std::vector<T> & _P, XOver<T> & _xover):
        HCMutation<T>(), P(_P), xover(_xover){}

    double propose(double fx){
      child = P[RNG::index(P.size())];
      T child2 = *(this->x);
      xover.apply(child, child2);
      if(RNG::bit()) child = child2;
      return this->f->eval(child);
    }

    void accept(){ *(this->x) = child; }

  protected:
    XOver<T>& xover;
    std::vector<T> & P;
    T child;
};

#endif // UNOPTCHAVELA_HPP