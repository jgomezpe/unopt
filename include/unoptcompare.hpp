#ifndef UNOPTCOMPARE_HPP
#define UNOPTCOMPARE_HPP
#include "unoptrandom.hpp"

//########################### COMPARE ###########################
class Compare{
  public:
    virtual ~Compare() = default;
    virtual bool worst(double fx, double fy) = 0;
    virtual bool equal(double fx, double fy){ return fx==fy; }
    virtual bool worstequal(double fx, double fy){
      return worst(fx, fy) || fx==fy;
    }

    size_t best(real & fP){
      size_t idx = 0;
      for(size_t i=1; i<fP.size(); i++){
        if(worst(fP[idx], fP[i])) idx = i;
      }
      return idx;
    }
};

class MinCompare: public Compare{
  public:
    MinCompare(){}
    bool worst(double fx, double fy){ return fy<fx; }
};

class MaxCompare: public Compare{
  public:
    MaxCompare(){}
    bool worst(double fx, double fy){ return fy>fx; }
};

// ############### Selection Mechanism ################
class Select{
  public:
    Select(Compare & _compare): compare(_compare){}

    virtual size_t pick(real & fP) = 0;

    std::vector<size_t> multipick(real & fP, size_t n){
      std::vector<size_t> idxs(n);
      multipick(fP, idxs);
      return idxs;
    }

    void multipick(real & fP, std::vector<size_t> & idxs){
      for(size_t i=0; i<idxs.size(); i++) idxs[i] = pick(fP);
    }

  protected:
    Compare & compare;
};

class Uniform: public Select{
  public:
    Uniform(Compare & _compare): Select(_compare){}

    size_t pick(real & fP){ return RNG::index(fP.size()); }
};

class Tournament: public Select{
  public:
    Tournament(Compare & _compare, size_t _k = 4): Select(_compare), raw(_compare), k(_k){}

    size_t pick(real & fP){
      std::vector<size_t> idxs = raw.multipick(fP, k);
      size_t idx = 0;
      for(size_t i=1; i<k; i++){
        if(compare.worst(fP[idxs[idx]], fP[idxs[i]])) idx=i;
      }
      return idxs[idx];
    }

  protected:
    Uniform raw;
    size_t k;
};

#endif // UNOPTCOMPARE_HPP