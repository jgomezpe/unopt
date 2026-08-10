#ifndef UNOPTGCHAVELA1_HPP
#define UNOPTGCHAVELA1_HPP

#include "unoptgabo.hpp"
#include "unoptchavela.hpp"

// ============================================================================
// GCHAVELA1
// ============================================================================
template <typename T>
class GCHAVELA1Base: public GABOBase<T> {
  public:
    GCHAVELA1Base( Fitness<T> * _f, StopCriteria & _stop, Compare & _compare,
                   CHAVELA1Mutation<T> * _mutation  ):
        GABOBase<T>(_f, _stop, _compare), mutation(_mutation){
          _mutation->setF(_f);
        }

    virtual double init(T * _x){
      double fx = GABOBase<T>::init(_x);
      double fy;
      bool flag = true;
      while(flag){
        fy = this->IOSA(fx);
        fy = this->COSA(fy);
        flag = this->compare.worst(fx,fy);
        if(flag) fx = fy;
      }
      mutation->init(_x);
      return fx;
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
    CHAVELA1Mutation<T> * mutation;
};

class GCHAVELA1 : public GCHAVELA1Base<binary>{
  public:
    GCHAVELA1( BinaryFitness * _f, StopCriteria & _stop, Compare & _compare,
          CHAVELA1Mutation<binary> * _mutation ):
        GCHAVELA1Base<binary>(_f, _stop, _compare, _mutation), bf(_f){}

    virtual size_t size(){ return x->size(); }
    virtual void set(binary * _x){ x = _x; }
    virtual void setbinary(binary & _x){ *x = _x; }
    virtual double eval_flip(size_t index, double fx){
      return bf->eval_flip(*x, index, fx);
    }

    void flip(size_t index){ (*x)[index] ^= 1; }

    virtual binary getbinary(){ return *x; }
    uint8_t get(size_t index){ return (*x)[index]; }
  protected:
    BinaryFitness * bf;
};

template <typename T>
class GCHAVELA1BE : public GCHAVELA1Base<T>{
  public:
    GCHAVELA1BE( Fitness<T> * _f, StopCriteria & _stop, Compare & _compare,
            CHAVELA1Mutation<T> * _mutation, BinaryEncode<T> * _rx ):
        GCHAVELA1Base<T>(_f, _stop, _compare, _mutation), rx(_rx){}

    virtual size_t size(){ return rx->size(); }

    virtual void set(T * _x){
      rx->set(_x);
      this->mutation->set(_x);
    }
    virtual void setbinary(binary & _x){ rx->setbinary(_x); }

    void flip(size_t index){ rx->flip(index); }

    virtual binary getbinary(){ return rx->getbinary(); }
    uint8_t get(size_t index){ return rx->getbit(index); }
  protected:
    BinaryEncode<T> * rx;
};

#endif // UNOPTGCHAVELA1_HPP