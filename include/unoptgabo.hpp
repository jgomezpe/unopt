#ifndef UNOPTGABO_HPP
#define UNOPTGABO_HPP

#include "unopthc.hpp"

// ============================================================================
// GABO: GENE ANALYSIS BASE OPTIMIZATION
// ============================================================================
template <typename T>
class GABOBase: public SGOAL1<T> {
  public:
    GABOBase( Fitness<T> * _f, StopCriteria & _stop, Compare & _compare ):
        SGOAL1<T>(_f, _stop, _compare){}

    virtual size_t size() = 0;
    virtual void set(T * x) = 0;
    virtual void setbinary(binary & x) = 0;
    virtual binary getbinary() = 0;
    virtual void flip(size_t index) = 0;
    virtual uint8_t get(size_t index) = 0;

    virtual double eval_flip(size_t index, double fx){
      flip(index);
      fx = this->f->eval(*this->best());
      flip(index);
      return fx;
    }

    double ICSplit(double fx){
      double fy;
      RNG::shuffle(P.begin(), P.end());
      for(size_t k : P){
        uint8_t bit = get(k);
        fy = eval_flip(k, fx);
        C[k] = abs(fy-fx);
        if (C[k] != 0.0) coding.push_back(k); else intron.push_back(k);
        if(this->compare.worst(fx, fy)){
          Cbit[k] = bit ^ 1;
          flip(k);
          fx = fy;
        }else Cbit[k] = bit;
      }
      return fx;
    }

    binary codingcomplement(){
      size_t D = size();
      binary complement = getbinary();
      for(size_t k : coding){
        complement[k] ^= 1;
      }
      return complement;
    }

    double COSA(double fx){
      double fy;
      RNG::shuffle(coding.begin(), coding.end());
      for(size_t k : coding){
        uint8_t bit = get(k);
        fy = eval_flip(k, fx);
        double ck = abs(fy-fx);
        if(this->compare.worst(fx, fy)){
          flip(k);
          fx = fy;
        }
        if(ck > C[k]){
          C[k] = ck;
          Cbit[k] = get(k);
        }
      }
      return fx;
    }

    double IOSA(double fx){
      if(intron.size()==0) return fx;
      double fy;
      RNG::shuffle(intron.begin(), intron.end());
      size_t k;
      size_t i = 0;
      while(i<intron.size()){
        k = intron[i];
        uint8_t bit = get(k);
        fy = this->eval_flip(k, fx);
        if(!this->compare.equal(fx,fy)){
          C[k] = std::abs(fy-fx);
          intron.erase(intron.begin() + i);
          coding.push_back(k);
          if(this->compare.worst(fx, fy)){
            flip(k);
            fx = fy;
          }

        }else{
          flip(k);
          i++;
        }
      }
      return fx;
    }

    double init(T * _x){
      SGOAL1<T>::init(_x);
      set(_x);
      size_t D = size();
      P.resize(D);
      Cbit = binary(D);
      for(size_t i=0; i<D; i++){
        P[i] = i;
        Cbit[i] = get(i);
      }
      C.assign(D, 0.0);
      coding.clear();
      intron.clear();

      double fx = this->f->eval(*(_x));
      fx = ICSplit(fx);
      if(this->f->isoptimum(fx)) return fx;
      // complement
      binary current = getbinary();
      complement = codingcomplement();
      setbinary(complement);
      double fc = COSA(this->f->eval(*(this->best())));
      if(this->compare.worst(fc,fx)){
        setbinary(current);
      }else{
        fx = fc;
      }

      current = getbinary();
      setbinary(Cbit);
      double fb = this->f->eval(*(this->best()));
      if(this->compare.worst(fx, fb)){
        fx = fb;
      }else{ setbinary(current); }

      this->f->eval(*this->best());

      return fx;
    }

    double next(double fx){
      fx = IOSA(fx);
      fx = COSA(fx);
      return fx;
    }
  protected:
    std::vector<double> C;
    std::vector<bool> C_has_value;
    std::vector<size_t> coding;
    std::vector<size_t> intron;
    std::vector<size_t> P;
    binary Cbit;
    binary complement;
};

class GABO : public GABOBase<binary>{
  public:
    GABO( BinaryFitness * _f, StopCriteria & _stop, Compare & _compare ):
        GABOBase<binary>(_f, _stop, _compare), bf(_f){}

    virtual size_t size(){ return x->size(); }
    virtual binary * best(){ return x; }
    virtual void set(binary * _x){ x = _x; }
    virtual void setbinary(binary & _x){ *x = _x; }
    virtual double eval_flip(size_t index, double fx){
      return bf->eval_flip(*x, index, fx);
    }

    void flip(size_t index){ (*x)[index] ^= 1; }

    virtual binary getbinary(){ return *x; }
    uint8_t get(size_t index){ return (*x)[index]; }
  protected:
    binary * x;
    BinaryFitness * bf;
};

class IOSAMutation: public BinaryHCMutation{
  public:
    IOSAMutation(): BinaryHCMutation(){}
    void setgabo( GABOBase<binary> * _gabo ){ gabo = _gabo; }
    double propose(double fx) { return gabo->IOSA(fx); }

    void accept(){}

  protected:
    GABOBase<binary> * gabo;
};

template <typename T>
class GABOBE: public GABOBase<T>{
  public:
    GABOBE( Fitness<T> * _f, StopCriteria & _stop, Compare & _compare,
            BinaryEncode<T> * _rx ):
        GABOBase<T>(_f, _stop, _compare), rx(_rx){}

    virtual size_t size(){ return rx->size(); }

    virtual void set(T * _x){
      this->x = _x;
      rx->set(_x);
    }
    virtual void setbinary(binary & _x){ rx->setbinary(_x); }

    void flip(size_t index){ rx->flip(index); }

    virtual binary getbinary(){ return rx->getbinary(); }
    uint8_t get(size_t index){ return rx->getbit(index); }
  protected:
    BinaryEncode<T> * rx;
};

#endif // UNOPTGABO_HPP