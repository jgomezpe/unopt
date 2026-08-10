#ifndef UNOPTSTOP_HPP
#define UNOPTSTOP_HPP

#include <chrono>

#include "unoptfitness.hpp"
#include "unoptcompare.hpp"

//########################### STOP CRITERIA ###########################

class StopCriteria{
  public:
    StopCriteria(OptimumCheck * _f): f(_f){}
    virtual bool reached(double fx){ return f->isoptimum(fx); };
    virtual void start(){}
    virtual void set(OptimumCheck * _f){ f = _f; }
  protected:
    OptimumCheck * f;
};

class StopTime: public StopCriteria{
  public:
    StopTime(OptimumCheck * _f, long long _maxtime ): StopCriteria(_f), maxtime(_maxtime){}

    void start(){ start_time = std::chrono::high_resolution_clock::now(); }

    long long get_elapsed() const {
      return std::chrono::duration_cast<std::chrono::nanoseconds>(current_time - start_time).count();
    }

    bool reached(double fx){
      current_time = std::chrono::high_resolution_clock::now();
      return StopCriteria::reached(fx) || get_elapsed() >= maxtime;
    }

  protected:
    std::chrono::high_resolution_clock::time_point start_time;
    std::chrono::high_resolution_clock::time_point current_time;
    long long maxtime;
};

class StopNonImprove: public StopTime{
  public:
    StopNonImprove(OptimumCheck * _f, long long _maxtime, double _nonimprovepercentage, Compare & _compare ):
      StopTime(_f, _maxtime), compare(_compare){
      nonimprove = static_cast<long long>(_maxtime * _nonimprovepercentage / 100.0);
    }

    bool reached(double fx){
      bool flag = StopTime::reached(fx);
      if(fbestempty || compare.worst(fbest, fx)){
        fbestempty = false;
        fbest = fx;
        last_improve_time = current_time;
      }
      return flag ||  std::chrono::duration_cast<std::chrono::nanoseconds>(current_time-last_improve_time).count() >= nonimprove;
    }

    void start() override{
      StopTime::start();
      last_improve_time = std::chrono::high_resolution_clock::now();
      fbest = std::numeric_limits<double>::quiet_NaN();
      fbestempty = true;
    }

    long long get_best_elapsed() const {
      return std::chrono::duration_cast<std::chrono::nanoseconds>(last_improve_time - start_time).count();
    }
  protected:
    bool fbestempty = true;
    long long nonimprove;
    double fbest;
    Compare & compare;
    std::chrono::high_resolution_clock::time_point last_improve_time;
};

#endif // UNOPTSTOP_HPP