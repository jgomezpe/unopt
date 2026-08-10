#include "unoptgchavela1.hpp"
#include "unoptchavela.hpp"
#include "unoptga.hpp"
#include "unoptgabo.hpp"
#include <iostream>

RealFitness * real_problem(std::string function_name, double & min, double & max){
  RealFitness * f;
  if (function_name == "Rastrigin") {
    f = new Rastrigin();
    min = -5.12;
    max = 5.12;
  } else if (function_name == "Griewank") {
    f = new Griewank();
    min = -600.0;
    max = 600.0;
  } else if (function_name == "Schwefel") {
    f = new Schwefel();
    min = -500.0;
    max = 500.0;
  } else if (function_name == "Ackley") {
    f = new Ackley();
    min = -32.768;
    max = 32.768;
  } else if (function_name == "Rosenbrock") {
    f = new Rosenbrock();
    min = -2.048;
    max = 2.048;
  } else {
    f = new Sphere();
    min = -5.12;
    max = 5.12;
  }
  return f;
}

using REALSGOAL = real(*)(Compare &, RealFitness *, LinearScale &, StopNonImprove &, double &);

// ## Solving a real value problem using Hill Climbing with Gaussian mutation ##
real REAL_HCGauss(Compare & compare, RealFitness * f, LinearScale & scale, StopNonImprove & sc,
  double & fx){
  GaussianHCMutation mutation(scale);
  HC<real> hc(f, sc, compare, &mutation);

  real x = scale.get();
  fx = hc.init(&x);
  fx = hc.run(fx);
  x = *(hc.best());
  return  x;
}

real REAL_HCCauchy(Compare & compare, RealFitness * f, LinearScale & scale, StopNonImprove & sc,
  double & fx){
  CauchyHCMutation mutation(scale);
  HC<real> hc(f, sc, compare, &mutation);

  real x = scale.get();
  fx = hc.init(&x);
  fx = hc.run(fx);
  x = *(hc.best());
  return  x;
}

real REAL_SSGA(Compare & compare, RealFitness * f, LinearScale & scale, StopNonImprove & sc,
  double & fx){
  size_t N = 100; // Population Size
  std::vector<real> P(N);
  for(size_t i=0; i<N; i++) P[i] = scale.get();

  GaussianMutation mutation(scale);
  SPX<double> xover;
  Tournament select(compare, 4);

  SSGA<real> ga(f, sc, compare, select, 0.7, mutation, xover);

  fx = ga.init(P);
  fx = ga.run(fx);

  real x = *(ga.best());
  return x;
}

real REAL_GGA(Compare & compare, RealFitness * f, LinearScale & scale, StopNonImprove & sc,
  double & fx){
  size_t N = 100; // Population Size
  std::vector<real> P(N);
  for(size_t i=0; i<N; i++) P[i] = scale.get();

  GaussianMutation mutation(scale);
  SPX<double> xover;
  Tournament select(compare, 4);

  GGA<real> ga(f, sc, compare, select, 0.7, mutation, xover);

  fx = ga.init(P);
  fx = ga.run(fx);

  real x = *(ga.best());
  return x;
}

real REAL_CHAVELA(Compare & compare, RealFitness * f, LinearScale & scale, StopNonImprove & sc,
  double & fx){
  size_t N = 100; // Population Size
  std::vector<real> P(N);
  for(size_t i=0; i<N; i++) P[i] = scale.get();
  GaussianHCMutation mutation(scale);
  HCTransposition<double> transposition;
  SPX<double> spx;
  CHAVELAXOver<real> xover(P, spx);
  std::vector<HCMutation<real> *> mutations = {&mutation, &transposition, &xover};
  CHAVELA1Mutation<real> chav_mutation(compare, mutations);

  CHAVELA<real> sgoal(f, sc, compare, &chav_mutation);

  fx = sgoal.init(P);
  fx = sgoal.run(fx);

  real x = *(sgoal.best());
  return x;
}

real REAL_GABO(Compare & compare, RealFitness * f, LinearScale & scale, StopNonImprove & sc,
  double & fx){
  RealBE rbe(scale);

  GABOBE<real> sgoal(f, sc, compare, &rbe);

  real x = scale.get();
  fx = sgoal.init(&x);
  fx = sgoal.run(fx);

  x = *(sgoal.best());
  return x;
}

real REAL_GCHAVELA1(Compare & compare, RealFitness * f, LinearScale & scale, StopNonImprove & sc,
  double & fx){
  RealBE rbe(scale);
  GaussianHCMutation m1(scale);
  CauchyHCMutation m2(scale);
  std::vector<HCMutation<real> *> mutations = {&m1, &m2};
  CHAVELA1Mutation<real> chav_mutation(compare, mutations);

  GCHAVELA1BE<real> sgoal(f, sc, compare, &chav_mutation, &rbe);

  real x = scale.get();
  fx = sgoal.init(&x);
  fx = sgoal.run(fx);

  x = *(sgoal.best());
  return x;
}
// ## Solving a real value problem using Hill Climbing with binary encoding scheme
real REALBE_HC(Compare & compare, RealFitness * f, LinearScale & scale, StopNonImprove & sc,
  double & fx, uint8_t mutationtype){
  RealBE rbe(scale);
  BEHCMutation<real> * mutation;
  switch(mutationtype){
    case 1: mutation = new BEPoissonHCMutation<real>(&rbe); break;
    default:
      mutation = new BE1FlipHCMutation<real>(&rbe);
  };
  HC<real> hc(f, sc, compare, mutation);

  real x = scale.get();
  fx = hc.init(&x);
  fx = hc.run(fx);

  x = *(hc.best());
  delete mutation;
  return x;
}

// ## Solving a real value problem using Hill Climbing with binary encoding scheme
real REALBE_1FLIPHC(Compare & compare, RealFitness * f, LinearScale & scale, StopNonImprove & sc,
  double & fx){
  return REALBE_HC(compare, f, scale, sc, fx, 0);
}

// ## Solving a real value problem using Hill Climbing with binary encoding scheme
real REALBE_POISSONHC(Compare & compare, RealFitness * f, LinearScale & scale, StopNonImprove & sc,
  double & fx){
  return REALBE_HC(compare, f, scale, sc, fx, 1);
}

REALSGOAL getsgoal(std::string name){
  if(name=="GCHAVELA1") return REAL_GCHAVELA1;
  if(name=="GABO") return REAL_GABO;
  if(name=="CHAVELA") return REAL_CHAVELA;
  if(name=="HCCAUCHY") return REAL_HCCauchy;
  if(name=="HCGAUSS") return REAL_HCGauss;
  if(name=="SSGA") return REAL_SSGA;
  if(name=="GGA") return REAL_GGA;
  return REAL_GABO;
}

void experiment(std::string F, size_t D, std::string SGOAL, size_t R){
  double min, max;
  RealFitness * f = real_problem(F, min, max);
  LinearScale scale(D, min, max);
  bool minimize = true;
  Compare * compare = minimize? (Compare *)new MinCompare(): (Compare *)new MaxCompare();

  long long MAXTIME = (long long)(5000000000); // given in nano seconds (actually 5 seconds)

  StopNonImprove sc(f, MAXTIME, 100.0, *compare);

  REALSGOAL sgoal;
  std::cout << " " << F << " " << D << " " << SGOAL <<" ";
  real fx(R);
  real total_time(R);
  real best_time(R);
  for(size_t i=0; i<R; i++){
    sgoal = getsgoal(SGOAL);
    sgoal(*compare, f, scale, sc, fx[i]);
    total_time[i] = (double)(sc.get_elapsed())/1000000.0;
    best_time[i] = (double)(sc.get_best_elapsed())/1000000.0;
  }

  double avg, std;
  stats(fx, avg, std);
  std::cout << avg << ' ' << std << ' ';
  stats(best_time, avg, std);
  std::cout << avg << ' ' << std << ' ';
  stats(total_time, avg, std);
  std::cout << avg << ' ' << std << '\n';

  delete compare;
  delete f;
}

int main(int argc, char* argv[]) {
  std::vector<std::string> TECH = {"GCHAVELA1", "GABO", "CHAVELA", "HCGAUSS", "HCCAUCHY",
  "SSGA", "GGA"};
  std::vector<std::string> F = {"Sphere", "Schwefel", "Rastrigin", "Griewank", "Ackley",
           "Rosenbrock"};
  std::vector<size_t> D = {10}; //, 20};
  size_t R = 30;
  for(size_t d:D){
    for(std::string f:F){
      for(std::string T:TECH){
        experiment(f, d, T, R);
      }
    }
  }
  return 0;
}