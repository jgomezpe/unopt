#include "unoptgchavela1.hpp"
#include "unoptchavela.hpp"
#include "unoptga.hpp"
#include "unoptgabo.hpp"
#include <iostream>

BinaryFitness * binary_problem(std::string function_name, size_t D){
  BinaryFitness * f;
  if (function_name == "Mixed") {
     f = new Mixed(D/20);
  } else if (function_name == "Deceptive3") {
    f = new Deceptive3(D/3);
  } else if (function_name == "Deceptive4") {
    f = new Deceptive4(D/4);
  } else if (function_name == "RoyalRoad1") {
    f = new RoyalRoad1(D/8);
  } else {
    f = new MaxOnes(D);
  }
  return f;
}

binary BINARY_SSGA(Compare & compare, BinaryFitness * f, size_t D, StopNonImprove & sc,
  double & fx){
  size_t N = 100; // Population Size
  std::vector<binary> P(N);
  for(size_t i=0; i<N; i++) P[i] = RNG::bits(D);

  Flip1Mutation mutation;
  SPX<uint8_t> xover;
  Tournament select(compare, 4);

  SSGA<binary> ga(f, sc, compare, select, 0.7, mutation, xover);

  fx = ga.init(P);
  fx = ga.run(fx);

  binary x = *(ga.best());
  return x;
}

binary BINARY_GGA(Compare & compare, BinaryFitness * f, size_t D, StopNonImprove & sc,
  double & fx){
  size_t N = 100; // Population Size
  std::vector<binary> P = RNG::binaryPop(N,D);

  Flip1Mutation mutation;
  SPX<uint8_t> xover;
  Tournament select(compare, 4);

  GGA<binary> ga(f, sc, compare, select, 0.7, mutation, xover);

  fx = ga.init(P);
  fx = ga.run(fx);

  binary x = *(ga.best());
  return x;
}

binary BINARY_CHAVELA(Compare & compare, BinaryFitness * f, size_t D, StopNonImprove & sc,
  double & fx){
  size_t N = 100; // Population Size
  std::vector<binary> P = RNG::binaryPop(N,D);
  BinaryPoissonHCMutation mutation;
  HCTransposition<uint8_t> transposition;
  SPX<uint8_t> spx;
  CHAVELAXOver<binary> xover(P, spx);
  std::vector<HCMutation<binary> *> mutations = {&mutation, &transposition, &xover};
  CHAVELA1Mutation<binary> chav_mutation(compare, mutations);

  CHAVELA<binary> sgoal(f, sc, compare, &chav_mutation);

  fx = sgoal.init(P);
  fx = sgoal.run(fx);

  binary x = *(sgoal.best());
  return x;
}

binary BINARY_CHAVELA1(Compare & compare, BinaryFitness * f, size_t D, StopNonImprove & sc,
  double & fx){

  Binary1FlipHCMutation m1;
  BinaryPoissonHCMutation m2;
  std::vector<HCMutation<binary> *> mutations = {&m1, &m2};
  CHAVELA1Mutation<binary> mutation(compare, mutations);
  HC<binary> sgoal(f, sc, compare, &mutation);

  binary x = RNG::bits(D);
  fx = sgoal.init(&x);
  fx = sgoal.run(fx);

  x = *(sgoal.best());
  return x;
}

// ## Solving a binary value problem using Hill Climbing
binary BINARY_HC(Compare & compare, BinaryFitness * f, size_t D, StopNonImprove & sc,
  double & fx, uint8_t mutationtype){
  HCMutation<binary> * mutation;
  switch(mutationtype){
    case 1: mutation = new BinaryPoissonHCMutation(); break;
    default:
      mutation = new Binary1FlipHCMutation();
  };
  HC<binary> hc(f, sc, compare, mutation);

  binary x = RNG::bits(D);
  fx = hc.init(&x);
  fx = hc.run(fx);

  x = *(hc.best());
  delete mutation;
  return x;
}

// ## Solving a real value problem using Hill Climbing with binary encoding scheme
binary BINARY_1FLIPHC(Compare & compare, BinaryFitness * f, size_t D, StopNonImprove & sc,
  double & fx){
  return BINARY_HC(compare, f, D, sc, fx, 0);
}

// ## Solving a real value problem using Hill Climbing with binary encoding scheme
binary BINARY_POISSONHC(Compare & compare, BinaryFitness * f, size_t D, StopNonImprove & sc,
  double & fx){
  return BINARY_HC(compare, f, D, sc, fx, 1);
}

binary BINARY_GABO(Compare & compare, BinaryFitness * f, size_t D, StopNonImprove & sc,
  double & fx){
  GABO sgoal(f, sc, compare);

  binary x = RNG::bits(D);

  fx = sgoal.init(&x);

  fx = sgoal.run(fx);

  x = *(sgoal.best());
  return x;
}

binary BINARY_GCHAVELA1(Compare & compare, BinaryFitness * f, size_t D, StopNonImprove & sc,
  double & fx){
  Binary1FlipHCMutation m1;
  BinaryPoissonHCMutation m2;
  IOSAMutation m3;
  std::vector<HCMutation<binary> *> mutations = {&m1, &m2, &m3};
  CHAVELA1Mutation<binary> mutation(compare, mutations);

  GCHAVELA1 sgoal(f, sc, compare, &mutation);
  m3.setgabo(&sgoal);
  binary x = RNG::bits(D);

  fx = sgoal.init(&x);
  fx = sgoal.run(fx);

//  x = *(sgoal.best());

  return x;
}

using BINSGOAL = binary(*)(Compare &, BinaryFitness *, size_t, StopNonImprove &, double &);

BINSGOAL get_binary_sgoal(std::string name){
  if(name=="GCHAVELA1") return BINARY_GCHAVELA1;
  if(name=="CHAVELA") return BINARY_CHAVELA;
  if(name=="CHAVELA1") return BINARY_CHAVELA1;
  if(name=="GABO") return BINARY_GABO;
  if(name=="1FLIPHC") return BINARY_1FLIPHC;
  if(name=="POISSONHC") return BINARY_POISSONHC;
  if(name=="SSGA") return BINARY_SSGA;
  if(name=="GGA") return BINARY_GGA;
  if(name=="SSGA") return BINARY_SSGA;
  return BINARY_GABO;
}

void binary_experiment(std::string F, size_t D, std::string SGOAL, size_t R){
  BinaryFitness * f = binary_problem(F, D);
  bool minimize = false;
  Compare * compare = minimize? (Compare *)new MinCompare(): (Compare *)new MaxCompare();

  long long MAXTIME = (long long)(5000000000); // given in nano seconds (actually 5 seconds)

  StopNonImprove sc(f, MAXTIME, 100.0, *compare);

  BINSGOAL sgoal;
  std::cout << " " << F << " " << D << " " << SGOAL <<" ";
  real fx(R);
  real total_time(R);
  real best_time(R);
  for(size_t i=0; i<R; i++){
    sgoal = get_binary_sgoal(SGOAL);
    sgoal(*compare, f, D, sc, fx[i]);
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

void binary_main() {
  std::vector<std::string> TECH = {"GCHAVELA1"}; //, "GABO", "CHAVELA", "CHAVELA1", "1FLIPHC", "POISSONHC", "SSGA", "GGA"};
  std::vector<std::string> F = {"Mixed", "MaxOnes", "Deceptive3", "Deceptive4",
     "RoyalRoad1"};
  std::vector<size_t> D = {120, 240, 360};
  size_t R = 30;
  for(size_t d:D){
    for(std::string f:F){
      for(std::string T:TECH){
        binary_experiment(f, d, T, R);
      }
    }
  }
}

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

REALSGOAL get_real_sgoal(std::string name){
  if(name=="GCHAVELA1") return REAL_GCHAVELA1;
  if(name=="GABO") return REAL_GABO;
  if(name=="CHAVELA") return REAL_CHAVELA;
  if(name=="HCCAUCHY") return REAL_HCCauchy;
  if(name=="HCGAUSS") return REAL_HCGauss;
  if(name=="SSGA") return REAL_SSGA;
  if(name=="GGA") return REAL_GGA;
  return REAL_GABO;
}

void real_experiment(std::string F, size_t D, std::string SGOAL, size_t R){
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
    sgoal = get_real_sgoal(SGOAL);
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

void real_main(){
  std::vector<std::string> TECH = {"GCHAVELA1", "GABO", "CHAVELA", "HCGAUSS", "HCCAUCHY", "SSGA", "GGA"};
  std::vector<std::string> F = {"Sphere", "Schwefel", "Rastrigin", "Griewank", "Ackley",
           "Rosenbrock"};
  std::vector<size_t> D = {10, 20, 50};
  size_t R = 30;
  for(size_t d:D){
    for(std::string f:F){
      for(std::string T:TECH){
        real_experiment(f, d, T, R);
      }
    }
  }
}

int main(int argc, char* argv[]) {
  binary_main();
  real_main();
  return 0;
}