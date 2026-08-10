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

BINSGOAL getsgoal(std::string name){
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

void experiment(std::string F, size_t D, std::string SGOAL, size_t R){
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
    sgoal = getsgoal(SGOAL);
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

int main(int argc, char* argv[]) {
  std::vector<std::string> TECH = {"GABO", "GCHAVELA1", "CHAVELA", "CHAVELA1", "1FLIPHC",
     "POISSONHC", "SSGA", "GGA"};
  std::vector<std::string> F = {"Mixed", "MaxOnes", "Deceptive3", "Deceptive4",
     "RoyalRoad1"};
  std::vector<size_t> D = {240}; //, 360};
  size_t R = 30;
  for(size_t d:D){
    for(std::string f:F){
      for(std::string T:TECH){
        std::cout << T << '\n';
        experiment(f, d, T, R);
      }
    }
  }
  return 0;
}