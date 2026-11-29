/*----------------------------------------------------------------------
kuramoto_mpi.h is an include file for the parallel Kuramoto-model
program, kuramoto_mpi.c.
----------------------------------------------------------------------*/
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "mpi.h"

/* Constants------------------------------------------------------------

NMAX = Maximum total # of oscillators (all ranks together)
PI = 3.14159...
D2P31M, DMUL = Constants of the random-number generator (the same
               generator as in the course MD codes)
----------------------------------------------------------------------*/
#define NMAX 2000000000
#define PI 3.141592653589793
#define D2P31M 2147483647.0
#define DMUL 16807.0

/* Input data (read from kuramoto.in, one value per line, in this order)--

N = Total # of oscillators
Sigma = Standard deviation of the natural frequencies (Gaussian)
KRatio = Coupling strength in units of the critical coupling, K/K_c
DeltaT = Size of a time step
StepLimit = # of time steps to be simulated
StepAvg = Reporting interval (print every StepAvg steps)
Seed = Seed of the random-number generator (0 < Seed < 2147483647)
----------------------------------------------------------------------*/
int N;
double Sigma;
double KRatio;
double DeltaT;
int StepLimit;
int StepAvg;
double Seed;

/* Derived constants----------------------------------------------------

Kc = Critical coupling for a Gaussian frequency distribution,
     Kc = Sigma*sqrt(8/PI), approximately 1.596*Sigma
K = Coupling strength, K = KRatio*Kc
----------------------------------------------------------------------*/
double Kc, K;

/* MPI variables--------------------------------------------------------

nprocs = # of MPI ranks
myid = My rank
nloc = # of oscillators owned by this rank
noff = Global index of the first oscillator owned by this rank
comt = Time spent in global communication (MPI_Allreduce), in seconds
----------------------------------------------------------------------*/
int nprocs, myid;
int nloc, noff;
double comt = 0.0;

/* Variables------------------------------------------------------------

theta[j] = Phase of local oscillator j (j = 0, ..., nloc-1), radians
omega[j] = Natural frequency of local oscillator j
           (both arrays are allocated in init_params with nloc entries,
           so each rank stores only its own oscillators)
stepCount = Current time step
rsum, rsq, nsum = Running sums of r & r^2, & the number of samples of the
             order parameter r taken during the second half of the run,
             used to report the time-averaged r & its standard
             deviation in time (a measure of how much r fluctuates)
----------------------------------------------------------------------*/
double *theta, *omega;
int stepCount;
double rsum = 0.0;
double rsq = 0.0;
int nsum = 0;

/* Functions & function prototypes------------------------------------*/

double Dmod(double a, double b) {
  int n;
  n = (int) (a/b);
  return (a - b*n);
}
/* Uniform random number in (0,1); the seed is updated on each call */
double RandR(double *seed) {
  *seed = Dmod(*seed*DMUL,D2P31M);
  return (*seed/D2P31M);
}
/* Gaussian random number (mean 0, standard deviation 1), Box-Muller */
double RandGauss(double *seed) {
  double u1,u2;
  u1 = RandR(seed);
  u2 = RandR(seed);
  return sqrt(-2.0*log(u1))*cos(2.0*PI*u2);
}

/* Returns the seed after k more calls of RandR, without making the k
   calls. RandR is a Lehmer generator, seed -> (DMUL*seed) mod D2P31M, so
   the seed after k calls is (DMUL^k mod D2P31M)*seed mod D2P31M, & the
   power is computed in O(log k) steps by repeated squaring. The seed must
   be an integer (< 2^31), so that all products fit in 64-bit integers. */
double JumpSeed(double seed, long long k) {
  unsigned long long m = 2147483647ULL, a = 16807ULL, result = 1ULL;
  while (k > 0) {
    if (k & 1) result = (result*a) % m;
    a = (a*a) % m;
    k >>= 1;
  }
  return (double) ((result*(unsigned long long)seed) % m);
}

void fail(char *msg);
void init_params();
void init_conf();
void order_parameter(double *r, double *psi);
void check_conf();
void single_step();
void eval_props();
/*--------------------------------------------------------------------*/
