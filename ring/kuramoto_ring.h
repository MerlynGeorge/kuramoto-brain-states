/*----------------------------------------------------------------------
kuramoto_ring.h is an include file for kuramoto_ring.c, a parallel
(MPI) Kuramoto-model program with RING coupling: each oscillator is
coupled only to its KNeigh nearest neighbors on each side of a ring.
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
TAG_LEFT_HALO, TAG_RIGHT_HALO = Message tags (labels) of the two halo
               messages, so that they cannot be mistaken for each other
----------------------------------------------------------------------*/
#define NMAX 2000000000
#define PI 3.141592653589793
#define D2P31M 2147483647.0
#define DMUL 16807.0
#define TAG_LEFT_HALO 1
#define TAG_RIGHT_HALO 2

/* Input data (read from ring.in, one value per line, in this order)------

N = Total # of oscillators
Sigma = Standard deviation of the natural frequencies (Gaussian)
KRatio = Coupling strength K in units of Kc, the critical coupling of
         ALL-TO-ALL coupling (a reference scale only: the ring has its own,
         different threshold)
DeltaT = Size of a time step
StepLimit = # of time steps to be simulated
StepAvg = Reporting interval (print every StepAvg steps)
Seed = Seed of the random-number generator (integer, 0 < Seed < 2147483647)
KNeigh = # of neighbors on EACH side to which an oscillator is coupled;
         needs 1 <= KNeigh <= N/(# of ranks) & 2*KNeigh+1 <= N
Overlap = 1: compute the interior oscillators while the halo messages are
          in flight (computation-communication overlap); 0: wait for the
          messages first. Both give the same results.
----------------------------------------------------------------------*/
int N;
double Sigma;
double KRatio;
double DeltaT;
int StepLimit;
int StepAvg;
double Seed;
int KNeigh;
int Overlap;

/* Derived constants----------------------------------------------------

Kc = Sigma*sqrt(8/PI), the critical coupling of all-to-all coupling
K = Coupling strength, K = KRatio*Kc
----------------------------------------------------------------------*/
double Kc, K;

/* MPI variables--------------------------------------------------------

nprocs = # of MPI ranks
myid = My rank
left, right = Ranks of my left & right neighbors on the ring of ranks
nloc = # of oscillators owned by this rank
noff = Global index of the first oscillator owned by this rank
comt = Time spent in communication, in seconds (halo exchange, not
       counting the computation that overlaps it, & global sums)
----------------------------------------------------------------------*/
int nprocs, myid;
int left, right;
int nloc, noff;
double comt = 0.0;

/* Variables------------------------------------------------------------

theta[j] = Phase of local oscillator j (j = 0, ..., nloc-1), radians
omega[j] = Natural frequency of local oscillator j
ext[]    = Extended phase array of nloc + 2*KNeigh entries: the KNeigh
           phases received from the left neighbor rank, then the nloc
           local phases, then the KNeigh phases received from the right
           neighbor rank. Local oscillator j sits at ext[KNeigh+j], & its
           neighbors at distance d (-KNeigh <= d <= KNeigh) at
           ext[KNeigh+j+d].
dth[j]   = Rate of change of the phase of local oscillator j
stepCount = Current time step
rsum, rsq, nsum = Running sums of r & r^2, & the number of samples of the
             order parameter r taken during the second half of the run
----------------------------------------------------------------------*/
double *theta, *omega, *ext, *dth;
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
   calls (see kuramoto_mpi.h). The seed must be an integer. */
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
void rates(int j1, int j2);
void single_step();
void eval_props();
/*--------------------------------------------------------------------*/
