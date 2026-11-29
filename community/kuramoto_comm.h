/*----------------------------------------------------------------------
kuramoto_comm.h is an include file for kuramoto_comm.c, a parallel (MPI)
Kuramoto-model program with COMMUNITY structure: the oscillators are
divided into NComm equal communities that are strongly coupled inside &
weakly coupled to each other. The communities are loose stand-ins for
brain areas; the wiring between them is made up.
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

/* Input data (read from comm.in, one value per line, in this order)------

N = Total # of oscillators; must be a multiple of NComm
Sigma = Standard deviation of the natural frequencies (Gaussian)
KInRatio = Coupling strength INSIDE a community, K_in, in units of Kc, the
         critical coupling of all-to-all coupling (a reference scale)
KOutRatio = Coupling strength of one link BETWEEN communities, K_out, in
         units of Kc (0 = communities do not talk to each other)
DeltaT = Size of a time step
StepLimit = # of time steps to be simulated
StepAvg = Reporting interval (print every StepAvg steps)
Seed = Seed of the random-number generator (integer, 0 < Seed < 2147483647)
NComm = # of communities, arranged on a ring of communities; needs
         NComm >= 3, & the # of ranks must divide NComm (each rank owns
         NComm/(# of ranks) whole communities)
NLink = # of oscillators in each community that carry links to the two
         neighboring communities, 0 <= NLink <= N/NComm. Linked oscillator m
         (m = 0, ..., NLink-1) of community c is coupled to oscillator m of
         community c-1 & of community c+1.
InitMode = 0: all phases random; 1: the phases of community 0 start close
         together (a "seed" of synchrony), all others random
Overlap = 1: compute the communities that need no halo while the halo
         messages are in flight; 0: wait for the messages first. Both give
         the same results.
----------------------------------------------------------------------*/
int N;
double Sigma;
double KInRatio;
double KOutRatio;
double DeltaT;
int StepLimit;
int StepAvg;
double Seed;
int NComm;
int NLink;
int InitMode;
int Overlap;

/* Derived constants----------------------------------------------------

Kc = Sigma*sqrt(8/PI), the critical coupling of all-to-all coupling
KIn, KOut = Coupling strengths, KIn = KInRatio*Kc, KOut = KOutRatio*Kc
nc = # of oscillators per community, N/NComm
----------------------------------------------------------------------*/
double Kc, KIn, KOut;
int nc;

/* MPI variables--------------------------------------------------------

nprocs = # of MPI ranks
myid = My rank
left, right = Ranks of my left & right neighbors on the ring of ranks
cloc = # of communities owned by this rank (NComm/nprocs)
c0 = Index of the first community owned by this rank
nloc = # of oscillators owned by this rank (cloc*nc)
noff = Global index of the first oscillator owned by this rank
comt = Time spent in communication, in seconds (halo exchange &
       the gather of the reported values)
----------------------------------------------------------------------*/
int nprocs, myid;
int left, right;
int cloc, c0;
int nloc, noff;
double comt = 0.0;

/* Variables------------------------------------------------------------

theta[j] = Phase of local oscillator j (j = 0, ..., nloc-1), radians;
           local community cl owns j = cl*nc, ..., cl*nc + nc - 1
omega[j] = Natural frequency of local oscillator j
dth[j]   = Rate of change of the phase of local oscillator j
hl[m], hr[m] = Halo: the phases of the linked oscillators m = 0, ...,
           NLink-1 of the community just left of my first community & just
           right of my last community (they live on the neighbor ranks)
lc[], gc[] = Local & gathered sums of cos & sin of the phases of each
           community (used for reporting)
fcomm    = Optional output file (rank 0 only): one line per report with the
           time, r of every community, & mean phase psi of every community
stepCount = Current time step
rsum, rsq, rcsum, Rcsum, nsum = Running sums, over the reports taken during
           the second half of the run, of r, r^2, the mean of the community
           r's, the alignment R_comm of the community phases, & their number
----------------------------------------------------------------------*/
double *theta, *omega, *dth;
double *hl, *hr;
double *lc, *gc;
FILE *fcomm = NULL;
int stepCount;
double rsum = 0.0;
double rsq = 0.0;
double rcsum = 0.0;
double Rcsum = 0.0;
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
void rates(int cl);
void single_step();
void eval_props();
/*--------------------------------------------------------------------*/
