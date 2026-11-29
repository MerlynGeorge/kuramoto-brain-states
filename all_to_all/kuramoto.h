/*----------------------------------------------------------------------
kuramoto.h is an include file for the Kuramoto-model program, kuramoto.c.
----------------------------------------------------------------------*/
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>

/* Constants------------------------------------------------------------

NMAX = Maximum # of oscillators
PI = 3.14159...
D2P31M, DMUL = Constants of the random-number generator (the same
               generator as in the course MD codes)
----------------------------------------------------------------------*/
#define NMAX 1000000
#define PI 3.141592653589793
#define D2P31M 2147483647.0
#define DMUL 16807.0

/* Input data (read from kuramoto.in, one value per line, in this order)--

N = # of oscillators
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

/* Variables------------------------------------------------------------

theta[i] = Phase of oscillator i (radians)
omega[i] = Natural frequency of oscillator i
stepCount = Current time step
rsum, rsq, nsum = Running sums of r & r^2, & the number of samples of the
             order parameter r taken during the second half of the run,
             used to report the time-averaged r & its standard
             deviation in time (a measure of how much r fluctuates)
----------------------------------------------------------------------*/
double theta[NMAX];
double omega[NMAX];
int stepCount;
double rsum = 0.0;
double rsq = 0.0;
int nsum = 0;

/* Optional snapshot file (opened only if a file name is given on the
   command line): each line holds the time followed by all N phases, so
   that a plotting script can animate the oscillators afterwards. */
FILE *fsnap = NULL;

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

void init_params();
void init_conf();
void order_parameter(double *r, double *psi);
void check_conf();
void single_step();
void eval_props();
void write_snapshot(double t);
/*--------------------------------------------------------------------*/
