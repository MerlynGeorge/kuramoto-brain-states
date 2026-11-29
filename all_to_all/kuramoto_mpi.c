/*----------------------------------------------------------------------
Program kuramoto_mpi.c simulates the Kuramoto model of N coupled phase
oscillators in parallel with the Message Passing Interface (MPI).

The oscillators are divided among the MPI ranks by oscillator index.
Because the equation of motion is written in the mean-field form,
  d(theta_i)/dt = omega_i + K*r*sin(psi - theta_i),
each oscillator needs only the global order parameter, r*exp(i*psi), which
is obtained with one MPI_Allreduce of two partial sums.

USAGE

%mpicc -O -o kuramoto_mpi kuramoto_mpi.c -lm
%mpirun -n 4 ./kuramoto_mpi     (reads kuramoto.in; see kuramoto_mpi.h)
----------------------------------------------------------------------*/
#include "kuramoto_mpi.h"

/*--------------------------------------------------------------------*/
int main(int argc, char **argv) {
/*--------------------------------------------------------------------*/
  double cpu, cpu1;
  double rmean, rstd;

  MPI_Init(&argc,&argv);                  /* Initialize the MPI environment */
  MPI_Comm_rank(MPI_COMM_WORLD,&myid);    /* My rank */
  MPI_Comm_size(MPI_COMM_WORLD,&nprocs);  /* # of ranks */

  init_params();
  init_conf();
  check_conf();

  if (myid == 0) printf("      time          r          psi\n");
  comt = 0.0;  /* Do not count the communication before the time loop */
  cpu1 = MPI_Wtime();
  for (stepCount=1; stepCount<=StepLimit; stepCount++) {
    single_step();
    if (stepCount%StepAvg == 0) eval_props();
  }
  cpu = MPI_Wtime() - cpu1;

  if (myid == 0) {
    if (nsum > 0) {
      rmean = rsum/nsum;
      rstd = sqrt(fmax(rsq/nsum - rmean*rmean, 0.0));
      printf("Time-averaged r over the second half of the run = %e (%d samples)\n",
             rmean,nsum);
      printf("Standard deviation of r(t) over the second half = %e\n",rstd);
      /* One-line summary, read by scripts */
      printf("RESULT %e %e %e\n",KRatio,rmean,rstd);
    }
    printf("CPU & COMT = %le %le\n",cpu,comt);
    /* One-line summary, read by the scaling scripts: # of ranks, N, run time, communication time */
    printf("SCALING %d %d %le %le\n",nprocs,N,cpu,comt);
  }

  MPI_Finalize();  /* Clean up the MPI environment */
  return 0;
}

/*--------------------------------------------------------------------*/
void fail(char *msg) {
/*----------------------------------------------------------------------
Prints an error message (from rank 0 only) & stops all ranks.
----------------------------------------------------------------------*/
  if (myid == 0) printf("Error: %s\n",msg);
  MPI_Abort(MPI_COMM_WORLD,1);
}

/*--------------------------------------------------------------------*/
void init_params() {
/*----------------------------------------------------------------------
Every rank reads the control parameters from kuramoto.in, checks that
they are plausible, computes the critical coupling, Kc, & the coupling
strength, K, & works out which oscillators this rank owns.
----------------------------------------------------------------------*/
  FILE *fp;
  int nread = 0;  /* # of values successfully read (fscanf returns 1 on success) */
  char msg[200];

  fp = fopen("kuramoto.in","r");
  if (fp == NULL) fail("cannot open kuramoto.in");
  nread += (fscanf(fp,"%d",&N) == 1);
  nread += (fscanf(fp,"%le",&Sigma) == 1);
  nread += (fscanf(fp,"%le",&KRatio) == 1);
  nread += (fscanf(fp,"%le",&DeltaT) == 1);
  nread += (fscanf(fp,"%d",&StepLimit) == 1);
  nread += (fscanf(fp,"%d",&StepAvg) == 1);
  nread += (fscanf(fp,"%le",&Seed) == 1);
  fclose(fp);

  /* Check the input (the values are read by position) */
  if (nread != 7) {
    sprintf(msg,"kuramoto.in must contain 7 values (read %d)",nread);
    fail(msg);
  }
  if (N < nprocs || N > NMAX) {
    sprintf(msg,"N = %d must be in the range [%d (= # of ranks), %d]",N,nprocs,NMAX);
    fail(msg);
  }
  if (Sigma <= 0.0) fail("Sigma must be positive");
  if (KRatio <= 0.0) fail("KRatio must be positive");
  if (DeltaT <= 0.0 || DeltaT > 1.0) fail("DeltaT must be in (0, 1]");
  if (StepLimit < 1 || StepAvg < 1 || StepAvg > StepLimit)
    fail("need 1 <= StepAvg <= StepLimit");
  if (Seed <= 0.0 || Seed >= D2P31M || Seed != floor(Seed))
    fail("Seed must be an integer in (0, 2147483647)");

  /* Compute the critical coupling & the coupling strength */
  Kc = Sigma*sqrt(8.0/PI);
  K = KRatio*Kc;

  /* Divide the N oscillators among the ranks: the first (N % nprocs) ranks
     get one extra oscillator */
  nloc = N/nprocs + (myid < N%nprocs ? 1 : 0);
  noff = myid*(N/nprocs) + (myid < N%nprocs ? myid : N%nprocs);

  /* Allocate the arrays for the local oscillators only */
  theta = (double *) malloc(sizeof(double)*nloc);
  omega = (double *) malloc(sizeof(double)*nloc);
  if (theta == NULL || omega == NULL) fail("cannot allocate memory for the oscillators");

  if (myid == 0) {
    printf("# of MPI ranks = %d\n",nprocs);
    if (N%nprocs == 0)
      printf("N = %d (%d oscillators per rank)\n",N,N/nprocs);
    else
      printf("N = %d (%d or %d oscillators per rank)\n",N,N/nprocs,N/nprocs+1);
    printf("Sigma = %e\n",Sigma);
    printf("Kc = %e, K/Kc = %e, K = %e\n",Kc,KRatio,K);
    printf("DeltaT = %e, StepLimit = %d, StepAvg = %d\n",DeltaT,StepLimit,StepAvg);
  }
}

/*--------------------------------------------------------------------*/
void init_conf() {
/*----------------------------------------------------------------------
Initializes the local oscillators: phases theta are uniform random
numbers in [0, 2*PI) & natural frequencies omega are Gaussian random
numbers with mean 0 and standard deviation Sigma.

Oscillator i always uses the numbers 3*i, 3*i+1 & 3*i+2 of the random
stream (one for theta, two for omega), so it gets the same values
whatever the number of ranks, & runs on different numbers of ranks are
directly comparable. Each rank jumps straight to its first oscillator
with JumpSeed, so the cost of initialization is proportional to the
number of local oscillators, not to N.
----------------------------------------------------------------------*/
  int j;
  double seed;

  seed = JumpSeed(Seed,3LL*noff);
  for (j=0; j<nloc; j++) {
    theta[j] = 2.0*PI*RandR(&seed);
    omega[j] = Sigma*RandGauss(&seed);
  }
}

/*--------------------------------------------------------------------*/
void order_parameter(double *r, double *psi) {
/*----------------------------------------------------------------------
Computes the order parameter r*exp(i*psi) = (1/N) sum_j exp(i*theta_j).
Each rank sums cos & sin of its own phases; one MPI_Allreduce adds the
partial sums over all ranks & gives every rank the global result.
This is a collective call: all ranks must call it.
----------------------------------------------------------------------*/
  int j;
  double ls[2] = {0.0, 0.0};  /* Local sums of cos & sin */
  double gs[2];               /* Global sums */
  double t1;

  for (j=0; j<nloc; j++) {
    ls[0] += cos(theta[j]);
    ls[1] += sin(theta[j]);
  }
  t1 = MPI_Wtime();
  MPI_Allreduce(ls,gs,2,MPI_DOUBLE,MPI_SUM,MPI_COMM_WORLD);
  comt += MPI_Wtime() - t1;

  *r = sqrt(gs[0]*gs[0] + gs[1]*gs[1])/N;
  *psi = atan2(gs[1],gs[0]);
}

/*--------------------------------------------------------------------*/
void check_conf() {
/*----------------------------------------------------------------------
Sanity checks on the initial state: the mean & standard deviation of
omega should be close to 0 & Sigma, and r at t = 0 should be small,
of order 1/sqrt(N), because the phases are random.
----------------------------------------------------------------------*/
  int j;
  double lsum, gsum, mean, lvar, gvar, r, psi;

  lsum = 0.0;
  for (j=0; j<nloc; j++) lsum += omega[j];
  MPI_Allreduce(&lsum,&gsum,1,MPI_DOUBLE,MPI_SUM,MPI_COMM_WORLD);
  mean = gsum/N;

  lvar = 0.0;
  for (j=0; j<nloc; j++) lvar += (omega[j]-mean)*(omega[j]-mean);
  MPI_Allreduce(&lvar,&gvar,1,MPI_DOUBLE,MPI_SUM,MPI_COMM_WORLD);
  gvar /= N;

  order_parameter(&r,&psi);

  if (myid == 0) {
    printf("omega: mean = %e (expect about 0), std = %e (expect about Sigma = %e)\n",
           mean,sqrt(gvar),Sigma);
    printf("t = 0: r = %e (typical size 1/sqrt(N) = %e), psi = %e\n",
           r,1.0/sqrt((double)N),psi);
  }
}

/*--------------------------------------------------------------------*/
void single_step() {
/*----------------------------------------------------------------------
Advances the phases of the local oscillators by DeltaT with the forward
Euler method, using the mean-field form of the equation of motion.
r & psi are computed once, from the phases at the start of the step, &
every oscillator then updates itself using only these two numbers.
----------------------------------------------------------------------*/
  int j;
  double r, psi;

  order_parameter(&r,&psi);
  for (j=0; j<nloc; j++) {
    theta[j] += DeltaT*(omega[j] + K*r*sin(psi - theta[j]));
    /* Wrap the phase back into [0, 2*PI) */
    theta[j] -= 2.0*PI*floor(theta[j]/(2.0*PI));
  }
}

/*--------------------------------------------------------------------*/
void eval_props() {
/*----------------------------------------------------------------------
Evaluates the order parameter, r, & the mean phase, psi (all ranks take
part, since this is a collective call), & prints them from rank 0.
Values of r from the second half of the run are accumulated to report
the time-averaged r at the end.
----------------------------------------------------------------------*/
  double r, psi;

  order_parameter(&r,&psi);
  if (myid == 0) printf("%10.4f  %10.6f  %11.6f\n",stepCount*DeltaT,r,psi);
  if (stepCount > StepLimit/2) {
    rsum += r;
    rsq += r*r;
    ++nsum;
  }
}
