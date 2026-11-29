/*----------------------------------------------------------------------
Program kuramoto_ring.c simulates N Kuramoto oscillators on a RING in
parallel with MPI. Oscillator i is coupled to the KNeigh oscillators on
each side of it (indices i-KNeigh, ..., i-1, i+1, ..., i+KNeigh, with the
indices wrapping around the ring):

  d(theta_i)/dt = omega_i + K/(2*KNeigh+1) * sum_{d != 0} sin(theta_{i+d} - theta_i)

With 2*KNeigh+1 = N every oscillator is coupled to every other one with
weight K/N: this is all-to-all coupling, & the program must then give the
same results as the all-to-all program.

The oscillators are divided among the ranks in contiguous blocks. An
oscillator near the edge of a block has neighbors in the neighboring
block, so before each step the ranks exchange their KNeigh edge phases
with the left & right neighbor ranks (a "halo exchange").

USAGE

%mpicc -O -o kuramoto_ring kuramoto_ring.c -lm
%mpirun -n 4 ./kuramoto_ring     (reads ring.in; see kuramoto_ring.h)
----------------------------------------------------------------------*/
#include "kuramoto_ring.h"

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
    /* One-line summary for the scaling scripts: # of ranks, N, run time, communication time */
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
Every rank reads the control parameters from ring.in, checks that they
are plausible, computes Kc & K, works out which oscillators this rank
owns & who its neighbor ranks are, & allocates the arrays.
----------------------------------------------------------------------*/
  FILE *fp;
  int nread = 0;  /* # of values successfully read (fscanf returns 1 on success) */
  char msg[200];

  fp = fopen("ring.in","r");
  if (fp == NULL) fail("cannot open ring.in");
  nread += (fscanf(fp,"%d",&N) == 1);
  nread += (fscanf(fp,"%le",&Sigma) == 1);
  nread += (fscanf(fp,"%le",&KRatio) == 1);
  nread += (fscanf(fp,"%le",&DeltaT) == 1);
  nread += (fscanf(fp,"%d",&StepLimit) == 1);
  nread += (fscanf(fp,"%d",&StepAvg) == 1);
  nread += (fscanf(fp,"%le",&Seed) == 1);
  nread += (fscanf(fp,"%d",&KNeigh) == 1);
  nread += (fscanf(fp,"%d",&Overlap) == 1);
  fclose(fp);

  /* Check the input (the values are read by position) */
  if (nread != 9) {
    sprintf(msg,"ring.in must contain 9 values (read %d)",nread);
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
  if (KNeigh < 1 || 2*(long long)KNeigh + 1 > N)
    fail("need 1 <= KNeigh and 2*KNeigh + 1 <= N");
  if (KNeigh > N/nprocs) {
    sprintf(msg,"KNeigh = %d must not exceed N/(# of ranks) = %d, so that the neighbors of an oscillator are on this rank or on the adjacent ranks",
            KNeigh,N/nprocs);
    fail(msg);
  }
  if (Overlap != 0 && Overlap != 1) fail("Overlap must be 0 or 1");

  /* Compute the reference critical coupling & the coupling strength */
  Kc = Sigma*sqrt(8.0/PI);
  K = KRatio*Kc;

  /* Divide the N oscillators among the ranks: the first (N % nprocs) ranks
     get one extra oscillator */
  nloc = N/nprocs + (myid < N%nprocs ? 1 : 0);
  noff = myid*(N/nprocs) + (myid < N%nprocs ? myid : N%nprocs);

  /* Neighbor ranks on the (periodic) ring of ranks */
  left = (myid - 1 + nprocs) % nprocs;
  right = (myid + 1) % nprocs;

  /* Allocate the arrays for the local oscillators (& the halo) */
  theta = (double *) malloc(sizeof(double)*nloc);
  omega = (double *) malloc(sizeof(double)*nloc);
  dth = (double *) malloc(sizeof(double)*nloc);
  ext = (double *) malloc(sizeof(double)*(nloc + 2*KNeigh));
  if (theta == NULL || omega == NULL || dth == NULL || ext == NULL)
    fail("cannot allocate memory for the oscillators");

  if (myid == 0) {
    printf("# of MPI ranks = %d\n",nprocs);
    if (N%nprocs == 0)
      printf("N = %d (%d oscillators per rank)\n",N,N/nprocs);
    else
      printf("N = %d (%d or %d oscillators per rank)\n",N,N/nprocs,N/nprocs+1);
    printf("Ring coupling: %d neighbors on each side (%d in total), overlap = %d\n",
           KNeigh,2*KNeigh,Overlap);
    printf("Sigma = %e\n",Sigma);
    printf("Kc (all-to-all reference) = %e, K/Kc = %e, K = %e\n",Kc,KRatio,K);
    printf("DeltaT = %e, StepLimit = %d, StepAvg = %d\n",DeltaT,StepLimit,StepAvg);
  }
}

/*--------------------------------------------------------------------*/
void init_conf() {
/*----------------------------------------------------------------------
Initializes the local oscillators: phases theta are uniform random
numbers in [0, 2*PI) & natural frequencies omega are Gaussian random
numbers with mean 0 and standard deviation Sigma. Oscillator i always
uses the numbers 3*i, 3*i+1 & 3*i+2 of the random stream, so it gets the
same values whatever the number of ranks; each rank jumps straight to
its first oscillator with JumpSeed.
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
Computes the order parameter r*exp(i*psi) = (1/N) sum_j exp(i*theta_j)
with one MPI_Allreduce of the partial sums of cos & sin. This is a
collective call: all ranks must call it. (It is used only to measure
the synchrony: the ring dynamics itself needs no global quantity.)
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
omega should be close to 0 & Sigma, and r at t = 0 should be small.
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
void rates(int j1, int j2) {
/*----------------------------------------------------------------------
Computes the rate of change, dth[j], of the phase of the local
oscillators j1 <= j < j2 from the extended array ext, which must hold
the current phases of the oscillators' neighbors.
----------------------------------------------------------------------*/
  int j,d,c;
  double tj,s,coef;

  coef = K/(2.0*KNeigh + 1.0);
  for (j=j1; j<j2; j++) {
    c = KNeigh + j;     /* Position of oscillator j in ext */
    tj = ext[c];
    s = 0.0;
    for (d=1; d<=KNeigh; d++)
      s += sin(ext[c+d] - tj) + sin(ext[c-d] - tj);
    dth[j] = omega[j] + coef*s;
  }
}

/*--------------------------------------------------------------------*/
void single_step() {
/*----------------------------------------------------------------------
Advances the phases of the local oscillators by DeltaT with the forward
Euler method (all oscillators are updated simultaneously: the rates are
all computed from the phases at the start of the step).

Halo exchange: each rank sends its first KNeigh phases to its left
neighbor & its last KNeigh phases to its right neighbor, & receives the
corresponding phases into the two ends of ext. As in the course
asynchronous-message programs, the receives are posted FIRST
(MPI_Irecv), then the messages are sent (MPI_Send), & MPI_Waitall
completes the receives; this avoids deadlock. The oscillators whose
neighbors are all on this rank (the interior, KNeigh <= j < nloc-KNeigh)
do not need the received phases, so with Overlap = 1 their rates are
computed between the sends & the wait, while the messages are in flight.
----------------------------------------------------------------------*/
  int j;
  double t1;
  MPI_Request req[2];

  /* Local phases go into the middle of the extended array */
  for (j=0; j<nloc; j++) ext[KNeigh+j] = theta[j];

  t1 = MPI_Wtime();
  /* Post the receives: my left halo (the last KNeigh phases of my left
     neighbor) & my right halo (the first KNeigh phases of my right neighbor) */
  MPI_Irecv(ext,KNeigh,MPI_DOUBLE,left,TAG_LEFT_HALO,MPI_COMM_WORLD,&req[0]);
  MPI_Irecv(ext+KNeigh+nloc,KNeigh,MPI_DOUBLE,right,TAG_RIGHT_HALO,
            MPI_COMM_WORLD,&req[1]);
  /* Send my last KNeigh phases to my right neighbor (its left halo) &
     my first KNeigh phases to my left neighbor (its right halo) */
  MPI_Send(ext+nloc,KNeigh,MPI_DOUBLE,right,TAG_LEFT_HALO,MPI_COMM_WORLD);
  MPI_Send(ext+KNeigh,KNeigh,MPI_DOUBLE,left,TAG_RIGHT_HALO,MPI_COMM_WORLD);
  comt += MPI_Wtime() - t1;

  /* Overlap: the interior does not need the halo, so compute it now */
  if (Overlap && nloc > 2*KNeigh) rates(KNeigh,nloc-KNeigh);

  t1 = MPI_Wtime();
  MPI_Waitall(2,req,MPI_STATUSES_IGNORE);  /* The halos are now in ext */
  comt += MPI_Wtime() - t1;

  if (Overlap && nloc > 2*KNeigh) {
    rates(0,KNeigh);              /* Oscillators near the left edge */
    rates(nloc-KNeigh,nloc);      /* Oscillators near the right edge */
  } else {
    rates(0,nloc);                /* Everything */
  }

  /* Update all the phases */
  for (j=0; j<nloc; j++) {
    theta[j] += DeltaT*dth[j];
    /* Wrap the phase back into [0, 2*PI) */
    theta[j] -= 2.0*PI*floor(theta[j]/(2.0*PI));
  }
}

/*--------------------------------------------------------------------*/
void eval_props() {
/*----------------------------------------------------------------------
Evaluates the order parameter, r, & the mean phase, psi (all ranks take
part, since this is a collective call), & prints them from rank 0.
Values of r from the second half of the run are accumulated.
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
