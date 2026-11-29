/*----------------------------------------------------------------------
Program kuramoto.c simulates the Kuramoto model of N coupled phase
oscillators (serial baseline, Stage 1).

USAGE

%gcc -O -o kuramoto kuramoto.c -lm
%./kuramoto     (reads kuramoto.in; see kuramoto.h for the input format)
%./kuramoto snap.dat   (same, and also writes the phases of all
                        oscillators to snap.dat every StepAvg steps)
----------------------------------------------------------------------*/
#include "kuramoto.h"

/*--------------------------------------------------------------------*/
int main(int argc, char **argv) {
/*--------------------------------------------------------------------*/
  double cpu, cpu1, cpu2;
  double rmean, rstd;

  /* Optional snapshot file, given as the first command-line argument */
  if (argc > 1) {
    fsnap = fopen(argv[1],"w");
    if (fsnap == NULL) {
      printf("Error: cannot open %s for writing\n",argv[1]);
      exit(1);
    }
  }

  init_params();
  init_conf();
  check_conf();
  write_snapshot(0.0);

  printf("      time          r          psi\n");
  cpu1 = ((double) clock())/CLOCKS_PER_SEC;
  for (stepCount=1; stepCount<=StepLimit; stepCount++) {
    single_step();
    if (stepCount%StepAvg == 0) eval_props();
  }
  cpu2 = ((double) clock())/CLOCKS_PER_SEC;
  cpu = cpu2-cpu1;
  if (fsnap != NULL) fclose(fsnap);

  if (nsum > 0) {
    rmean = rsum/nsum;
    rstd = sqrt(fmax(rsq/nsum - rmean*rmean, 0.0));
    printf("Time-averaged r over the second half of the run = %e (%d samples)\n",
           rmean,nsum);
    printf("Standard deviation of r(t) over the second half = %e\n",rstd);
    /* One-line summary, read by the sweep script */
    printf("RESULT %e %e %e\n",KRatio,rmean,rstd);
  }
  printf("Execution time (s) = %le\n",cpu);
  return 0;
}

/*--------------------------------------------------------------------*/
void init_params() {
/*----------------------------------------------------------------------
Reads the control parameters from kuramoto.in, checks that they are
plausible, & computes the critical coupling, Kc, and the coupling
strength, K.
----------------------------------------------------------------------*/
  FILE *fp;
  int nread = 0;  /* # of values successfully read (fscanf returns 1 on success) */

  fp = fopen("kuramoto.in","r");
  if (fp == NULL) {
    printf("Error: cannot open kuramoto.in\n");
    exit(1);
  }
  nread += (fscanf(fp,"%d",&N) == 1);
  nread += (fscanf(fp,"%le",&Sigma) == 1);
  nread += (fscanf(fp,"%le",&KRatio) == 1);
  nread += (fscanf(fp,"%le",&DeltaT) == 1);
  nread += (fscanf(fp,"%d",&StepLimit) == 1);
  nread += (fscanf(fp,"%d",&StepAvg) == 1);
  nread += (fscanf(fp,"%le",&Seed) == 1);
  fclose(fp);

  /* Check the input. The values are read by position, so a missing or
     extra line shifts every later value; check that each one is plausible */
  if (nread != 7) {
    printf("Error: kuramoto.in must contain 7 values (read %d)\n",nread);
    exit(1);
  }
  if (N < 2 || N > NMAX) {
    printf("Error: N = %d is outside the range [2, %d]\n",N,NMAX);
    exit(1);
  }
  if (Sigma <= 0.0) {
    printf("Error: Sigma = %e must be positive\n",Sigma);
    exit(1);
  }
  if (KRatio <= 0.0) {
    printf("Error: KRatio = %e must be positive\n",KRatio);
    exit(1);
  }
  if (DeltaT <= 0.0 || DeltaT > 1.0) {
    printf("Error: DeltaT = %e must be in (0, 1]\n",DeltaT);
    exit(1);
  }
  if (StepLimit < 1 || StepAvg < 1 || StepAvg > StepLimit) {
    printf("Error: need 1 <= StepAvg <= StepLimit (StepLimit = %d, StepAvg = %d)\n",
           StepLimit,StepAvg);
    exit(1);
  }
  if (Seed <= 0.0 || Seed >= D2P31M) {
    printf("Error: Seed = %e must be in (0, %.0f)\n",Seed,D2P31M);
    exit(1);
  }

  /* Compute the critical coupling & the coupling strength */
  Kc = Sigma*sqrt(8.0/PI);
  K = KRatio*Kc;

  printf("N = %d\n",N);
  printf("Sigma = %e\n",Sigma);
  printf("Kc = %e, K/Kc = %e, K = %e\n",Kc,KRatio,K);
  printf("DeltaT = %e, StepLimit = %d, StepAvg = %d\n",DeltaT,StepLimit,StepAvg);
}

/*--------------------------------------------------------------------*/
void init_conf() {
/*----------------------------------------------------------------------
Initializes the oscillators: phases theta are uniform random numbers in
[0, 2*PI) & natural frequencies omega are Gaussian random numbers with
mean 0 and standard deviation Sigma. Both numbers are always drawn for
oscillator i in the same order, so that oscillator i gets the same
values however the oscillators are later divided among processors.
----------------------------------------------------------------------*/
  int i;
  double seed;

  seed = Seed;
  for (i=0; i<N; i++) {
    theta[i] = 2.0*PI*RandR(&seed);
    omega[i] = Sigma*RandGauss(&seed);
  }
}

/*--------------------------------------------------------------------*/
void order_parameter(double *r, double *psi) {
/*----------------------------------------------------------------------
Computes the order parameter r*exp(i*psi) = (1/N) sum_j exp(i*theta_j):
r in [0,1] measures phase coherence & psi is the mean phase.
----------------------------------------------------------------------*/
  int j;
  double c = 0.0, s = 0.0;

  for (j=0; j<N; j++) {
    c += cos(theta[j]);
    s += sin(theta[j]);
  }
  *r = sqrt(c*c + s*s)/N;
  *psi = atan2(s,c);
}

/*--------------------------------------------------------------------*/
void check_conf() {
/*----------------------------------------------------------------------
Sanity checks on the initial state: the mean & standard deviation of
omega should be close to 0 & Sigma, and r at t = 0 should be small,
of order 1/sqrt(N), because the phases are random.
----------------------------------------------------------------------*/
  int i;
  double mean = 0.0, var = 0.0, r, psi;

  for (i=0; i<N; i++) mean += omega[i];
  mean /= N;
  for (i=0; i<N; i++) var += (omega[i]-mean)*(omega[i]-mean);
  var /= N;

  order_parameter(&r,&psi);

  printf("omega: mean = %e (expect about 0), std = %e (expect about Sigma = %e)\n",
         mean,sqrt(var),Sigma);
  printf("t = 0: r = %e (typical size 1/sqrt(N) = %e), psi = %e\n",
         r,1.0/sqrt((double)N),psi);
}

/*--------------------------------------------------------------------*/
void single_step() {
/*----------------------------------------------------------------------
Advances the phases by DeltaT with the forward Euler method, using the
mean-field form of the equation of motion,
  d(theta_i)/dt = omega_i + K*r*sin(psi - theta_i).
r & psi are computed once, from the phases at the start of the step, &
every oscillator then updates itself using only these two numbers.
----------------------------------------------------------------------*/
  int i;
  double r, psi;

  order_parameter(&r,&psi);
  for (i=0; i<N; i++) {
    theta[i] += DeltaT*(omega[i] + K*r*sin(psi - theta[i]));
    /* Wrap the phase back into [0, 2*PI) */
    theta[i] -= 2.0*PI*floor(theta[i]/(2.0*PI));
  }
}

/*--------------------------------------------------------------------*/
void eval_props() {
/*----------------------------------------------------------------------
Evaluates & prints the order parameter, r, & the mean phase, psi. Values
of r from the second half of the run are accumulated to report the
time-averaged r at the end.
----------------------------------------------------------------------*/
  double r, psi;

  order_parameter(&r,&psi);
  printf("%10.4f  %10.6f  %11.6f\n",stepCount*DeltaT,r,psi);
  write_snapshot(stepCount*DeltaT);
  if (stepCount > StepLimit/2) {
    rsum += r;
    rsq += r*r;
    ++nsum;
  }
}

/*--------------------------------------------------------------------*/
void write_snapshot(double t) {
/*----------------------------------------------------------------------
Writes one line to the snapshot file: the time, then the phase of every
oscillator. Does nothing if no snapshot file was requested.
----------------------------------------------------------------------*/
  int i;

  if (fsnap == NULL) return;
  fprintf(fsnap,"%.4f",t);
  for (i=0; i<N; i++) fprintf(fsnap," %.4f",theta[i]);
  fprintf(fsnap,"\n");
}
