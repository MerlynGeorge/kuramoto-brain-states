/*----------------------------------------------------------------------
Program kuramoto_comm.c simulates N Kuramoto oscillators with COMMUNITY
structure in parallel with MPI.

The N oscillators form NComm equal communities of nc = N/NComm
oscillators, arranged on a ring of communities. For oscillator i in
community c:

  d(theta_i)/dt = omega_i
                + (K_in/nc) * sum_{j in c} sin(theta_j - theta_i)       (inside)
                + K_out * [ sin(theta_L - theta_i) + sin(theta_R - theta_i) ]
                                      (only if i is one of the NLink linked
                                       oscillators of its community)

where L & R are the oscillators with the same position m inside the
communities c-1 & c+1. Inside a community the coupling is all-to-all, so
the sum is computed with the community's order parameter (cost O(nc), as
in kuramoto.c): (K_in/nc) sum_j sin(theta_j - theta_i) = K_in r_c sin(psi_c - theta_i).

Parallel decomposition: each rank owns NComm/nprocs WHOLE communities, so
the sums inside a community need no communication. Only the phases of the
NLink linked oscillators cross a rank boundary: before each step, every
rank sends the linked phases of its first community to its left neighbor
rank & those of its last community to its right neighbor rank (a halo
exchange of NLink numbers in each direction).

USAGE

%mpicc -O -o kuramoto_comm kuramoto_comm.c -lm
%mpirun -n 4 ./kuramoto_comm            (reads comm.in; see kuramoto_comm.h)
%mpirun -n 4 ./kuramoto_comm comm.dat   (also writes r & psi of every
                                         community to comm.dat)
----------------------------------------------------------------------*/
#include "kuramoto_comm.h"

/*--------------------------------------------------------------------*/
int main(int argc, char **argv) {
/*--------------------------------------------------------------------*/
  double cpu, cpu1;
  double rmean, rstd;

  MPI_Init(&argc,&argv);                  /* Initialize the MPI environment */
  MPI_Comm_rank(MPI_COMM_WORLD,&myid);    /* My rank */
  MPI_Comm_size(MPI_COMM_WORLD,&nprocs);  /* # of ranks */

  /* Optional output file for the community values (rank 0 only) */
  if (argc > 1 && myid == 0) {
    fcomm = fopen(argv[1],"w");
    if (fcomm == NULL) fail("cannot open the output file given on the command line");
  }

  init_params();
  init_conf();
  check_conf();

  if (myid == 0)
    printf("      time          r          psi    mean(r_c)    R_comm\n");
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
      printf("Second-half means: r = %e (std %e), mean community r_c = %e, R_comm = %e\n",
             rmean,rstd,rcsum/nsum,Rcsum/nsum);
      /* One-line summary, read by scripts */
      printf("RESULT %e %e %e %e %e %e\n",KInRatio,KOutRatio,rmean,rstd,
             rcsum/nsum,Rcsum/nsum);
    }
    printf("CPU & COMT = %le %le\n",cpu,comt);
    /* One-line summary for the scaling scripts: # of ranks, N, run time, communication time */
    printf("SCALING %d %d %le %le\n",nprocs,N,cpu,comt);
    if (fcomm != NULL) fclose(fcomm);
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
Every rank reads the control parameters from comm.in, checks that they
are plausible, computes Kc, KIn & KOut, works out which communities this
rank owns & who its neighbor ranks are, & allocates the arrays.
----------------------------------------------------------------------*/
  FILE *fp;
  int nread = 0;  /* # of values successfully read (fscanf returns 1 on success) */
  char msg[200];

  fp = fopen("comm.in","r");
  if (fp == NULL) fail("cannot open comm.in");
  nread += (fscanf(fp,"%d",&N) == 1);
  nread += (fscanf(fp,"%le",&Sigma) == 1);
  nread += (fscanf(fp,"%le",&KInRatio) == 1);
  nread += (fscanf(fp,"%le",&KOutRatio) == 1);
  nread += (fscanf(fp,"%le",&DeltaT) == 1);
  nread += (fscanf(fp,"%d",&StepLimit) == 1);
  nread += (fscanf(fp,"%d",&StepAvg) == 1);
  nread += (fscanf(fp,"%le",&Seed) == 1);
  nread += (fscanf(fp,"%d",&NComm) == 1);
  nread += (fscanf(fp,"%d",&NLink) == 1);
  nread += (fscanf(fp,"%d",&InitMode) == 1);
  nread += (fscanf(fp,"%d",&Overlap) == 1);
  fclose(fp);

  /* Check the input (the values are read by position) */
  if (nread != 12) {
    sprintf(msg,"comm.in must contain 12 values (read %d)",nread);
    fail(msg);
  }
  if (NComm < 3) fail("NComm must be at least 3");
  if (NComm % nprocs != 0) {
    sprintf(msg,"the # of ranks (%d) must divide NComm (%d): each rank owns whole communities",
            nprocs,NComm);
    fail(msg);
  }
  if (N < NComm || N > NMAX || N % NComm != 0) {
    sprintf(msg,"N = %d must be a multiple of NComm = %d, & at most %d",N,NComm,NMAX);
    fail(msg);
  }
  if (Sigma <= 0.0) fail("Sigma must be positive");
  if (KInRatio <= 0.0) fail("KInRatio must be positive");
  if (KOutRatio < 0.0) fail("KOutRatio must not be negative");
  if (DeltaT <= 0.0 || DeltaT > 1.0) fail("DeltaT must be in (0, 1]");
  if (StepLimit < 1 || StepAvg < 1 || StepAvg > StepLimit)
    fail("need 1 <= StepAvg <= StepLimit");
  if (Seed <= 0.0 || Seed >= D2P31M || Seed != floor(Seed))
    fail("Seed must be an integer in (0, 2147483647)");
  nc = N/NComm;
  if (NLink < 0 || NLink > nc) {
    sprintf(msg,"NLink = %d must be in the range [0, %d (= N/NComm)]",NLink,nc);
    fail(msg);
  }
  if (InitMode != 0 && InitMode != 1) fail("InitMode must be 0 or 1");
  if (Overlap != 0 && Overlap != 1) fail("Overlap must be 0 or 1");

  /* Compute the reference critical coupling & the coupling strengths */
  Kc = Sigma*sqrt(8.0/PI);
  KIn = KInRatio*Kc;
  KOut = KOutRatio*Kc;

  /* Divide the communities among the ranks: contiguous blocks of whole
     communities, the same number on every rank */
  cloc = NComm/nprocs;
  c0 = myid*cloc;
  nloc = cloc*nc;
  noff = c0*nc;

  /* Neighbor ranks on the (periodic) ring of ranks */
  left = (myid - 1 + nprocs) % nprocs;
  right = (myid + 1) % nprocs;

  /* Allocate the arrays */
  theta = (double *) malloc(sizeof(double)*nloc);
  omega = (double *) malloc(sizeof(double)*nloc);
  dth = (double *) malloc(sizeof(double)*nloc);
  hl = (double *) malloc(sizeof(double)*(NLink > 0 ? NLink : 1));
  hr = (double *) malloc(sizeof(double)*(NLink > 0 ? NLink : 1));
  lc = (double *) malloc(sizeof(double)*2*cloc);
  gc = (double *) malloc(sizeof(double)*2*NComm);
  if (theta == NULL || omega == NULL || dth == NULL || hl == NULL ||
      hr == NULL || lc == NULL || gc == NULL)
    fail("cannot allocate memory for the oscillators");

  if (myid == 0) {
    printf("# of MPI ranks = %d (%d communities per rank)\n",nprocs,cloc);
    printf("N = %d in %d communities of %d oscillators; %d linked oscillators per community\n",
           N,NComm,nc,NLink);
    printf("Sigma = %e, Kc (all-to-all reference) = %e\n",Sigma,Kc);
    printf("K_in/Kc = %e, K_out/Kc = %e (K_in = %e, K_out = %e)\n",
           KInRatio,KOutRatio,KIn,KOut);
    printf("DeltaT = %e, StepLimit = %d, StepAvg = %d, InitMode = %d, Overlap = %d\n",
           DeltaT,StepLimit,StepAvg,InitMode,Overlap);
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
its first oscillator with JumpSeed. With InitMode = 1 the phases of
community 0 are then squeezed into a narrow window, [-0.1*PI, 0.1*PI).
----------------------------------------------------------------------*/
  int j;
  double seed, u;

  seed = JumpSeed(Seed,3LL*noff);
  for (j=0; j<nloc; j++) {
    theta[j] = 2.0*PI*RandR(&seed);
    omega[j] = Sigma*RandGauss(&seed);
  }
  if (InitMode == 1 && c0 == 0) {      /* This rank owns community 0 */
    for (j=0; j<nc; j++) {
      u = theta[j]/(2.0*PI);           /* The same uniform number, in [0,1) */
      theta[j] = 0.2*PI*(u - 0.5);
      if (theta[j] < 0.0) theta[j] += 2.0*PI;
    }
  }
}

/*--------------------------------------------------------------------*/
void community_sums() {
/*----------------------------------------------------------------------
Computes, for each local community, the sums of cos & sin of its phases
into lc[2*cl], lc[2*cl+1].
----------------------------------------------------------------------*/
  int cl,m,j;
  double sc,ss;

  for (cl=0; cl<cloc; cl++) {
    sc = 0.0;
    ss = 0.0;
    for (m=0; m<nc; m++) {
      j = cl*nc + m;
      sc += cos(theta[j]);
      ss += sin(theta[j]);
    }
    lc[2*cl] = sc;
    lc[2*cl+1] = ss;
  }
}

/*--------------------------------------------------------------------*/
void order_parameter(double *r, double *psi) {
/*----------------------------------------------------------------------
Computes the order parameter of the WHOLE system, r*exp(i*psi) =
(1/N) sum_j exp(i*theta_j), by adding up the community sums. Uses one
MPI_Allreduce: a collective call, all ranks must call it.
----------------------------------------------------------------------*/
  int cl;
  double ls[2] = {0.0, 0.0};  /* Local sums of cos & sin */
  double gs[2];               /* Global sums */
  double t1;

  community_sums();
  for (cl=0; cl<cloc; cl++) {
    ls[0] += lc[2*cl];
    ls[1] += lc[2*cl+1];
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
omega should be close to 0 & Sigma, and r at t = 0 should be small
(unless InitMode = 1, which starts community 0 in sync).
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
void rates(int cl) {
/*----------------------------------------------------------------------
Computes the rate of change, dth[j], of the phases of all the oscillators
of local community cl. Inside the community: K_in*r_c*sin(psi_c - theta),
written with the sums C = sum cos(theta_j) & S = sum sin(theta_j) as
K_in*(S*cos(theta) - C*sin(theta))/nc. For the NLink linked oscillators
(m < NLink) the phases of the matching oscillators in the two neighboring
communities are added: these come from this rank if the neighboring
community is local, otherwise from the halo arrays hl (left) & hr (right).
----------------------------------------------------------------------*/
  int m,base;
  double sc,ss,t,s,tl,tr;

  base = cl*nc;
  sc = 0.0;
  ss = 0.0;
  for (m=0; m<nc; m++) {
    sc += cos(theta[base+m]);
    ss += sin(theta[base+m]);
  }
  for (m=0; m<nc; m++) {
    t = theta[base+m];
    s = KIn*(ss*cos(t) - sc*sin(t))/nc;
    if (m < NLink) {
      tl = (cl == 0) ? hl[m] : theta[base-nc+m];
      tr = (cl == cloc-1) ? hr[m] : theta[base+nc+m];
      s += KOut*(sin(tl-t) + sin(tr-t));
    }
    dth[base+m] = omega[base+m] + s;
  }
}

/*--------------------------------------------------------------------*/
void single_step() {
/*----------------------------------------------------------------------
Advances the phases of the local oscillators by DeltaT with the forward
Euler method (all oscillators are updated simultaneously: the rates are
all computed from the phases at the start of the step).

Halo exchange (needed only if NLink > 0): each rank sends the NLink
linked phases of its first community to its left neighbor rank & those of
its last community to its right neighbor rank, & receives the matching
phases into hl & hr. As in the course asynchronous-message programs, the
receives are posted FIRST (MPI_Irecv), then the messages are sent
(MPI_Send), & MPI_Waitall completes the receives; this avoids deadlock.
Communities that are not at the edge of the rank's block (cl = 1, ...,
cloc-2) need no halo, so with Overlap = 1 their rates are computed
between the sends & the wait, while the messages are in flight.
----------------------------------------------------------------------*/
  int j,cl;
  double t1;
  MPI_Request req[2];
  int exchange = (NLink > 0);

  if (exchange) {
    t1 = MPI_Wtime();
    /* Post the receives: my left halo (the linked phases of the last
       community of my left neighbor) & my right halo (those of the first
       community of my right neighbor) */
    MPI_Irecv(hl,NLink,MPI_DOUBLE,left,TAG_LEFT_HALO,MPI_COMM_WORLD,&req[0]);
    MPI_Irecv(hr,NLink,MPI_DOUBLE,right,TAG_RIGHT_HALO,MPI_COMM_WORLD,&req[1]);
    /* Send the linked phases of my last community to my right neighbor
       (its left halo) & those of my first community to my left neighbor
       (its right halo) */
    MPI_Send(theta+(cloc-1)*nc,NLink,MPI_DOUBLE,right,TAG_LEFT_HALO,MPI_COMM_WORLD);
    MPI_Send(theta,NLink,MPI_DOUBLE,left,TAG_RIGHT_HALO,MPI_COMM_WORLD);
    comt += MPI_Wtime() - t1;
  }

  /* Overlap: the inner communities do not need the halo, so compute them now */
  if (exchange && Overlap) {
    for (cl=1; cl<cloc-1; cl++) rates(cl);
  }

  if (exchange) {
    t1 = MPI_Wtime();
    MPI_Waitall(2,req,MPI_STATUSES_IGNORE);  /* The halos are now in hl & hr */
    comt += MPI_Wtime() - t1;
  }

  if (exchange && Overlap) {
    rates(0);                        /* The edge communities */
    if (cloc > 1) rates(cloc-1);
  } else {
    for (cl=0; cl<cloc; cl++) rates(cl);   /* Everything */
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
Evaluates, from the community sums gathered on rank 0 (MPI_Gather, a
collective call: all ranks take part), & prints from rank 0:
  r, psi       order parameter of the whole system
  mean(r_c)    average over the communities of their own order parameter
               (how synchronized each community is by itself)
  R_comm       |(1/NComm) sum_c exp(i*psi_c)|, how well the mean phases of
               the communities line up with each other (synchrony BETWEEN
               communities)
Values from the second half of the run are accumulated. If an output file
was requested, one line is written to it: the time, r_c of every community,
& psi_c of every community.
----------------------------------------------------------------------*/
  int c;
  double t1,sc,ss,rc,r,psi,rcm,zr,zi,Rcomm;

  community_sums();
  t1 = MPI_Wtime();
  MPI_Gather(lc,2*cloc,MPI_DOUBLE,gc,2*cloc,MPI_DOUBLE,0,MPI_COMM_WORLD);
  comt += MPI_Wtime() - t1;

  if (myid != 0) return;

  sc = 0.0; ss = 0.0; rcm = 0.0; zr = 0.0; zi = 0.0;
  for (c=0; c<NComm; c++) {
    sc += gc[2*c];
    ss += gc[2*c+1];
    rc = sqrt(gc[2*c]*gc[2*c] + gc[2*c+1]*gc[2*c+1])/nc;
    rcm += rc;
    zr += cos(atan2(gc[2*c+1],gc[2*c]));
    zi += sin(atan2(gc[2*c+1],gc[2*c]));
  }
  r = sqrt(sc*sc + ss*ss)/N;
  psi = atan2(ss,sc);
  rcm /= NComm;
  Rcomm = sqrt(zr*zr + zi*zi)/NComm;

  printf("%10.4f  %10.6f  %11.6f  %10.6f  %10.6f\n",stepCount*DeltaT,r,psi,rcm,Rcomm);

  if (fcomm != NULL) {
    fprintf(fcomm,"%.4f",stepCount*DeltaT);
    for (c=0; c<NComm; c++)
      fprintf(fcomm," %.5f",sqrt(gc[2*c]*gc[2*c] + gc[2*c+1]*gc[2*c+1])/nc);
    for (c=0; c<NComm; c++)
      fprintf(fcomm," %.5f",atan2(gc[2*c+1],gc[2*c]));
    fprintf(fcomm,"\n");
  }

  if (stepCount > StepLimit/2) {
    rsum += r;
    rsq += r*r;
    rcsum += rcm;
    Rcsum += Rcomm;
    ++nsum;
  }
}
