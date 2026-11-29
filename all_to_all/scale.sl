#!/bin/bash
#SBATCH --nodes=2
#SBATCH --ntasks-per-node=8
#SBATCH --time=00:15:00
#SBATCH --output=scale_%j.out
#SBATCH -A anakano_429

#----------------------------------------------------------------------
# scale.sl measures the scalability of kuramoto_mpi in a single batch job
# (to minimize measurement fluctuations), on P = 1, 2, 4, 8 & 16 MPI ranks
# (16 ranks = 2 nodes x 8 cores). Each configuration is repeated REPEAT
# times. Three studies are done:
#   STRONG_BIG   fixed large problem (N = 4,000,000), P varied
#   STRONG_SMALL fixed small problem (N =   200,000), P varied
#   WEAK         fixed work per rank (250,000 oscillators per rank)
#
# USAGE (in the folder holding the compiled executable kuramoto_mpi)
#   mpicc -O -o kuramoto_mpi kuramoto_mpi.c -lm
#   sbatch scale.sl
# The results are lines of the form
#   LABEL  P  N  run_time  communication_time
# in the file scale_<jobid>.out; plot them with plot_scaling.py.
#----------------------------------------------------------------------
PLIST="1 2 4 8 16"
REPEAT=3
EXE="$(pwd)/kuramoto_mpi"

echo "# Nodes: $SLURM_JOB_NODELIST"
echo "# Where do the ranks run? (# of ranks per node)"
echo "# P = 8:";  mpirun -n 8  hostname | sort | uniq -c
echo "# P = 16:"; mpirun -n 16 hostname | sort | uniq -c

# Each run reads kuramoto.in from the folder where it is run, so the runs
# are done in a scratch folder & your own kuramoto.in is left untouched.
mkdir -p scale_tmp
cd scale_tmp

# run LABEL P N STEPS : writes kuramoto.in (StepAvg = StepLimit, so that
# the only output is the final summary) & runs P ranks. The result line is
# kept; if a run fails (no SCALING line), a FAILED line with the start of
# the program's output is written instead, so that errors are not hidden.
run() {
  printf '%d\n1.0\n1.5\n0.05\n%d\n%d\n13597\n' $3 $4 $4 > kuramoto.in
  mpirun -n $2 $EXE > run_out.txt 2>&1
  if grep -q '^SCALING' run_out.txt; then
    grep '^SCALING' run_out.txt | sed "s/^SCALING/$1/"
  else
    echo "# FAILED: $1 P=$2 N=$3; the program's output starts:"
    head -6 run_out.txt | sed 's/^/#   /'
  fi
}

# The repeats are the outer loop, so that slow drifts in the machine's
# load do not bias any one configuration
for rep in $(seq 1 $REPEAT); do
  for p in $PLIST; do
    run STRONG_BIG   $p 4000000 50
    run STRONG_SMALL $p 200000 1000
    run WEAK         $p $((250000*p)) 100
  done
done

cd ..
rm -rf scale_tmp
