#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=4
#SBATCH --time=00:05:00
#SBATCH --output=kuramoto_mpi.out
#SBATCH -A anakano_429

# Compile first (once), in the folder holding these files:
#   mpicc -O -o kuramoto_mpi kuramoto_mpi.c -lm
# Then submit this script:  sbatch kuramoto_mpi.sl

# Run the same problem on 1, 2 & 4 MPI ranks
for p in 1 2 4; do
  mpirun -n $p ./kuramoto_mpi > out_p$p.txt
done

# Compare the r(t) tables (lines that start with spaces & a number) with
# the 1-rank run: the largest difference in r should be zero or tiny
grep -E '^ +[0-9]' out_p1.txt > tab_p1.txt
for p in 2 4; do
  grep -E '^ +[0-9]' out_p$p.txt > tab_p$p.txt
  paste tab_p1.txt tab_p$p.txt | awk -v p=$p 'BEGIN{m=0} {d=$2-$5; if(d<0)d=-d; if(d>m)m=d} END{printf "P=%d: max |r(P=1) - r(P=%d)| = %e over %d rows\n", p, p, m, NR}'
done

# Timing summaries (CPU & COMT = total run time & communication time)
for p in 1 2 4; do
  echo "P = $p: $(grep 'CPU & COMT' out_p$p.txt)"
done
