#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=4
#SBATCH --time=00:10:00
#SBATCH --output=ring_%j.out
#SBATCH -A anakano_429

#----------------------------------------------------------------------
# ring.sl checks the ring-coupling program, kuramoto_ring, on 1 to 4 ranks:
#   TEST 1  Equal connections. With N = 2*k + 1 every oscillator is coupled
#           to every other one with weight K/N, so the ring must reproduce
#           the all-to-all program (kuramoto).
#   TEST 2  The results must not depend on the number of ranks (this checks
#           the halo exchange).
#   TEST 3  A first timing of computation-communication overlap
#           (Overlap = 0 or 1; the results are the same, only the time differs).
#
# USAGE (run from this folder, ring/; the serial program is built in all_to_all/)
#   (cd ../all_to_all && gcc -O -o kuramoto kuramoto.c -lm)
#   mpicc -O -o kuramoto_ring kuramoto_ring.c -lm
#   sbatch ring.sl
#----------------------------------------------------------------------
EXE_S="$(pwd)/../all_to_all/kuramoto"
EXE_R="$(pwd)/kuramoto_ring"

# The runs are done in a scratch folder, so your own input files are untouched
mkdir -p ring_tmp
cd ring_tmp

# tab FILE : the r(t) table (lines that start with spaces & a number)
tab() { grep -E '^ +[0-9]' "$1"; }
# maxdiff TABLE1 TABLE2 : the largest difference in the r column
maxdiff() { paste "$1" "$2" | awk 'BEGIN{m=0} {d=$2-$5; if(d<0)d=-d; if(d>m)m=d} END{printf "%e", m}'; }

echo "TEST 1: equal connections (N = 1001, k = 500 = (N-1)/2), compared with all-to-all"
printf '1001\n1.0\n1.5\n0.05\n2000\n10\n13597.0\n' > kuramoto.in
$EXE_S > serial.txt
tab serial.txt > t_serial.txt
printf '1001\n1.0\n1.5\n0.05\n2000\n10\n13597\n500\n1\n' > ring.in
for p in 1 2; do
  mpirun -n $p $EXE_R > ring_p$p.txt
  tab ring_p$p.txt > t_ring_p$p.txt
  echo "  ring on $p rank(s): max |r(ring) - r(all-to-all)| = $(maxdiff t_serial.txt t_ring_p$p.txt)"
done

echo "TEST 2: same results on different numbers of ranks (N = 1000, k = 5)"
printf '1000\n1.0\n1.5\n0.05\n2000\n10\n13597\n5\n1\n' > ring.in
mpirun -n 1 $EXE_R > b1.txt
tab b1.txt > t_b1.txt
for p in 2 4; do
  mpirun -n $p $EXE_R > b$p.txt
  tab b$p.txt > t_b$p.txt
  echo "  P=$p vs P=1: max |dr| = $(maxdiff t_b1.txt t_b$p.txt)"
done

echo "TEST 3: overlap off (0) and on (1), N = 100000, k = 50, 4 ranks, 3 repeats"
echo "  (lines: run time & communication time in seconds)"
for rep in 1 2 3; do
  for ov in 0 1; do
    printf '100000\n1.0\n1.5\n0.05\n20\n20\n13597\n50\n%d\n' $ov > ring.in
    echo "  Overlap=$ov: $(mpirun -n 4 $EXE_R | grep 'CPU & COMT')"
  done
done

cd ..
rm -rf ring_tmp
