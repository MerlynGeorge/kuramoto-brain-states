#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=16
#SBATCH --time=00:30:00
#SBATCH --output=comm_%j.out
#SBATCH -A anakano_429

#----------------------------------------------------------------------
# comm.sl checks & runs the community program, kuramoto_comm:
#   TEST 1  The results must not depend on the number of ranks or on
#           Overlap (this checks the halo exchange between ranks).
#   RUN 2   The four demo runs of the network animation (same seed, only
#           K_out changes), saved to comm_data/comm_k<K_out>.dat
#   RUN 3   A sweep over K_out & the # of linked oscillators, 3 seeds each,
#           saved to comm_data/sweep.txt
#   TEST 4  Timing for P = 1, 2, 4, 8, 16 ranks (strong scaling, N fixed),
#           3 repeats, saved to comm_data/scaling.txt
#
# USAGE (in the folder holding the source files)
#   mpicc -O -o kuramoto_comm kuramoto_comm.c -lm
#   sbatch comm.sl
# When the job has finished, copy the folder comm_data/ to your Mac
# (sftp or scp) & run plot_comm.py there.
#
# To try a quick, small version first:  FAST=1 sbatch comm.sl
#----------------------------------------------------------------------
EXE="$(pwd)/kuramoto_comm"
OUT="$(pwd)/comm_data"
mkdir -p "$OUT" comm_tmp
cd comm_tmp

if [ "$FAST" = "1" ]; then SEEDS="101"; BIGN=160000; BIGSTEPS=20; else SEEDS="101 2027 30011"; BIGN=1600000; BIGSTEPS=100; fi

# input N Sigma KIn KOut DT STEPS AVG SEED NCOMM NLINK INIT OVERLAP
mkin() { printf '%d\n1.0\n1.5\n%s\n0.05\n%d\n%d\n%d\n16\n%d\n%d\n%d\n' "$1" "$2" "$3" "$4" "$5" "$6" "$7" "$8" > comm.in; }

echo "TEST 1: same results on 1, 2, 4, 8, 16 ranks & with Overlap = 0 / 1 (N = 1600, 16 communities, 50 links)"
mkin 1600 0.5 400 20 13597 50 0 1
mpirun -n 1 $EXE ref.dat > /dev/null
for ov in 1 0; do
  mkin 1600 0.5 400 20 13597 50 0 $ov
  for p in 2 4 8 16; do
    mpirun -n $p $EXE t.dat > /dev/null
    if cmp -s ref.dat t.dat; then echo "  Overlap=$ov P=$p: identical to P=1"; else echo "  Overlap=$ov P=$p: DIFFERENT from P=1 (problem!)"; fi
  done
done

echo "RUN 2: demo runs for the network animation (N = 1600, 50 links, seed 101)"
for ko in 0 0.5 1 2; do
  mkin 1600 $ko 1600 8 101 50 0 1
  mpirun -n 4 $EXE "$OUT/comm_k$ko.dat" | grep RESULT | sed "s/^/  K_out\/Kc=$ko /"
done

echo "RUN 3: sweep over # of links & K_out (lines: NLink K_out seed RESULT ...)"
: > "$OUT/sweep.txt"
for nl in 1 5 10 25 50 100; do
  for ko in 0 0.25 0.5 1 2 4 8; do
    for sd in $SEEDS; do
      mkin 1600 $ko 4000 40 $sd $nl 0 1
      echo "$nl $ko $sd $(mpirun -n 2 $EXE | grep RESULT)" >> "$OUT/sweep.txt"
    done
  done
done
echo "  $(wc -l < "$OUT/sweep.txt") runs written to comm_data/sweep.txt"

echo "TEST 4: timing, N = $BIGN, $BIGSTEPS steps, 3 repeats (lines: SCALING ranks N run-time comm-time)"
: > "$OUT/scaling.txt"
for rep in 1 2 3; do
  for p in 1 2 4 8 16; do
    mkin $BIGN 0.5 $BIGSTEPS $BIGSTEPS 13597 50 0 1
    mpirun -n $p $EXE | grep SCALING >> "$OUT/scaling.txt"
  done
done
cat "$OUT/scaling.txt"

cd ..
rm -rf comm_tmp
