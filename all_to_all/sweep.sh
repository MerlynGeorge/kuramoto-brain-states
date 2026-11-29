#!/bin/bash
#----------------------------------------------------------------------
# sweep.sh runs the program kuramoto for a range of K/K_c values & several
# random seeds, & collects the time-averaged order parameter r & its
# standard deviation in time into the file sweep.dat.
#
# USAGE
#   gcc -O -o kuramoto kuramoto.c -lm     (compile first)
#   chmod +x sweep.sh                     (once, to make this script runnable)
#   ./sweep.sh [N]                        (N = # of oscillators, default 1000)
#----------------------------------------------------------------------
N=${1:-1000}
SIGMA=1.0
DT=0.05
STEPS=4000      # t = 200 with DT = 0.05; the average uses the second half
AVG=10
KLIST="0.2 0.4 0.6 0.8 0.9 0.95 1.0 1.05 1.1 1.15 1.2 1.3 1.4 1.5 1.75 2.0 2.5 3.0"
SEEDS="13597 24681 35791 46802 57913"

EXE="$(pwd)/kuramoto"
if [ ! -x "$EXE" ]; then
  echo "Cannot find the executable kuramoto. Compile first: gcc -O -o kuramoto kuramoto.c -lm"
  exit 1
fi

# Each run reads kuramoto.in from the folder where it is run, so the runs
# are done in a scratch folder & your own kuramoto.in is left untouched.
WORK=sweep_tmp
mkdir -p $WORK
cd $WORK

echo "# KRatio Seed mean_r std_r   (N = $N, Sigma = $SIGMA, DeltaT = $DT, StepLimit = $STEPS)" > ../sweep.dat
for kr in $KLIST; do
  for seed in $SEEDS; do
    printf '%d\n%s\n%s\n%s\n%d\n%d\n%s\n' $N $SIGMA $kr $DT $STEPS $AVG $seed > kuramoto.in
    "$EXE" | grep '^RESULT' | awk -v s=$seed '{print $2, s, $3, $4}' >> ../sweep.dat
  done
  echo "K/Kc = $kr done"
done

cd ..
rm -rf $WORK
echo "Wrote sweep.dat ($(grep -vc '^#' sweep.dat) runs)"
