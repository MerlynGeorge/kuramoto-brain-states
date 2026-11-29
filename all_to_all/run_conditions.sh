#!/bin/bash
#----------------------------------------------------------------------
# run_conditions.sh runs the six coupling conditions with the SAME seed
# (so the same natural frequencies and the same starting phases) and saves
#   conditions/snap_<name>.dat   phases of all oscillators over time
#   conditions/out_<name>.txt    the usual printed output (t, r, psi)
#
# Only K/Kc changes between conditions, so any difference between the
# animations is caused by the coupling alone.
#
# USAGE (in the folder holding kuramoto.c)
#   gcc -O -o kuramoto kuramoto.c -lm
#   chmod +x run_conditions.sh
#   ./run_conditions.sh          (N = 1000)
#   ./run_conditions.sh 2000     (a different N)
#
# The runs happen in a scratch folder, so your own kuramoto.in is untouched.
#----------------------------------------------------------------------
N=${1:-1000}
SIGMA=1.0
DT=0.05
STEPS=1200      # t = 60
AVG=4           # one snapshot every 4 steps (t = 0.2)
SEED=13597

CONDITIONS="1_incoherent:0.5 2_critical:1.0 3_nearcritical:1.15 4_moderate:1.5 5_high:2.5 6_hypersync:5.0"

EXE="$(pwd)/kuramoto"
if [ ! -x "$EXE" ]; then
  echo "Cannot find ./kuramoto. Compile it first: gcc -O -o kuramoto kuramoto.c -lm"
  exit 1
fi

OUT="$(pwd)/conditions"
mkdir -p "$OUT" cond_tmp
cd cond_tmp

for c in $CONDITIONS; do
  name=${c%%:*}
  kr=${c##*:}
  printf '%d\n%s\n%s\n%s\n%d\n%d\n%d\n' $N $SIGMA $kr $DT $STEPS $AVG $SEED > kuramoto.in
  "$EXE" "$OUT/snap_$name.dat" > "$OUT/out_$name.txt"
  echo "$name (K/Kc = $kr): $(grep '^RESULT' "$OUT/out_$name.txt")"
done

cd ..
rm -rf cond_tmp
echo "Done. Files are in conditions/"
