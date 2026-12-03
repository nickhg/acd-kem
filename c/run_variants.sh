#!/bin/bash
# Timings of the C KEM variants at xi = 0, levels 1/3/5 -> results/c_kem_variants.txt (run from the repo root after `make -C c variants`).
# Each variant is run REPS times (median of 35 operations each); make_numbers.py takes the fastest run, to filter background noise.
set -e
out=results/c_kem_variants.txt; : > $out
REPS=${REPS:-3}
for rep in $(seq $REPS); do
for lv in 1 3 5; do
  P=$(python3 -c "from pure_acd_kem import spec; P=spec($lv,'0'); print($lv,'0',P['lam'],P['L'],P['mu'],P['eta'],P['rho'],P['gamma'],P['k'],P['s'])")
  for v in ${VARIANTS:-gmp avx2 vnni omp2}; do
    case $v in
      gmp)  line=$(ACDKEM_REF=1 c/acdkem $P 5 10) ;;
      avx2) line=$(c/acdkem_avx2 $P 5 30) ;;
      vnni) line=$(c/acdkem $P 5 30) ;;
      omp2) line=$(OMP_NUM_THREADS=2 c/acdkem_omp $P 5 30) ;;
    esac
    echo "variant=$v rep=$rep $line" | tee -a $out
  done
done
done
