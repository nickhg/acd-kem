#!/bin/bash
# Build the FrodoKEM reference (github.com/microsoft/PQCrypto-LWEKE, cloned into third_party/) in its optimised x64/AVX2 configuration
# (OPT_LEVEL=FAST, -O3 -march=native, as its Makefile sets) with AES128 and SHAKE128 generation of A, run its own test_KEM benchmark
# (mean over ~1 s per operation) on this machine, and write results/frodo_bench.txt. Run from the repo root.
set -e
F=third_party/PQCrypto-LWEKE/FrodoKEM; out=$PWD/results/frodo_bench.txt
echo "# FrodoKEM $(git -C third_party/PQCrypto-LWEKE log -1 --format='%h %cs') OPT_LEVEL=FAST ARCH=x64; $(grep -m1 'model name' /proc/cpuinfo | cut -d: -f2)" > $out
for gen in AES128 SHAKE128; do
  (cd $F && make clean >/dev/null 2>&1 && make GENERATION_A=$gen >/dev/null 2>&1)
  for p in 640 976 1344; do
    r=$($F/frodo$p/test_KEM)
    echo "$r" | grep -q "Tests PASSED" || { echo "Frodo-$p $gen: test failed"; exit 1; }
    for op in "Key generation" "KEM encapsulate" "KEM decapsulate"; do
      us=$(echo "$r" | grep "$op" | awk '{print $(NF-3)}')
      echo "frodo=$p gen=$gen op=$(echo $op | awk '{print $NF}') us=$us" >> $out
    done
  done
done
cat $out
