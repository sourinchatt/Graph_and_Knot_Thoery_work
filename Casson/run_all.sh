#!/bin/sh
# Reproduces every number quoted in the paper. About 15 minutes on one core (enumeration for n = 12 takes most of it; pass NMAX=11 to skip it).
set -e
: "${NMAX:=12}"; mkdir -p data results
gcc -O3 -march=native -o data/enum enum.c; gcc -O3 -march=native -o data/floor exhaustive_floor.c; gcc -O3 -march=native -o data/proof check_proof.c
gcc -O3 -march=native -o data/partial check_forest.c; gcc -O3 -march=native -o data/balfloor balfloor.c
for n in $(seq 4 $NMAX); do data/enum $n 0 1 data/planar$n.txt; done > results/enum.log
data/floor $(for n in $(seq 4 $NMAX); do echo data/planar$n.txt; done) > results/exhaustive_floor.log
for n in 4 5 6 7 8; do data/enum $n 1 0 data/bal$n.txt > /dev/null; data/proof data/bal$n.txt; done > results/check_proof.log
data/enum 6 1 0 data/bal6.txt > /dev/null; data/balfloor data/bal6.txt > results/balance_only.log
data/partial $(for n in $(seq 4 $NMAX); do echo data/planar$n.txt; done) > results/partial.log
python3 positive_etau.py > results/positive_etau.log
python3 check_refined_knots.py > results/jones.log
python3 check_large.py > results/large.log
python3 lower_bound_search.py > results/lower.log
python3 upper_bound_search.py > results/upper.log
