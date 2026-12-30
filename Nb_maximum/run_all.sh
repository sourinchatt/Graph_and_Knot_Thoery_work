#!/bin/sh
# Runs everything from this folder; one core.  Binaries go to ./bin, results to ./output (the shipped logs are overwritten).
set -e
cd "$(dirname "$0")"; mkdir -p bin output
export OPENBLAS_NUM_THREADS=1
CC=${CC:-gcc}
echo "[proof] graph list is complete";        $CC -O2 -o bin/check_graph_list check_graph_list.c
./bin/check_graph_list < data/graphs_n3-8_mindeg2.g6 > output/check_graph_list.log
echo "[proof] small blocks, exact";           python3 small_blocks.py --crosscheck > output/small_blocks.log
echo "[proof] integer configurations, exact"; python3 integer_configs.py > output/integer_configs.log
echo "[proof] certificate check";             python3 check_certificate.py > output/check_certificate.log
echo "[check] independent maximum of F";      $CC -O2 -o bin/max_F_independent max_F_independent.c
./bin/max_F_independent < output/integer_configs.csv > output/max_F_independent.log
echo "[test]  path lemmas";                   $CC -O2 -o bin/check_lemmas check_lemmas.c -lm
grep '^[B-F]' data/graphs_n3-8_mindeg2.g6 > bin/graphs_n3-7.g6
{ echo "== all blocks with N <= 7"; ./bin/check_lemmas list < bin/graphs_n3-7.g6
  echo "== random blocks, 9 <= N <= 16"; ./bin/check_lemmas random 1 200000 9 16
  echo "== random blocks, 17 <= N <= 24"; ./bin/check_lemmas random 2 100000 17 24; } > output/check_lemmas.log
{ echo "== control, N <= 7, total length T+1"; ./bin/check_lemmas list 1 < bin/graphs_n3-7.g6
  echo "== control, N <= 7, total length T+3"; ./bin/check_lemmas list 3 < bin/graphs_n3-7.g6; } > output/check_lemmas_control.log
echo "[test]  network formulas (floating point)"; python3 check_network_formula.py > output/check_network_formula.log
