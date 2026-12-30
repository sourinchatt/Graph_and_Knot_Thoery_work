#!/bin/sh
# Runs every check (2-3 minutes on one core) and rewrites outputs/.
set -e
cd "$(dirname "$0")"; mkdir -p outputs
for s in formulas v3 degree4 realise tree levels splits; do echo "check_$s"; python3 check_$s.py > outputs/$s.txt; done
python3 make_figures.py > /dev/null
