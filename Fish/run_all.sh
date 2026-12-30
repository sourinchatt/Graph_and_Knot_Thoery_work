#!/bin/sh
# Repeats the computer-assisted part of the proof of "The asymptotic Willerton fish" and the tests.  See README.md for the requirements.
set -e
cd "$(dirname "$0")"
NAMES="sigma3 sigma3_case sigma2_case eta_case1 eta eta_case2 beta_case beta"
g++ -O2 -frounding-math -o verify_certificates verify_certificates.cpp
echo "== certificates, program 1"
for c in $NAMES; do printf "%-12s " $c; ./verify_certificates certificates/$c.txt 1e-12 | tail -1; done
echo "== certificates, program 2"
python3 second_verifier.py $(for c in $NAMES; do echo certificates/$c.txt; done) | grep VERIFIED
echo "== order of the curves"; python3 order_of_curves.py
echo "== tests: altered certificates"; python3 negative_tests.py | tail -1
echo "== tests: identities in the hand proofs"; python3 identities.py | tail -1
echo "== tests: conjecture for 2-bridge knots"; g++ -O2 -std=c++17 -o finite_n/two_bridge finite_n/two_bridge.cpp; finite_n/two_bridge 3 21 | tail -1
if python3 -c "import snappy" 2>/dev/null; then
  echo "== Table 2"; python3 examples.py 2>/dev/null
  echo "== tests: twist regions"; python3 twist_regions.py 2>/dev/null
  echo "== tests: conjecture for tabulated knots"; python3 finite_n/tables.py 2>/dev/null
fi
