# Ancillary files for "The asymptotic Willerton fish"

Publication: [AlphaXiv](https://www.alphaxiv.org/abs/2612.willerton-fish-knot-invariants)

`sh run_all.sh` repeats all checks of the computer-assisted part of the proof and all tests (about 15 minutes on one core).

## Part of the proof
| file | content | arithmetic |
|---|---|---|
| `certificates/` | the eight certificates of Section 6.4 (table below) | rationals |
| `verify_certificates.cpp` | program 1: checks a certificate for all parameters between its first and last node. `./verify_certificates certificates/NAME.txt 1e-12` prints `ALL VERIFIED` on success | intervals of IEEE doubles, outward rounding |
| `second_verifier.py` | program 2: does the same, written separately. `python3 second_verifier.py certificates/NAME.txt` | balls with 100 bits (Arb) |
| `order_of_curves.py` | Lemma "Order of the curves" (Section 6.5) | balls with 100 bits (Arb) |

Each of the two programs is sufficient. Both compute all graphs, types, flags, functionals and kernel vectors from the definitions in Section 6; they share only the certificates.

## Tests, tables, figures, search (not part of the proof)
| file | content |
|---|---|
| `negative_tests.py` | both verifiers reject altered certificates (reversed or moved case constraints, missing localizing matrices, negative multipliers, an indefinite matrix, a certificate continued beyond its range) |
| `identities.py` | the polynomial identities and one-variable polynomial inequalities in the hand proofs of Sections 2-5 and 8, and the tangent directions of Section 6.2, in exact arithmetic |
| `examples.py` | Table 2, computed from diagrams, and the twist regions of the knots in Table 1 (needs SnapPy) |
| `twist_regions.py` | the exact formulas of Section 2.5 and the last proposition of Section 8 for random diagrams made of twist regions and for connected sums, and the formulas for C(2a,2b) and C(2a,b) in Section 1.3 (needs SnapPy) |
| `finite_n/tables.py`, `finite_n/two_bridge.cpp` | tests of the conjecture in Section 1.3 and of the two statements after it (the case of equality, even n): prime knots with at most 14 crossings and their connected sums with at most 22 crossings (needs SnapPy); all 2-bridge knots with at most 23 crossings (`run_all.sh` stops at 21) |
| `make_figures.py`, `knots12.csv` | Figures 1 and 2; `knots12.csv` contains v2 and v3 of the prime knots with 12 crossings |
| `search/` | `flaggen.cpp`, `locgen.cpp` write the flag-algebra data; `find_certificates.py` finds the certificates by floating-point semidefinite programming: `python3 search/find_certificates.py OUTDIR [NAMES]` |

Requirements: a C++ compiler on a machine with IEEE 754 rounding modes; Python 3 with python-flint (program 2, order of the curves), sympy (identities), numpy, scipy and matplotlib (figures), SnapPy (knots), clarabel (search).

## Certificates
| name | curve and parameter | case constraint | values of x |
|---|---|---|---|
| `sigma3` | star with 3 leaves, q | none | -0.01719 to 0.0033 |
| `sigma3_case` | star with 3 leaves, q | q >= 17/20, with localizing matrices | 0.0031 to 0.0049 |
| `sigma2_case` | star with 2 leaves, q | 13/20 <= q <= 17/20 | 0.0031 to 0.0049 |
| `eta_case1` | eta, a | q <= 13/20 | 0.0031 to 0.0049 |
| `eta` | eta, a | none | 0.0047 to 0.0236 |
| `eta_case2` | eta, a | q >= 11/50 | 0.0234 to 0.0291 |
| `beta_case` | beta, u | q <= 11/50 | 0.0234 to 0.0291 |
| `beta` | beta, u | none | 0.0289 to 0.0450 |

Format of a certificate (text, integers only):
1. `NAME 0 nodes cases loc` - the curve (`S3`, `S2`, `H` = eta, `B` = beta), the number 0 (the bound is exactly the value of the curve), the number of nodes, the number of case constraints, and 1 if localizing matrices are used;
2. one line `sign q0` per case constraint, meaning sign*(q - q0/2^40) >= 0;
3. 22 lists of pivot flags of the moment blocks, then (if loc = 1) 10 lists of pivot flags of the localizing blocks; a list is its length followed by its entries;
4. one line per node: the parameter times 2^50, then the variables times 2^30: the 20 multipliers mu_L, the reduced matrices (upper triangles by columns), and for each case constraint the 90 multipliers nu_L followed by the reduced localizing matrices;
5. for each interval between two nodes, the list of pivot variables and the list of dropped graphs.

A signed graph on k vertices is coded by k colour bits (1 = positive) followed by the edges in lexicographic order; the canonical code of a graph is the smallest code over all orderings of its vertices.
