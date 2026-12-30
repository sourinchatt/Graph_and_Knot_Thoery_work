# Code for "Sharp bounds for the Casson invariant of a knot from the numbers of positive and negative crossings"

Publication: [AlphaXiv](https://www.alphaxiv.org/abs/2612.casson-invariant-knot-crossing-bounds)

Theorems 1 and 2 and Proposition 9 are proved by hand and do not depend on these programs. The statement that Conjecture 8 holds
for all diagrams with at most 12 crossings does depend on `enum.c` and `exhaustive_floor.c`.

Requirements: gcc, Python 3 with numpy. Run everything with `sh run_all.sh` (the enumeration for n = 12 takes most of the time;
`NMAX=11 sh run_all.sh` skips it). Logs go to `results/`. The enumeration and all values of v2, E_tau and T are integers. Floating
point is used only to find the crossings of random polygons.

| Program | What it does |
|---|---|
| `enum.c` | lists all prime plane curves with n crossings as Gauss words with the signs tau (balance test, then a planarity test) |
| `exhaustive_floor.c` | Conjecture 8 for every curve in these lists and all choices of crossings; prints minimum/bound for each (c+, c-) |
| `check_forest.c` | every step of the proof of Proposition 9 on the same lists; prints the largest E_tau |
| `check_proof.c` | every inequality in the proof of Theorem 1, for all balanced diagrams (planar or not) with n <= 8 and all partitions |
| `balfloor.c` | Conjecture 8 on balanced diagrams; finds the non-planar counterexamples of Remark 12 |
| `positive_etau.py` | prime curves with E_tau >= 2, among them the 16-crossing curve of Remark 11 |
| `check_refined_knots.py` | Theorem 1 against v2 computed from the Jones polynomial, 400 random diagrams |
| `check_large.py` | the steps of the proof on large curves and on random balanced diagrams |
| `lower_bound_search.py`, `upper_bound_search.py` | choose crossings to push v2 towards the two bounds |

Helpers: `curves.py` (crossings of a closed polygon), `kd.py` (knot diagrams, bracket state sum). Data: `nb_curves.txt`, `nbpos.txt`
(curves used by `check_large.py`).
