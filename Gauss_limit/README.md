# Code for "Limits of Gauss diagrams and finite type invariants of large knot diagrams"

Publication: [AlphaXiv](https://www.alphaxiv.org/abs/2612.gauss-diagrams-finite-type-invariants)

No proof in the paper depends on these scripts. They test formulas and constructions on examples.
Requirements: Python 3 with numpy (and matplotlib for the figure), gcc. The C programs are compiled on first use.

Run everything: `sh run_all.sh` (2-3 minutes, one core). Outputs go to `outputs/`. All random seeds are fixed; another numpy version may give other random curves.

Exactness: plane curves are generated and their crossings located in double precision. From the resulting Gauss code on, all
counts (v2, v3, a4, E_tau, genus, algebraic crossing numbers, coefficients) are integers. Printed ratios are floating point.

| Script | What it checks | Expected | Time |
|---|---|---|---|
| `check_formulas.py` | Polyak-Viro formulas for v2, v3 and v2=(E_eps-E_tau)/4 against the Jones polynomial (300 diagrams); v2 and the a4 count against the Alexander polynomial, in rational arithmetic (200 diagrams) | all mismatches 0 | 4 s |
| `check_v3.py` | exact expansion of v3 in the crossing signs | all mismatches 0 | 21 s |
| `check_degree4.py` | expansion of a4 in the signs; torus values; size of the lower coefficients; leading formula | 0 failures, table of ratios | 35 s |
| `check_realise.py` | twist-row realisation of signed chord diagrams (planarity by genus, limits of v2/n^2 and v3/n^3); sign rule for alternating diagrams | genus 0, values near the block formula, 0 violations | 8 s |
| `check_tree.py` | balance and loop pairings on real curves; the non-planar labelling of the double rainbow | pairing at most 1 on real curves, 20 and 40 on the double rainbow | 4 s |
| `check_levels.py` | level cycles of the dual distance and the common-ancestor property | non-simple=0, violations=0, total length = 2n | 8 s |
| `check_splits.py` | strong splits occupy two arcs (exhaustive for 4-6 chords, random for 7-9) | "not a share: 0" | 3 s |
| `make_figures.py` | writes `../fig1.pdf` | | 2 s |

Helpers: `curves.py` (crossings of a polygon), `kd.py` (diagrams, bracket state sum), `annular.py` (strands across an annulus),
`lib.py`, `v3fast.c` (Polyak-Viro count for v3, O(n^3)), `a4.c` (count of one-component ascending 4-chord sub-diagrams, O(n^4)).
