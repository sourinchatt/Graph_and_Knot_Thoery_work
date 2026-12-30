# Code for "One extra link in a dense network: when does it slow a random walk?"

Publication: [AlphaXiv](https://www.alphaxiv.org/abs/2612.kemeny-braess-paradox-graphons)

No theorem of the paper depends on these scripts. They compare the statements with exact
finite-graph formulas in **double-precision floating point**. This is evidence, not proof;
nothing here uses exact or interval arithmetic. Random seeds are fixed.

Run from this folder (Python 3.13.18, numpy 2.5.3, scipy 1.18.1, matplotlib 3.11.2, one core,
`OPENBLAS_NUM_THREADS=1`). Run times go to stderr, so the `.out` files are reproducible.

| command | checks | time |
|---|---|---|
| `python3 check_fixed.py > check_fixed.out` | Theorems 1 and 3, Propositions 4 and 7 at fixed q; formula (A.1) against eigenvalues; Table 1; Chung-Lu, graphon, Paley, bipartite and split graphs | about 20-30 s |
| `python3 check_lemmas.py > check_lemmas.out` | sizes of the quantities bounded in Lemmas 9, 10, 11 (16 points of the contour) | about 20-30 s |
| `python3 check_growing.py > check_growing.out` | Lemma 17 against eigenvalues; constants (1.4) computed in three ways; Theorem 5: counts near q*, fractions, means and standard deviations over all pairs. Also writes `fractions.csv` | about 2-3 min |
| `python3 make_figure.py` | Figure 1 (`../fig-fractions.pdf`) from `fractions.csv` | 2 s |

`lib.py` holds the formulas: `exact_toggle_all` (formula (A.1) and its deletion version),
`exact_moment_toggle_all` (Lemma 17), `BG_all` (Proposition 7), `two_block` (Proposition 4(iv)),
`limit_constants` (equation (1.4)).

Expected key values
- formula (A.1) against eigenvalues: maximal error 2.9e-14 (60 toggles);
- Lemma 17 against eigenvalues: at most 2.3e-10 of the median effect (200 toggles, q = 1, 5, 14, 40);
- closed two-block form against the block formula: relative error 2.8e-14 (2000 parameter sets);
- largest B(1,2) over 200000 random two-block models: -2.008;
- constants alpha and V: Bessel formula, quadrature and Chebyshev series agree to 11 digits or more;
- n = 1200, p = 1/2, q* = 13.01, five graphs: no Braess pair at 0.6 q* and 0.8 q*, 30 to 42 pairs at 1.2 q*.
