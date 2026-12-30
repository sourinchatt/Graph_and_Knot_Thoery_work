# Code for "The largest non-backtracking Kemeny constant is asymptotic to n^3/297"

Publication: [AlphaXiv](https://www.alphaxiv.org/abs/2612.nonbacktracking-kemeny-constant-extremal-graphs)

Run everything: `./run_all.sh` (about 3 minutes of CPU time, one core). Compare the new logs in `output/` with the expected results below.
Needs Python 3.9 or later, a C compiler, and numpy for the last script only. nauty is not needed. Used here: Python 3.13.18, gcc 13.3.0, numpy 2.5.3.

| Script | Status | What it does | Arithmetic | CPU time |
|---|---|---|---|---|
| `check_graph_list.c` | part of the proof | shows that `data/graphs_n3-8_mindeg2.g6` has exactly one graph per isomorphism class | integers | 20 s |
| `small_blocks.py --crosscheck` | part of the proof (Proposition "Small blocks") | R(Q) for all 219,379 blocks with N <= 8; two methods | exact fractions | 90 s |
| `integer_configs.py` | writes the certificate | lists the 3327 configurations with the exact maximum of F, slack and multiplier | exact fractions | 3 s |
| `check_certificate.py` | part of the proof (Proposition "Finite check") | regenerates the set of configurations in another way and verifies the dual bound on every line | exact integers | 1 s |
| `max_F_independent.c` | independent check | recomputes the maximum of F for every line by another method | 64-bit integers | < 1 s |
| `check_lemmas.c` | test, not a proof | tests the path lemmas on all minimum pairs; includes control runs | integers; doubles for R <= F | 1 min |
| `check_network_formula.py` | test, not a proof | exact formula for K_E, K_V <= 1 + K_E, crossing probability, growth of the chain family | doubles | 2 s |

Compile commands are in the header of each C file and in `run_all.sh`.

## Class enumerated for N <= 8
Connected simple graphs with minimum degree >= 2 (degree inside Q), one representative per isomorphism class (8025 graphs, made with
`geng -c -d2 N` from nauty, the copy built from the pynauty source). Terminals: all unordered pairs a != b, not reduced by automorphisms.
Removed: pairs separated by a bridge of Q (690 pairs). Degrees in the resistances include the external edge at a and at b.

## Expected results
* `check_graph_list.log`: last line `LIST COMPLETE`.
* `small_blocks.log`: `total blocks 219379 | R <= 2N/11 in every case | equality graphs ['C~']` (`C~` is K_4).
* `integer_configs.log`: 3327 configurations, smallest slack 1/88, no uncertified row.
* `check_certificate.log`: `CERTIFICATE VALID`.
* `max_F_independent.log`: 0 rows different, 0 violations.
* `check_lemmas.log`: `ALL PASSED` three times. `check_lemmas_control.log`: `SOME FAILURES` twice, as it should.

## Output files
* `output/small_blocks_summary.json`: per N the counts, maximum, all maximisers, all equality cases, largest value below the bound.
* `output/small_blocks_values.csv.gz`: `N,graph6,a,b,R`, one line per block, R as a fraction.
* `output/integer_configs.csv`: `N,t,D,S,O,p,types,j_counts,F_max,bound,slack,multiplier,dual_value,dual_slack`.
  To check a line by hand, insert `multiplier` as mu in the dual bound of the paper.
