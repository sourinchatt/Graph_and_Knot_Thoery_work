# The knots a random walker ties: code and data

Programs, summary data and scripts behind the paper *The knots a random walker ties: knotting and linking of erased loops in three dimensions* (Sourin Chatterjee).
Every number and figure in Sections 11 and 12 can be recomputed from the tables in this folder, and the tests of Appendix B can be run again.

    make                        # builds all programs into bin/ (g++; those marked * below, and detector_loops, need a CPU with AVX-512)
    make numbers                # recomputes all numbers from data/
    make figures                # redraws all figures into figs/
    make checks                 # the tests of Appendix B (about four minutes on two cores)
    make paper PAPER=<folder>   # compares every number in the text of the paper with the result files; <folder> holds the LaTeX source

Python 3 with numpy, scipy and matplotlib is needed for everything except the first line.

## Folders

| Folder | Content |
| --- | --- |
| `src/` | the C++ programs of the simulations |
| `data/` | their output, reduced to tables: one line per knotted loop, one line per walk, totals by length |
| `scripts/` | from the data to the result files (`run3.json`, `results.json`, `thick.json`), to `numbers.tex` and to the figures of the paper |
| `checks/` | computations on small examples: the exact formulas, and single steps of the proofs |

## Which program made which data

| Data | Program | Command |
| --- | --- | --- |
| `data/walks_all` (run 1) | `run1_all_loops.cpp` | `run1_all_loops 101 55 200000000 100000 26`, and the same with seed 202 |
| `data/walks_long` (run 2) | `run2_long_loops.cpp` * | `run2_long_loops 6 <seed> <seconds> 200000000 1024 <tag>`; the file names contain the tag |
| `data/walks_run3` (run 3) | `run3_long_loops.cpp` * | `run3_long_loops 2026122801 9000 28 1024 m1 1050000`; seed 2026122802 for m2; seed 2026122803 and 5700 seconds for m3 |
| `sizes_*.csv` in both | `knot_sizes.cpp` * | `knot_sizes 6 raw_<tag>.bin sizes_<tag>.csv 0 <seconds>`; the raw files are written by the runs and are too large to be included |
| `data/linking/pairs_A.txt` | `linking_loops.cpp`, `linking_pairs.cpp` | erased loops of two independent walkers, then linking numbers of pairs; see the first lines of the programs |
| other files in `data/linking` | `linking_wilson.cpp` | spanning trees in a box |
| `data/checks` | programs of the same names in `checks/` | results of tests that are quoted in Appendix B: `detector_loops` with seeds 77 and 78 for 150 seconds each, `white_noise_limit.py 40`, `proof_window 6 3000 3000 100` |
| `data/thick` | `thick_line.cpp` | the same rule off the grid, for a line of thickness d |
| `data/relax` | `relaxing_line/*.cpp` | a line that moves while it grows |

Run 1: the program was built and run again for this archive with seed 101; the first knots agree with the stored file. The last two arguments limit the time and set the size of a table in memory; they do not influence the walk.

Run 2: the files with tags `sc10` to `sc17` have the seeds 5010 to 5017 and ran for 900 seconds each. The files `sc1` to `sc4` come from shorter runs whose seeds were not recorded.

Run 3 has three processes, which all ended before their planned time: m1 after 421 walks, when another program had used up the memory, and m2 (891 walks) and m3 (444 walks) when the computer was shut down. Process m3 was started,
with a new seed, after m1 had ended. `run3_numbers.py` counts completed walks only and checks for every process that the totals agree with the sum over its walks.

## Columns

`knots_*.csv`: `walk` number of the walk, `L` edges of the loop, `type` name of the knot, `det` determinant, `ncr` crossings left after simplification, `nsurv` vertices left, `a_cheap`, `w0`, `w1` first estimate and
position of the knotted piece, `d1`, `d2` values of the Alexander polynomial at two points modulo 2^61 - 1 (as products with the value at the inverse), `epoch` time in units of 2^14 steps.
`walks_sc*.csv`: `steps`, `maxU` longest unknotted loop, `maxL` longest loop, `finalN` edges of the path at the end.
`walks_m*.csv`: `steps`, `finalN`, `n10`, `k10`, ... number of erased loops and of knotted ones with 2^10 to 2^11 - 1 edges, and so on.
`records_*.csv`: longest unknotted loop and longest loop erased in the first 2^`log2steps` steps.
`sizes_*.csv`: as `knots`, with `a_min` and `a_T`, the length of the knotted piece (`status` 1 if it was found).
`stat_*.txt`: `bin b n k s`: number of loops, of knotted loops, and sum of lengths, for lengths from 2^(b/8) to 2^((b+1)/8). In run 1: `bin b n k`, for lengths from 2^(b/4) to 2^((b+1)/4).

## Knot detection

Loops are simplified without passing strands through each other. A loop counts as knotted if the Alexander polynomial of the result is not trivial at one of three points. So the numbers of knotted loops are lower bounds.
The smallest nontrivial knots with trivial Alexander polynomial have eleven crossings.

## The formula for two networks

`scripts/entanglement.py` evaluates Theorem 9.2 for any two networks given as lists of vertices and links:

    python3 scripts/entanglement.py nodes1.csv links1.csv nodes2.csv links2.csv

`checks/two_windows_example.py` is the example of Section 9.

## The tests

| File in `checks/` | What it tests |
| --- | --- |
| `tree_law.py`, `tree_law_sampling.cpp` | Theorem 5.1 on a 2x2x2 box (exact) and on a 5x5x5 box (sampled) |
| `identity_check.py` | Corollary 5.2: the exact law of the loop lengths against the simulated walk (table of Appendix B) |
| `wilson_check.py` | the meaning of the weight w in Wilson's algorithm (end of Section 5.1) |
| `check_by_enumeration.py`, `two_windows_example.py` | Theorem 9.2 and Corollary 9.3 on small networks, and the example of Section 9 |
| `unicycles.py`, `inductance_box.py`, `curves.py` | the count of subgraphs with one loop in Section 9.1, and Corollary 9.5 on an 8x8x8 box |
| `interlocked_grids.py` | Corollary 9.6 on finite grids |
| `white_noise_limit.py`, with `src/white_noise.cpp` | Corollary 9.7 for six wave vectors |
| `detector_curves.cpp`, `detector_loops.cpp` | the knot detector: eight curves of known type, and loops of the walk classified in three ways |
| `proof_window.cpp` | the event F_j in the proof of Theorem 4.3 |
| `proof_flips.py`, `proof_decomposition.py`, `proof_current.py` | Lemma 10.5, the decomposition in the proof of Proposition 10.6, Lemma 10.7 |
| `proof_onepoint.py`, `proof_onepoint_bound.py` | Lemma A.1 |
| `rate_formula.cpp` | the formula of Theorem 3.3 for single loops |

## Still to be decided by the author

- a licence (for example MIT for the programs and CC BY 4.0 for the data),
- the address of the public repository and the DOI, to be entered in `CITATION.cff` and in the paper.
