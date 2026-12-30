# Code for "Graphs with the largest non-backtracking Kemeny constant for a fixed number of cycles"

Publication: [AlphaXiv](https://www.alphaxiv.org/abs/2612.nonbacktracking-kemeny-constant-fixed-cycles)

Python 3 with numpy, networkx, sympy. Run every command from this folder, starting with `python3 kenum.py 6`, which writes the lists of kernels `kern2.pkl`, ..., `kern6.pkl` used by the other programs (a few minutes). The outputs of the runs used in the paper are in `results/`.

## Used in proofs (exact arithmetic decides every comparison)
| Statement | Command | Time |
|---|---|---|
| Theorem for c = 3, n = 10, 11 (range n <= 38) | `python3 cert.py 3 6 40` | 1 s |
| Theorem for c = 4 (n <= 139) | `python3 cert.py 4 8 142` | 1 s |
| Theorem for c = 5 (n <= 174) | `python3 cert.py 5 9 178` | 2 s |
| Theorem for c = 6 (n <= 209) | `python3 cert.py 6 10 214` | about 1 min |
| Switch points of families I, II, III; ties | `python3 switch.py 200` | 3 s |
| Exclusion of graphs that are not tree-like, 7 <= c <= 26 | `python3 excl2_more.py 7 26` | minutes |
| Tree-like graphs, c = 7, 8, all n >= 3c | `python3 tl.py 7 27 316`, `python3 tl.py 8 31 352` | seconds |
| Tree-like graphs with at most four lollipops, 9 <= c <= 26 | `python3 tlcheck.py` | minutes |

`cert.py` writes `results/cert<c>.json`: for each m the exact maximum of K_E, all maximisers up to isomorphism (kernel edges and lengths), and how each kernel was excluded.
Floating point proposes tangent points and branching variables. It never decides an inequality.
`kern<c>.pkl` are the kernels (15, 111, 1076, 13870 for c = 3, 4, 5, 6), produced by `kenum.py` from the cubic multigraphs by edge contraction.

## Symbolic checks of identities in the text
`famalg.py`, `handalg.py`, `sharp.py`, `lastk.py`, `moves.py`.

## Tests, not used in proofs
- `t_kernel.py`: the exact formula against tr(I-P)^# on 150 random subdivided kernels.
- `treelike_identity.py`: equality in the master inequality on 300 random tree-like graphs (rational arithmetic).
- `lemmas.py 5 2000`, `textbounds.py`, `m0test.py`: random tests of the lemmas, of the lines of Section 7 and of move (M0).
- `brute.py`: all graphs from nauty's `geng` (set the environment variable GENG to its path), double precision.
