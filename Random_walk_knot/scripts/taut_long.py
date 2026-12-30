"""Frequencies of the longer rings cut off by the completely relaxed line (held ends), relative to the line that never moves.
Writes taut_long.json, which figures.py uses for Figure 6(b).  Usage: python3 taut_long.py"""
import json, math, os
H = os.path.dirname(os.path.abspath(__file__)); D = os.path.join(H, '..', 'data', 'relax')
A = 0.3659411074507303          # frozen line: r(L) = A * L^(-2.23) for these lengths (fit in relax_tables.py)
T = {}
for f in ('tk_101.txt', 'tk_102.txt'):
    for l in open(os.path.join(D, f)):
        if l.startswith('den'): den = float(l.split()[1])
        if l.startswith('b '): _, b, r, k, n, kn = l.split(); T.setdefault(int(b), []).append((float(r), den))
out = []
for b in range(36, 45):
    Ls = [L for L in range(4, 9000, 2) if math.floor(4 * math.log2(L) + 1e-9) == b]
    r = sum(x * d for x, d in T[b]) / sum(d for _, d in T[b])
    out.append((round(math.exp(sum(math.log(L) for L in Ls) / len(Ls)), 1), round(r / (A * sum(L ** -2.23 for L in Ls)), 3)))
json.dump(out, open(os.path.join(H, 'taut_long.json'), 'w')); print(out)
