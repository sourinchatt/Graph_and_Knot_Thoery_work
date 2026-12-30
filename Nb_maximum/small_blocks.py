#!/usr/bin/env python3
"""Blocks with 3 <= N <= 8 vertices: exact values of R(Q) (Proposition "small blocks").

Class enumerated
  * graphs: connected simple graphs on N vertices with minimum degree >= 2 (degree inside Q),
    one representative per isomorphism class, read from data/graphs_n3-8_mindeg2.g6 (graph6 format);
  * terminals: all unordered pairs {a,b}, a != b (no reduction by automorphisms);
  * removed: pairs separated by a bridge of Q.
Conventions: d_v = degree inside Q, plus 1 at a and plus 1 at b (external edges); r_v = 1/2 - 1/d_v;
edge uv has resistance r_u + r_v (0 is allowed: such an edge is contracted; parallel conductances add up);
R(Q) = r_a + R_eff(a,b) + r_b.

All arithmetic uses fractions.Fraction.  R_eff is computed by star-mesh elimination.  With --crosscheck it is
computed a second time as a ratio of two determinants (matrix-tree theorem, Gaussian elimination over Q).

Output: output/small_blocks_summary.json and output/small_blocks_values.csv.gz (one line per block)."""
import sys, json, gzip, io
from fractions import Fraction as Fr
H, C = Fr(1, 2), Fr(2, 11)

def graph6(s):
    n = ord(s[0]) - 63
    bits = ''.join(format(ord(c) - 63, '06b') for c in s[1:])
    pairs = [(i, j) for j in range(1, n) for i in range(j)]
    return n, [p for p, b in zip(pairs, bits) if b == '1']

def comps(n, E):
    p = list(range(n))
    def f(x):
        while p[x] != x: x = p[x]
        return x
    for u, v in E: p[f(u)] = f(v)
    return [f(x) for x in range(n)]

def contracted(n, E, a, b):
    d = [0] * n
    for u, v in E: d[u] += 1; d[v] += 1
    d[a] += 1; d[b] += 1
    r = [H - Fr(1, x) for x in d]
    cl = comps(n, [(u, v) for u, v in E if r[u] + r[v] == 0])
    W = {x: {} for x in set(cl)}
    for u, v in E:
        x, y = cl[u], cl[v]
        if x != y: W[x][y] = W[y][x] = W[x].get(y, 0) + 1 / (r[u] + r[v])
    return r[a] + r[b], cl[a], cl[b], W

def R_starmesh(n, E, a, b):
    tot, A, B, W = contracted(n, E, a, b)
    if A == B: return tot
    for z in [z for z in W if z not in (A, B)]:
        nb = W.pop(z); s = sum(nb.values()); K = list(nb)
        for x in K: del W[x][z]
        for i, x in enumerate(K):
            for y in K[:i]: W[x][y] = W[y][x] = W[x].get(y, 0) + nb[x] * nb[y] / s
    return tot + 1 / W[A][B]

def det(M):
    M = [r[:] for r in M]; D = Fr(1)
    for i in range(len(M)):
        p = next((k for k in range(i, len(M)) if M[k][i] != 0), None)
        if p is None: return Fr(0)
        if p != i: M[i], M[p] = M[p], M[i]; D = -D
        D *= M[i][i]
        for k in range(i + 1, len(M)):
            q = M[k][i] / M[i][i]
            if q:
                for l in range(i, len(M)): M[k][l] -= q * M[i][l]
    return D

def R_det(n, E, a, b):
    tot, A, B, W = contracted(n, E, a, b)
    if A == B: return tot
    def minor(rem):
        V = [x for x in W if x not in rem]
        return det([[sum(W[x].values()) if x == y else -W[x].get(y, Fr(0)) for y in V] for x in V])
    return tot + minor((A, B)) / minor((A,))

def main():
    cross = '--crosscheck' in sys.argv
    byN = {}
    for s in open('data/graphs_n3-8_mindeg2.g6').read().split(): byN.setdefault(ord(s[0]) - 63, []).append(s)
    out, buf, total = [], io.StringIO(), 0
    buf.write('N,graph6,a,b,R\n')
    for n in sorted(byN):
        vals = []; removed = 0
        for s in byN[n]:
            _, E = graph6(s)
            br = [e for e in E if len(set(comps(n, [f for f in E if f != e]))) > 1]
            cc = comps(n, [e for e in E if e not in br])
            for a in range(n):
                for b in range(a + 1, n):
                    if cc[a] != cc[b]: removed += 1; continue
                    R = R_starmesh(n, E, a, b)
                    if cross: assert R == R_det(n, E, a, b), (s, a, b)
                    vals.append((R, s, a, b)); buf.write('%d,%s,%d,%d,%s\n' % (n, s, a, b, R))
        assert all(R <= C * n for R, *_ in vals), 'VIOLATION'
        mx = max(vals)[0]; eq = [v for v in vals if v[0] == C * n]
        strict = max(R for R, *_ in vals if R < C * n); total += len(vals)
        out.append(dict(N=n, graphs=len(byN[n]), pairs=len(byN[n]) * n * (n - 1) // 2, removed_bridge=removed,
            blocks=len(vals), bound=str(C * n), max_R=str(mx),
            maximisers=[[s, a, b] for R, s, a, b in vals if R == mx],
            equality_cases=[[s, a, b] for R, s, a, b in eq],
            largest_R_below_bound=str(strict), min_gap_per_vertex_excluding_equality=str(C - strict / n)))
        print('N=%d graphs=%d pairs=%d removed=%d blocks=%d max R=%s (%.4f) bound=%s (%.4f) maximisers=%d equality=%d gap/N=%.5f'
              % (n, len(byN[n]), out[-1]['pairs'], removed, len(vals), mx, mx, C * n, C * n, len(out[-1]['maximisers']), len(eq), C - strict / n), flush=True)
    print('total blocks', total, '| R <= 2N/11 in every case | equality graphs', sorted({s for o in out for s, *_ in o['equality_cases']}),
          '| determinant cross-check', 'passed' if cross else 'not run')
    json.dump(dict(total_blocks=total, rows=out), open('output/small_blocks_summary.json', 'w'), indent=1)
    with open('output/small_blocks_values.csv.gz', 'wb') as f:
        with gzip.GzipFile(filename='', mode='wb', fileobj=f, mtime=0) as g: g.write(buf.getvalue().encode())
if __name__ == '__main__': main()
