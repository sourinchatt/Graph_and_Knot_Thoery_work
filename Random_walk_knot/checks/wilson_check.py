"""Test of the meaning of the weight w (end of Section 5.1): in Wilson's algorithm an oriented cycle g is popped 6^{-|g|} det G[g] times on average,
and the number of times is geometric.
Box 4x4x4 with wired (killing) boundary.  Usage: python3 wilson_check.py <runs>"""
import numpy as np, random, collections, sys, itertools
N = 4; idx = {p: i for i, p in enumerate(itertools.product(range(N), repeat=3))}; D = [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)]
nb = [[idx.get((p[0] + d[0], p[1] + d[1], p[2] + d[2]), -1) for d in D] for p in idx]; n = N ** 3
P = np.zeros((n, n))
for i in range(n):
    for j in nb[i]:
        if j >= 0: P[i, j] += 1 / 6
G = np.linalg.inv(np.eye(n) - P)
def canon(c): k = c.index(min(c)); return tuple(c[k:] + c[:k])
def cycles(L):
    """all oriented cycles with L edges in the box, each listed from its smallest vertex"""
    out = []
    def go(path):
        if len(path) == L:
            if path[0] in nb[path[-1]]: out.append(tuple(path))
            return
        for w in nb[path[-1]]:
            if w > path[0] and w not in path: go(path + [w])
    for v in range(n): go([v])
    return out
exact = lambda c: 6.0 ** -len(c) * np.linalg.det(G[np.ix_(c, c)])
T = int(sys.argv[1]); rnd = random.Random(3).randrange; tot = collections.Counter(); sq = collections.Counter(); hist = collections.defaultdict(collections.Counter)
for t in range(T):
    done = [False] * n; pop = collections.Counter()
    for s in range(n):
        if done[s]: continue
        path = [s]; pos = {s: 0}; v = s
        while True:
            w = nb[v][rnd(6)]
            if w < 0 or done[w]: break
            if w in pos:
                i = pos[w]; pop[canon(path[i:])] += 1
                for u in path[i + 1:]: del pos[u]
                del path[i + 1:]
            else: pos[w] = len(path); path.append(w)
            v = w
        for u in path: done[u] = True
    per = collections.Counter()
    for c, k in pop.items():
        tot[c] += k; per[len(c)] += k; per['edges'] += len(c) * k
        if len(c) <= 4: hist[c][k] += 1
    for q, k in per.items(): sq[q] += k * k
err = lambda q, m: np.sqrt(max(sq[q] / T - m * m, 0) / T)
m = sum(len(c) * k for c, k in tot.items()) / T; print('popped edges per run: simulation %.4f +- %.4f, exact tr(G) - n = %.4f' % (m, err('edges', m), np.trace(G) - n))
for L in (2, 4, 6):
    cs = cycles(L); m = sum(tot[c] for c in cs) / T; print('all %d oriented cycles with %d edges, popped per run: simulation %.4f +- %.4f, exact %.4f' % (len(cs), L, m, err(L, m), sum(map(exact, cs))))
for c in (cycles(2)[0], cycles(4)[0]):
    q = exact(c); h = hist[c]; print(c, 'mean: simulation %.5f, exact %.5f; P(1, 2, 3 times): simulation' % (tot[c] / T, q), [round(h[k] / T, 5) for k in (1, 2, 3)], 'geometric law', [round((q / (1 + q)) ** k / (1 + q), 5) for k in (1, 2, 3)])
