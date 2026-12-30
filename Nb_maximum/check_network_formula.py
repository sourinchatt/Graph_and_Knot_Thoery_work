#!/usr/bin/env python3
"""Floating-point sanity checks (numpy; not part of any proof).
(a) K_E from the 2m x 2m transition matrix against the resistance formula of Lemma "exact formula";
(b) K_V <= 1 + K_E, K_V computed from hitting times;
(c) crossing probability of a block: 1/t - 1 = R(Q);
(d) 297 K/n^3 for two cliques joined by a chain of K4's."""
import random, numpy as np
def arcs(G): return [(u, v) for u in range(len(G)) for v in sorted(G[u])]
def P_of(G):
    A = arcs(G); ix = {a: i for i, a in enumerate(A)}; P = np.zeros((len(A),) * 2)
    for (u, v), i in ix.items():
        for w in G[v]:
            if w != u: P[i, ix[v, w]] = 1 / (len(G[v]) - 1)
    return A, P
def K_E(G):
    A, P = P_of(G); N = len(A); return np.trace(np.linalg.inv(np.eye(N) - P + np.ones((N, N)) / N)) - 1
def K_V(G):
    A, P = P_of(G); N = len(A); tot = 0
    for v in range(len(G)):
        k = [i for i, x in enumerate(A) if x[1] != v]; h = np.zeros(N)
        h[k] = np.linalg.solve(np.eye(len(k)) - P[np.ix_(k, k)], np.ones(len(k)))
        for u in range(len(G)):
            if u != v: tot += len(G[u]) * len(G[v]) / N**2 * (1 + np.mean([h[i] for i, x in enumerate(A) if x[0] == u]))
    return tot
def edges(G): return [(u, v) for u, v in arcs(G) if u < v]
def Rfun(nodes, res):
    """resistance function of a network with resistances >= 0 (0 = contracted)"""
    p = {x: x for x in nodes}
    def f(x):
        while p[x] != x: x = p[x]
        return x
    for x, y, r in res:
        if r == 0: p[f(x)] = f(y)
    ix = {}
    for x in nodes: ix.setdefault(f(x), len(ix))
    L = np.zeros((len(ix),) * 2)
    for x, y, r in res:
        i, j = ix[f(x)], ix[f(y)]
        if i != j: L[i, i] += 1 / r; L[j, j] += 1 / r; L[i, j] -= 1 / r; L[j, i] -= 1 / r
    M = np.linalg.pinv(L); return lambda x, y: (lambda i, j: M[i, i] + M[j, j] - 2 * M[i, j])(ix[f(x)], ix[f(y)])
def connected(n, E):
    c = {0}
    while True:
        new = c | {v for u, v in E if u in c} | {u for u, v in E if v in c}
        if new == c: return len(c) == n
        c = new
def formula(G):
    n, E = len(G), edges(G); m = len(E); r = [(len(a) - 2) / (2 * len(a)) for a in G]
    R = Rfun(list(range(n)) + E, [(x, e, r[x]) for e in E for x in e])
    val = sum(R(e, f) for e in E for f in E) / m + m - .5
    for e in E:
        E2 = [f for f in E if f != e]
        if connected(n, E2): val += .5 / (r[e[0]] + r[e[1]] + Rfun(range(n), [(u, v, r[u] + r[v]) for u, v in E2])(*e))
    return val
def rand(n, p, rng):
    while True:
        G = [set() for _ in range(n)]
        for u in range(n):
            for v in range(u):
                if rng.random() < p: G[u].add(v); G[v].add(u)
        if min(map(len, G)) >= 2 and connected(n, edges(G)) and max(map(len, G)) > 2: return G
def chain(s, k):
    G = []
    def clique(q):
        o = len(G); G.extend({o + i for i in range(q) if i != j} for j in range(q)); return o
    last = clique(s)
    for q in [4] * k + [s]:
        o = clique(q); G[last].add(o); G[o].add(last); last = o + 1
    return G
def crossing(G, a, b):
    """solve for the probability of leaving through b (dummy vertices n, n+1 carry the external edges)"""
    n = len(G); H = [set(x) for x in G]; H[a].add(n); H[b].add(n + 1)
    A = [(u, v) for u in range(n) for v in sorted(H[u])]; ix = {x: i for i, x in enumerate(A)}; M = np.eye(len(A)); y = np.zeros(len(A))
    for (u, v), i in ix.items():
        if v == n + 1: y[i] = 1
        elif v < n:
            for w in H[v]:
                if w != u: M[i, ix[v, w]] -= 1 / (len(H[v]) - 1)
    h = np.linalg.solve(M, y); return np.mean([h[ix[a, w]] for w in H[a] if w != n]), H
if __name__ == '__main__':
    rng = random.Random(1); e1 = e2 = 0; gap = 9e9
    for _ in range(200):
        G = rand(rng.randint(4, 11), rng.uniform(.25, .8), rng); k = K_E(G)
        e1 = max(e1, abs(k - formula(G))); gap = min(gap, 1 + k - K_V(G))
        n = len(G); a, b = rng.sample(range(n), 2); t, H = crossing(G, a, b); r = [.5 - 1 / len(H[v]) for v in range(n)]
        e2 = max(e2, abs(1 / t - 1 - r[a] - r[b] - Rfun(range(n), [(u, v, r[u] + r[v]) for u, v in edges(G)])(a, b)))
    print('200 random graphs: exact formula error < 1e-9: %s; 1+K_E-K_V > 0: %s; crossing formula error < 1e-9: %s' % (e1 < 1e-9, gap > 0, e2 < 1e-9))
    for s, k in [(8, 2), (16, 4), (24, 6), (32, 8)]:
        G = chain(s, k); n = len(G); print('two K_%d and %d copies of K_4, n = %d: 297 K_E/n^3 = %.4f' % (s, k, n, 297 * K_E(G) / n**3), '  297 K_V/n^3 = %.4f' % (297 * K_V(G) / n**3) if n <= 48 else '')
