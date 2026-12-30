"""Theorems 1-3 and Proposition 4 at fixed q (mostly q=1).  Floating point; evidence, not proof."""
import sys, time
import numpy as np
from lib import *

t0 = time.time(); rng = np.random.default_rng(1)


def BW(al, P, q):
    """block values of B_W for any q>0"""
    al = np.asarray(al, float); P = np.asarray(P, float); d = P @ al; rho = al @ d
    h = lambda t: q * (1 - t) ** (-q - 1) - q - q * (q + 1) * t
    p1 = np.sqrt(al * d / rho)
    w, V = np.linalg.eigh(P / np.sqrt(np.outer(d, d)) * np.sqrt(np.outer(al, al)) - np.outer(p1, p1))
    F = V / np.sqrt(al)[:, None]; H = (F * h(w)) @ F.T; J = (F ** 2 * (w * h(w))).sum(1)
    M = ((P / d) @ al) / d                          # M(x) = mean inverse degree of the neighbours
    one = -q * (q + 1) * M / d - J / d
    return q * (q + 1) / np.outer(d, d) + one[:, None] + one[None, :] + 2 * H / np.sqrt(np.outer(d, d))


print('--- Formula (A.1) against eigenvalues')
A, lab = sample_sbm([30, 30], [[.2, .1], [.1, .5]], rng); K, dK, _ = exact_toggle_all(A); err = 0
print('K', K, kemeny_eig(A))
for _ in range(60):
    u, v = rng.choice(60, 2, replace=False); C = A.copy(); C[u, v] = C[v, u] = 1 - A[u, v]
    err = max(err, abs(kemeny_eig(C) - K - dK[u, v]))
print('max error over 60 pairs %.1e' % err)

print('--- Proposition 4(iv): closed two-block form against the general block formula')
mx = 0
for _ in range(2000):
    a_, a, b, c = rng.uniform(.02, .98, 4); M = BW([a_, 1 - a_], [[a, b], [b, c]], 1.); D = two_block(a_, a, b, c)
    mx = max([mx] + [abs(M[i, j] - D[k]) / (1 + abs(M[i, j])) for i, j, k in ((0, 0, 'B11'), (0, 1, 'B12'), (1, 1, 'B22'))])
g = rng.uniform(0, 1, (200000, 4)); D = two_block(g[:, 0], g[:, 1], g[:, 2], g[:, 3])
print('max relative difference %.1e ; max of B(1,2) over 2e5 random parameters %.3f' % (mx, np.nanmax(D['B12'])))

print('--- Theorem 1: F_q(G)-n against the limit, n=1200, q=1/2,1,2')
for al, P in [((.5, .5), [[.2, .5], [.5, .9]]), ((.7, .3), [[.05, .6], [.6, .8]]), ((.5, .5), [[.6, .05], [.05, .6]])]:
    n = 1200; n1 = int(round(n * al[0])); A, lab = sample_sbm([n1, n - n1], P, rng)
    print(al, P, [('%.3f' % (kemeny_eig(A, q) - n), '%.3f' % FW_blocks(al, P, q)) for q in (.5, 1, 2)])

print('--- Proposition 7: n * max over all pairs of the error, q=1')
for n in (200, 400, 800):
    A, lab = sample_sbm([n // 2, n // 2], [[.2, .5], [.5, .9]], rng); K, dK, _ = exact_toggle_all(A)
    print(n, '%.1f' % (n * np.nanmax(abs(n * n * (1 - 2 * A) * dK - BG_all(A)))))

print('--- Theorem 3: block means of n^2 eps dK, and share of ALL pairs of the block with the sign of B_W')
for n, al, a, b, c in [(1000, .5, .05, .5, .9), (1000, .7, .05, .6, .8), (1000, .5, .2, .5, .9), (1000, .5, .6, .05, .6),
                       (1000, .5, .5, .09, .5), (1000, .5, .5, .07, .5), (600, .8, .05, .5, .9), (1000, .8, .05, .5, .9), (2000, .8, .05, .5, .9)]:
    n1 = int(round(al * n)); A, lab = sample_sbm([n1, n - n1], [[a, b], [b, c]], rng); K, dK, _ = exact_toggle_all(A)
    X = n * n * (1 - 2 * A) * dK; D = two_block(al, a, b, c); o = []
    for i, j, k in ((0, 0, 'B11'), (0, 1, 'B12'), (1, 1, 'B22')):
        m = np.outer(lab == i, lab == j) & ~np.eye(n, dtype=bool)
        o.append('%s %.2f: %.2f %.2f %.1f%%' % (k, D[k], X[m & (A == 0)].mean(), X[m & (A == 1)].mean(), 100 * np.mean(np.sign(X[m]) == np.sign(D[k]))))
    print(n, al, (a, b, c), ' | '.join(o))

print('--- Theorem 3, q in {1/2,2,4}, all pairs by the contour formula, n=700')
al = (.6, .4); P = [[.1, .4], [.4, .8]]; n = 700; A, lab = sample_sbm([420, 280], P, rng)
for q, X in zip((.5, 2., 4.), exact_moment_toggle_all(A, [.5, 2., 4.], npts=192)):
    M = BW(al, P, q); X = n * n * X
    print(q, [('%.2f' % M[i, j], '%.2f' % np.nanmean(X[np.outer(lab == i, lab == j)])) for i, j in ((0, 0), (0, 1), (1, 1))])

print('--- Degree-sum rule on Chung-Lu graphs')
for n, name, w in [(1000, 'uniform', rng.uniform(.05, 1, 1000)), (1000, 'two-point', np.where(rng.random(1000) < .7, .15, .9)), (1500, 'uniform', rng.uniform(.05, 1, 1500))]:
    U = rng.random((n, n)); A = np.triu(U < .95 * np.outer(w, w) / w.max() ** 2, 1); A = (A | A.T).astype(float); d = A.sum(1)
    K, dK, _ = exact_toggle_all(A); off = ~np.eye(n, dtype=bool); s = np.add.outer(d, d) / d.mean(); ok = ((1 - 2 * A) * dK > 0) == (s < 1)
    print(n, name, 'min degree %d: right on %.4f of all pairs, %.4f of pairs with |sum/mean-1|>0.1' % (d.min(), ok[off].mean(), ok[off & (abs(s - 1) > .1)].mean()))

print('--- Graphon .1+.8xy, n=1000, stratified types on a 50 x 50 grid')
k = 50; x = (np.arange(k) + .5) / k; P = .1 + .8 * np.outer(x, x); al = np.full(k, 1 / k); n = 1000
A, lab = sample_sbm([n // k] * k, P, rng); K, dK, _ = exact_toggle_all(A); B = BW(al, P, 1.); X = n * n * (1 - 2 * A) * dK; off = ~np.eye(n, dtype=bool)
print('sign right on %.4f of all pairs' % np.mean((X > 0)[off] == (B[lab][:, lab] > 0)[off]))
d = P @ al; print('sum rule %.12f %.12f' % (al @ (P * B) @ al, -2 * al @ (P / np.outer(d, d)) @ al))

print('--- Deterministic graphs')
for N in (601, 1201):
    sq = np.zeros(N, bool); sq[(np.arange(1, N) ** 2) % N] = True
    A = sq[(np.arange(N)[:, None] - np.arange(N)[None, :]) % N].astype(float); np.fill_diagonal(A, 0); K, dK, _ = exact_toggle_all(A); X = N * N * (1 - 2 * A) * dK
    print('Paley', N, 'nonedges %.3f edges %.3f (limit -8)' % (np.nanmean(X[A == 0]), np.nanmean(X[A == 1])))
for l in (301, 302):
    A = np.zeros((700, 700)); A[:l, l:] = 1; A[l:, :l] = 1; print('K_{%d,%d}: n^2 dK inside the first part %.4f' % (l, 700 - l, 700 ** 2 * exact_toggle_all(A)[1][0, 1]))
for n, ls in ((1000, (281, 282, 283, 284, 285)), (200, (56, 57, 58))):
    o = []
    for l in ls:
        A = np.ones((n, n)); A[:l, :l] = 0; np.fill_diagonal(A, 0); o.append((l, '%.4f' % (n * n * exact_toggle_all(A)[1][0, 1])))
    print('complete split graph n=%d' % n, o)
print('time %.0f s' % (time.time() - t0), file=sys.stderr)
