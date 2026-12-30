"""Theorem 5 (growing moments) on G(n,p): all pairs, no sampling of pairs.
Floating point; evidence, not proof."""
import csv, sys, time
import numpy as np
from scipy.special import iv
from scipy.stats import norm
from lib import *

t0 = time.time()
rng = np.random.default_rng(2026)

# 0. the contour formula against direct eigenvalues
n = 200; A = gnp(n, .5, rng); qs = [1., 5., 14., 40.]
D = exact_moment_toggle_all(A, qs)
F = [kemeny_eig(A, q) for q in qs]; worst = np.zeros(len(qs))
for _ in range(200):
    u, v = rng.choice(n, 2, replace=False); B = A.copy(); B[u, v] = B[v, u] = 1 - A[u, v]
    e = 1 - 2 * A[u, v]
    for k, q in enumerate(qs):
        worst[k] = max(worst[k], abs(D[k][u, v] - e * (kemeny_eig(B, q) - F[k])) / np.nanmedian(abs(D[k])))
print('contour formula vs eigenvalues, max error / median effect, 200 pairs:', ['%.1e' % w for w in worst])

# 1. constants: Bessel formula vs quadrature vs Chebyshev series
x_, w_ = np.polynomial.chebyshev.chebgauss(400)
for p, c in ((.5, 1.), (.3, 2.)):
    s = np.sqrt((1 - p) / p); x = 2 * s * x_; w = w_ * 2 / np.pi * (1 - x_ ** 2)
    f = np.exp(c * x); a = (w * x * f).sum() / s ** 2; V = (w * f * f).sum() - (w * f).sum() ** 2 - s * s * a * a
    ser = sum(((k + 1) * iv(k + 1, 2 * s * c) / (s * c)) ** 2 for k in range(2, 60))
    print('constants p=%.1f c=%g: alpha %.12f %.12f  V %.12f %.12f %.12f' % (p, c, limit_constants(c, p)[0], a, limit_constants(c, p)[1], V, ser))

# 2. onset near q*: number of Braess pairs, five graphs
n, p = 1200, .5; qst = np.sqrt(n / np.log(n)) / (2 * (1 - p)); fac = (.6, .8, 1., 1.2, 1.5, 2.)
print('onset n=%d p=%.1f q*=%.2f' % (n, p, qst))
for rep in range(5):
    A = gnp(n, p, rng); X = exact_moment_toggle_all(A, [f * qst for f in fac], npts=48); iu = np.triu_indices(n, 1)
    print('  graph', rep, 'Braess (nonedges, edges) at q/q* =', fac, [(int(((x > 0) & (A == 0))[iu].sum()), int(((x > 0) & (A == 1))[iu].sum())) for x in X])

# 3. limiting fractions and law
rows = []
cs = [.5, 1., 1.5, 2., 3., 4.]
for p in (.3, .5):
    for n in (400, 1600):
        A = gnp(n, p, rng); X = exact_moment_toggle_all(A, [c * np.sqrt(n) for c in cs])
        off = ~np.eye(n, dtype=bool); ne = off & (A == 0); ed = off & (A == 1)
        for c, x in zip(cs, X):
            al, V, th = limit_constants(c, p); Y = p * n * x
            rows.append([p, n, c, norm.sf(th), (x[ne] > 0).mean(), (x[ed] > 0).mean(), -c * al / p, Y[ne].mean(), Y[ed].mean(), 2 * c * np.sqrt(V), Y[ne].std(), Y[ed].std()])
            print('p=%.1f n=%4d c=%.1f | fraction: limit %.3f nonedges %.3f edges %.3f | mean: limit %9.2f nonedges %9.2f edges %9.2f | sd: limit %9.2f nonedges %9.2f edges %9.2f' % tuple(rows[-1]))
with open('fractions.csv', 'w', newline='') as fh:
    wr = csv.writer(fh, lineterminator='\n'); wr.writerow('p n c limit nonedges edges mean_limit mean_nonedges mean_edges sd_limit sd_nonedges sd_edges'.split())
    wr.writerows([['%.6g' % v for v in r] for r in rows])
print('time %.0f s' % (time.time() - t0), file=sys.stderr)
