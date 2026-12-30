"""The conjecture of Section 1.3 of the paper for the prime knots with at most 14 crossings and all their connected sums with at most 22
crossings (not part of any proof).  Needs SnapPy with its knot tables, numpy, scipy.  Usage: python3 tables.py [CORES]"""
import warnings; warnings.filterwarnings('ignore')
import os, sys; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from multiprocessing import Pool
import snappy
from examples import invariants, Y, Ymin
def job(a):
    n, i, j = a; T = snappy.HTLinkExteriors(knots_vs_links='knots', crossings=n); r = []
    for M in T[i:j]: m, v2, v3 = invariants(M.link()); assert m == n; r.append((v2, abs(v3)))
    return r
if __name__ == '__main__':
    cores = int(sys.argv[1]) if len(sys.argv) > 1 else os.cpu_count(); prime = {}; knots = 0
    for n in range(3, 15):
        N = len(snappy.HTLinkExteriors(knots_vs_links='knots', crossings=n)); step = max(1, N // 64); knots += N
        with Pool(cores) as P: values = sum(P.imap_unordered(job, [(n, i, min(N, i + step)) for i in range(0, N, step)]), [])
        assert sum(8 * v2 == n * n - 1 for v2, v3 in values) == n % 2; prime[n] = set(values)  # only T(2,n) has v2 = (n^2-1)/8
    points = {0: {(0, 0)}}; total = 0; outer = even = -9.; gap = 9e9
    for n in range(1, 23):
        S = points[n] = {(a + c, s * b + d) for k in range(3, min(n, 14) + 1) for a, b in prime[k] for s in (1, -1) for c, d in points[n - k]}
        total += len(S); cache = {}
        for v2, v3 in S:
            x = v2 / n ** 2; f = cache.setdefault(v2, n ** 3 * Y(x)) if v2 not in cache else cache[v2]; d = abs(v3) - f; outer = max(outer, d - (n - 1) / 48)
            if d - (n - 1) / 48 > -1e-6 and n > 1: assert 8 * v2 == n * n - 1 and 24 * abs(v3) == n * (n * n - 1), 'equality not only for T(2,n)'
            if n % 2 == 0: even = max(even, d)  # for even n the inequality holds without the last term
            if 16 * v2 > n * n: gap = min(gap, abs(v3) - n ** 3 * Ymin(x))
    print(f'{knots} prime knots; {total} points (n, v2, v3) with connected sums; outer {outer:.6f}, even n without the last term {even:.6f}, gap {gap:.6f}')
    print('NO COUNTEREXAMPLE' if outer < 1e-6 and even < 1e-6 and gap > -1e-6 else 'COUNTEREXAMPLE')
