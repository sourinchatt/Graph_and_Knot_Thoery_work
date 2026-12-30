"""Test of Corollary 9.6: for two interlocked cubic grids, n x n x n inside (n+1) x (n+1) x (n+1), the linking index per dual vertex tends to G0/3 = 0.50546,
slowly, because of the walls.  Fits with the terms log(n)/n and 1/n, without and with a further term 1/n^2, estimate the limit.
Usage: python3 interlocked_grids.py [largest n, default 12; 12 takes about 45 seconds]"""
import itertools, time
import numpy as np
import os, sys; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'scripts'))
from entanglement import linking_index

def grid(n, shift):
    idx = {p: k for k, p in enumerate(itertools.product(range(n), repeat=3))}
    E = [(idx[p], idx[tuple(np.add(p, d))]) for p in idx for d in ((1, 0, 0), (0, 1, 0), (0, 0, 1)) if tuple(np.add(p, d)) in idx]
    return np.array(list(idx), float) + shift, np.array(E)

if __name__ == '__main__':
  N = int(sys.argv[1]) if len(sys.argv) > 1 else 12; y = {}
  for n in range(2, N + 1):
    t = time.time(); q, b1, b2 = linking_index(*grid(n + 1, 0.0), *grid(n, 0.5)); y[n] = q / n**3
    print('inner grid %d^3: index %.6f, per dual vertex %.5f, per independent loop of the inner grid %.5f  (%.1f s)' % (n, q, y[n], q / b2, time.time() - t), flush=True)
  for n0 in (4, 6, 8):
    n = np.arange(n0, N + 1.0)
    if len(n) > 4:
      f = [np.ones(len(n)), np.log(n) / n, 1 / n, 1 / n**2]; a, b = (np.linalg.lstsq(np.stack(f[:k], 1), np.array([y[m] for m in n]), rcond=None)[0][0] for k in (3, 4))
      print('fit to n = %d, ..., %d: limit %.4f, with the term 1/n^2 %.4f' % (n0, N, a, b))
