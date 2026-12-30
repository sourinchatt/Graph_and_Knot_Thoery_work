"""Exact expansion of v3 in the crossing signs (integer arithmetic) against the Polyak-Viro count."""
import numpy as np
from lib import *
def expansion16(p, tau, eps):
    A = inter(p); J = A * np.outer(tau, tau); E0 = int(J.sum()) // 2; m = A.sum(1); lin = 0; s, t = p[:, 0], p[:, 1]
    for i in range(len(p)):
        ins = (s > s[i]) & (t < t[i]); out = ~ins & (A[i] == 0); out[i] = False
        lin += int(eps[i]) * (int(m[i]) + int(J[np.ix_(ins, ins)].sum() + J[np.ix_(out, out)].sum()) - 2 * E0)
    return 2 * cubic8(p, eps) + lin, lin
def run(name, curves):
    tot = bad = nz = mx = 0; w = 0.
    for X in curves:
        n = len(X)
        if n < 3: continue
        p, tau = pos(X); eps = rng.choice([-1, 1], n); v16, lin = expansion16(p, tau, eps); r = v3(p, tau, eps)
        tot += 1; mx = max(mx, n); nz += r != 0; bad += v16 != 16 * r; w = max(w, abs(lin) / 16 / n ** 2.5)
    print(f"{name}: {tot} diagrams, n <= {mx}, {nz} with v3 != 0, mismatches {bad}, max |linear part|/n^2.5 = {w:.4f}", flush=True)
rng = np.random.default_rng(3)
run("small random polygons", (gauss(rng.random((int(rng.integers(5, 11)), 2))) for _ in range(5000)))
run("large random polygons", (gauss(rng.random((int(rng.integers(14, 40)), 2))) for _ in range(60)))
run("torus shadows T(p,p+1)", (gauss(torus(a, a + 1)) for a in (3, 5, 7, 9, 11, 13)))
