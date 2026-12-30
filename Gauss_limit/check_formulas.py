"""Gauss-diagram formulas for v2, v3 against the Jones polynomial (Kauffman bracket), and v2, a4 against the
Conway polynomial computed from the Alexander matrix in exact rational arithmetic."""
import numpy as np
from fractions import Fraction as F
from curves import gauss
from kd import diagram, jones_vs, v2_pv, v3_pv, Eeps_Etau
from lib import pos, a4, v2, torus
def conway(p, tau, eps):
    """coefficients a_0, a_2, a_4 from the Alexander polynomial"""
    n = len(p); L = 2 * n; over = {}; under = {}
    for i, ((s, t), ta, e) in enumerate(zip(p, tau, eps)):
        o, u = (s, t) if ta * e > 0 else (t, s); over[o] = i; under[u] = i
    arc = np.zeros(L, int); us = sorted(under)            # arc[x]: arc leaving passage x
    for x in range(L): arc[x] = sum(u <= x for u in us) % n
    rows = []
    for o, i in over.items():
        u = next(k for k, v in under.items() if v == i); rows.append((arc[o], arc[u - 1], arc[u], int(eps[i])))
    def det(t):
        M = [[F(0)] * n for _ in range(n)]
        for r, (a, b, c, e) in enumerate(rows):
            if e < 0: b, c = c, b
            M[r][a] += 1 - t; M[r][b] += t; M[r][c] -= 1
        M = [r[:-1] for r in M[:-1]]; d = F(1)
        for i in range(n - 1):
            k = next((k for k in range(i, n - 1) if M[k][i]), None)
            if k is None: return F(0)
            if k != i: M[i], M[k] = M[k], M[i]; d = -d
            d *= M[i][i]
            for k in range(i + 1, n - 1):
                f = M[k][i] / M[i][i]
                if f: M[k] = [x - f * y for x, y in zip(M[k], M[i])]
        return d
    xs = [F(k) for k in range(2, n + 2)]; ys = [det(x) for x in xs]; c = list(ys)   # Newton interpolation
    for j in range(1, n):
        for i in range(n - 1, j - 1, -1): c[i] = (c[i] - c[i - 1]) / (xs[i] - xs[i - j])
    P = [F(0)]
    for i in range(n - 1, -1, -1):
        Q = [F(0)] + P; P = [Q[k] - xs[i] * (P[k] if k < len(P) else 0) for k in range(len(Q))]; P[0] += c[i]
    while P and P[-1] == 0: P.pop()
    while P[0] == 0: P.pop(0)
    s = sum(P); assert abs(s) == 1; P = [x / s for x in P]; assert P == P[::-1] and len(P) % 2 == 1
    m = len(P) // 2; out = {}
    from math import comb
    P = {k - m: x for k, x in enumerate(P)}              # subtract multiples of (t^1/2 - t^-1/2)^(2j)
    for j in range(m, -1, -1):
        a = P[j]; out[2 * j] = a
        for r in range(2 * j + 1): P[j - r] -= a * (-1) ** r * comb(2 * j, r)
    return [out.get(k, F(0)) for k in (0, 2, 4)]
rng = np.random.default_rng(1); tot = b2 = b3 = bE = 0
while tot < 300:
    P = rng.random((int(rng.integers(5, 9)), 2)); X = gauss(P); n = len(X)
    if n < 2 or n > 11: continue
    cr = diagram(P, rng.random(n) < .5); a2, a3, _ = jones_vs(cr); Ee, Et = Eeps_Etau(cr); tot += 1
    b2 += a2 != v2_pv(cr); b3 += a3 != v3_pv(cr); bE += 4 * v2_pv(cr) != Ee - Et
print(f"{tot} random diagrams, n <= 11: mismatches  v2 against Jones {b2},  v3 against Jones {b3},  v2=(E_eps-E_tau)/4 {bE}")
tot = b2 = b4 = nz = mx = 0
while tot < 200:
    X = gauss(rng.random((int(rng.integers(6, 11)), 2))); n = len(X)
    if not 4 <= n <= 18: continue
    p, tau = pos(X); eps = rng.choice([-1, 1], n) if tot % 2 else np.ones(n, int); c = conway(p, tau, eps); r = a4(p, tau, eps)
    tot += 1; mx = max(mx, n); b2 += c[1] != v2(p, tau, eps); b4 += c[2] != r[1]; nz += c[2] != 0
print(f"{tot} random diagrams, n <= {mx} ({nz} with a4 != 0): mismatches  v2 against Alexander {b2},  a4 count against Alexander {b4}")
