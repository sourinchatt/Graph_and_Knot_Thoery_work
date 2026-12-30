"""Table 2 of the paper: explicit knots near the boundary of R.  v_2 and v_3 are computed exactly (integers) from the diagrams
with the formulas of Section 2, and the structure of the twist regions is read off from the diagrams.
Needs SnapPy/Spherogram, numpy and make_figures.py (for Y).  Usage: python3 examples.py"""
import warnings; warnings.filterwarnings('ignore')
from fractions import Fraction
import numpy as np
from spherogram import RationalTangle
from make_figures import Y
def twobridge(*a):
    x = Fraction(a[-1])
    for k in a[-2::-1]: x = k + 1 / x
    return RationalTangle(x.numerator, x.denominator).numerator_closure()
def pretzel(*p):
    T = RationalTangle(1, p[0])
    for k in p[1:]: T = T + RationalTangle(1, k)
    return T.numerator_closure()
def gauss(L):
    """first and second passage, sign and tau of every crossing"""
    comp = L.link_components; assert len(comp) == 1, 'not a knot'; o = {}; u = {}
    for i, ce in enumerate(comp[0]): (u if ce.strand_index in (0, 2) else o)[ce.crossing] = i
    C = list(o); a = np.array([o[c] for c in C]); b = np.array([u[c] for c in C]); e = np.array([c.sign for c in C])
    return np.minimum(a, b), np.maximum(a, b), e, e * np.where(a < b, 1, -1)
def adjacency(s, t): A = (s[:, None] < s) & (s < t[:, None]) & (t[:, None] < t); return (A | A.T).astype(int)
def invariants(L):
    """n, v_2, v_3 by the exact formulas; half = -def/2 is the sum of tau_a tau_b over crossing pairs"""
    s, t, e, tau = gauss(L); A = adjacency(s, t); J = A * np.outer(tau, tau); half = lambda S: int(J[np.ix_(S, S)].sum()) // 2
    h = A @ e; M = A * e; F48 = 3 * int((e * h * h).sum()) - int(np.trace(M @ M @ M)); E = half(np.ones(len(e), bool)); lin = 0
    for i in range(len(e)):
        ins = (s > s[i]) & (t < t[i]); out = (A[i] == 0) & ~ins; out[i] = False; lin += int(e[i]) * (half(ins) + half(out) - E)
    x4 = int((A * np.outer(e, e)).sum()) // 2 - E; y48 = F48 + 6 * lin; assert x4 % 4 == 0 and y48 % 48 == 0
    return len(e), x4 // 4, y48 // 48
def structure(L):
    """twist regions: classes of crossings with the same sign and the same neighbours; type P (pairwise crossing) or R"""
    s, t, e, _ = gauss(L); A = adjacency(s, t); n = len(e); cl = []
    for i in range(n):
        for c in cl:
            j = c[0]; k = [m for m in range(n) if m not in (i, j)]
            if e[i] == e[j] and (A[i, k] == A[j, k]).all(): c.append(i); break
        else: cl.append([i])
    name = [('.' if len(c) == 1 else 'P' if A[c[0], c[1]] else 'R') + ('+' if e[c[0]] > 0 else '-') + str(len(c)) for c in cl]
    return name, [name[a] + '~' + name[b] for a in range(len(cl)) for b in range(a) if A[cl[a][0], cl[b][0]]]
def Ymin(x): s = (16 * x - 1) ** .5; return s * (3 + s * s) / 96
def add(a, b, sign=1): return a[0] + b[0], a[1] + b[1], a[2] + sign * b[2]
def pos(r): return r[0], r[1], abs(r[2])
def row(curve, name, r, f=Y):
    n, v2, v3 = r; x = v2 / n ** 2; print(f'{curve:9s} {name:24s} n={n} v2={v2} v3={v3}  v2/n^2={x:.5f}  v3/n^3={v3 / n ** 3:.6f}  boundary={f(x):.6f}  ratio={v3 / n ** 3 / f(x):.5f}', flush=True)
if __name__ == '__main__':
    print('structure of small members of the families')
    for nm, L in (('C(8,12)', twobridge(8, 12)), ('P(8,7,7,7,7)', pretzel(8, 7, 7, 7, 7)), ('P(8,7,7,7,1)', pretzel(8, 7, 7, 7, 1)), ('P(6,9,9)', pretzel(6, 9, 9)), ('C(8,11,6,10)', twobridge(8, 11, 6, 10)), ('C(8,9)', twobridge(8, 9)), ('T(2,9)', twobridge(9))): print(f'  {nm}:', *structure(L))
    print('Table 2'); T = lambda k: pos(invariants(twobridge(k)))
    row('sigma_inf', 'C(98,202)', pos(invariants(twobridge(98, 202)))); row('sigma_4', 'P(74,57,57,57,57)', pos(invariants(pretzel(74, 57, 57, 57, 57))))
    row('sigma_3', 'P(44,87,87,87,1)', pos(invariants(pretzel(44, 87, 87, 87, 1)))); row('sigma_2', 'P(56,123,125)', pos(invariants(pretzel(56, 123, 125))))
    row('eta', 'T(2,147)#C(54,102)', add(T(147), pos(invariants(twobridge(54, 102))))); row('beta', 'C(60,111,22,110)', pos(invariants(twobridge(60, 111, 22, 110))))
    row('rho', 'C(120,181)', pos(invariants(twobridge(120, 181)))); row('Ymin', 'T(2,221)#mirror T(2,79)', add(T(221), T(79), -1), Ymin)
