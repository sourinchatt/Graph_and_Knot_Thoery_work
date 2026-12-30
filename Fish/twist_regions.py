"""Tests of the propositions on diagrams made of twist regions (Sections 2.5 and 8), in exact arithmetic, for random 2-bridge,
pretzel and Montesinos diagrams (alternating and non-alternating) and for connected sums:
(1) v_2 and v_3 of the diagram agree with the formulas in terms of the twist regions;
(2) if no two different regions with odd numbers of crossings are adjacent, then the shorter formulas with P+ - P- and both
    inequalities of the conjecture in Section 1.3 hold;
(3) the formulas for C(2a,2b) and C(2a,b) in Section 1.3.
Needs SnapPy/Spherogram.  Usage: python3 twist_regions.py [SEED]"""
import random, sys
from fractions import Fraction
from math import gcd
from examples import RationalTangle, Y, Ymin, adjacency, gauss, invariants, pretzel, twobridge
def regions(s, t, e, A):
    """crossings that follow each other on both strands, with equal sign and equal neighbours, belong to one region"""
    n = len(e); at = {int(p): i for i in range(n) for p in (s[i], t[i])}; root = list(range(n)); count = {}
    def find(i):
        while root[i] != i: i = root[i]
        return i
    for p in range(2 * n): a, b = at[p], at[(p + 1) % (2 * n)]; count[min(a, b), max(a, b)] = count.get((min(a, b), max(a, b)), 0) + 1
    for (a, b), c in count.items():
        if a != b and c >= 2 and e[a] == e[b] and all(A[a, k] == A[b, k] for k in range(n) if k not in (a, b)): root[find(a)] = find(b)
    g = {}
    for i in range(n): g.setdefault(find(i), []).append(i)
    return list(g.values())
def division(L):
    """adjacency matrix K (K_ii = 1 for type P), numbers of crossings m, signs and numbers chi of the twist regions"""
    s, t, e, tau = gauss(L); A = adjacency(s, t); R = regions(s, t, e, A); k = range(len(R))
    K = [[int(len(R[i]) > 1 and A[R[i][0], R[i][1]]) if i == j else int(A[R[i][0], R[j][0]]) for j in k] for i in k]
    assert all(A[a, b] == K[i][j] for i in k for j in k for a in R[i] for b in R[j] if a != b)
    return K, [len(r) for r in R], [int(e[r[0]]) for r in R], [int(tau[r].sum()) for r in R]
def block_graph(K, m, sg):
    """n^2 F_2 and n^3 F_3 of the block graph"""
    k = range(len(m)); v = [sg[i] * m[i] for i in k]; h = [sum(K[i][j] * v[j] for j in k) for i in k]
    return Fraction(sum(v[i] * h[i] for i in k), 8), Fraction(3 * sum(v[i] * h[i] ** 2 for i in k) - sum(K[i][j] * K[j][l] * K[i][l] * v[i] * v[j] * v[l] for i in k for j in k for l in k), 48)
def formula(K, m, sg, chi):
    """right sides of the two general formulas (exact for every base point, with chi_i the sum of tau over region i)"""
    k = range(len(m)); v = [sg[i] * m[i] for i in k]; F2, F3 = block_graph(K, m, sg)
    v2 = F2 - Fraction(sum(K[i][j] * chi[i] * chi[j] for i in k for j in k), 8)
    v3 = F3 + Fraction(sum(K[i][i] * v[i] for i in k), 48) - Fraction(sum(v[l] * K[i][j] * chi[i] * chi[j] for l in k for i in k for j in k if K[i][l] or K[j][l]), 16)
    return v2, v3
def odd_regions_not_adjacent(K, m): odd = [i for i in range(len(m)) if m[i] % 2]; return not any(K[i][j] for i in odd for j in odd if i != j)
def shorter_formula_and_conjecture(n, v2, v3, K, m, sg):
    """split one crossing, as a region of type R, off every region of type P with an odd number of crossings; then test (2)"""
    K = [r[:] for r in K]; m = m[:]; sg = sg[:]
    for i in range(len(m)):
        if m[i] % 2 and K[i][i]:
            new = K[i][:]; m[i] -= 1; m.append(1); sg.append(sg[i])
            for j, r in enumerate(K): r.append(new[j])
            K.append(new + [0])
    F2, F3 = block_graph(K, m, sg); P, M = (sum(m[i] for i in range(len(m)) if K[i][i] and sg[i] == s) for s in (1, -1)); x = v2 / n ** 2
    return (F2, F3 + Fraction(P - M, 48)) == (v2, v3) and P + M <= n - 1 and abs(v3) < n ** 3 * Y(x) + (n - 1) / 48 + 1e-6 and (16 * v2 < n * n or abs(v3) > n ** 3 * Ymin(x) - 1e-6)
def connected_sum(a, b, s):
    """data (n, v2, v3, K, m, signs) of the connected sum of a and b (s = 1) or of a and the mirror image of b (s = -1)"""
    k, l = len(a[4]), len(b[4]); return a[0] + b[0], a[1] + b[1], a[2] + s * b[2], [r + [0] * l for r in a[3]] + [[0] * k + r for r in b[3]], a[4] + b[4], a[5] + [s * z for z in b[5]]
def diagrams(rng):
    entry = lambda M, even: rng.randint(1, M) * 2 - (rng.random() > even)
    for even in (0.5, 0.8):
        for _ in range(500): yield lambda: twobridge(*[entry(5, even) * rng.choice([1, 1, 1, -1]) for _ in range(rng.randint(1, 6))])
        for _ in range(300): yield lambda: pretzel(*[entry(4, even) * rng.choice([1, 1, -1]) for _ in range(rng.randint(3, 6))])
    def montesinos():
        T = None
        while T is None or rng.random() < .6:
            q = rng.randint(2, 30); p = rng.randint(1, q - 1)
            if gcd(p, q) == 1: X = RationalTangle(p, q); T = X if T is None else T + X
        return T.numerator_closure()
    for _ in range(300): yield montesinos
if __name__ == '__main__':
    rng = random.Random(int(sys.argv[1]) if len(sys.argv) > 1 else 1); knots = bad = kmax = nmax = 0; good = []
    for make in diagrams(rng):
        try: L = make()
        except ZeroDivisionError: continue
        if len(L.link_components) != 1 or len(L.crossings) < 3: continue
        n, v2, v3 = invariants(L); K, m, sg, chi = division(L); knots += 1; bad += formula(K, m, sg, chi) != (v2, v3); kmax = max(kmax, len(m)); nmax = max(nmax, n)
        if odd_regions_not_adjacent(K, m): good.append((n, v2, v3, K, m, sg)); bad += not shorter_formula_and_conjecture(*good[-1])
    print(f'{knots} knots with at most {nmax} crossings and {kmax} twist regions, {len(good)} of them without adjacent odd regions, mismatches: {bad}')
    for _ in range(5000): bad += not shorter_formula_and_conjecture(*connected_sum(rng.choice(good), rng.choice(good), rng.choice((1, -1))))
    bad += sum((lambda r: not (r[1] == -a * b and 2 * abs(r[2]) == a * b * abs(a - b)))(invariants(twobridge(2 * a, 2 * b))) for a in range(1, 9) for b in range(1, 9))
    bad += sum((lambda r: not (r[0] ** 2 - 8 * r[1] == b * b and 48 * abs(r[2]) == 24 * r[0] * r[1] - r[0] ** 3 + b ** 3 + 2 * a))(invariants(twobridge(2 * a, b))) for a in range(1, 9) for b in range(1, 18, 2))
    print('ALL TWIST REGION TESTS PASSED' if bad == 0 else f'{bad} FAILURES'); raise SystemExit(bad > 0)
