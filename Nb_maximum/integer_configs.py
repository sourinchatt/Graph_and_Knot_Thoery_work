#!/usr/bin/env python3
"""Integer configurations with 9 <= N <= 16 (Proposition "finite check"): exact maximum of F and a certificate.

A configuration is (N; multiset of segment types (l,l')), l <= l', l+l' >= 1, with t segments, D = t-1 inner shared
vertices, S = sum(l+l') single vertices and O = N-2-D-S >= 0 outside vertices.  Excluded: t = 1 with type (0,m)
(ab is an edge) and type (1,1) (two common neighbours).  Over integers 0 <= k_v <= O with
    k_a + k_b <= O   and   2(k_a+k_b) + 2 sum k_shared + sum k_single <= p*O,   p = 5 if all types are (0,1), else 6,
F = 3/2(r_a+r_b) + sum r_shared + 1/2 sum r_single is maximised by dynamic programming over fractions.Fraction.

Certificate: a rational multiplier L >= 0 such that
  U(L) = L*p*O + max_{x+y<=O}[e(x)+e(y)-2L(x+y)] + sum_shared max_k[c(k)-2Lk] + sum_single max_k[s_j(k)-Lk] < 2N/11.
Weak duality gives F <= U(L), so one line of the table can be checked by hand.

Output: output/integer_configs.csv.  The file is checked by check_certificate.py and recomputed by max_F_independent.c."""
import csv
from fractions import Fraction as Fr
H, C = Fr(1, 2), Fr(2, 11)
e = lambda k: Fr(3, 2) * (H - Fr(1, 3 + k))
c = lambda k: H - Fr(1, 4 + k)
s = lambda j, k: H * (H - Fr(1, 2 + j + k))

def max_F(js, D, O, p):
    B = p * O; f = [None] * (B + 1)
    for K in range(O + 1):
        if 2 * K <= B: f[2 * K] = max(e(x) + e(K - x) for x in range(K + 1))
    for w, g in [(2, c)] * D + [(1, lambda k, j=j: s(j, k)) for j in js]:
        h = [None] * (B + 1); gv = [g(k) for k in range(O + 1)]
        for b, x in enumerate(f):
            if x is None: continue
            for k in range(min(O, (B - b) // w) + 1):
                y = x + gv[k]
                if h[b + w * k] is None or y > h[b + w * k]: h[b + w * k] = y
        f = h
    return max(x for x in f if x is not None)

def dual(L, js, D, O, p):
    v = L * p * O + max(e(x) + e(y) - 2 * L * (x + y) for x in range(O + 1) for y in range(O + 1 - x))
    v += D * max(c(k) - 2 * L * k for k in range(O + 1))
    for j in set(js): v += js.count(j) * max(s(j, k) - L * k for k in range(O + 1))
    return v

def multiplier(js, D, O, p):
    cand = {Fr(0)} | {(e(k + 1) - e(k)) / 2 for k in range(O)} | {(c(k + 1) - c(k)) / 2 for k in range(O)} \
         | {s(j, k + 1) - s(j, k) for j in set(js) for k in range(O)}
    return min((dual(L, js, D, O, p), L) for L in cand)

def types(total, t, first=(0, 1)):
    if t == 0: yield (); return
    for l in range(first[0], total + 1):
        for m in range(max(l, 1), total - l + 1):
            if (l, m) < first or l + m > total - (t - 1): continue
            for rest in types(total - l - m, t - 1, (l, m)): yield ((l, m),) + rest

def main():
    rows = 0; uncertified = 0; best = None
    with open('output/integer_configs.csv', 'w', newline='') as fh:
        w = csv.writer(fh, lineterminator='\n')
        w.writerow('N t D S O p types j_counts F_max bound slack multiplier dual_value dual_slack'.split())
        for N in range(9, 17):
            nrow = 0; mn = None; md = None
            for t in range(1, N):
                D, room = t - 1, N - 1 - t
                if room < t: break
                for T in types(room, t):
                    if t == 1 and (T[0][0] == 0 or T[0] == (1, 1)): continue
                    js = [min(3, m) for l, m in T for _ in range(l)] + [min(3, l) for l, m in T for _ in range(m)]
                    S = len(js); O = room - S; p = 5 if all(x == (0, 1) for x in T) else 6
                    F = max_F(js, D, O, p); U, L = multiplier(js, D, O, p); b = C * N
                    assert F < b and F <= U
                    uncertified += U >= b
                    w.writerow([N, t, D, S, O, p, ' '.join('%d,%d' % x for x in T), ' '.join(str(js.count(j)) for j in range(4)),
                                F, b, b - F, L, U, b - U])
                    nrow += 1; mn = min(mn or (b - F, T, O), (b - F, T, O)); md = min(md or b - U, b - U)
            rows += nrow; best = min(best or mn, mn)
            print('N=%d configurations=%d smallest slack %s = %.5f at types %s O=%d | smallest certificate slack %.5f' % (N, nrow, mn[0], mn[0], mn[1], mn[2], md), flush=True)
    print('total %d configurations, F_max < 2N/11 in all; smallest slack %s; rows whose multiplier does not certify: %d' % (rows, best[0], uncertified))
if __name__ == '__main__': main()
