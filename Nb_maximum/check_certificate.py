#!/usr/bin/env python3
"""Independent check of output/integer_configs.csv.  Shares no code with integer_configs.py.

(1) The set of configurations is generated again in another way: start from the empty multiset and keep adding one
    segment while 2 + D + S <= N; the set obtained must equal the set of rows of the file.
(2) For every row the multiplier L is checked: every path vertex is treated separately, and the sum of the
    maxima of (gain - L*weight*k) plus L*p*O must be < 2N/11.  This alone proves F < 2N/11 (weak duality);
    the dynamic programme of integer_configs.py is not needed for the proof.
Arithmetic: integers after multiplying by a common denominator."""
import csv
from fractions import Fraction as Q
from math import lcm

def all_multisets(room):
    """multisets of types with t + S <= room  (2 + D + S <= N means t + S <= N - 1)"""
    kinds = [(l, m) for m in range(1, room + 1) for l in range(m + 1) if l + m <= room]
    seen, new = set(), {()}
    while new:
        nxt = set()
        for T in new:
            used = sum(l + m for l, m in T) + len(T)              # t + S; a further segment adds l+m+1
            for (l, m) in kinds:
                if used + l + m + 1 <= room: nxt.add(tuple(sorted(T + ((l, m),))))
        nxt -= seen; seen |= nxt; new = nxt
    return seen

def excluded(T): return len(T) == 1 and (T[0][0] == 0 or T[0] == (1, 1))

def certified(N, T, L):
    S = sum(map(sum, T)); O = N - 1 - len(T) - S
    p = 5 if set(T) == {(0, 1)} else 6
    den = lcm(*range(1, O + 6)) * 4 * L.denominator
    i = lambda x: int(x * den) if (x * den).denominator == 1 else 1 / 0
    half_minus = lambda d: Q(d - 2, 2 * d)
    total = i(L * p * O)
    total += max(i(Q(3, 2) * (half_minus(3 + x) + half_minus(3 + y)) - 2 * L * (x + y)) for x in range(O + 1) for y in range(O + 1) if x + y <= O)
    for _ in range(len(T) - 1): total += max(i(half_minus(4 + k) - 2 * L * k) for k in range(O + 1))
    for l, m in T:
        for own, other in ((l, m), (m, l)):
            for _ in range(own): total += max(i(half_minus(2 + min(3, other) + k) / 2 - L * k) for k in range(O + 1))
    return 11 * total < 2 * N * den, Q(total, den)

def main():
    rows = list(csv.DictReader(open('output/integer_configs.csv'))); have = {}
    for r in rows:
        T = tuple(sorted(tuple(map(int, x.split(','))) for x in r['types'].split()))
        assert (int(r['N']), T) not in have, 'duplicate row'
        have[int(r['N']), T] = r
    want = {(N, T) for N in range(9, 17) for T in all_multisets(N - 1) if not excluded(T)}
    print('rows %d, configurations generated independently %d, sets equal: %s' % (len(have), len(want), want == set(have)))
    bad = 0; tight = None
    for (N, T), r in have.items():
        L = Q(r['multiplier']); ok, U = certified(N, T, L); assert L >= 0 and U == Q(r['dual_value'])
        bad += not ok; tight = min(tight or Q(2 * N, 11) - U, Q(2 * N, 11) - U)
    print('certificates failing: %d; smallest certified slack %s; distinct multipliers used: %d' % (bad, tight, len({r['multiplier'] for r in rows})))
    print('CERTIFICATE VALID' if want == set(have) and not bad else 'FAILED')
main()
