"""Rebuilds the numbers on the relaxing line from the raw output in data/.  Usage: python3 tables.py"""
import math
import os
import re

HERE = os.path.dirname(os.path.abspath(__file__))
D = lambda name: os.path.join(HERE, '..', 'data', 'relax', name)
SPEEDS = ['0', '0.3', '1', '3', '10', '30', '100', '300']      # moves per vertex and growth step


# ---------------------------------------------------------------- output of relax.cpp
def bin_lengths(b):
    """even ring lengths L with floor(8 log2 L) = b"""
    return [L for L in range(int(2 ** (b / 8)) // 2 * 2, int(2 ** ((b + 1) / 8)) + 3, 2)
            if L >= 4 and math.floor(8 * math.log2(L) + 1e-9) == b]


def read_relax(name):
    exact, bins = {}, {}
    for line in open(D(name)):
        q = line.split()
        if q[0] == '#':
            steps, kept = float(q[q.index('steps') + 1]), int(q[q.index('M') + 1])
            assert q[-1] == '1', 'line was broken'
        elif q[0] == 'E':
            exact[int(q[1])] = float(q[2])
        elif q[0] == 'B':
            bins[int(q[1])] = float(q[2])
    return dict(steps=steps, kept=kept, exact=exact, bins=bins)


def mean_rate(r, lo, hi):
    """rings per step, averaged over the even lengths lo..hi, and its relative error"""
    if hi <= 64:
        c, n = sum(r['exact'].get(L, 0) for L in range(lo, hi + 1, 2)), (hi - lo) // 2 + 1
    else:
        c = n = 0
        for b, k in r['bins'].items():
            Ls = bin_lengths(b)
            if Ls and Ls[0] >= lo and Ls[-1] <= hi:
                c, n = c + k, n + len(Ls)
    return (c / r['steps'] / n, 1 / math.sqrt(c)) if c else (float('nan'), 9)


def edges_in_short_rings(r, cut=128):
    """edges per step taken off by rings shorter than cut, and the error"""
    s = sum(L * c for L, c in r['exact'].items() if L < 64)
    v = sum(L * L * c for L, c in r['exact'].items() if L < 64)
    for b, c in r['bins'].items():
        Ls = bin_lengths(b)
        if not Ls or Ls[-1] < 64 or Ls[0] >= cut:
            continue
        c -= sum(r['exact'].get(L, 0) for L in Ls if L < 64)
        Ls = [L for L in Ls if L >= 64]
        w = [L ** -2.2 for L in Ls]
        s += c * sum(a * q for a, q in zip(Ls, w)) / sum(w)
        v += c * sum(a * a * q for a, q in zip(Ls, w)) / sum(w)
    return s / r['steps'], math.sqrt(v) / r['steps']


# ---------------------------------------------------------------- output of taut.cpp
def read_rings(name):
    """ring length -> rings per step ('pull' output is per step already, 'free' output is counts)"""
    rings, steps = {}, 1.0
    for line in open(D(name)):
        q = line.split()
        if q[:2] == ['#', 'free']:
            steps = float(q[q.index('steps') + 1])
        elif q[0] == 'L':
            rings[int(q[1])] = float(q[2])
    if steps == 1.0 or name.startswith('p'):
        return rings
    return rings if max(rings.values()) < 1 else {L: c / steps for L, c in rings.items()}


GROUPS = [(4, 4), (6, 6), (8, 10), (12, 16), (18, 24), (26, 40), (42, 64), (64, 90), (92, 126), (128, 180), (182, 254), (256, 362), (364, 510)]

runs = {k: read_relax('k%s.txt' % k) for k in SPEEDS}
frozen = runs['0']
taut = read_rings('p4000_0.0505.txt')
print('1. Ring frequency relative to the frozen line (only rings up to about half the kept length)')
print('   length     ' + ''.join('%15s' % (k + ' moves') for k in SPEEDS[1:]) + '   completely relaxed, held ends')
for lo, hi in GROUPS:
    r0, e0 = mean_rate(frozen, lo, hi)
    cells = []
    for k in SPEEDS[1:]:
        x, e = mean_rate(runs[k], lo, hi)
        cells.append('%8.3f(%4.1f%%)' % (x / r0, 100 * math.hypot(e, e0)) if lo <= runs[k]['kept'] / 2 else '%15s' % '-')
    n = (hi - lo) // 2 + 1
    print('  %4d-%4d   ' % (lo, hi) + ''.join(cells) + '   %.3f' % (sum(taut.get(L, 0) for L in range(lo, hi + 1, 2)) / n / r0))

print('\n2. Edges per step taken off by rings of 128 edges or more (budget: all rings together take off 1)')
s0, e0 = edges_in_short_rings(frozen)
print('   frozen line %.4f' % (1 - s0))
for k in SPEEDS[1:]:
    s, e = edges_in_short_rings(runs[k])
    q = (1 - s) / (1 - s0)
    print('   %5s moves  %.4f   relative %.3f +- %.3f' % (k, 1 - s, q, math.hypot(e, q * e0) / (1 - s0)))

print('\n3. Complete relaxation: edges lost per step')
for name in ('s0a.txt', 's0b.txt', 'p3000_0.01.txt', 'p3000_0.02.txt', 'p3000_0.03.txt', 'p3000_0.05.txt', 'p3000_0.08.txt', 'p4000_0.0505.txt'):
    for line in open(D(name)):
        if line.startswith('# pull'):
            q = line.split()
            print('   %5s edges, force %-7s loss %s +- %s, distance per edge %s' % (q[3], q[5], q[11], q[13], q[9]))
for name in ('free_5.txt', 'free_20.txt', 'free_80.txt', 'free_80b.txt'):
    q = open(D(name)).readline().split()
    print('   free ends, %2s moves per step: mean length %s +- %s, 99%% below %s' % (q[3], q[8], q[10], q[16]))


# ---------------------------------------------------------------- knots
def read_odds(names):
    out = []
    for name in names:
        for line in open(D(name)):
            m = re.search(r'L (\d+) share (\S+) \+- (\S+)', line)
            if m:
                out.append((int(m[1]), float(m[2]), float(m[3])))
    return sorted(out)


def odds(L, table):
    if L < 24:
        return 0.0
    k = 0
    while k < len(table) - 2 and L > table[k + 1][0]:
        k += 1
    (a, pa, _), (b, pb, _) = table[k], table[k + 1]
    t = math.log(L / a) / math.log(b / a)
    return math.exp(math.log(pa) + t * math.log(pb / pa))


closed, tailed = read_odds(['rk_a.txt', 'rk_b.txt', 'rk_c.txt']), read_odds(['rt_a.txt', 'rt_b.txt'])
both = [(p, q) for p in closed for q in tailed if p[0] == q[0]]
w = [(q[1] / p[1], math.hypot(p[2] / p[1], q[2] / q[1]) * q[1] / p[1]) for p, q in both]
tail = sum(x / e ** 2 for x, e in w) / sum(1 / e ** 2 for _, e in w)
print('\n4. Knotting odds of a ring still attached to the line, relative to a closed polygon: %.2f +- %.2f' % (tail, 1 / math.sqrt(sum(1 / e ** 2 for _, e in w))))
tailed += [(L, p * tail, e) for L, p, e in closed if L > tailed[-1][0]]


def knots(rings, table):
    return sum(c * odds(L, table) for L, c in rings.items())


print('\n5. Knots per billion steps')
for label, name in (('held ends', 'p4000_0.0505.txt'), ('free ends, 20 moves', 'free_20.txt'), ('free ends, 80 moves', 'free_80.txt'), ('free ends, 80 moves', 'free_80b.txt')):
    rings = read_rings(name)
    k, v = knots(rings, tailed), 0
    for i in range(len(tailed)):
        moved = tailed[:i] + [(tailed[i][0], tailed[i][1] + tailed[i][2], 0)] + tailed[i + 1:]
        v += (knots(rings, moved) - k) ** 2
    acc = 0
    for L in sorted(rings):
        acc += rings[L] * odds(L, tailed)
        if acc >= 0.99 * k:
            break
    print('   %-20s %.0f +- %.0f, 99%% of them in rings of at most %d edges' % (label, 1e9 * k, 1e9 * math.sqrt(v), L))
x = []
for name in ('tk_1.txt', 'tk_101.txt', 'tk_102.txt'):
    q = open(D(name)).readline().split()
    x.append((float(q[q.index('knots/step') + 1]), float(q[q.index('knots/step') + 3])))
s = sum(1 / e ** 2 for _, e in x)
print('   %-20s %.0f +- %.0f' % ('held ends, direct', 1e9 * sum(a / e ** 2 for a, e in x) / s, 1e9 / math.sqrt(s)))
bins, steps = {}, 0
for name in ('stat_first_101.txt', 'stat_first_202.txt'):
    for line in open(os.path.join(HERE, '..', 'data', 'walks_all', name.replace('stat_first_', 'stat_'))):
        q = line.split()
        if q[0] == 'steps':
            steps += float(q[1])
        if q[0] == 'bin':
            c = bins.setdefault(int(q[1]), [0, 0])
            c[0], c[1] = c[0] + int(q[2]), c[1] + int(q[3])
total, acc = sum(k for _, k in bins.values()), 0
for b in sorted(bins):
    acc += bins[b][1]
    if acc >= 0.9 * total:
        break
print('   %-20s %.0f +- %.0f, one in ten in rings of more than %d edges' % ('frozen line', 1e9 * total / steps, 1e9 * math.sqrt(total) / steps, 2 ** ((b + 1) / 4)))
r = []
for b in range(24, 46):
    n, k = bins[b]
    q = odds(2 ** ((b + .5) / 4), tailed) / (k / n)
    r.append((q, q / math.sqrt(k)))
print('   relaxed ring against frozen ring of the same length (64 to 2,900 edges): %.2f times as likely to be knotted' % (sum(a / e ** 2 for a, e in r) / sum(1 / e ** 2 for _, e in r)))
