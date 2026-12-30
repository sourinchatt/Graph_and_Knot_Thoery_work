"""Recomputes every simulation number quoted in the paper from the raw output in ../data.
Writes results.json (used by check_paper.py) and prints a summary.   Usage: python3 walker_numbers.py"""
import collections, glob, json, math, os
import numpy as np
from scipy.optimize import minimize, minimize_scalar
from knots_id import decompose

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, '..', 'data')
OUT = collections.OrderedDict()
BETA = 1.624                                   # growth exponent, Wilson 2010


def put(key, value, err=None):
    OUT[key] = value if err is None else [value, err]
    print('%-46s %s%s' % (key, value, '' if err is None else ' +- %s' % err))


# ------------------------------------------------------------------ the walker: run A classifies all loops, run B loops >= 1024
def load_A():
    steps = walks = 0
    bins, knots, runs = collections.defaultdict(lambda: [0, 0]), [], []
    small = np.zeros(65)
    for f in sorted(glob.glob(DATA + '/walks_all/stat_*.txt')):
        for l in open(f):
            q = l.split()
            if q[0] == 'steps':
                steps += int(q[1]); walks += int(q[3])
            elif q[0] == 'small':
                small[1:len(q)] += np.array([float(x) for x in q[1:]])
            elif q[0] == 'bin':
                bins[int(q[1])][0] += int(q[2]); bins[int(q[1])][1] += int(q[3])
    for f in sorted(glob.glob(DATA + '/walks_all/knots_*.txt')):
        cur = []
        for l in open(f):
            q = l.split()
            if q[0] == '#':
                runs.append((int(q[4]), int(q[6]), cur)); cur = []
            else:
                cur.append((int(q[1]), int(q[2]), q[3], int(q[4])))
    knots = [k for r in runs for k in r[2]]
    return steps, walks, bins, knots, runs, small


def load_B():
    steps = walks = 0
    bins, knots, small = collections.defaultdict(lambda: [0, 0, 0]), [], np.zeros(65)
    for f in sorted(glob.glob(DATA + '/walks_long/stat_sc*.txt')):
        for l in open(f):
            q = l.split()
            if q[0] == 'steps':
                steps += int(q[1]); walks += int(q[3])
            elif q[0] == 'small':
                small += np.array([float(x) for x in q[1:]])
            elif q[0] == 'bin':
                for i in range(3):
                    bins[int(q[1])][i] += int(q[2 + i])
    for f in sorted(glob.glob(DATA + '/walks_long/knots_sc*.csv')):
        for l in open(f):
            q = l.strip().split(',')
            if q[0] != 'walk' and len(q) >= 11:
                knots.append((int(q[1]), decompose(int(q[9])), q[2]))
    return steps, walks, bins, knots, small


def summands_A(name, det):
    table = {'3_1': (1, 0), '4_1': (0, 1), '3_1#3_1': (2, 0), '3_1#3_1#3_1': (3, 0), '3_1#4_1': (1, 1)}
    if name in table:
        return table[name]
    if name == 'other':
        x = y = 0
        while det % 3 == 0: det //= 3; x += 1
        while det % 5 == 0: det //= 5; y += 1
        if det == 1: return x, y
    return 0, 0


sA, wA, bA, kA, runsA, smallA = load_A()
sB, wB, bB, kB, smallB = load_B()
put('A steps', sA); put('A walks', wA); put('A knotted', len(kA)); put('B steps', sB); put('B walks', wB); put('B knotted', len(kB))
put('all steps', sA + sB)
kA_long = [k for k in kA if k[1] >= 1024]
put('knotted loops of at least 1024 edges, A+B', len(kA_long) + len(kB))
put('steps per knot, all lengths (A)', sA / len(kA))
put('knots per 1e9 steps (A)', round(len(kA) / sA * 1e9, 1), round(math.sqrt(len(kA)) / sA * 1e9, 1))
L = np.array([k[1] for k in kA])
put('median length of a knotted loop (A)', float(np.median(L)))
put('share of knotted loops above 280000 edges (A)', round(float((L > 280000).mean()), 4))
gaps = np.array([b[0] - a[0] for r in runsA for a, b in zip(r[2], r[2][1:])], float)
put('mean gap between knots', float(gaps.mean())); put('gap standard deviation / mean', round(float(gaps.std() / gaps.mean()), 3))
put('walks whose longest loop is knotted', sum(r[1] > r[0] for r in runsA)); put('mean longest unknotted loop per walk', float(np.mean([r[0] for r in runsA])))
print('runs', len(runsA), 'shortest knotted loop', L.min())

# knotted share by octave, and the maximum-likelihood fit for loops of at least 4096 edges
edge = lambda b, per: 2 ** (b / per)
rows = []
for o in range(5, 25):
    n = sum(bA[b][0] for b in range(4 * o, 4 * o + 4)); k = sum(bA[b][1] for b in range(4 * o, 4 * o + 4))
    if o >= 10:
        n += sum(bB[b][0] for b in range(8 * o, 8 * o + 8)); k += sum(bB[b][1] for b in range(8 * o, 8 * o + 8))
    if n: rows.append((o, n, k))
OUT['octaves'] = [[2 ** o, n, k, k / n, math.sqrt(k * (1 - k / n)) / n] for o, n, k in rows]
for r in OUT['octaves']: print('   %8d %10d %6d  %.4g +- %.1g' % tuple(r))


def mean_in_bin(b, per):                        # loops of the first run: mean length within a bin from the law L^(-1-2/beta)
    Ls = np.arange(math.ceil(edge(b, per) / 2) * 2, edge(b + 1, per), 2.0)
    w = Ls ** (-1 - 2 / BETA)
    return float((Ls * w).sum() / w.sum()) if len(Ls) < 200000 else edge(b + .5, per)


def fit(lo):
    m, n, k = [], [], []
    for b in sorted(bA):
        if b >= 4 * lo and bA[b][0]: m.append(mean_in_bin(b, 4)); n.append(bA[b][0]); k.append(bA[b][1])
    for b in sorted(bB):
        if b >= 8 * lo and bB[b][0]: m.append(bB[b][2] / bB[b][0]); n.append(bB[b][0]); k.append(bB[b][1])
    m, n, k = map(lambda v: np.array(v, float), (m, n, k))
    def nll(q):
        q = np.clip(q, 1e-15, 1 - 1e-12); return -(k * np.log(q) + (n - k) * np.log(1 - q)).sum()
    f1 = lambda t: nll(1 - np.exp(-m / np.exp(t))); r1 = minimize_scalar(f1, bounds=(10, 16), method='bounded')
    h = 1e-3; se = 1 / math.sqrt((f1(r1.x + h) + f1(r1.x - h) - 2 * f1(r1.x)) / h ** 2)
    f2 = lambda t: nll(1 - np.exp(-(m / np.exp(t[0])) ** t[1])); r2 = minimize(f2, [r1.x, 1.], method='Nelder-Mead', options=dict(xatol=1e-6, fatol=1e-6, maxiter=4000))
    H = np.zeros((2, 2)); hs = [1e-2, 1e-3]
    for i in range(2):
        for j in range(2):
            def g(a, b): y = np.array(r2.x, float); y[i] += a * hs[i]; y[j] += b * hs[j]; return f2(y)
            H[i, j] = (g(1, 1) - g(1, -1) - g(-1, 1) + g(-1, -1)) / (4 * hs[i] * hs[j])
    return math.exp(r1.x), math.exp(r1.x) * se, float(r2.x[1]), float(np.sqrt(np.linalg.inv(H)[1, 1]))


N0, eN0, ex, eex = fit(12)
put('N0 (loops >= 4096)', round(N0), round(eN0)); put('exponent of L in the fit', round(ex, 4), round(eex, 4))
for lo in (10, 13, 14, 15): print('   fit from 2^%d:' % lo, ['%.4g' % x for x in fit(lo)])

# trefoils against figure-eights
a = b = 0
for _, ell, name, det in kA:
    if ell >= 4096: x, y = summands_A(name, det); a += x; b += y
for ell, c, _ in kB:
    if ell >= 4096 and c: a += c.count('3_1'); b += c.count('4_1')
put('trefoil summands (loops >= 4096)', a); put('figure-eight summands (loops >= 4096)', b)
put('ratio 3_1/4_1', round(a / b, 1), round(a / b * math.sqrt(1 / a + 1 / b), 1))
def ratio(lo, hi):                              # summands in loops with lo <= length < hi, both runs from 1024 edges on
    a = b = 0
    for _, ell, name, det in kA:
        if lo <= ell < hi: x, y = summands_A(name, det); a += x; b += y
    for ell, c, _ in kB:
        if lo <= ell < hi and c: a += c.count('3_1'); b += c.count('4_1')
    return a, b, round(a / b, 1), round(a / b * math.sqrt(1 / a + 1 / b), 1)
OUT['ratio by length'] = {'%d-%s' % (lo, hi if hi < 1e9 else 'inf'): ratio(lo, hi) for lo, hi in [(1024, 4096)] + [(2 ** o, 2 ** (o + 1)) for o in range(12, 19)] + [(2 ** 19, 1e18)]}
for q in OUT['ratio by length'].items(): print('   ratio 3_1/4_1 in loops of %s edges: %s' % q)

# r(L) for short loops against the exact values of the tree law
exact = {4: 0.084783, 6: 0.051409, 8: 0.033810, 10: 0.025010}
# run A lists the counts for L = 2, 4, 6, ...; run B lists them for L = 0 (number of steps covered), 1, 2, ...
cs = sA + smallB[0]
put('steps with short loops counted (A+B)', cs)
OUT['short loops'] = {}
for e in (2, 4, 6, 8, 10):
    c = smallA[e // 2] + smallB[e]
    OUT['short loops'][str(e)] = [e * c / cs, e * math.sqrt(c) / cs]
    print('   L r(L) at L=%d: %.6f +- %.6f   exact %s' % (e, e * c / cs, e * math.sqrt(c) / cs, exact.get(e)))

# sizes of the knotted pieces (run B, single prime knots)
S = []
for f in sorted(glob.glob(DATA + '/walks_long/sizes_sc*.csv')):
    h = None
    for l in open(f):
        q = l.strip().split(',')
        if q[0] == 'rec': h = q; continue
        r = dict(zip(h, q)); S.append((int(r['L']), r['type'], int(r['a_T']), int(r['status'])))
put('size records', len(S))
OUT['size table'] = []
for lo in (0, 256, 1024, 4096):
    n3 = sum(1 for L_, t, a_, s_ in S if t == '3_1' and s_ == 1 and L_ >= 4096 and a_ >= lo); n4 = sum(1 for L_, t, a_, s_ in S if t == '4_1' and s_ == 1 and L_ >= 4096 and a_ >= lo)
    OUT['size table'].append([lo, n3, n4, n3 / n4, n3 / n4 * math.sqrt(1 / n3 + 1 / n4)]); print('   pieces >= %5d: %6d %4d  %.1f +- %.1f' % tuple(OUT['size table'][-1]))
for thr in (1024, 4096):
    sz = np.array([a_ for L_, t, a_, s_ in S if t == '3_1' and s_ == 1 and L_ >= thr]); print('   loops >=', thr, 'median', np.median(sz), '95% quantile', np.quantile(sz, .95), 'n', len(sz))
sz = np.array([a_ for L_, t, a_, s_ in S if t == '3_1' and s_ == 1])
put('median size of a trefoil piece', float(np.median(sz))); put('95% quantile of trefoil size', float(np.quantile(sz, .95)))
# number of pieces >= a per unit length, from loops of at least 10 a that carry no other knot
bs = sorted(bB); cnt = np.array([bB[b_][0] for b_ in bs], float); sl = np.array([bB[b_][2] for b_ in bs], float); mL = sl / cnt; expo = sl * np.exp(-mL / N0)
def density(t, x, rmin=10):
    c = sum(1 for L_, tt, a_, s_ in S if tt == t and s_ == 1 and a_ >= x and L_ >= rmin * x); E = expo[mL >= rmin * x].sum(); return c / E, math.sqrt(c) / E, c
D = {x: density('3_1', x) for x in (64, 128, 256, 512, 1024, 2048, 4096, 8000, 8192)}
OUT['size density 3_1'] = {str(x): [D[x][0] * x, D[x][1] * x, D[x][2]] for x in D}
for x in D: print('   a>=%5d: a*density %.3e +- %.1e (%d)' % (x, D[x][0] * x, D[x][1] * x, D[x][2]))
for lo, hi in ((64, 256), (256, 1024), (1024, 8000)):
    p = math.log(D[lo][0] / D[hi][0]) / math.log(hi / lo); e = math.sqrt(1 / D[lo][2] + 1 / D[hi][2]) / math.log(hi / lo); put('power of the size law %d-%d' % (lo, hi), round(p, 3), round(e, 3))

# linking of two loops
P = []
for l in open(DATA + '/linking/pairs_A.txt'):
    if l.startswith('BIN'): q = l.split(); ell = float(q[q.index('<L>') + 1])
    elif l.strip().startswith('overlap') and 'E[lk^2]' in l: q = l.split(); P.append((ell, float(q[2]), float(q[4]), float(q[6]), float(q[8])))
OUT['linking'] = P
print('   linking rows in pairs_A:', len(P))
json.dump(OUT, open(os.path.join(HERE, 'results.json'), 'w'), indent=1)
