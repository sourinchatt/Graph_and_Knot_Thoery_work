"""Statistics of the walker from all three runs, with errors that are computed from independent walks.
Reads ../data/walks_all (run 1), ../data/walks_long (run 2) and ../data/walks_run3 (run 3), writes run3.json.
Usage: python3 run3_numbers.py

Errors.  The loops of one walk are not independent of each other, so whole walks are the units: every error below is the
cluster-robust (sandwich) error with one cluster per walk.  For comparison the error that treats all loops as independent is
printed too.  Runs 1 and 2 stored the number of all loops only in total; there the exposure (the sum of the lengths of the unknotted
loops) of a walk is replaced by its mean over the walks of the run."""
import collections, csv, glob, json, math, os
import numpy as np
from scipy.optimize import brentq, minimize
from knots_id import decompose

HERE = os.path.dirname(os.path.abspath(__file__)); DATA = os.path.join(HERE, '..', 'data'); OUT = collections.OrderedDict()
BETA = 1.624; LO = 4096


def put(key, *v):
    OUT[key] = v[0] if len(v) == 1 else list(v); print('%-52s %s' % (key, OUT[key]))


def summands(det, d1=None, name=None):
    if d1 is not None:
        c = decompose(d1); return (c.count('3_1'), c.count('4_1')) if c else (0, 0)
    table = {'3_1': (1, 0), '4_1': (0, 1), '3_1#3_1': (2, 0), '3_1#3_1#3_1': (3, 0), '3_1#4_1': (1, 1)}
    if name in table: return table[name]
    if name == 'other':
        x = y = 0
        while det % 3 == 0: det //= 3; x += 1
        while det % 5 == 0: det //= 5; y += 1
        if det == 1: return x, y
    return 0, 0


# ---------------------------------------------------------------- one dictionary per walk: knotted loops (L, trefoils, figure-eights) and exposure
def run1():
    W = []; sl = 0.
    for f in sorted(glob.glob(DATA + '/walks_all/knots_*.txt')):
        cur = []
        for l in open(f):
            q = l.split()
            if q[0] == '#': W.append(cur); cur = []
            else: cur.append((int(q[2]),) + summands(int(q[4]), name=q[3]))
    bins = collections.Counter()
    for f in glob.glob(DATA + '/walks_all/stat_*.txt'):
        for l in open(f):
            q = l.split()
            if q[0] == 'bin': bins[int(q[1])] += int(q[2])
    def mean_len(b):                           # quarter octaves; law L^(-1-2/beta) inside a bin
        Ls = np.arange(math.ceil(2 ** (b / 4) / 2) * 2, 2 ** ((b + 1) / 4), 2.); w = Ls ** (-1 - 2 / BETA); return float((Ls * w).sum() / w.sum()) if len(Ls) < 2e5 else 2 ** ((b + .5) / 4)
    tot = sum(n * mean_len(b) for b, n in bins.items() if b >= 48); nl = sum(n for b, n in bins.items() if b >= 48)
    return W, tot, nl, 2e8 * len(W)


def run2():
    W = collections.defaultdict(list); tot = 0.; nl = 0; steps = walks = 0
    for f in sorted(glob.glob(DATA + '/walks_long/stat_sc*.txt')):
        for l in open(f):
            q = l.split()
            if q[0] == 'steps': steps += int(q[1]); walks += int(q[3])
            elif q[0] == 'bin' and int(q[1]) >= 96: tot += int(q[4]); nl += int(q[2])
    for f in sorted(glob.glob(DATA + '/walks_long/knots_sc*.csv')):
        for r in csv.DictReader(open(f)): W[f, int(r['walk'])].append((int(r['L']),) + summands(0, d1=int(r['d1'])))
    W = list(W.values()); W += [[]] * (walks - len(W)); return W, tot, nl, steps


FULL = {}
def tags(): return sorted(os.path.basename(f)[6:-4] for f in glob.glob(DATA + '/walks_run3/walks_*.csv'))


# Run 3 consists of three processes: m1, m2 and m3.  m1 was stopped by the operating system for lack of memory (another program had used it up).
# Its 421 completed walks are used, the unfinished ones are left out; m3 replaced it with a new seed.  Only completed walks are ever counted.
def run3():
    W, S, N, rec, steps, bins = [], [], [], [], 0, np.zeros((224, 3))
    for t in tags():
        rows = list(csv.DictReader(open(DATA + '/walks_run3/walks_%s.csv' % t))); full = {int(r['walk']) for r in rows}
        K = collections.defaultdict(list)
        for r in csv.DictReader(open(DATA + '/walks_run3/knots_%s.csv' % t)):
            if r['epoch'] is not None and int(r['walk']) in full: K[int(r['walk'])].append((int(r['L']),) + summands(0, d1=int(r['d1'])))
        for l in open(DATA + '/walks_run3/stat_%s.txt' % t):
            q = l.split()
            if q[0] == 'bin': bins[int(q[1])] += [int(x) for x in q[2:5]]
        tot = np.array([[sum(int(r['%s%d' % (c, o)]) for r in rows) for c in 'nk'] for o in range(10, 28)]); b_ = np.zeros((224, 3))
        for l in open(DATA + '/walks_run3/stat_%s.txt' % t):
            q = l.split()
            if q[0] == 'bin': b_[int(q[1])] += [int(x) for x in q[2:5]]
        assert (tot == b_[80:, :2].reshape(18, 8, 2).sum(1)).all() and sum(map(len, (K[w] for w in full))) == tot[:, 1].sum(), 'totals and walks of %s disagree' % t
        assert all(int(r['steps']) == 2 ** 28 for r in rows); print('   run 3, process %s: %d completed walks, %d knotted loops' % (t, len(rows), tot[:, 1].sum())); FULL[t] = full
        for r in rows:
            steps += int(r['steps']); W.append(K[int(r['walk'])]); N.append([[int(r['n%d' % o]), int(r['k%d' % o])] for o in range(10, 28)])
        R = collections.defaultdict(dict)
        for r in csv.DictReader(open(DATA + '/walks_run3/records_%s.csv' % t)):
            if int(r['walk']) in full: R[int(r['walk'])][int(r['log2steps'])] = (int(r['longestU']), int(r['longest']))
        rec += [R[w] for w in sorted(full)]
    return W, np.array(N), bins, steps, rec


W1, T1, n1, s1 = run1(); W2, T2, n2, s2 = run2(); W3, N3, B3, s3, REC = run3()
# exposure of every walk of run 3: loops of each octave times the mean length of the unknotted loops of this octave, all of run 3 together
mean_u = np.zeros(18)
klen = np.zeros(18)
for w in W3:
    for L, _, _ in w: klen[int(math.log2(L)) - 10] += L
for o in range(18):
    n, k, sl = B3[8 * (o + 10):8 * (o + 11)].sum(0); mean_u[o] = (sl - klen[o]) / (n - k) if n > k else 0
S3 = ((N3[:, :, 0] - N3[:, :, 1]) * mean_u)[:, 2:].sum(1)                       # unknotted loops of at least 4096 edges


def clusters(W, exposure):
    return [(np.array([L for L, _, _ in w if L >= LO], float), e) for w, e in zip(W, exposure)]


def kl(W): return sum(L for w in W for L, _, _ in w if L >= LO)
C1 = clusters(W1, [(T1 - kl(W1)) / len(W1)] * len(W1)); C2 = clusters(W2, [(T2 - kl(W2)) / len(W2)] * len(W2)); C3 = clusters(W3, S3)


def fit(C):
    """maximum likelihood for P(knotted) = 1 - exp(-L / N0), loops >= 4096; returns N0, error from walks, error from loops"""
    K = np.concatenate([c[0] for c in C]); S = sum(c[1] for c in C)
    g = lambda x, a: x / np.expm1(np.minimum(x * a, 700))                                        # derivative of log(1 - exp(-a x)) in a = 1 / N0
    a = brentq(lambda a: g(K, a).sum() - S, 1e-8, 1e-3); U = np.array([g(c[0], a).sum() - c[1] for c in C])
    I = (K ** 2 * np.exp(-a * K) / (-np.expm1(-a * K)) ** 2).sum()              # observed information, given the lengths
    n = len(C); robust = math.sqrt(((U - U.mean()) ** 2).sum() * n / (n - 1)) / I
    # the model error: information = sum over all loops of L^2 e^(-aL)/(1-e^(-aL)); knotted loops sample it with weight 1/(1-e^(-aL))
    return 1 / a, robust / a ** 2, 1 / math.sqrt(I) / a ** 2


def ratio(W, lo=LO, hi=1e18):
    x = np.array([sum(t for L, t, _ in w if lo <= L < hi) for w in W], float); y = np.array([sum(f for L, _, f in w if lo <= L < hi) for w in W], float)
    r = x.sum() / y.sum(); n = len(W); return int(x.sum()), int(y.sum()), r, math.sqrt(((x - r * y) ** 2).sum() * n / (n - 1)) / y.sum(), r * math.sqrt(1 / x.sum() + 1 / y.sum())


put('run 3: walks', len(W3)); put('run 3: steps', s3); put('all steps', s1 + s2 + s3); put('knotted loops of at least 1024 edges, all runs', sum(L >= 1024 for W in (W1, W2, W3) for w in W for L, _, _ in w))
for nm, C, W in (('run 1', C1, W1), ('run 2', C2, W2), ('run 3', C3, W3), ('all runs', C1 + C2 + C3, W1 + W2 + W3)):
    N0, e, em = fit(C); put('N0, ' + nm, round(N0), round(e), round(em)); r = ratio(W); put('ratio, ' + nm, r[0], r[1], round(r[2], 2), round(r[3], 2), round(r[4], 2))
N0 = fit(C1 + C2 + C3)[0]


# ---------------------------------------------------------------- is the law exponential?  1 - exp(-(L/N0)^x), loops >= 4096, errors from walks
def load_bins():
    """number and mean length of all loops per bin, for every run: run 1 in quarter octaves, runs 2 and 3 in eighths"""
    b1 = collections.Counter(); b2 = np.zeros((224, 3))
    for f in glob.glob(DATA + '/walks_all/stat_*.txt'):
        for l in open(f):
            q = l.split()
            if q[0] == 'bin': b1[int(q[1])] += int(q[2])
    for f in glob.glob(DATA + '/walks_long/stat_sc*.txt'):
        for l in open(f):
            q = l.split()
            if q[0] == 'bin': b2[int(q[1])] += [int(x) for x in q[2:5]]
    r1 = [(2 ** ((b + .5) / 4), n) for b, n in b1.items() if b >= 48]
    return [r1] + [[(B[b, 2] / B[b, 0], B[b, 0]) for b in range(96, 224) if B[b, 0]] for B in (b2, B3)]


def fit2(runs):
    """runs: list of (walks, bins, n_u) with n_u = unknotted loops per walk and octave, or None"""
    dat = []
    for W, bins, nu in runs:
        K = [np.array([L for L, _, _ in w if L >= LO], float) for w in W]; allk = np.concatenate(K)
        o = np.floor(np.log2(allk)).astype(int); m = np.array([b[0] for b in bins]); n = np.array([b[1] for b in bins], float)
        # unknotted loops per bin: all minus knotted ones, assigned to the bins by length
        edges_ = np.sqrt(m[1:] * m[:-1]); order = np.argsort(m); assert (order == np.arange(len(m))).all() or True
        m, n = m[order], n[order]; edges_ = np.sqrt(m[1:] * m[:-1]); n = n - np.bincount(np.searchsorted(edges_, allk), minlength=len(m)); n = np.maximum(n, 0)
        dat.append((K, m, n, nu))
    def nll(t):
        N, x = math.exp(t[0]), t[1]; v = 0
        for K, m, n, _ in dat: k = np.concatenate(K); v -= np.log(-np.expm1(-(k / N) ** x)).sum() - (n * (m / N) ** x).sum()
        return v
    r = minimize(nll, [math.log(8e5), 1.], method='Nelder-Mead', options=dict(xatol=1e-7, fatol=1e-7, maxiter=4000)); t = r.x; h = np.array([1e-3, 1e-4])
    def score(L, knotted):                                                      # derivative of the log-likelihood of one loop in (log N, x)
        N, x = math.exp(t[0]), t[1]; z = (L / N) ** x; dz = np.array([-x * z, z * np.log(L / N)])
        return dz / np.expm1(np.minimum(z, 700)) if knotted else -dz
    U = []
    for K, m, n, nu in dat:
        if nu is None: e = (score(m, False) * n).sum(1) / len(K); U += [score(k, True).sum(1) + e if len(k) else e for k in K]
        else:
            oc = np.floor(np.log2(m)).astype(int) - 12; per = np.array([(score(m[oc == j], False) * n[oc == j]).sum(1) / max(n[oc == j].sum(), 1) if (oc == j).any() else np.zeros(2) for j in range(16)])
            U += [(score(k, True).sum(1) if len(k) else 0) + nu_ @ per for k, nu_ in zip(K, nu)]
    U = np.array(U); V = np.cov(U.T) * len(U)
    H = np.zeros((2, 2))
    for i in range(2):
        for j in range(2):
            g = lambda a_, b_: nll([t[q] + a_ * h[q] * (q == i) + b_ * h[q] * (q == j) for q in range(2)]); H[i, j] = (g(1, 1) - g(1, -1) - g(-1, 1) + g(-1, -1)) / (4 * h[i] * h[j])
    I = np.linalg.inv(H); return math.exp(t[0]), t[1], math.sqrt((I @ V @ I)[1, 1]), math.sqrt(I[1, 1])


bb = load_bins(); nu3 = (N3[:, :, 0] - N3[:, :, 1])[:, 2:]; e2 = fit2([(W1, bb[0], None), (W2, bb[1], None), (W3, bb[2], nu3)]); put('exponent of L in the fit, all runs: N0, exponent, error from walks, from loops', round(e2[0]), *[round(v, 4) for v in e2[1:]])

put('ratio by length', {'%d-%s' % (lo, hi if hi < 1e9 else 'inf'): [round(float(v), 2) for v in ratio(W1 + W2 + W3, lo, hi)] for lo, hi in [(1024, 4096)] + [(2 ** o, 2 ** (o + 1)) for o in range(12, 20)] + [(2 ** 20, 1e18)]})
# number of knotted loops per walk: is it more variable than a Poisson number?
k = np.array([len(w) for w in W3]); put('run 3: knotted loops per walk, variance / mean', round(float(k.var(ddof=1) / k.mean()), 3), round(math.sqrt(2 / (len(k) - 1)), 3))
k = np.array([len(w) for w in W1]); put('run 1: knots per 1e9 steps, error from walks', round(k.mean() * 5, 1), round(k.std(ddof=1) / math.sqrt(len(k)) * 5, 1), round(math.sqrt(k.sum()) / len(k) * 5, 1))

# ---------------------------------------------------------------- longest unknotted loop and longest loop up to time 2^k
lg = sorted(REC[0]); OUT['records'] = []
Uq = lambda k, i, q: float(np.quantile([r[k][i] for r in REC if k in r], q))
# law of the lengths: frequency of loops of length >= L per step, from all loops of run 3 (eighths of an octave); unknotted ones by exp(-L/N0)
edges = 2 ** (np.arange(225) / 8); n = B3[:, 0]; tail = np.r_[np.cumsum(n[::-1])[::-1], 0] / s3
c0 = float((tail[96:128] * edges[96:128] ** (2 / BETA)).mean()); put('frequency of loops of length >= L times L^(2/beta), L from 4096 to 65536', round(c0, 4), round(float((tail[96:128] * edges[96:128] ** (2 / BETA)).std()), 4))
r0tail = lambda L: float((lambda x: np.trapezoid(c0 * 2 / BETA * np.exp(x) ** (-2 / BETA) * np.exp(-np.exp(x) / N0), x))(np.linspace(math.log(L), math.log(L + 60 * N0), 6000)))
med = lambda n: brentq(lambda t: n * r0tail(math.exp(t)) - math.log(2), math.log(10), math.log(1e9))
for k in lg:
    m = sum(1 for r in REC if k in r); OUT['records'].append([k, m, Uq(k, 0, .5), Uq(k, 0, .25), Uq(k, 0, .75), Uq(k, 1, .5), Uq(k, 1, .25), Uq(k, 1, .75), math.exp(med(2. ** k))])
    print('   2^%d  walks %d  longest unknotted: median %.0f (%.0f to %.0f), predicted %.0f   longest: median %.0f (%.0f to %.0f)' % tuple(OUT['records'][-1][i] for i in (0, 1, 2, 3, 4, 8, 5, 6, 7)))
put('knotted share of the longest loop', {str(k): round(float(np.mean([r[k][1] > r[k][0] for r in REC if k in r])), 3) for k in lg if k >= 20})
slope = {}
for k in (24, 28, 34, 40, 60, 80, 120, 200): slope[str(k)] = round((math.exp(med(2. ** (k + .5))) - math.exp(med(2. ** (k - .5)))) / math.log(2) / N0, 3)
slp = lambda k: (math.exp(med(2. ** (k + .5))) - math.exp(med(2. ** (k - .5)))) / math.log(2) / N0
put('log2 of the number of steps at which the slope is 0.9 N0', next(k for k in range(28, 200) if slp(k) >= .9))
put('slope of the predicted median in units of N0', slope); put('predicted median at 2^40 steps', round(math.exp(med(2. ** 40))))
# ---------------------------------------------------------------- sizes of the knotted pieces, runs 2 and 3 (loops from 1024 edges on)
SF = sorted(glob.glob(DATA + '/walks_long/sizes_sc*.csv')) + sorted(glob.glob(DATA + '/walks_run3/sizes_m*.csv'))
P = collections.defaultdict(list); nrec = 0
for f in SF:
    for r in csv.DictReader(open(f)):
        nrec += 1
        if 'sizes_m' in f and int(r['walk']) not in FULL[os.path.basename(f)[6:-4]]: continue
        if r['status'] == '1' and r['type'] in ('3_1', '4_1'): P[f, int(r['walk'])].append((int(r['L']), r['type'], int(r['a_T'])))
NW = len(W2) + (len(W3) if any('sizes_m' in f for f in SF) else 0); PW = list(P.values()); PW += [[]] * (NW - len(PW)); put('size records', nrec)
B2 = np.array([[0, 0]] * 224, float)
for f in glob.glob(DATA + '/walks_long/stat_sc*.txt'):
    for l in open(f):
        q = l.split()
        if q[0] == 'bin': B2[int(q[1])] += [int(q[2]), int(q[4])]
BB = B2 + (B3[:, [0, 2]] if any('sizes_m' in f for f in SF) else 0); ok = BB[:, 0] > 0; mL = BB[ok, 1] / BB[ok, 0]; EXPO = BB[ok, 1] * np.exp(-mL / N0)


def cl_ratio(x, y):
    r = x.sum() / y.sum(); n = len(x); return int(x.sum()), int(y.sum()), float(r), float(math.sqrt(((x - r * y) ** 2).sum() * n / (n - 1)) / y.sum())


OUT['size table'] = []
for lo in (0, 256, 1024, 4096):
    x, y = (np.array([sum(1 for L, t, a in w if t == ty and L >= LO and a >= lo) for w in PW], float) for ty in ('3_1', '4_1')); OUT['size table'].append([lo] + list(cl_ratio(x, y))); print('   pieces of at least', OUT['size table'][-1])
allp = np.array([a for w in PW for L, t, a in w if t == '3_1']); put('median size of a trefoil piece', float(np.median(allp))); put('95% quantile of trefoil size', float(np.quantile(allp, .95)))
CW = {}; OUT['size density 3_1'] = {}
for x in (64, 128, 256, 512, 1024, 2048, 4096, 8000, 8192):
    c = np.array([sum(1 for L, t, a in w if t == '3_1' and a >= x and L >= 10 * x) for w in PW], float); E = EXPO[mL >= 10 * x].sum(); CW[x] = (c, E); n = len(c)
    OUT['size density 3_1'][str(x)] = [c.sum() / E * x, math.sqrt(((c - c.mean()) ** 2).sum() * n / (n - 1)) / E * x, int(c.sum())]; print('   a >= %5d: a * density %.4g +- %.1g (%d pieces)' % ((x,) + tuple(OUT['size density 3_1'][str(x)])))
for lo, hi in ((64, 256), (256, 1024), (1024, 8000)):
    (c1, E1), (c2, E2) = CW[lo], CW[hi]; u = c1 / c1.sum() - c2 / c2.sum(); n = len(u); put('power of the size law %d-%d' % (lo, hi), round(math.log(c1.sum() / E1 / (c2.sum() / E2)) / math.log(hi / lo), 4), round(math.sqrt((u ** 2).sum() * n / (n - 1)) / math.log(hi / lo), 4))

# shares by octave for the figure: loops below 1024 edges from run 1, longer ones from all runs; binomial errors
ROW = []
b1 = collections.Counter(); k1 = collections.Counter()
for f in glob.glob(DATA + '/walks_all/stat_*.txt'):
    for l in open(f):
        q = l.split()
        if q[0] == 'bin': b1[int(q[1]) // 4] += int(q[2]); k1[int(q[1]) // 4] += int(q[3])
k2 = collections.Counter()
for f in glob.glob(DATA + '/walks_long/stat_sc*.txt'):
    for l in open(f):
        q = l.split()
        if q[0] == 'bin': k2[int(q[1]) // 8] += int(q[3])
for o in range(5, 28):
    n_, k_ = b1[o], k1[o]
    if o >= 10: n_ += int(B2[8 * o:8 * o + 8, 0].sum() + B3[8 * o:8 * o + 8, 0].sum()); k_ += k2[o] + int(B3[8 * o:8 * o + 8, 1].sum())
    if n_: ROW.append([2 ** o, n_, k_, k_ / n_, math.sqrt(max(k_ * (1 - k_ / n_), 0)) / n_])
OUT['octaves'] = ROW
for r in ROW: print('   %9d %10d %7d  %.4g +- %.1g' % tuple(r))
json.dump(OUT, open(os.path.join(HERE, 'run3.json'), 'w'), indent=1)
