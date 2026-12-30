"""Numbers for lines of finite thickness (off-lattice runs in ../data/thick).  Usage: python3 thick_numbers.py"""
import glob, json, math, os, re
import numpy as np
from scipy.optimize import minimize_scalar
HERE = os.path.dirname(os.path.abspath(__file__)); D = os.path.join(HERE, '..', 'data', 'thick'); OUT = []
def load(f):
    head, rows = None, []
    for l in open(f):
        if l.startswith('# d'): head = l.split()
        elif l[0] != '#' and l.strip(): rows.append([float(x) for x in l.split()])
    return head, np.array(rows)
for f in sorted(glob.glob(D + '/free_d*.txt'), key=lambda x: float(re.search(r'free_d([\d.]+)\.txt', x)[1])):
    h, a = load(f); d = float(h[2]); steps = float(h[h.index('steps') + 1])
    Lo, Lm, cnt, cl, kn, t3, t4, s3, s4 = a[:, 0], a[:, 1], a[:, 2], a[:, 3], a[:, 4], a[:, 5], a[:, 6], a[:, 9], a[:, 10]
    m = (cl > 0) & (cl == cnt) & (Lo >= 100)
    nll = lambda x: -(((cl - kn)[m] * (-Lm[m] / math.exp(x))) + kn[m] * np.log(np.clip(1 - np.exp(-Lm[m] / math.exp(x)), 1e-300, 1))).sum()
    r = minimize_scalar(nll, bounds=(2, 20), method='bounded'); k = 1e-3; e = 1 / math.sqrt((nll(r.x + k) - 2 * nll(r.x) + nll(r.x - k)) / k ** 2)
    K = kn.sum(); row = dict(d=d, steps=steps, N0=math.exp(r.x), err=math.exp(r.x) * e, knotted=int(K), share31=t3.sum() / K, ratio=t3.sum() / t4.sum(), ratio_err=t3.sum() / t4.sum() * math.sqrt(1 / t3.sum() + 1 / t4.sum()), sum_ratio=s3.sum() / s4.sum(), n4=int(t4.sum()))
    OUT.append(row); print('d %.3f steps %.3g knotted %6d  N0 %9.0f +- %5.0f  share of trefoils %.3f  3_1:4_1 = %.1f +- %.1f (summands %.1f, n4 %d)' % (d, steps, K, row['N0'], row['err'], row['share31'], row['ratio'], row['ratio_err'], row['sum_ratio'], row['n4']))
    # two checks: the exponential law (loops of at least 100 steps) and the heavy tail (number of loops of at least L steps, L >= 64)
    q = m & (kn > 5) & (cl - kn > 5); ex = 1 - np.exp(-Lm[q] / row['N0']); z = (kn[q] / cl[q] - ex) / np.sqrt(ex * (1 - ex) / cl[q]); tail = np.cumsum(cnt[::-1])[::-1]
    sl = [np.polyfit(np.log(Lo[u]), np.log(tail[u]), 1)[0] for u in ((Lo >= 64) & (Lo < 1024), (Lo >= 1024) & (tail > 200))]; row.update(chi2=float((z ** 2).sum()), bins=int(q.sum()), tail_exponents=sl)
    print('        exponential law: chi2 = %.1f for %d bins; exponent of the tail %.2f below 1024 steps, %.2f above' % (row['chi2'], row['bins'], *sl))
# DNA: thickness 5 nm / Kuhn length 100 nm = 0.05; 0.34 nm per base pair
x = np.log([r['d'] for r in OUT]); y = np.log([r['N0'] for r in OUT]); N005 = math.exp(np.interp(math.log(.05), x, y)); print('N0 at d = 0.05 (log-log interpolation): %.0f' % N005)
for bp in (10000, 100000): n = bp * .34 / 100; print('   %6d bp = %.0f Kuhn lengths: knotted share %.3f' % (bp, n, 1 - math.exp(-n / N005)))
# 10^4 base pairs are 34 steps, where the exponential law does not hold yet: interpolate the counted shares at d = 0.03 and 0.1
def counted(d, n):
    a = load(D + '/free_d%g.txt' % d)[1]; a = a[(a[:, 3] == a[:, 2]) & (a[:, 4] > 0)]; return np.interp(math.log(n), np.log(a[:, 1]), np.log(a[:, 4] / a[:, 3]))
t = math.log(.05 / .03) / math.log(.1 / .03); dna = {str(bp): math.exp((1 - t) * counted(.03, bp * .0034) + t * counted(.1, bp * .0034)) for bp in (10000, 100000)}
print('   from the counted shares:', {k: round(v, 4) for k, v in dna.items()})
json.dump(dict(rows=OUT, N005=N005, dna_counted=dna), open(os.path.join(HERE, 'thick.json'), 'w'), indent=1)
