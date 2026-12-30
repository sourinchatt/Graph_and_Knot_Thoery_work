"""Lemma "Order of the curves" (Section 6): ball arithmetic (Arb, 100 bits).  Every printed statement is proved by the
computation; any failure stops the program.
 (1) 8x is strictly increasing in the parameter a in [0.41,0.57] of eta and in the parameter u in [0.32,0.4] of beta;
 (2) d(48 eta)/d(8x) > 0 and d(48 sigma_2)/d(8x) < 0 on [0.0031,0.0049];
 (3) d(48 eta)/d(8x) < 5/4 < d(48 beta)/d(8x) on [0.0234,0.0291];
 (4) enclosures of the zeros t_2 of sigma_2-sigma_3, x_1 of eta-sigma_2 and x_2 of beta-eta;
 (5) the end points of the curves that are used in the paper."""
from flint import arb, fmpq, ctx
from second_verifier import Jet, masses
ctx.prec = 100
def Q(s):
    """decimal string or fraction -> exact ball"""
    if '/' in s: a, b = s.split('/'); return arb(fmpq(int(a), int(b)))
    neg = s.startswith('-'); s = s.lstrip('-'); a, _, b = s.partition('.'); v = fmpq(int((a or '0') + b), 10 ** len(b)); return arb(-v if neg else v)
def box(a, b): m = (a + b) / 2; return arb(m.mid(), ((b - a) / 2 + arb(2) ** -90).upper())
def eta(t): a, b, c = masses('H', t); return a * a - 2 * b * c, 2 * a * a * a + 3 * b * c * (c - b)
def beta(t):
    u, p, s = masses('B', t)
    return 4 * u * p - 2 * u * s + p * p, 2 * p * p * p + 12 * u * p * p + 12 * u * u * p - 6 * u * p * s + 3 * u * s * s - 3 * u * u * s
def star(m):
    def f(q): z = Jet(1) / m; p = 1 - q; return (2 + z) * q * q - 2 * q, 3 * p * q * (q - p) + 3 * z * p * q * q - 2 * z * z * q * q * q
    return f
def pieces(a, b, n):
    a, b = Q(a), Q(b); return [box(a + (b - a) * i / n, a + (b - a) * (i + 1) / n) for i in range(n)]
def increasing(f, a, b, n, name):
    for T in pieces(a, b, n): assert f(Jet(T, 1))[0].d > 0
    x0, x1 = (f(Jet(Q(v)))[0].v / 8 for v in (a, b)); print(f'{name}: x increases on [{a},{b}], from {float(x0):.6f} to {float(x1):.6f}'); return x0, x1
def slopes(f, a, b, n, test, name):
    lo = hi = None
    for T in pieces(a, b, n):
        X, Y = f(Jet(T, 1)); s = Y.d / X.d; assert X.d > 0 and test(s), (name, s)
        lo = s.lower() if lo is None or s.lower() < lo else lo; hi = s.upper() if hi is None or s.upper() > hi else hi
    x0, x1 = f(Jet(Q(a)))[0].v / 8, f(Jet(Q(b)))[0].v / 8
    print(f'{name}: slope d(48y)/d(8x) in [{float(lo):.4f}, {float(hi):.4f}] for x in [{float(x0):.6f}, {float(x1):.6f}]'); return x0, x1
def at(f, x, a, b):
    """enclosure of 48y at the point of the curve with abscissa x (8x increasing in the parameter on [a,b])"""
    lo, hi = Q(a), Q(b)
    for _ in range(85):
        m = arb(((lo + hi) / 2).mid()); X = f(Jet(m))[0].v - 8 * x
        if X < 0: lo = m
        elif X > 0: hi = m
        else: break
    return f(Jet(box(lo, hi)))[1].v
def zero(g, x0, name):
    """proves a sign change of the function g between x0-1e-13 and x0+1e-13"""
    e = Q('0.0000000000001'); assert g(Q(x0) - e) < 0 < g(Q(x0) + e); print(f'{name} = {x0} +- 1e-13'); return Q(x0)
if __name__ == '__main__':
    a, b = increasing(eta, '0.41', '0.57', 400, 'eta '); assert a < Q('0.0031') and b > Q('0.0291')
    a, b = increasing(beta, '0.32', '0.4', 400, 'beta'); assert a < Q('0.0234') and b.overlaps(Q('0.045'))
    a, b = slopes(eta, '0.4122', '0.4250', 200, lambda s: s > 0, 'eta    '); assert a < Q('0.0031') and b > Q('0.0049')
    a, b = slopes(star(2), '0.8120', '0.8193', 200, lambda s: s < 0, 'sigma_2'); assert a < Q('0.0031') and b > Q('0.0049')
    f54 = Q('5/4')
    a, b = slopes(eta, '0.5361', '0.5672', 400, lambda s: s < f54, 'eta    '); assert a < Q('0.0234') and b > Q('0.0291')
    a, b = slopes(beta, '0.3244', '0.3454', 400, lambda s: s > f54, 'beta   '); assert a < Q('0.0234') and b > Q('0.0291')
    S = lambda m, x: at(star(m), x, '0.75', '1')
    t2 = zero(lambda x: S(2, x) - S(3, x), '0.0040210241723', 't_2'); x1 = zero(lambda x: at(eta, x, '0.41', '0.57') - S(2, x), '0.0041558905666', 'x_1')
    x2 = zero(lambda x: at(beta, x, '0.32', '0.4') - at(eta, x, '0.41', '0.57'), '0.0261001003936', 'x_2'); assert Q('0.0032') < t2 < x1 < Q('0.0048') and Q('0.0235') < x2 < Q('0.0290')
    print('ORDER OF THE CURVES PROVED')
