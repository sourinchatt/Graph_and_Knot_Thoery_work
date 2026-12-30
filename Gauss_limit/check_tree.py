"""Labelled limits: balance, zero defect and the cycle condition on real curves and on the non-planar labelling of the double rainbow."""
from lib import *
from annular import annular_exact
rng = np.random.default_rng(3)
def bal(p, tau): A = directed(p); return int(np.abs(A @ tau - A.T @ tau).max())
def loops(p, tau):
    """max over pairs of crossings a,b of |algebraic crossing number of the loops [s_a,t_a],[s_b,t_b]|"""
    n = len(p); M = np.zeros((2 * n, 2 * n), int); M[p[:, 0], p[:, 1]] = tau; M[p[:, 1], p[:, 0]] = -tau
    C = np.zeros((2 * n + 1, 2 * n + 1), int); C[1:, 1:] = M.cumsum(0).cumsum(1); s, t = p[:, 0] + 1, p[:, 1]; f = lambda a, b: C[np.ix_(a, b)]
    return int(np.abs(f(t, t) - f(s, t) - f(t, s) + f(s, s)).max())
def inout(p, tau):
    A = inter(p); w = 0
    for a, b in p:
        i = (p[:, 0] > a) & (p[:, 1] < b); o = (p[:, 1] < a) | (p[:, 0] > b) | ((p[:, 0] < a) & (p[:, 1] > b))
        for m in (i, o): w = max(w, abs(int(tau[m] @ A[np.ix_(m, m)] @ tau[m]) // 2))
    return w
print("real curves: genus, balance residual, |mean tau|, E_tau/n^2, max loop pairing")
C = [('torus T(14,15)', gauss(torus(14, 15)))] + [(f'random {m}-gon', gauss(rng.random((m, 2)))) for m in (30, 50)] + \
    [(f'4-strand annulus x{k}', annular_exact(k * np.array([0, 1, -.6, .3]), rng.random(4) * 6.28)) for k in (8, 32, 100)] + [(f'double spiral x{k}', annular_exact(k * np.array([0, 1.]), [0.3, 2.9])) for k in (20, 200)]
for nm, X in C:
    p, tau = pos(X); n = len(p); print(f"   {nm:24s} n={n:3d}  {genus(p,tau)}  {bal(p,tau)}  {abs(tau.mean()):.2f}  {int(tau@inter(p)@tau)/2/n**2:+.4f}  {loops(p,tau)}")
print("double rainbow with d=+1 on the outer half of the red and the inner half of the blue chords (red eps=+1, blue eps=-1)")
for q in (20, 40):
    p = np.array([(i, 3 * q - 1 - i) for i in range(q)] + [(q + i, 4 * q - 1 - i) for i in range(q)]); eps = np.array([1] * q + [-1] * q)
    d = np.array([1 if i < q / 2 else -1 for i in range(q)] + [1 if i >= q / 2 else -1 for i in range(q)]); tau = eps * d; n = 2 * q
    print(f"   n={n}: genus {genus(p,tau)}  balance residual {bal(p,tau)}  E_tau {int(tau@inter(p)@tau)//2}  max |E_tau| inside/outside a chord {inout(p,tau)}  max loop pairing {loops(p,tau)}"
          f"  omega([0,1/8]xY)={tau[:q//2].sum()/n:+.3f}  Polyak-Viro count/n^3={v3(p,tau,eps)/n**3:+.6f}  sign formula={cubic8(p,eps)/8/n**3:+.6f}")
