"""Degree 4: the Conway coefficient a4, expanded exactly in the crossing signs (integer counts, O(n^4))."""
from lib import *
from annular import annular_exact
rng = np.random.default_rng(1); bad = tot = 0
for m, val in ((5, 1), (7, 5), (9, 15)): p, tau = pos(gauss(torus(2, m))); bad += a4(p, tau, np.ones(len(p), int))[1] != val
for _ in range(60):
    X = gauss(rng.random((9, 2))); n = len(X)
    if n < 5: continue
    p, tau = pos(X); eps = rng.choice([-1, 1], n); q, t2 = pos(X, int(rng.integers(1, 2 * n))); tot += 1
    bad += a4(p, tau, eps)[1] != a4(q, t2, eps)[1]; bad += a4(p, tau, tau)[1] != 0
print(f"a4(T(2,m)) for m=5,7,9; base point independence and a4(descending)=0 on {tot} random curves: {bad} failures")
w = 0
for a in range(3, 19):
    p, tau = pos(gauss(torus(a, a + 1))); n = len(p); w += n != a*a-1 or v2(p, tau, np.ones(n, int)) != (a*a-1)*a*(a+2)//24 or int(tau @ inter(p) @ tau)//2 != -(a+1)*a*(a-1)//6
print(f"T(p,p+1), 3<=p<=18: n=p^2-1, v2=(p^2-1)p(p+2)/24 with all crossings positive, E_tau=-C(p+1,3): {w} failures")
print("torus shadows T(p,p+1): c_empty/n^3, sum|c_ij|/n^3.5, and the odd parts sum|c_i|, sum|c_ijk|")
for a in (6, 10, 14, 18):
    p, tau = pos(gauss(torus(a, a + 1))); n = len(p); r = a4(p, tau, tau); print(f"   n={n:3d}  {r[3]/n**3:.6f}  {r[5]/n**3.5:.6f}  {r[4]:.0f}  {r[6]:.0f}", flush=True)
print("four strands across an annulus (tau far from fair), eps=+1: value/n^k and leading formula")
al = rng.random(4) * 2 * np.pi
for k in (8, 16, 32):
    p, tau = pos(annular_exact(k * np.array([0, 1, -.6, .3]), al)); n = len(p); e = np.ones(n, int); r = a4(p, tau, e)
    print(f"   n={n:3d}  |mean tau|={abs(tau.mean()):.2f}  v3/n^3 {v3(p,tau,e)/n**3:.5f} ({cubic8(p,e)/8/n**3:.5f})   a4/n^4 {r[1]/n**4:.6f} ({r[2]/n**4:.6f})", flush=True)
