"""Exact test of the lemma on flips (Lemma 10.5) on small polygons.  Usage: python3 proof_flips.py   (about a minute)


For a polygon with F free squares the 2^F weights w = 6^-|g| det G[g] are computed from the lattice Green's
function.  A dual polygon g* only enters through lk = c + sum_i e_i x_i (x_i = 0/1: which corner is chosen,
e_i = +-1 for squares that g* crosses, 0 for the others, c an integer).  So the worst case over ALL g* is bounded
by the worst case over all sign vectors e in {-1,0,1}^F and all c.
"""
import itertools, math, sys, random
import numpy as np
from scipy.special import ive

# ---------- Green's function of simple random walk on Z^3 ----------
def green_table(n):
    # G(x) = int_0^inf prod_j exp(-t/3) I_{x_j}(t/3) dt ; Gauss-Legendre on dyadic panels + tail
    xs, ws = np.polynomial.legendre.leggauss(40)
    edges = [0.0] + [2.0 ** k for k in range(-3, 31)]
    T, W = [], []
    for a, b in zip(edges[:-1], edges[1:]):
        T.append(0.5 * (b - a) * xs + 0.5 * (a + b)); W.append(0.5 * (b - a) * ws)
    T = np.concatenate(T); W = np.concatenate(W)
    I = np.array([ive(k, T / 3) for k in range(n + 1)])
    tail = 2 * (3 / (2 * math.pi)) ** 1.5 * edges[-1] ** -0.5
    g = {}
    for a in range(n + 1):
        for b in range(a + 1):
            for c in range(b + 1):
                g[(a, b, c)] = float(np.sum(W * I[a] * I[b] * I[c]) + tail)
    return g

N = 26
g = green_table(N)
print("G(0) =", g[(0, 0, 0)], " G(e1) = G(0)-1:", g[(0, 0, 0)] - 1 - g[(1, 0, 0)])

def G(p, q):
    a, b, c = sorted((abs(p[0] - q[0]), abs(p[1] - q[1]), abs(p[2] - q[2])), reverse=True)
    return g[(a, b, c)]

def Gm(A, B=None):
    B = A if B is None else B
    return np.array([[G(p, q) for q in B] for p in A])

def is_polygon(P):
    return len(set(P)) == len(P) and all(sum(abs(a - b) for a, b in zip(P[i], P[i - 1])) == 1 for i in range(len(P)))

def free_squares(P):
    """list of (index of the middle corner, middle corner, fourth corner)"""
    S = set(P); out = []
    L = len(P)
    for i in range(L):
        a, m, b = P[i - 1], P[i], P[(i + 1) % L]
        if a[2] != m[2] or b[2] != m[2]:
            continue
        if a[0] + b[0] == 2 * m[0] and a[1] + b[1] == 2 * m[1]:
            continue  # straight
        if len({(v[0] // 2, v[1] // 2) for v in (a, m, b)}) != 1:
            continue  # not in one square of the family
        m2 = (a[0] + b[0] - m[0], a[1] + b[1] - m[1], m[2])
        if m2 in S:
            continue
        out.append((i, m, m2))
    return out

def analyse(P, name, verbose=True):
    assert is_polygon(P), name
    fs = free_squares(P); F = len(fs)
    mid = {i for i, _, _ in fs}
    B = [v for i, v in enumerate(P) if i not in mid]
    Y = [(m, m2) for _, m, m2 in fs]
    ally = [v for p in Y for v in p]
    # Green's function in D = Z^3 \ B on Y
    GB = Gm(B); X = Gm(ally, B)
    GD = Gm(ally) - X @ np.linalg.solve(GB, X.T)
    GD = (GD + GD.T) / 2
    logdetY = np.linalg.slogdet(GD)[1]
    # two neighbours in B, det of a pair at most 9
    pairdet = [np.linalg.det(GD[np.ix_([2 * i, 2 * i + 1], [2 * i, 2 * i + 1])]) for i in range(F)]
    diag = np.diag(GD)
    coins = list(itertools.product((0, 1), repeat=F))
    lw = np.empty(len(coins))
    direct_err = 0.0
    for k, x in enumerate(coins):
        idx = [2 * i + x[i] for i in range(F)]
        lw[k] = np.linalg.slogdet(GD[np.ix_(idx, idx)])[1]
    # check the factorisation det G[g] = det G[B] det G_D[Y_g] directly for some g
    ld_B = np.linalg.slogdet(GB)[1]
    for k in random.sample(range(len(coins)), min(5, len(coins))):
        V = B + [ally[2 * i + coins[k][i]] for i in range(F)]
        direct_err = max(direct_err, abs(np.linalg.slogdet(Gm(V))[1] - ld_B - lw[k]))
    p = np.exp(lw - lw.max()); p /= p.sum()
    PG = np.exp(lw - logdetY).mean()                      # P(event G)
    # P(i-th square untouched | G)
    unt = []
    for i in range(F):
        rest = [j for j in range(2 * F) if j // 2 != i]
        pr = [2 * i, 2 * i + 1]
        if rest:
            Gi = GD[np.ix_(rest, rest)] - GD[np.ix_(rest, pr)] @ np.linalg.solve(GD[np.ix_(pr, pr)], GD[np.ix_(pr, rest)])
            ldr = np.linalg.slogdet(Gi)[1]
            pos = {j: t for t, j in enumerate(rest)}
            s = 0.0
            for y in itertools.product((0, 1), repeat=F - 1):
                idx = []; t = 0
                for l in range(F):
                    if l == i: continue
                    idx.append(pos[2 * l + y[t]]); t += 1
                s += math.exp(np.linalg.slogdet(Gi[np.ix_(idx, idx)])[1] - ldr) if idx else math.exp(-ldr)
            s /= 2 ** (F - 1)
        else:
            s = 1.0
        unt.append(s / pairdet[i] / PG)
    X01 = np.array(coins, float)
    mean = p @ X01
    cov = (X01 * p[:, None]).T @ X01 - np.outer(mean, mean)
    # worst case over all sets of crossed squares, all signs and all integers c
    worst_a = worst_b = 1e9
    for e in itertools.product((-1, 0, 1), repeat=F):
        M = sum(map(abs, e))
        if M == 0 or next(v for v in e if v) < 0: continue
        s = X01 @ np.array(e, float)
        k = np.rint(s).astype(int) + F
        law = np.bincount(k, weights=p, minlength=2 * F + 1)
        # second moment of c + s minimised over integers c
        m1 = p @ s; m2 = p @ (s * s)
        c = -round(m1)
        worst_a = min(worst_a, (m2 + 2 * c * m1 + c * c) / M)
        worst_b = min(worst_b, 1 - law.max())            # sqrt(M)/20 < 1, so the event is lk != 0
    if verbose:
        print(f"{name:28s} |g|={len(P):3d} F={F:2d}  fact.err={direct_err:.1e}  G_D(m,m)<= {diag.max():.3f} (3)"
              f"  pair det<= {max(pairdet):.3f} (9)  P(untouched|G)>= {min(unt):.3f} (0.111), uncond. {1/max(pairdet):.3f}"
              f"  min E lk^2/M = {worst_a:.4f} (0.0278)  min P(lk!=0) = {worst_b:.4f} (0.02)  lam_min(cov)={np.linalg.eigvalsh(cov)[0]:.3f}")
    assert min(unt) >= 1 / max(pairdet) - 1e-9
    return F, min(unt), worst_a, worst_b, max(pairdet), diag.max()

# ---------- polygons ----------
hexagon = [(0,0,0),(1,0,0),(1,1,0),(1,1,1),(0,1,1),(0,0,1)]
def staircase(n):
    """two staircases in the planes z=0 and z=1 joined at the ends; many free squares, corners stacked"""
    a = [(0, 0)]
    for i in range(n):
        a += [(a[-1][0] + 1, a[-1][1]), (a[-1][0] + 1, a[-1][1] + 1)]
    return [(x, y, 0) for x, y in a] + [(x, y, 1) for x, y in reversed(a)]
def staircase_opposite(n):
    a = [(0, 0)]; b = [(0, 0)]
    for i in range(n):
        a += [(a[-1][0] + 1, a[-1][1]), (a[-1][0] + 1, a[-1][1] + 1)]
        b += [(b[-1][0], b[-1][1] + 1), (b[-1][0] + 1, b[-1][1] + 1)]
    return [(x, y, 0) for x, y in a] + [(x, y, 1) for x, y in reversed(b)]

def random_loops(k, lo, hi, Fmin, Fmax, seed):
    rnd = random.Random(seed); out = []
    dirs = [(1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1)]
    path = [(0, 0, 0)]; where = {path[0]: 0}
    while len(out) < k:
        d = rnd.choice(dirs); p = path[-1]; q = (p[0]+d[0], p[1]+d[1], p[2]+d[2])
        if q in where:
            j = where[q]; loop = path[j:]
            for v in path[j+1:]: del where[v]
            del path[j+1:]
            if lo <= len(loop) <= hi:
                F = len(free_squares(loop))
                ext = max(max(v[i] for v in loop) - min(v[i] for v in loop) for i in range(3))
                if Fmin <= F <= Fmax and ext < N - 2: out.append(loop)
        else:
            where[q] = len(path); path.append(q)
    return out

if __name__ == "__main__":
    random.seed(1)
    analyse(hexagon, "hexagon")
    for n in (3, 5, 7):
        analyse(staircase(n), f"double staircase {n}")
        analyse(staircase_opposite(n), f"opposite staircases {n}")
    res = []
    for i, P in enumerate(random_loops(24, 20, 90, 4, 7, 7)):
        res.append(analyse(P, f"erased loop {i}", verbose=i < 6))
    res = np.array(res)
    print("24 erased loops: smallest P(untouched|G)=%.3f, E lk^2/M=%.4f, P(lk!=0)=%.4f; largest pair det=%.3f, G_D(m,m)=%.3f"
          % (res[:,1].min(), res[:,2].min(), res[:,3].min(), res[:,4].max(), res[:,5].max()))
