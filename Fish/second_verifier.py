"""Second verification of the certificates, written separately from verify_certificates.cpp.

Differences to the C++ program: the flag data are built here from the definitions of Section 6.1 with Python integers;
the arithmetic is ball arithmetic with 100 bits (library Arb, through python-flint); and enclosures on a cell use the
centred form  g([c-r,c+r]) in g(c) + [-r,r] g'([c-r,c+r])  with derivatives computed along with the values, so that far
fewer cells are needed.

Usage:  python3 second_verifier.py certificates/NAME.txt [...]
"""
import sys, time
from itertools import permutations, product
from flint import arb, arb_mat, ctx
ctx.prec = 100
ORD5 = list(permutations(range(5)))

# ---------------------------------------------------------------- signed graphs on k vertices: (colours, edge set) coded as integers
def bits(k):
    pairs = [(i, j) for i in range(k) for j in range(i + 1, k)]
    return pairs, {frozenset(pq): k + a for a, pq in enumerate(pairs)}
PB = {k: bits(k) for k in range(0, 6)}
def code(col, adj, vs):
    """code of the graph induced on the tuple vs, in this order; colour bit 1 = positive"""
    k = len(vs); m = 0
    for a, v in enumerate(vs): m |= col[v] << a
    for a, (i, j) in enumerate(PB[k][0]): m |= adj[vs[i]][vs[j]] << (k + a)
    return m
def canonical(col, adj, vs, roots=0):
    """smallest code over the orderings of vs that fix the first `roots` entries"""
    return min(code(col, adj, vs[:roots] + r) for r in permutations(vs[roots:]))
def graph(m, k):
    col = [m >> a & 1 for a in range(k)]; adj = [[0] * k for _ in range(k)]
    for a, (i, j) in enumerate(PB[k][0]): adj[i][j] = adj[j][i] = m >> (k + a) & 1
    return col, adj

class Data:
    """all functionals of Section 6.1; every density is multiplied by 120"""
    def __init__(s):
        perm = []                                                       # action of S_5 on the 15 bits
        for p in ORD5:
            a = [0] * 15
            for i in range(5): a[p[i]] = i
            for n, (i, j) in enumerate(PB[5][0]): a[PB[5][1][frozenset((p[i], p[j]))]] = 5 + n
            perm.append(a)
        seen = bytearray(1 << 15); s.H = []; s.canon5 = [0] * (1 << 15)
        for m in range(1 << 15):
            if seen[m]: continue
            on = [b for b in range(15) if m >> b & 1]
            for a in perm:
                x = 0
                for b in on: x |= 1 << a[b]
                seen[x] = 1; s.canon5[x] = m
            s.H.append(m)
        s.ixH = {m: i for i, m in enumerate(s.H)}; N = s.N = len(s.H)
        s.obj = [0] * N; A3 = {}; B3 = {}; mom = {}; A4 = {}; Q4 = {}; loc = {}
        for h, m in enumerate(s.H):
            col, adj = graph(m, 5); memo = {}
            def can(vs, r):
                key = (vs[:r], frozenset(vs[r:]), r)
                if key not in memo: memo[key] = canonical(col, adj, vs, r)
                return memo[key]
            for v in ORD5:
                e = adj[v[0]][v[1]] + adj[v[0]][v[2]] + adj[v[1]][v[2]]
                if e > 1: s.obj[h] += (e - 1) * (1 if (col[v[0]] + col[v[1]] + col[v[2]]) % 2 else -1)
                L = can(v[:3], 0); A3.setdefault(L, {}); B3.setdefault(L, {})
                A3[L][h] = A3[L].get(h, 0) + 1
                if adj[v[3]][v[4]]: B3[L][h] = B3[L].get(h, 0) + (1 if col[v[3]] == col[v[4]] else -1)
                L = can(v[:4], 0); A4.setdefault(L, {}); Q4.setdefault(L, {})
                A4[L][h] = A4[L].get(h, 0) + 1
                if not col[v[4]]: Q4[L][h] = Q4[L].get(h, 0) + 1
                for t, f in ((1, 3), (3, 4)):
                    root = v[:t]; ty = code(col, adj, root)
                    if ty != can(root, 0): continue
                    F1 = can(v[:f], t); F2 = can(root + v[f:2 * f - t], t); d = mom.setdefault((t, f, ty), {}); d[F1, F2, h] = d.get((F1, F2, h), 0) + 1
                for t, f in ((0, 1), (0, 2), (1, 2), (2, 3)):
                    root = v[:t]; ty = code(col, adj, root) if t else 0
                    if t and ty != can(root, 0): continue
                    F1 = can(v[:f], t); F2 = can(root + v[f:2 * f - t], t); d = loc.setdefault((t, f, ty), {}); c = d.setdefault((F1, F2, h), [0, 0])
                    c[0] += 1 - col[v[2 * f - t]]; c[1] += 1
        s.L3 = sorted(A3); s.A3 = [A3[L] for L in s.L3]; s.B3 = [B3[L] for L in s.L3]
        s.L4 = sorted(A4); s.A4 = [A4[L] for L in s.L4]; s.Q4 = [Q4[L] for L in s.L4]
        s.blocks = [s.block(k, d) for k, d in sorted(mom.items())]; s.loc = [s.block(k, d) for k, d in sorted(loc.items())]
        assert (N, len(s.L3), len(s.L4), len(s.blocks), len(s.loc)) == (544, 20, 90, 22, 10)
    @staticmethod
    def block(key, d):
        fl = sorted({a for a, b, h in d} | {b for a, b, h in d}); ix = {a: i for i, a in enumerate(fl)}; ent = {}
        for (a, b, h), c in d.items():                                  # symmetric matrices: keep i <= j, add the two entries
            i, j = sorted((ix[a], ix[b])); e = ent.setdefault((i, j), {})
            e[h] = [x + y for x, y in zip(e.get(h, [0, 0]), c)] if isinstance(c, list) else e.get(h, 0) + c
        return dict(t=key[0], f=key[1], ty=key[2], fl=fl, ix=ix, ent=ent)

# ---------------------------------------------------------------- the four block graphs; masses as functions of the parameter
FAMILY = {  # adjacency matrix (diagonal 1: block P, 0: block R), signs, index of the mass variable of each block
    'S3': ([[0, 1, 1, 1], [1, 1, 0, 0], [1, 0, 1, 0], [1, 0, 0, 1]], [1, -1, -1, -1], [0, 1, 1, 1]),
    'S2': ([[0, 1, 1], [1, 1, 0], [1, 0, 1]], [1, -1, -1], [0, 1, 1]),
    'H':  ([[1, 0, 0], [0, 0, 1], [0, 1, 0]], [1, 1, -1], [0, 1, 2]),
    'B':  ([[0, 1, 0, 0], [1, 1, 1, 0], [0, 1, 0, 1], [0, 0, 1, 0]], [1, 1, 1, -1], [0, 1, 0, 2])}
class Jet:
    """value and first derivative"""
    __slots__ = ('v', 'd')
    def __init__(s, v, d=0): s.v = arb(v); s.d = arb(d)
    def __add__(s, o): o = o if isinstance(o, Jet) else Jet(o); return Jet(s.v + o.v, s.d + o.d)
    __radd__ = __add__
    def __neg__(s): return Jet(-s.v, -s.d)
    def __sub__(s, o): return s + (-o if isinstance(o, Jet) else Jet(-arb(o)))
    def __rsub__(s, o): return (-s) + o
    def __mul__(s, o): o = o if isinstance(o, Jet) else Jet(o); return Jet(s.v * o.v, s.v * o.d + s.d * o.v)
    __rmul__ = __mul__
    def __truediv__(s, o): o = o if isinstance(o, Jet) else Jet(o); q = s.v / o.v; return Jet(q, (s.d - q * o.d) / o.v)
    def sqrt(s): r = s.v.sqrt(); return Jet(r, s.d / (2 * r))
def masses(f, t):
    if f == 'S3': return [1 - t, t / 3, Jet(0)]
    if f == 'S2': return [1 - t, t / 2, Jet(0)]
    if f == 'H':
        A = 5 * t + 1; B = 1 + 4 * t - t * t; C = t * (1 - t * t); b = 2 * C / (B + (B * B - 4 * A * C).sqrt()); return [t, b, 1 - t - b]
    p = (1 + t - (5 * t * t - 2 * t + 1).sqrt()) / 2; return [t, p, 1 - 2 * t - p]
# polynomials in the three mass variables: {(i,j,k): integer}
def padd(p, q, c=1):
    r = dict(p)
    for e, a in q.items():
        r[e] = r.get(e, 0) + c * a
        if r[e] == 0: del r[e]
    return r
def pmul(p, q):
    r = {}
    for e, a in p.items():
        for f, b in q.items(): g = (e[0] + f[0], e[1] + f[1], e[2] + f[2]); r[g] = r.get(g, 0) + a * b
    return {e: a for e, a in r.items() if a}
def var(i, c=1): e = [0, 0, 0]; e[i] = 1; return {tuple(e): c}
def pdiv(p, i):
    if any(e[i] == 0 for e in p): return None
    return {tuple(a - (j == i) for j, a in enumerate(e)): c for e, c in p.items()}

class Family:
    def __init__(s, name, D):
        K, sg, va = s.K, s.sg, s.va = FAMILY[name]; k = len(sg); s.name = name; col = [int(x > 0) for x in sg]
        def pick(bl):   # the graph induced by vertices in the blocks bl (different vertices of one block are adjacent iff it has type P)
            n = len(bl); return [col[b] for b in bl], [[int(i != j and K[bl[i]][bl[j]]) for j in range(n)] for i in range(n)]
        def mono(bl):
            e = [0, 0, 0]
            for b in bl: e[va[b]] += 1
            return {tuple(e): 1}
        s.x8 = {}; s.y48 = {}
        for i, j in product(range(k), repeat=2):
            if K[i][j]:
                s.x8 = padd(s.x8, mono((i, j)), sg[i] * sg[j])
                for l in range(k):
                    if K[i][l]: s.y48 = padd(s.y48, mono((i, j, l)), sg[i] * sg[j] * sg[l] * (3 - (1 if K[j][l] else 0)))
        # densities of the 5-vertex graphs and their gradients
        p = {}; g = [{} for _ in range(k)]
        for bl in product(range(k), repeat=5):
            c, a = pick(bl); h = D.ixH[D.canon5[code(c, a, tuple(range(5)))]]; p[h] = padd(p.get(h, {}), mono(bl))
            for i in range(5): g[bl[i]][h] = padd(g[bl[i]].get(h, {}), mono(bl[:i] + bl[i + 1:]))
        s.T = sorted(p); s.rows = [p]
        # directions tau with sum(tau) = 0 and dF2(tau) = 0
        u, v, w = (var(i) for i in range(3)); dirs = []
        if name == 'H': dirs = [([padd(v, w, -1), padd(padd({}, u, -1), v, -1), padd(u, w)], None)]
        if name == 'B':
            A = padd(var(0, 6), var(1, 2)); C = padd(var(0, 8), var(2, 2))
            dirs = [([A, var(2, -2), padd({}, A, -1), var(2, 2)], 2), ([A, padd(C, A, -2), A, padd({}, C, -1)], None)]
        for tau, dv in dirs:
            tot = {}; dx = {}
            for i in range(k):
                tot = padd(tot, tau[i]); hi = {}
                for j in range(k):
                    if K[i][j]: hi = padd(hi, mono((j,)), 2 * sg[i] * sg[j])
                dx = padd(dx, pmul(tau[i], hi))
            assert not tot and not dx, 'direction is not tangent'
            r = {}
            for h in s.T:
                q = {}
                for i in range(k): q = padd(q, pmul(tau[i], g[i].get(h, {})))
                if dv is not None: q = pdiv(q, dv); assert q is not None
                r[h] = q
            s.rows.append(r)
        s.d = len(s.rows)
        # kernel vectors
        def kernel(B):
            t, f = B['t'], B['f']; vs = []
            for phi in product(range(k), repeat=t):
                c, a = pick(phi)
                if t and code(c, a, tuple(range(t))) != B['ty']: continue
                vec = [{} for _ in B['fl']]
                for psi in product(range(k), repeat=f - t):
                    c, a = pick(phi + psi); i = B['ix'][canonical(c, a, tuple(range(f)), t)]; vec[i] = padd(vec[i], mono(psi))
                if vec not in vs: vs.append(vec)
            return vs
        s.ker = [s.basis(kernel(B)) for B in D.blocks]; s.lker = [s.basis(kernel(B)) for B in D.loc]
        s.supp4 = set()
        for bl in product(range(k), repeat=4): c, a = pick(bl); s.supp4.add(D.L4.index(canonical(c, a, (0, 1, 2, 3))))
    def basis(s, vs):
        """For the path R+ P+ R+ R- some vectors coincide when the last mass s is 0: replace them by (difference)/s."""
        if s.name != 'B': return vs
        plain, out = [], []
        for vec in vs:
            for b in plain:
                q = [pdiv(padd(x, y, -1), 2) for x, y in zip(vec, b)]
                if all(x is not None for x in q): out.append(q); break
            else: plain.append(vec); out.append(vec)
        return out
def peval(p, x):
    """polynomial at jets of the masses"""
    r = Jet(0)
    for e, c in p.items():
        m = Jet(c)
        for i in range(3):
            for _ in range(e[i]): m = m * x[i]
        r = r + m
    return r

# ---------------------------------------------------------------- certificate
class Certificate:
    def __init__(s, fn, D):
        it = iter(open(fn).read().split()); nxt = lambda: int(next(it)); s.f = next(it); eta = nxt(); n = nxt(); nc = nxt(); s.useloc = nxt()
        s.cases = []
        for _ in range(nc): sg = nxt(); s.cases.append((sg, arb(nxt()) / 2 ** 40))
        lst = lambda: [nxt() for _ in range(nxt())]
        s.piv = [lst() for _ in D.blocks]; s.lpiv = [lst() for _ in D.loc] if s.useloc else [[] for _ in D.loc]
        s.layout = [('mu', None, len(D.L3))]; pack = lambda m: m * (m + 1) // 2
        s.dim = [len(B['fl']) - len(P) for B, P in zip(D.blocks, s.piv)]; s.ldim = [len(B['fl']) - len(P) for B, P in zip(D.loc, s.lpiv)]
        tot = len(D.L3) + sum(map(pack, s.dim)) + nc * (len(D.L4) + (sum(map(pack, s.ldim)) if s.useloc else 0))
        s.nodes = [(nxt(), [nxt() for _ in range(tot)]) for _ in range(n)]; s.segs = [(lst(), lst()) for _ in range(n - 1)]
        assert next(it, None) is None, 'trailing data'
        assert eta == 0, 'the bound must be the value of the block graph: only then do the dropped equations follow from the others'
        assert all(sg in (1, -1) for sg, _ in s.cases) and all(a[0] < b[0] for a, b in zip(s.nodes, s.nodes[1:]))

def tomat(z, o, m):
    """packed upper triangle, column by column"""
    M = [[None] * m for _ in range(m)]
    for b in range(m):
        for a in range(b + 1): M[a][b] = M[b][a] = z[o]; o += 1
    return M, o
def posdef(M, shift):
    """M - shift*1 positive definite (M a list of rows of balls)?"""
    n = len(M); A = [row[:] for row in M]
    for i in range(n): A[i][i] = A[i][i] - shift
    for c in range(n):
        if not A[c][c] > 0: return False
        for i in range(c + 1, n):
            g = A[i][c] / A[c][c]
            for j in range(i, n): A[i][j] = A[i][j] - g * A[c][j]; A[j][i] = A[i][j]
    return True

class Checker:
    def __init__(s, D, C):
        s.D = D; s.C = C; F = s.F = Family(C.f, D); s.T = F.T; s.notT = [h for h in range(D.N) if h not in set(F.T)]
        for _, z in C.nodes:                                            # case multipliers: >= 0, and 0 on the graphs that occur in the block graph
            o = len(D.L3) + sum(m * (m + 1) // 2 for m in C.dim)
            for _ in C.cases:
                nu = z[o:o + len(D.L4)]; assert min(nu) >= 0 and all(nu[i] == 0 for i in F.supp4), 'case multipliers'
                o += len(D.L4) + (sum(m * (m + 1) // 2 for m in C.ldim) if C.useloc else 0)
        s.rowsT = [{h: [] for h in F.T} for _ in D.blocks]
        for r, B in zip(s.rowsT, D.blocks):
            for (i, j), e in B['ent'].items():
                for h, c in e.items():
                    if h in r: r[h].append((i, j, c))
    def bmat(s, ker, P, n, x):
        """columns = basis of the orthogonal complement of the kernel vectors, identity on the coordinates outside P; with derivative"""
        rest = [i for i in range(n) if i not in P]; m = len(rest)
        V = [[arb(0)] * m for _ in range(n)]; W = [[arb(0)] * m for _ in range(n)]
        for a, i in enumerate(rest): V[i][a] = arb(1)
        if ker:
            assert len(ker) == len(P); K = [[peval(p, x) for p in v] for v in ker]
            KP = arb_mat([[r[i].v for i in P] for r in K]); dKP = arb_mat([[r[i].d for i in P] for r in K])
            KR = arb_mat([[r[i].v for i in rest] for r in K]); dKR = arb_mat([[r[i].d for i in rest] for r in K])
            X = KP.solve(KR) * arb(-1); Y = KP.solve(dKR + dKP * X) * arb(-1)
            for b, i in enumerate(P):
                for a in range(m): V[i][a] = X[b, a]; W[i][a] = Y[b, a]
        else: assert not P
        return V, W
    def sandwich(s, BB, R, dR):
        V, W = arb_mat(BB[0]), arb_mat(BB[1]); R = arb_mat(R); dR = arb_mat(dR); Vt = V.transpose()
        A = W * R * Vt; return V * R * Vt, A + A.transpose() + V * dR * Vt
    def part(s, seg, x, z, dz, only=None):
        """120*s_H and its derivative for the variables z (jets of the masses x)"""
        D, C, F = s.D, s.C, s.F; X = peval(F.x8, x); U = peval(F.y48, x)
        S = [Jet(120 * U.v - D.obj[h], 120 * U.d) for h in range(D.N)]; keep = None if only is None else set(only)
        Sv = [a.v for a in S]; Sd = [a.d for a in S]
        for l in range(len(D.L3)):
            m, dm = z[l], dz[l]; mx = m * X.v; dmx = dm * X.v + m * X.d
            for h, c in D.B3[l].items(): Sv[h] += m * c; Sd[h] += dm * c
            for h, c in D.A3[l].items(): Sv[h] -= mx * c; Sd[h] -= dmx * c
        o = len(D.L3); mats = []
        for k, (B, m) in enumerate(zip(D.blocks, C.dim)):
            R, o2 = tomat(z, o, m); dR, _ = tomat(dz, o, m); o = o2; mats.append((R, dR)); Q, dQ = s.sandwich(s.BB[k], R, dR)
            if keep is None:
                for (i, j), e in B['ent'].items():
                    q, dq = Q[i, j], dQ[i, j]
                    for h, c in e.items(): Sv[h] -= q * c; Sd[h] -= dq * c
            else:
                for h in keep:
                    for i, j, c in s.rowsT[k][h]: Sv[h] -= Q[i, j] * c; Sd[h] -= dQ[i, j] * c
        lmats = []
        for sg, q0 in C.cases:
            for l in range(len(D.L4)):
                n, dn = z[o + l] * sg, dz[o + l] * sg
                if n == 0 and dn == 0: continue
                for h, c in D.Q4[l].items(): Sv[h] -= n * c; Sd[h] -= dn * c
                n, dn = n * q0, dn * q0
                for h, c in D.A4[l].items(): Sv[h] += n * c; Sd[h] += dn * c
            o += len(D.L4)
            if C.useloc:
                for k, (B, m) in enumerate(zip(D.loc, C.ldim)):
                    R, o2 = tomat(z, o, m); dR, _ = tomat(dz, o, m); o = o2; lmats.append((R, dR)); Q, dQ = s.sandwich(s.LL[k], R, dR)
                    for (i, j), e in B['ent'].items():
                        q, dq = Q[i, j] * sg, dQ[i, j] * sg
                        for h, (cn, ca) in e.items(): w = cn - q0 * ca; Sv[h] -= q * w; Sd[h] -= dq * w
        return Sv, Sd, mats, lmats, X
    def columns(s, P, rows, X):
        """derivatives of 120*s_H, H in rows, in the pivot variables: matrix and its derivative along the curve"""
        D, C = s.D, s.C; A = [[None] * len(P) for _ in rows]; dA = [[None] * len(P) for _ in rows]; off = []; o = len(D.L3)
        for m in C.dim: off.append(o); o += m * (m + 1) // 2
        for j, v in enumerate(P):
            assert 0 <= v < o
            if v < len(D.L3):
                for i, h in enumerate(rows): A[i][j] = D.B3[v].get(h, 0) - X.v * D.A3[v].get(h, 0); dA[i][j] = -X.d * D.A3[v].get(h, 0)
                continue
            k = max(a for a in range(len(off)) if off[a] <= v and C.dim[a] > 0); r = v - off[k]; b = 0
            while (b + 1) * (b + 2) // 2 <= r: b += 1
            a = r - b * (b + 1) // 2; V, W = s.BB[k]
            for i, h in enumerate(rows):
                p = dp = arb(0)
                for i1, i2, c in s.rowsT[k][h]:
                    p += (V[i1][a] * V[i2][b] + (V[i1][b] * V[i2][a] if a != b else 0)) * c
                    dp += (V[i1][a] * W[i2][b] + W[i1][a] * V[i2][b] + (V[i1][b] * W[i2][a] + W[i1][b] * V[i2][a] if a != b else 0)) * c
                A[i][j] = -p; dA[i][j] = -dp
        return arb_mat(A), arb_mat(dA)
    def frame(s, t):
        D, C, F = s.D, s.C, s.F; x = masses(C.f, t)
        s.BB = [s.bmat(k, P, len(B['fl']), x) for k, P, B in zip(F.ker, C.piv, D.blocks)]
        s.LL = [s.bmat(k, P, len(B['fl']), x) for k, P, B in zip(F.lker, C.lpiv, D.loc)] if C.useloc else []
        return x
    def cell(s, g, t0, t1):
        """verify all parameters in [t0,t1] (integers, unit 2^-60); returns the smallest slack or None"""
        D, C, F = s.D, s.C, s.F; P, drop = C.segs[g]; (n0, z0), (n1, z1) = C.nodes[g], C.nodes[g + 1]; T = s.T
        rows = [h for h in T if h not in drop]; assert len(drop) == F.d and len(P) == len(rows) and set(drop) <= set(T)
        c = arb(t0 + t1) / 2 ** 61; r = arb(t1 - t0) / 2 ** 61; box = arb(c.mid(), r.upper()); a0 = arb(n0) / 2 ** 50; ln = arb(n1 - n0) / 2 ** 50; unit = arb(1) / 2 ** 30; Ps = set(P)
        slope = [arb(0) if i in Ps else arb(b - a) * unit / ln for i, (a, b) in enumerate(zip(z0, z1))]
        zat = lambda t: [arb(0) if i in Ps else arb(a) * unit + (t - a0) * d for i, (a, d) in enumerate(zip(z0, slope))]
        try:
            # ---- on the whole cell: values, derivatives, pivot variables
            x = s.frame(Jet(box, 1)); zb = zat(box); Sv, Sd, _, _, X = s.part(g, x, zb, slope, rows)
            m = [[peval(q.get(h, {}), x).v for h in drop] for q in F.rows]
            if arb_mat(m).det().contains(0): return None                # Lemma: the dropped equations follow from the others
            A, dA = s.columns(P, rows, X); y = A.solve(arb_mat([[-Sv[h]] for h in rows])); dy = A.solve(arb_mat([[-Sd[h]] for h in rows]) - dA * y)
            dz = slope[:]
            for j, v in enumerate(P): zb[v] = y[j, 0]; dz[v] = dy[j, 0]
            _, dS, M, LM, _ = s.part(g, x, zb, dz)
            # ---- at the centre
            x = s.frame(Jet(c, 1)); zc = zat(c); Sv, Sd, _, _, X = s.part(g, x, zc, slope, rows); A, dA = s.columns(P, rows, X); y = A.solve(arb_mat([[-Sv[h]] for h in rows]))
            for j, v in enumerate(P): zc[v] = y[j, 0]
            Sc, _, Mc, LMc, _ = s.part(g, x, zc, slope)
        except ZeroDivisionError: return None
        low = None
        for h in s.notT:
            v = Sc[h] - r * dS[h].abs_upper()
            if not v > 0: return None
            low = v.lower() if low is None or v.lower() < low else low
        for (R, _), (_, dR) in zip(Mc + LMc, M + LM):
            if not R: continue
            rho = arb(0)
            for row in dR:
                rho = rho.max(sum((e.abs_upper() for e in row), arb(0)))
            if not posdef(R, r * rho): return None
        return low / 120

def run(fn, D, quiet=False):
    C = Certificate(fn, D); K = Checker(D, C); n = 0; t0 = time.time(); least = None; small = None
    for g in range(len(C.segs)):
        a, b = C.nodes[g][0] << 10, C.nodes[g + 1][0] << 10; todo = [(a, b)]
        while todo:
            a, b = todo.pop(); low = K.cell(g, a, b)
            if low is None:
                if b - a < 1 << 30: print(fn, 'FAILED near', a / 2 ** 60); return False
                m = (a + b) // 2; todo += [(m, b), (a, m)]; continue
            n += 1; least = low if least is None or low < least else least; small = min(small or 1, (b - a) / 2 ** 60)
        if not quiet: print(f'  segment {g + 1}/{len(C.segs)}: {n} cells, smallest slack so far {float(least):.2e}, {time.time() - t0:.0f}s', flush=True)
    F = K.F; ends = [peval(F.x8, masses(C.f, Jet(arb(C.nodes[i][0]) / 2 ** 50))).v / 8 for i in (0, -1)]
    print(f'{fn}: ALL VERIFIED, {n} cells, x from {float(ends[0].mid()):.10f} to {float(ends[1].mid()):.10f}, smallest slack {float(least):.2e}, smallest cell {small:.1e}, {time.time() - t0:.0f}s', flush=True)
    return True
if __name__ == '__main__':
    t = time.time(); D = Data(); print(f'flag data: {time.time() - t:.0f}s', flush=True)
    ok = [run(f, D) for f in sys.argv[1:]]; print('ALL VERIFIED' if ok and all(ok) else 'FAILURE'); raise SystemExit(0 if ok and all(ok) else 1)
