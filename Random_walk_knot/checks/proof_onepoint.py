#!/usr/bin/env python3
r"""Exact tests of the identities in the proof of Lemma A.1 (bound for one point).

Everything is done on small graphs with step weight W per edge (1/6 in 3D pieces, 1/4 on planar
pieces) and killing outside D.  The loop-erased path is itself a Markov chain on self-avoiding
paths: from path eta a step to a neighbour y gives eta+y, or eta cut back to y.  Its Green matrix
gives, WITHOUT using any LERW formula, the total weight of walks omega with LE(Gamma omega)=eta.

A. prefix identity:
   weight{omega1: LE(Gamma omega1)=eta} = sum over v in the common prefix of
       G_{D\Gamma[0,v)}(w,v) 6^{-|xi|} det G_{D\Gamma[0,v]}[xi \ v]
A'. the same split by v = lowest vertex of Gamma hit (refined chain that remembers the lowest index).
B. sum over v:  sum_v G_{D\Gamma[0,v)}(w,v) H_v(u') = G_D(w,u'),
   H_v(u') = weight of walks u'->v, stopped at v, avoiding Gamma[0,v).
C. one-point: mass{x on LE(Gamma omega)}, omega run until it is killed,
   = sum_eta weight(eta) P_x(S[1..] avoids eta), and the bound used in (*).
"""
import itertools, random, sys
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spl

def grid(dims):
    V = list(itertools.product(*[range(d) for d in dims]))
    idx = {v: i for i, v in enumerate(V)}
    N = [[] for _ in V]
    for v in V:
        for k in range(len(dims)):
            for s in (-1, 1):
                u = list(v); u[k] += s; u = tuple(u)
                if u in idx: N[idx[v]].append(idx[u])
    return V, idx, N

class Graph:
    def __init__(self, dims, W):
        self.V, self.idx, self.N = grid(dims); self.W = W; self.n = len(self.V)
        self.P = np.zeros((self.n, self.n))
        for i in range(self.n):
            for j in self.N[i]: self.P[i, j] = W
        self.cache = {}
    def G(self, removed=()):
        """Green matrix of the walk killed on D^c and on `removed` (zeros on removed)."""
        key = frozenset(removed)
        if key in self.cache: return self.cache[key]
        keep = [i for i in range(self.n) if i not in key]
        M = np.zeros((self.n, self.n))
        if keep:
            K = np.ix_(keep, keep)
            M[K] = np.linalg.inv(np.eye(len(keep)) - self.P[K])
        self.cache[key] = M
        return M

def random_sap(g, start, L, rng, avoid=frozenset()):
    for _ in range(1000):
        p = [start]
        while len(p) <= L:
            c = [y for y in g.N[p[-1]] if y not in p and y not in avoid]
            if not c: break
            p.append(rng.choice(c))
        if len(p) == L + 1: return tuple(p)
    return None

def le_green(g, Gamma):
    """Exact weights: dict (lowest index j, path eta) -> total weight of omega from w with
    LE(Gamma omega)=eta and lowest vertex of Gamma visited = Gamma_j."""
    pos = {}
    start = (len(Gamma) - 1, tuple(Gamma))
    states = {start: 0}; todo = [start]; rows = []; cols = []
    where = {x: j for j, x in enumerate(Gamma)}
    while todo:
        s = todo.pop(); j, eta = s; i = states[s]
        for y in g.N[eta[-1]]:
            if y in eta: new = eta[:eta.index(y) + 1]
            else: new = eta + (y,)
            jj = min(j, where[y]) if y in where else j
            t = (jj, new)
            if t not in states: states[t] = len(states); todo.append(t)
            rows.append(states[t]); cols.append(i)
    n = len(states)
    A = sp.csc_matrix((np.full(len(rows), g.W), (rows, cols)), shape=(n, n))
    b = np.zeros(n); b[0] = 1
    sol = spl.spsolve(sp.identity(n, format='csc') - A, b)
    return {s: sol[i] for s, i in states.items()}

def test(dims, W, LG, trials, seed, onept=True):
    rng = random.Random(seed); g = Graph(dims, W); GD = g.G()
    worstA = worstB = worstC = 0; nst = 0; ratios = []
    for _ in range(trials):
        Gamma = random_sap(g, rng.randrange(g.n), LG, rng)
        if Gamma is None: continue
        w = Gamma[-1]
        gr = le_green(g, Gamma); nst = max(nst, len(gr))
        # A' : split by lowest vertex
        tot = {}
        for (j, eta), val in gr.items():
            v = Gamma[j]
            assert eta[:j + 1] == Gamma[:j + 1]       # prefix really kept
            xi = eta[j:]                              # from v to x
            f = g.G(Gamma[:j])[w, v] * W ** (len(xi) - 1)
            if len(xi) > 1:
                H = g.G(Gamma[:j + 1]); I = list(xi[1:])
                f *= np.linalg.det(H[np.ix_(I, I)])
            worstA = max(worstA, abs(f - val) / max(val, 1e-300))
        # B : sum over v
        for u in range(g.n):
            s = 0
            for j, v in enumerate(Gamma):
                Gj = g.G(Gamma[:j])
                if Gj[v, v] > 0: s += Gj[w, v] * (Gj[u, v] / Gj[v, v])
            worstB = max(worstB, abs(s - GD[w, u]))
        # C : x on LE at the end; compare with a direct absorbing computation
        if onept:
            for x in range(g.n):
                if x in Gamma: continue
                m1 = 0
                for (j, eta), val in gr.items():
                    if eta[-1] != x: continue
                    # P_x(S[1..] avoids eta until killed)
                    keep = g.G(eta)
                    esc = 0
                    kill = 1 - W * np.array([len(g.N[i]) for i in range(g.n)])
                    esc = kill[x] + sum(W * (keep[y] @ kill) for y in g.N[x] if y not in eta)
                    m1 += val * esc
                # direct: mass that the final path (when killed) contains x
                kill = 1 - W * np.array([len(g.N[i]) for i in range(g.n)])
                m2 = sum(val * kill[eta[-1]] for (j, eta), val in gr.items() if x in eta)
                worstC = max(worstC, abs(m1 - m2))
    print(f"dims={dims} W=1/{round(1/W)} |Gamma|={LG} states<= {nst}: "
          f"max rel err A'={worstA:.2e}, max err B={worstB:.2e}, max err C={worstC:.2e}", flush=True)

if __name__ == "__main__":
    test((3, 3), 1/4, 3, 12, 1)
    test((2, 2, 2), 1/6, 3, 12, 2)
    test((2, 2, 3), 1/6, 4, 6, 3, onept=True)
    test((3, 4), 1/4, 5, 6, 4)
