#!/usr/bin/env python3
r"""Exact check of the inequality in the proof of Lemma A.1 on a small planar grid D (weight 1/4).

M(x; J) = mass of walks omega from w with x on LE(Gamma omega) and kept vertex v = Gamma_j, j in J
        = sum_{j in J} G_{D\Gamma[0,v)}(w,v) sum_{xi: x->v} W^|xi| det(...) P_x(S[1..] avoids Gamma[0,v] u xi)
U(x)    = sum_beta W^|beta| det G_D[beta] sum_u' P_u(exit B2 at u', beta not hit) G_D(w,u')
                                      * P_x(S[1..] leaves B1 without hitting beta)
beta = initial piece of the reversed path up to its first exit from B1.
Claim: M(x;J) <= U(x) if Gamma_j is outside B2 for all j in J -- even if Gamma itself enters B2.
"""
import itertools, random, time
import numpy as np
from proof_onepoint import Graph, random_sap

W = 0.25

def downdate(G, a):
    """Green matrix after additionally killing at a."""
    if G[a, a] == 0: return G
    return G - np.outer(G[:, a], G[a, :]) / G[a, a]

def escape_from(g, x, bad, region):
    """P_x(S[1..] leaves `region` before hitting bad (bad contains x))."""
    keep = [i for i in region if i not in bad]
    K = np.ix_(keep, keep)
    Gk = np.linalg.inv(np.eye(len(keep)) - g.P[K]) if keep else np.zeros((0, 0))
    out = {i: 1 - sum(W for y in g.N[i] if y in region) for i in region}
    pos = {i: k for k, i in enumerate(keep)}
    r = out[x]
    for y in g.N[x]:
        if y in pos: r += W * sum(Gk[pos[y], k] * out[z] for z, k in pos.items())
    return r

def M_exact(g, Gamma, x, J):
    w = Gamma[-1]; total = 0.0
    allD = set(range(g.n))
    for j in J:
        v = Gamma[j]
        g0 = g.G(Gamma[:j])[w, v]
        if g0 == 0: continue
        blocked = set(Gamma[:j + 1])
        if x in blocked: continue
        G0 = g.G(Gamma[:j + 1])
        # DFS over self-avoiding xi from x to v
        kill = np.array([1 - W * len(g.N[i]) for i in range(g.n)])
        def rec(path, weight, G):
            nonlocal total
            z = path[-1]
            for y in g.N[z]:
                if y == v:      # G is already killed on Gamma[0,v] and on the path
                    esc = kill[x] + W * sum(G[a] @ kill for a in g.N[x])
                    total += g0 * weight * W * esc
                elif y not in blocked and y not in path:
                    rec(path + [y], weight * W * G[y, y], downdate(G, y))
        rec([x], G0[x, x], downdate(G0, x))
    return total

def U_bound(g, w, x, B1, B2):
    GD = g.G(); tot = 0.0; B1 = set(B1); B2 = set(B2)
    def rec(path, weight, G):
        nonlocal tot
        z = path[-1]
        if z not in B1:
            beta = set(path)
            # exit distribution of B2 from u=z avoiding beta after time 0
            if z not in B2: s = GD[w, z]
            else:
                keep = [i for i in B2 if i not in beta]
                Gk = np.linalg.inv(np.eye(len(keep)) - g.P[np.ix_(keep, keep)]) if keep else np.zeros((0, 0))
                ex = np.zeros(g.n)
                for y in g.N[z]:
                    if y not in B2: ex[y] += W
                    elif y not in beta:
                        k = keep.index(y)
                        for m, a in enumerate(keep):
                            for b in g.N[a]:
                                if b not in B2: ex[b] += W * Gk[k, m] * W
                s = ex @ GD[:, w]
            tot += weight * s * escape_from(g, x, beta, B1)
            return
        for y in g.N[z]:
            if y not in path: rec(path + [y], weight * W * G[y, y], downdate(G, y))
    rec([x], GD[x, x], downdate(GD, x))
    return tot

def main():
    rng = random.Random(7); t0 = time.time()
    dims = (4, 5); g = Graph(dims, W)
    ix = lambda a, b: g.idx[(a, b)]
    x = ix(1, 2)
    plus = [x] + g.N[x]; block = [ix(a, b) for a in (0, 1, 2) for b in (1, 2, 3)]
    for name, B1, B2 in (("B1=x,B2=plus", [x], plus), ("B1=x,B2=3x3", [x], block), ("B1=plus,B2=3x3", plus, block)):
        res = {"far": [], "past near x, v far": [], "v near x allowed": []}
        for kind in res:
            tries = 0
            while len(res[kind]) < 25 and tries < 4000 and time.time() - t0 < 60:
                tries += 1
                L = rng.randrange(4, 10)
                if kind == "far":
                    G_ = random_sap(g, rng.randrange(g.n), L, rng, avoid=set(B2))
                    if G_ is None or G_[0] in B2: continue
                    J = range(len(G_))
                else:
                    G_ = random_sap(g, rng.randrange(g.n), L, rng, avoid={x})
                    if G_ is None or G_[0] == x or G_[-1] in B2 or not (set(G_) & set(B2)): continue
                    if kind == "past near x, v far":
                        last = max(j for j, a in enumerate(G_) if a in B2)
                        J = range(last + 1, len(G_))
                    else: J = range(len(G_))
                M = M_exact(g, G_, x, J); U = U_bound(g, G_[-1], x, B1, B2)
                res[kind].append(M / U)
            r = np.array(res[kind])
            if len(r) == 0: print(name, kind, 'no sample'); continue
            print(f"{name:15s} {kind:20s} n={len(r):3d}  max M/U = {r.max():.4f}  min = {r.min():.4f}", flush=True)
    print("time", round(time.time() - t0, 1))

if __name__ == "__main__": main()
