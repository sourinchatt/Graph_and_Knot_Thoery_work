"""Shared helpers.  A crossing is stored as passages (first, second), tau = sign det(first tangent, second tangent)."""
import os, subprocess
import numpy as np
from curves import gauss
HERE = os.path.dirname(os.path.abspath(__file__))
def exe(name):
    b, s = os.path.join(HERE, name), os.path.join(HERE, name + '.c')
    if not os.path.exists(b) or os.path.getmtime(b) < os.path.getmtime(s):
        subprocess.run(['gcc', '-O2', '-o', b, s, '-lm'], check=True)
    return b
def pos(X, shift=0):
    """passage numbers 0..2n-1 (shift = move the base point) and tau"""
    n = len(X); pas = sorted([(c[0], k) for k, c in enumerate(X)] + [(c[1], k) for k, c in enumerate(X)])
    p = np.zeros((n, 2), int); seen = {}
    for i, (x, k) in enumerate(pas): p[k, seen.get(k, 0)] = i; seen[k] = 1
    tau = np.array([c[2] for c in X]).copy()
    if shift:
        q = (p - shift) % (2 * n); sw = q[:, 0] > q[:, 1]; tau[sw] *= -1; q[sw] = q[sw][:, ::-1]; p = q
    return p, tau
def directed(p):
    s, t = p[:, 0], p[:, 1]
    return ((s[:, None] < s[None]) & (s[None] < t[:, None]) & (t[:, None] < t[None])).astype(np.int64)
def inter(p): A = directed(p); return A + A.T
def v3(p, tau, eps):
    """Polyak-Viro formula, O(n^3) integer count"""
    s = f"{len(p)}\n" + "".join(f"{a if t*e>0 else b} {b if t*e>0 else a} {e}\n" for (a, b), t, e in zip(p, tau, eps))
    return float(subprocess.run([exe('v3fast')], input=s, capture_output=True, text=True).stdout)
def a4(p, tau, eps):
    """[n, a4, leading formula, c_empty, sum|c_i|, sum|c_ij|, sum|c_ijk|]"""
    s = f"{len(p)}\n" + "\n".join(f"{a} {b} {t} {e}" for (a, b), t, e in zip(p, tau, eps))
    return [float(x) for x in subprocess.run([exe('a4')], input=s, capture_output=True, text=True).stdout.split()]
def cubic8(p, eps):
    """sum over triples of W eps eps eps (integer): W=2 triangle, W=1 exactly two crossing pairs"""
    A = inter(p); e = np.asarray(eps).astype(np.int64); B = A * e[None]
    tri = int(np.trace(B @ B @ B)) // 6; h = B.sum(1); paths = int((e * (h * h - A.sum(1))).sum()) // 2
    return 2 * tri + (paths - 3 * tri)
def v2(p, tau, eps):
    A = inter(p); return int(eps @ A @ eps - tau @ A @ tau) // 8
def torus(p, q, N=None):
    """shadow of the closed p-strand braid of T(p,q)"""
    N = N or 60 * p * q; t = np.arange(N) / N * 2 * np.pi + .01234
    r = 3 + np.cos(q * t); return np.c_[r * np.cos(p * t), r * np.sin(p * t)]
def genus(p, tau):
    """genus of the surface carrying the signed Gauss code (0 iff the code is planar)"""
    n = len(p); L = 2 * n; nxt = {}
    for (s, t), ta in zip(p, tau):
        o = [('o', s), ('o', t), ('i', s), ('i', t)] if ta > 0 else [('o', s), ('i', t), ('i', s), ('o', t)]
        for j in range(4): nxt[o[j]] = o[(j + 1) % 4]
    opp = lambda h: ('i', (h[1] + 1) % L) if h[0] == 'o' else ('o', (h[1] - 1) % L)
    seen = set(); F = 0
    for h in list(nxt):
        if h in seen: continue
        F += 1; g = h
        while g not in seen: seen.add(g); g = nxt[opp(g)]
    return (2 - (n - 2 * n + F)) // 2
