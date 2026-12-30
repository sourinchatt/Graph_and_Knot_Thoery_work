"""Exact tangling of physical networks, averaged over random spanning trees (Theorem 9.2 of the paper).

A network is a list of vertex positions (n x 3) and a list of links (i, j), drawn as straight segments.
Curved links: add vertices along them. Links may have any positive lengths; the default 1 counts links.
A random spanning tree T has probability proportional to the product of 1/length over its links.
Each link outside the tree closes one loop.

  linking_index(net1, net2) = mean of  sum lk(loop_e, loop_f)^2 / (length(loop_e) length(loop_f))
  handedness(net)           = mean of  sum writhe(loop_e) / length(loop_e)

Command line:
  python3 entanglement.py nodes1.csv links1.csv nodes2.csv links2.csv
where a nodes file has lines x,y,z and a links file has lines i,j (0-based row numbers of the nodes file).
"""
import sys
import numpy as np


def gauss_matrix(P1, E1, P2, E2):
    """Gauss linking integral of every pair of straight links (signed solid angle / 4 pi)."""
    P1, P2, E1, E2 = np.asarray(P1, float), np.asarray(P2, float), np.asarray(E1), np.asarray(E2)
    c, d = P2[E2[:, 0]], P2[E2[:, 1]]
    out = np.zeros((len(E1), len(E2)))
    for k, (i, j) in enumerate(E1):
        a, b = P1[i], P1[j]
        r = [c - a, d - a, d - b, c - b]
        n = [np.cross(r[m], r[(m + 1) % 4]) for m in range(4)]
        size = [np.linalg.norm(x, axis=1) for x in n]
        ok = np.min(size, axis=0) > 1e-12                      # coplanar or touching links give 0
        n = [x / np.where(ok, s, 1)[:, None] for x, s in zip(n, size)]
        angle = sum(np.arcsin(np.clip((n[m] * n[(m + 1) % 4]).sum(1), -1, 1)) for m in range(4))
        sign = np.sign((np.cross(d - c, b - a) * r[0]).sum(1))
        out[k] = np.where(ok, angle * sign / (4 * np.pi), 0)
    return out


def cycle_basis(n, E):
    """Integer basis of the loops, one column per link outside a breadth-first forest."""
    adj = [[] for _ in range(n)]
    for e, (i, j) in enumerate(E):
        adj[i].append((j, e, 1)); adj[j].append((i, e, -1))
    parent, tree = {}, set()
    for root in range(n):
        if root in parent: continue
        parent[root] = None; queue = [root]
        for u in queue:
            for v, e, s in adj[u]:
                if v not in parent:
                    parent[v] = (u, e, s); tree.add(e); queue.append(v)
    rest = [e for e in range(len(E)) if e not in tree]
    B = np.zeros((len(E), len(rest)))
    for col, e in enumerate(rest):
        B[e, col] = 1
        for v, sign in ((E[e][0], 1), (E[e][1], -1)):
            while parent[v] is not None:
                u, f, s = parent[v]; B[f, col] += sign * s; v = u
    return B


def linking_index(P1, E1, P2, E2, len1=None, len2=None):
    """Returns (index, independent loops in network 1, independent loops in network 2)."""
    B1, B2 = cycle_basis(len(P1), E1), cycle_basis(len(P2), E2)
    l1 = np.ones(len(E1)) if len1 is None else np.asarray(len1, float)
    l2 = np.ones(len(E2)) if len2 is None else np.asarray(len2, float)
    L = B1.T @ gauss_matrix(P1, E1, P2, E2) @ B2
    if L.size and np.abs(L - np.rint(L)).max() > 1e-6:
        raise ValueError('linking numbers are not integers: do the two networks touch?')
    L = np.rint(L)
    M1, M2 = B1.T @ (l1[:, None] * B1), B2.T @ (l2[:, None] * B2)
    return float(np.sum(np.linalg.solve(M1, L) * np.linalg.solve(M2, L.T).T)), B1.shape[1], B2.shape[1]


def handedness(P, E, lengths=None):
    B = cycle_basis(len(P), E)
    l = np.ones(len(E)) if lengths is None else np.asarray(lengths, float)
    W = gauss_matrix(P, E, P, E); np.fill_diagonal(W, 0)
    return float(np.trace(np.linalg.solve(B.T @ (l[:, None] * B), B.T @ W @ B)))


if __name__ == '__main__':
    if len(sys.argv) != 5:
        sys.exit(__doc__)
    n1, e1, n2, e2 = (np.loadtxt(f, delimiter=',', ndmin=2) for f in sys.argv[1:])
    e1, e2 = e1.astype(int), e2.astype(int)
    q, b1, b2 = linking_index(n1, e1, n2, e2)
    print('independent loops: %d and %d' % (b1, b2))
    print('tangling index: %.6g' % q)
    if b1 and b2:
        print('per independent loop: %.6g and %.6g (random trees on interlocked cubic grids: 0.2527)' % (q / b1, q / b2))
    print('handedness: %.6g and %.6g' % (handedness(n1, e1), handedness(n2, e2)))
