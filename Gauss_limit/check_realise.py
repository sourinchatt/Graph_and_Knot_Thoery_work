"""Realisation theorem on examples.  A signed chord diagram is drawn as a closed polygon through marked points; each marked
crossing becomes an odd twist row (P: parallel strands, R: antiparallel).  The Gauss code is tested for planarity (genus 0)
and v2/n^2, v3/n^3 are compared with the block formula.  Also: alternating diagrams have eps = const*(-1)^index."""
from lib import *
def draw(seq, k, rng):
    c = rng.random((k, 2)); ang = rng.random((k, 2)) * 2 * np.pi; seen = [0] * k; P = []; r = 1e-3
    for a in seq:
        th = ang[a, seen[a]]; seen[a] += 1; u = np.array([np.cos(th), np.sin(th)]) * r; P += [c[a] - u, c[a] + u, rng.random(2)]
    X = gauss(np.array(P))
    marked = {i: seq[int(s) // 3] for i, (s, t, _) in enumerate(X) if int(s) % 3 == 0 == int(t) % 3 and seq[int(s) // 3] == seq[int(t) // 3]}
    assert len(marked) == k
    return X, marked
def insert(X, marked, e, typ, a, rng):
    ev = sorted([(s, i, 0) for i, (s, t, _) in enumerate(X)] + [(t, i, 1) for i, (s, t, _) in enumerate(X)])
    f = ({}, {}); x = 0
    for _, i, w in ev: f[w][i] = x; x += a[marked[i]] if i in marked else 1
    p = []; tau = []; eps = []
    for i, (_, _, ta) in enumerate(X):
        if i in marked:
            b = marked[i]
            for j in range(a[b]): p.append((f[0][i] + j, f[1][i] + (j if typ[b] == 'P' else a[b] - 1 - j))); tau.append(ta * (-1) ** j); eps.append(e[b])
        else: p.append((f[0][i], f[1][i])); tau.append(ta); eps.append(int(rng.choice([-1, 1])))
    return np.array(p), np.array(tau), np.array(eps)
def block(seq, k, e, typ, w):
    q = [[i for i, c in enumerate(seq) if c == a] for a in range(k)]; cr = lambda i, j: (q[i][0] < q[j][0] < q[i][1]) != (q[i][0] < q[j][1] < q[i][1])
    K = np.array([[float(cr(i, j) if i != j else typ[i] == 'P') for j in range(k)] for i in range(k)])
    v = np.array(e) * np.array(w); h = K @ v; M = K * v; return v @ h / 8, (v * h * h).sum() / 16 - np.trace(M @ M @ M) / 48
if __name__ == '__main__':
    rng = np.random.default_rng(5); C5 = [0, 4, 1, 0, 2, 1, 3, 2, 4, 3]
    for name, seq, k, e, typ in [('5-cycle, mixed types and signs', C5, 5, [1, -1, 1, 1, -1], 'PRRPR'), ('5-cycle, all R, all +', C5, 5, [1] * 5, 'RRRRR'),
                                 ('one crossing pair', [0, 1, 0, 1], 2, [1, -1], 'PR'), ('path on 3 chords', [0, 1, 0, 2, 1, 2], 3, [1, -1, 1], 'RPR')]:
        X, m = draw(seq, k, rng); print(f"{name}: {len(X)-k} further crossings")
        for a0 in (11, 41, 121):
            a = [a0 + 2 * (i % 3) * (a0 // 6) for i in range(k)]; p, tau, eps = insert(X, m, e, typ, a, rng); n = len(p); x, y = block(seq, k, e, typ, np.array(a) / n)
            print(f"   n={n:4d} genus {genus(p,tau)}  v2/n^2 = {v2(p,tau,eps)/n**2:+.5f} (block formula {x:+.5f})   v3/n^3 = {v3(p,tau,eps)/n**3:+.5f} ({y:+.5f})", flush=True)
    bad = tot = 0
    for _ in range(200):
        P = rng.random((int(rng.integers(5, 14)), 2)); X = gauss(P)
        if len(X) < 3: continue
        p, tau = pos(X); alt = tau * (-1) ** p[:, 0]; ind = []
        for s, t, _ in X:
            i, j = int(s), int(t); N = len(P); z = P[i] * (1 - s + i) + P[(i + 1) % N] * (s - i); u = P[(i + 1) % N] - P[i]; v = P[(j + 1) % N] - P[j]
            w = u / np.hypot(*u) + v / np.hypot(*v); Q = P - z - 1e-7 * np.array([-w[1], w[0]]) / np.hypot(*w); th = np.arctan2(Q[:, 1], Q[:, 0])
            D = (np.diff(np.r_[th, th[0]]) + np.pi) % (2 * np.pi) - np.pi; ind.append(round(D.sum() / 2 / np.pi))
        tot += 1; bad += len(set(alt * (1 - 2 * (np.array(ind) % 2)))) > 1
    print(f"alternating diagrams, eps = const*(-1)^index: {tot} random curves, {bad} violations")
