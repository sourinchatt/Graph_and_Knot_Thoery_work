"""Exact toggling formulas for Kemeny's constant and the graphon prediction B_W."""
import numpy as np


def sample_sbm(sizes, P, rng):
    """Simple graph with deterministic block sizes and independent edges."""
    lab = np.repeat(np.arange(len(sizes)), sizes)
    n = lab.size
    prob = np.asarray(P, float)[lab][:, lab]
    U = rng.random((n, n))
    A = np.triu(U < prob, 1)
    return (A | A.T).astype(float), lab


def kemeny_eig(A, s=1.0):
    d = A.sum(1)
    S = A / np.sqrt(np.outer(d, d))
    mu = np.linalg.eigvalsh(S)
    return np.sum((1.0 - mu[:-1]) ** (-s))


def exact_toggle_all(A):
    """Exact K(G) and exact K(G xor uv)-K(G) for ALL pairs (Sherman-Morrison).

    eps=+1 for a nonedge (addition), eps=-1 for an edge (deletion).
    """
    n = A.shape[0]
    d = A.sum(1)
    m = d.sum() / 2
    J = np.full((n, n), 1.0 / n)
    Lp = np.linalg.inv(np.diag(d) - A + J) - J
    l = np.diag(Lp).copy()
    r = Lp @ d
    Q = (Lp * d) @ Lp
    ld = l @ d
    K = ld - d @ r / (2 * m)
    alpha = 2 * m * l + ld - 2 * r - K           # stationary mean hitting time of u
    R = l[:, None] + l[None, :] - 2 * Lp
    eps = 1 - 2 * A
    m1 = m + eps
    gu = l[:, None] - Lp
    gv = Lp - l[None, :]
    q = np.diag(Q)
    s2 = q[:, None] + q[None, :] - 2 * Q + eps * (gu ** 2 + gv ** 2)
    s1 = r[:, None] - r[None, :] + eps * (gu + gv)
    var = s2 / (2 * m1) - (s1 / (2 * m1)) ** 2
    dK = (eps * (alpha[:, None] + alpha[None, :]) + R) / (2 * m1) \
        - 2 * eps * m1 * var / (1 + eps * R)
    np.fill_diagonal(dK, np.nan)
    return K, dK, alpha


def h1(t):
    """h(t) = (1-t)^-2 - 1 - 2t = t^2(3-2t)/(1-t)^2."""
    return t * t * (3 - 2 * t) / (1 - t) ** 2


def BG_all(A):
    """Finite-graph first-order kernel B_G(u,v) (Proposition 7), q = 1."""
    n = A.shape[0]
    d = A.sum(1)
    sd = np.sqrt(d)
    S = A / np.outer(sd, sd)
    phi = sd / np.sqrt(d.sum())
    w, V = np.linalg.eigh(S - np.outer(phi, phi))
    R = (V * h1(w)) @ V.T
    RS = np.einsum('ij,j,ij->i', V, w * h1(w), V)
    mbar = (A / d[None, :]).sum(1) / d            # mean inverse degree of neighbours
    one = -2 * mbar / d - RS / d
    return n ** 2 * (2 / np.outer(d, d) + one[:, None] + one[None, :] + 2 * R / np.outer(sd, sd))


def BW_blocks(al, P):
    """B_W for a block graphon: weights al, densities P. Returns matrix of block values."""
    al = np.asarray(al, float)
    P = np.asarray(P, float)
    k = al.size
    d = P @ al
    rho = al @ d
    T = P / np.sqrt(np.outer(d, d)) * np.sqrt(np.outer(al, al))
    psi1 = np.sqrt(al * d / rho)
    w, V = np.linalg.eigh(T - np.outer(psi1, psi1))
    F = V / np.sqrt(al)[:, None]                  # eigenfunctions as block values
    R = (F * h1(w)) @ F.T
    TR = np.einsum('ij,j,ij->i', F, w * h1(w), F)
    mb = (P / d[None, :]) @ al / d
    one = -2 * mb / d - TR / d
    return 2 / np.outer(d, d) + one[:, None] + one[None, :] + 2 * R / np.sqrt(np.outer(d, d))


def FW_blocks(al, P, s=1.0):
    al = np.asarray(al, float)
    P = np.asarray(P, float)
    d = P @ al
    T = P / np.sqrt(np.outer(d, d)) * np.sqrt(np.outer(al, al))
    mu = np.sort(np.linalg.eigvalsh(T))[::-1][1:]
    noise = np.sum(np.outer(al, al) * P * (1 - P) / np.outer(d, d))
    return -1 - s + np.sum((1 - mu) ** (-s) - 1 - s * mu) + s * (s + 1) / 2 * noise


def two_block(alpha, a, b, c):
    """Closed form: B11, B12, B22 and the iff-criterion left-hand sides (compare with 1)."""
    beta = 1 - alpha
    d1 = alpha * a + beta * b
    d2 = alpha * b + beta * c
    rho = alpha * d1 + beta * d2
    s = beta * b / d1
    t = alpha * b / d2
    mu = 1 - s - t
    Phi = mu ** 2 * (3 - 2 * mu) / (1 - mu) ** 2
    lhs1 = 2 * s * (1 - d1 / d2) + beta * b / alpha * Phi
    lhs2 = 2 * t * (1 - d2 / d1) + alpha * b / beta * Phi
    B11 = 2 / d1 ** 2 * (lhs1 - 1)
    B22 = 2 / d2 ** 2 * (lhs2 - 1)
    m1 = (1 - s) / d1 + s / d2
    m2 = (1 - t) / d2 + t / d1
    kap = s / t
    B12 = 2 / (d1 * d2) * (1 - d2 * m1 - d1 * m2) - Phi / rho * (2 + mu * (kap + 1 / kap))
    return dict(d1=d1, d2=d2, s=s, t=t, mu=mu, lhs1=lhs1, lhs2=lhs2, B11=B11, B12=B12, B22=B22)


def exact_moment_toggle_all(A, qs, npts=64, radius=None):
    """n x n arrays eps_uv [F_q(G xor uv) - F_q(G)] for every q in qs and ALL pairs u != v.

    Uses  det(zD'-A') = det(zD-A) * Dl_uv(z),
          Dl_uv(z) = 1 + eps (z(g_uu+g_vv) - 2 g_uv) + (z^2-1)(g_uu g_vv - g_uv^2),  g(z)=(zD-A)^{-1},
    so that F_q(G')-F_q(G) = -(1/2 pi i) \\oint f'(z) log Dl_uv(z) dz, f(z)=(1-z)^{-q}, over a circle
    enclosing all transition eigenvalues of G and G' except 1.  Exact up to rounding and
    the (exponentially small) trapezoidal error.
    """
    n = A.shape[0]
    d = A.sum(1)
    sd = np.sqrt(d)
    lam, V = np.linalg.eigh(A / np.outer(sd, sd))
    V = V / sd[:, None]                                   # g(z) = V (z-lam)^{-1} V^T
    rad = np.abs(lam[:-1]).max()
    r = 1.6 * rad if radius is None else radius
    assert rad + 4 / d.min() < r < 1
    eps = 1 - 2 * A
    out = [np.zeros((n, n)) for _ in qs]
    th = (np.arange(npts // 2) + .5) * 2 * np.pi / npts   # upper half circle; conjugate symmetry
    for t in th:
        z = r * np.exp(1j * t)
        w = 1 / (z - lam)
        g = (V * w.real) @ V.T + 1j * ((V * w.imag) @ V.T)
        gd = np.diag(g).copy()
        s = gd[:, None] + gd[None, :]
        x = eps * (z * s - 2 * g) + (z * z - 1) * (np.outer(gd, gd) - g * g)
        lg = np.log1p(x)
        for k, q in enumerate(qs):
            c = -q * (1 - z) ** (-q - 1) * z * 2 / npts
            out[k] += c.real * lg.real - c.imag * lg.imag
    for o in out:
        o *= eps
        np.fill_diagonal(o, np.nan)
    return out


def gnp(n, p, rng):
    A = np.triu(rng.random((n, n)) < p, 1)
    return (A | A.T).astype(float)


def limit_constants(c, p):
    """alpha, V, theta of Theorem 5."""
    from scipy.special import iv
    s = np.sqrt((1 - p) / p)
    y = s * c
    al = 2 * iv(2, 2 * y) / (s * y)
    V = iv(1, 4 * y) / (2 * y) - (iv(1, 2 * y) / y) ** 2 - s * s * al ** 2
    return al, V, al / (2 * p * np.sqrt(V))
