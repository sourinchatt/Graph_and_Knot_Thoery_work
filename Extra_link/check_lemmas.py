"""Sizes of the quantities bounded in Lemmas 9, 10 and 11 on G(n,1/2). Floating point; evidence only."""
import sys, time
import numpy as np
from lib import *
t0 = time.time(); rng = np.random.default_rng(8); p = .5; s2 = (1 - p) / p
for n in (300, 600, 1200):
    A = gnp(n, p, rng); d = A.sum(1); L = np.sqrt(np.log(n) / n)
    H = A - p * (1 - np.eye(n)); Y = H / (p * np.sqrt(n))
    phi = np.sqrt(d / d.sum()); X = np.sqrt(n) * (A / np.sqrt(np.outer(d, d)) - np.outer(phi, phi))
    ly, Vy = np.linalg.eigh(Y); lx, Vx = np.linalg.eigh(X); one = np.ones(n)
    rad = 2 * np.sqrt(s2) + 1; mY = mX = m1 = 0; off = ~np.eye(n, dtype=bool)
    for t in (np.arange(16) + .5) * np.pi / 16:
        z = rad * np.exp(1j * t)
        a = 1 / (z - ly); G = (Vy * a.real) @ Vy.T + 1j * (Vy * a.imag) @ Vy.T
        b = 1 / (z - lx); GX = (Vx * b.real) @ Vx.T + 1j * (Vx * b.imag) @ Vx.T
        mY = max(mY, abs(G[off]).max()); mX = max(mX, abs(GX[off]).max()); m1 = max(m1, abs(G @ one).max())
    g = H @ H / (p * (1 - p) * np.sqrt(n)); iu = np.triu_indices(n, 1)
    print('n=%4d ||Y||=%.3f ||X||=%.3f ||X-Y||_HS=%.3f | contour |z|=%.0f: max|G_Y|/L=%.2f max|G_X|/L=%.2f max|1^T G_Y e_v|/sqrt(log n)=%.2f | max|X^2_uv - s2 g_uv/sqrt n|/L^2=%.2f | max g/sqrt(log n)=%.2f'
          % (n, abs(ly).max(), abs(lx).max(), np.linalg.norm(X - Y), rad, mY / L, mX / L, m1 / np.sqrt(np.log(n)), abs((X @ X - s2 * g / np.sqrt(n))[iu]).max() / L ** 2, g[iu].max() / np.sqrt(np.log(n))))
print('time %.0f s' % (time.time() - t0), file=sys.stderr)
