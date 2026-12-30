"""Figure 1 of the paper: two plane curves with their chord diagrams (written to ../fig1.pdf)."""
import numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from curves import gauss
plt.rcParams.update({'font.family': 'serif', 'mathtext.fontset': 'cm', 'font.size': 11, 'pdf.fonttype': 42})
RED, BLUE = '#b2182b', '#2166ac'
def curve(z): return np.c_[z.real, z.imag]
def at(P, x): i = int(x); f = x - i; return P[i] * (1 - f) + P[(i + 1) % len(P)] * f
N = 1500; t = (np.arange(N) + .3) / N
A = curve((2 + np.cos(4 * np.pi * (t + .03))) * np.exp(6j * np.pi * (t + .03)))      # shadow of the figure-eight knot
B = curve((1.25 + np.cos(2 * np.pi * t)) * np.exp(2j * np.pi * 9 * t))                # double spiral, 8 crossings
fig, ax = plt.subplots(1, 4, figsize=(9.2, 2.45), gridspec_kw=dict(wspace=.12))
def draw(P, a, b, label):
    X = sorted(gauss(P)); n = len(X); col = lambda ta: RED if ta > 0 else BLUE
    a.plot(*np.r_[P, P[:1]].T, color='black', lw=1.1); s = np.abs(P).max()
    order = sorted([(c[0], k) for k, c in enumerate(X)] + [(c[1], k) for k, c in enumerate(X)]); ps = {}
    for i, (x, k) in enumerate(order): ps.setdefault(k, []).append(i)
    b.add_patch(plt.Circle((0, 0), 1, fill=False, lw=1.1)); pt = lambda i: np.array([-np.sin(2 * np.pi * (i + .5) / (2 * n)), np.cos(2 * np.pi * (i + .5) / (2 * n))])
    for k, c in enumerate(X):
        z = at(P, c[0]); a.plot(*z, 'o', ms=4.5, color=col(c[2]), zorder=3)
        u, v = pt(ps[k][0]), pt(ps[k][1]); b.plot([u[0], v[0]], [u[1], v[1]], color=col(c[2]), lw=1.3)
        if label:
            a.annotate(str(k + 1), z, xytext=z + np.array([(.27 if abs(z[1]) < .5 else 0) * np.sign(-z[0]), 0 if abs(z[1]) < .5 else .3]) * s / 2.2, ha='center', va='center')
            for w in (u, v): b.annotate(str(k + 1), w * 1.17, ha='center', va='center')
    a.plot(*P[0], 's', ms=5, color='black', zorder=4)
    a.annotate('', P[40], P[25], arrowprops=dict(arrowstyle='-|>', color='black', lw=1.1, mutation_scale=11))
    b.plot([0, 0], [.93, 1.07], color='black', lw=2)
    a.set_xlim(-1.12 * s, 1.12 * s); a.set_ylim(-1.12 * s, 1.12 * s); b.set_xlim(-1.3, 1.3); b.set_ylim(-1.3, 1.3)
    for q in (a, b): q.set_aspect('equal'); q.axis('off')
    return n, [c[2] for c in X]
print(draw(A, ax[0], ax[1], True), draw(B, ax[2], ax[3], False))
for q, s in zip(ax, '(a)|(b)|(c)|(d)'.split('|')): q.text(.5, -.08, s, transform=q.transAxes, ha='center')
fig.savefig('../fig1.pdf', bbox_inches='tight', pad_inches=.03)
