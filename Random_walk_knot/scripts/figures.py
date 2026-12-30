"""Draws the figures of the paper from results.json, thick.json and ../data.  Usage: python3 figures.py"""
import json, math, os, re, subprocess, sys
import numpy as np
import matplotlib
matplotlib.use('pdf')
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
HERE = os.path.dirname(os.path.abspath(__file__)); FIG = os.path.join(HERE, '..', 'figs'); DATA = os.path.join(HERE, '..', 'data')
BLUE, INK, MID, SOFT, GRID = '#257de0', '#26262a', '#6f6f6b', '#b9b9b2', '#e4e4df'
plt.rcParams.update({'font.family': 'STIXGeneral', 'mathtext.fontset': 'stix', 'font.size': 9, 'axes.edgecolor': MID, 'axes.linewidth': .6, 'axes.labelcolor': INK,
                     'xtick.color': MID, 'ytick.color': MID, 'xtick.labelcolor': INK, 'ytick.labelcolor': INK, 'text.color': INK, 'axes.spines.top': False, 'axes.spines.right': False,
                     'xtick.major.width': .6, 'ytick.major.width': .6, 'xtick.minor.visible': False, 'ytick.minor.visible': False, 'pdf.fonttype': 42, 'legend.frameon': False, 'figure.constrained_layout.use': True})
R = json.load(open(os.path.join(HERE, 'results.json'))); R3 = json.load(open(os.path.join(HERE, 'run3.json')))
def save(fig, name): fig.savefig(os.path.join(FIG, name + '.pdf')); fig.savefig(os.path.join(FIG, name + '.png'), dpi=170); plt.close(fig); print('wrote', name)

# ---------------------------------------------------------------- 2. knotted share, and the longest loops
fig, (ax, bx) = plt.subplots(1, 2, figsize=(5.95, 2.6)); O = [r for r in R3['octaves'] if r[2] > 0 and r[1] >= 100]
x = np.array([r[0] * 2 ** .5 for r in O]); y = np.array([r[3] for r in O]); e = np.array([r[4] for r in O]); N0 = R3['N0, all runs'][0]
g = np.geomspace(4096, 9e6, 300); ax.plot(g, 1 - np.exp(-g / N0), color=SOFT, lw=1.6, zorder=1); m = x >= 90
ax.errorbar(x[m], y[m], yerr=e[m], fmt='o', ms=3.6, color=BLUE, ecolor=BLUE, elinewidth=.8, zorder=3); print('shares', [(int(r[0]), r[1], r[2], round(r[3], 6)) for r in O])
ax.set_xscale('log'); ax.set_yscale('log'); ax.set_ylim(5e-6, 2); ax.set_xlim(60, 1.2e7); ax.grid(axis='y', color=GRID, lw=.6); ax.set_axisbelow(True); ax.set_xticks([1e2, 1e3, 1e4, 1e5, 1e6, 1e7])
ax.set_xlabel('edges of the erased loop, $L$'); ax.set_ylabel('share of loops that are knotted'); ax.annotate('$1-e^{-L/N_0}$', xy=(3e4, 1 - math.exp(-3e4 / N0)), xytext=(1.3e5, 3.2e-3), color=INK, fontsize=9, ha='left', va='center', arrowprops=dict(arrowstyle='-', color=MID, lw=.6)); ax.set_title('(a) knotted loops', fontsize=9, loc='left')
Q = np.array([r for r in R3['records'] if r[0] >= 18]); n_ = 2. ** Q[:, 0]; print('records', Q.tolist())
gn = np.geomspace(2. ** 18, 2. ** 28.6, 60); bx.plot(gn, Q[-1, 5] * (gn / n_[-1]) ** .812, color=SOFT, lw=1.4, zorder=1)
bx.plot(n_, Q[:, 8], color=BLUE, lw=1.2, zorder=2, alpha=.55)
for c, col, dx, mk in ((5, MID, 1.05, 's'), (2, BLUE, .95, 'o')): bx.errorbar(n_ * dx, Q[:, c], yerr=[Q[:, c] - Q[:, c + 1], Q[:, c + 2] - Q[:, c]], fmt=mk, ms=3.2, color=col, ecolor=col, elinewidth=.7, zorder=3)
bx.set_xscale('log'); bx.set_yscale('log'); bx.set_xlim(1.8e5, 6e8); bx.set_ylim(2.5e3, 4e6); bx.grid(axis='y', color=GRID, lw=.6); bx.set_axisbelow(True); bx.set_xlabel('steps of the walk, $n$'); bx.set_ylabel('edges'); bx.set_title('(b) longest loops of a walk', fontsize=9, loc='left')
bx.text(1.5e7, 6.5e5, 'longest loop', color=MID, ha='right', va='center', fontsize=8.5); bx.text(4e7, 8.5e4, 'longest\nunknotted loop', color=BLUE, ha='left', va='center', fontsize=8.5)
save(fig, 'share')

# ---------------------------------------------------------------- 3. sizes of trefoil pieces: a * (pieces of size >= a per edge)
D = sorted((int(k), v) for k, v in R3['size density 3_1'].items() if int(k) != 8000)
fig, ax = plt.subplots(1, 2, figsize=(5.9, 2.45)); a = ax[0]
a.errorbar([d[0] for d in D], [d[1][0] * 1e4 for d in D], yerr=[d[1][1] * 1e4 for d in D], fmt='o-', ms=4, lw=1.2, color=BLUE, elinewidth=.8); a.set_xscale('log'); a.set_ylim(0, 5); a.set_xlim(45, 1.2e4); a.grid(axis='y', color=GRID, lw=.6); a.set_axisbelow(True)
a.set_xticks([100, 1000, 10000], ['100', '1,000', '10,000']); a.set_xlabel('length $a$ of the knotted piece'); a.set_ylabel(r'$a\,\rho_{3_1}(a)\times 10^{4}$'); a.set_title('(a) trefoil pieces of length at least $a$', fontsize=9, loc='left')
b = ax[1]; Lk = np.array(R['linking'], float); f = lambda t, c: np.c_[np.ones_like(t), t ** .153] @ c
W = 1 / Lk[:, 2]; A = np.c_[np.ones(len(Lk)), Lk[:, 0] ** .153] * W[:, None]; C = np.linalg.lstsq(A, Lk[:, 1] * W, rcond=None)[0]; chi = float(((A @ C - Lk[:, 1] * W) ** 2).sum()); print('linking fit', C, 'chi2', chi, 'dof', len(Lk) - 2)
g = np.geomspace(500, 1.3e5, 200); b.plot(g, f(g, C), color=SOFT, lw=1.6); b.errorbar(Lk[:, 0], Lk[:, 1], yerr=Lk[:, 2], fmt='o', ms=4, color=BLUE, elinewidth=.8); b.set_xscale('log'); b.set_ylim(0, 1.8); b.grid(axis='y', color=GRID, lw=.6); b.set_axisbelow(True)
b.set_xticks([1000, 10000, 100000], ['1,000', '10,000', '100,000']); b.set_xlabel('edges of each loop, $L$'); b.set_ylabel(r'mean of $\mathrm{lk}^2$'); b.set_title('(b) linking of two overlapping loops', fontsize=9, loc='left'); b.text(2.2e3, 1.3, r'$A+B\,L^{2-3/\beta}$', color=INK)
save(fig, 'sizes_linking'); json.dump(dict(A=C[0], B=C[1], chi2=chi, dof=len(Lk) - 2), open(os.path.join(HERE, 'linking_fit.json'), 'w'))

# ---------------------------------------------------------------- 4. thickness; 5. relaxation
T = json.load(open(os.path.join(HERE, 'thick.json')))['rows']; fig, ax = plt.subplots(1, 2, figsize=(5.9, 2.55), gridspec_kw=dict(width_ratios=[1, 1.45])); a = ax[0]
a.errorbar([r['d'] for r in T], [r['N0'] for r in T], yerr=[r['err'] for r in T], fmt='o-', ms=4, lw=1.2, color=BLUE, elinewidth=.8); a.set_yscale('log'); a.set_ylim(100, 3e5); a.set_xlim(-.012, .32); a.grid(axis='y', color=GRID, lw=.6); a.set_axisbelow(True)
a.set_xlabel('thickness $d$ (in steps)'); a.set_ylabel('knotting length $N_0$ (in steps)'); a.set_title('(a) thickness', fontsize=9, loc='left')
out = subprocess.run([sys.executable, os.path.join(HERE, 'relax_tables.py')], capture_output=True, text=True).stdout
rows = [l.split() for l in out.split('2. Edges')[0].splitlines() if re.match(r'\s+\d+-\s*\d+', l)]
def parse(l):
    m = re.match(r'\s+(\d+)-\s*(\d+)\s+(.*)$', l); c = re.findall(r'([\d.]+)\(\s*([\d.]+)%\)|(-)(?=\s)|([\d.]+)$', m[3]); return int(m[1]), int(m[2]), c
RL = [parse(l) for l in out.split('2. Edges')[0].splitlines() if re.match(r'\s+\d+-\s*\d+', l)]
b = ax[1]; mid = lambda lo, hi: math.exp(np.mean(np.log(np.arange(lo, hi + 1, 2))))
for idx, name, col, maxL in ((4, '30 moves', SOFT, 128), (6, '300 moves', MID, 91)):
    pts = [(mid(lo, hi), float(c[idx][0]), float(c[idx][1]) / 100 * float(c[idx][0])) for lo, hi, c in RL if hi <= maxL and c[idx][0]]
    b.errorbar(*np.array(pts).T[:2], yerr=np.array(pts).T[2], fmt='o-', ms=3.2, lw=1.2, color=col, elinewidth=.8)
lev = {q[0]: float(q[q.index('relative') + 1]) for q in (l.split() for l in out.split('2. Edges')[1].split('3. Complete')[0].splitlines()) if 'relative' in q}
for k, col in (('30', SOFT), ('300', MID)): b.plot([128, 2300], [lev[k]] * 2, '--', color=col, lw=1.2)
full = [(mid(lo, hi), float(c[-1][3])) for lo, hi, c in RL]; tk = json.load(open(os.path.join(HERE, 'taut_long.json'))); full += [tuple(q) for q in tk]
b.plot(*np.array(full).T, 'o-', ms=3.2, lw=1.5, color=BLUE); b.axhline(1, color=INK, lw=.6)
b.set_xscale('log'); b.set_ylim(0, 1.85); b.set_xlim(3.4, 9000); b.set_xticks([4, 16, 64, 256, 1024], ['4', '16', '64', '256', '1,024']); b.set_xlabel('ring length in edges'); b.set_ylabel('frequency relative to a\nline that never moves'); b.set_title('(b) relaxation between steps', fontsize=9, loc='left')
b.text(420, 1.62, 'completely relaxed', color=INK, fontsize=8.5, va='center'); b.text(2500, lev['30'] + .005, '30 moves', fontsize=8.5, va='center'); b.text(2500, lev['300'] - .03, '300 moves', fontsize=8.5, va='center')
save(fig, 'thick_relax')
