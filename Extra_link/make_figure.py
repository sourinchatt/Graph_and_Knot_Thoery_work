"""Figure 1 from fractions.csv (written by check_growing.py) and the limit formula."""
import csv, os
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.stats import norm
from lib import limit_constants
plt.rcParams.update({'font.size': 9, 'font.family': 'serif', 'mathtext.fontset': 'cm', 'pdf.fonttype': 42})
R = [dict((k, float(v)) for k, v in r.items()) for r in csv.DictReader(open('fractions.csv'))]
fig, ax = plt.subplots(figsize=(6, 2.25)); cs = np.linspace(.2, 4.3, 300)
for p, col, dy in ((.3, '#257de0', .012), (.5, '#f47230', -.03)):
    ax.plot(cs, norm.sf([limit_constants(c, p)[2] for c in cs]), color=col, lw=1.6, label='limit, $p=%.1f$' % p, zorder=2)
    for n, fc, mk in ((400, 'white', 'o'), (1600, col, 'o')):
        r = [x for x in R if x['p'] == p and x['n'] == n]
        ax.plot([x['c'] for x in r], [x['edges'] for x in r], mk, ms=5, mfc=fc, mec=col, mew=1.1, ls='none', label='edges, $p=%.1f$, $n=%d$' % (p, n), zorder=3)
ax.set_xlabel('$c=q/\\sqrt{n}$'); ax.set_ylabel('fraction of edges'); ax.set_ylim(-.01, .4); ax.set_xlim(0, 4.4)
ax.grid(axis='y', color='#dddddd', lw=.6); ax.set_axisbelow(True)
for s in ('top', 'right'): ax.spines[s].set_visible(False)
ax.legend(frameon=False, fontsize=8.5, loc='center left', bbox_to_anchor=(1.0, .5))
fig.tight_layout(); fig.savefig(os.path.join('..', 'fig-fractions.pdf'), metadata={'CreationDate': None}); fig.savefig('/tmp/fig.png', dpi=130) if os.environ.get('PREVIEW') else None
