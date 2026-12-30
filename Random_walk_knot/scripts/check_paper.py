"""Checks that the numbers quoted in the paper agree with the result files.
Usage: python3 check_paper.py [folder with the LaTeX source of the paper, default ..]
Macros from numbers.tex (written by numbers_tex.py) are expanded first.
Each entry: (value computed from a result file, text that must occur in the named section)."""
import json, math, os, re, subprocess, sys
H = os.path.dirname(os.path.abspath(__file__)); B = sys.argv[1] if len(sys.argv) > 1 else os.path.join(H, '..'); S = os.path.join(B, 'sections')
tex = {f: ' '.join(l for l in open(os.path.join(S, f)).read().split('\n') if not l.lstrip().startswith('%')) for f in os.listdir(S) if f.endswith('.tex')}
MAC = dict(re.findall(r'\\newcommand\{\\(\w+)\}\{((?:[^{}]|\{[^{}]*\})*)\}', open(os.path.join(B, 'numbers.tex')).read()))
for f in tex: tex[f] = re.sub(r'\\(%s)(?![A-Za-z])' % '|'.join(sorted(MAC, key=len, reverse=True)), lambda m: MAC[m[1]], tex[f])
R3 = json.load(open(os.path.join(H, 'run3.json')))
R = json.load(open(os.path.join(H, 'results.json'))); T = json.load(open(os.path.join(H, 'thick.json'))); L = json.load(open(os.path.join(H, 'linking_fit.json')))
relax = subprocess.run([sys.executable, os.path.join(H, 'relax_tables.py')], capture_output=True, text=True).stdout
row = {r['d']: r for r in T['rows']}; bad = 0
def c(value, text, *files, show=None):
    global bad
    ok = all(text in tex[f] for f in files); bad += not ok
    print('%-4s %-46s <- %s  %s' % ('ok' if ok else 'MISS', text, value, '' if ok else [f for f in files if text not in tex[f]]))
sim, li, intro, ab, chk = '11-simulation.tex', '12-lines.tex', '01-introduction.tex', '00-abstract.tex', 'B-checks.tex'
c(R['A walks'], '1 & 110 & $2\\cdot10^8$', sim); c(R['B walks'], '2 & 685 & $2\\cdot10^8$', sim)
c(R3['run 1: knots per 1e9 steps, error from walks'], '$247.2\\pm3.5$', sim); c(R['steps per knot, all lengths (A)'], 'one knot in 4 million steps', sim); c(R['gap standard deviation / mean'], '$0.98$ times their mean', sim)
c(R['median length of a knotted loop (A)'], '$2{,}112$ edges', sim); c(R['share of knotted loops above 280000 edges (A)'], '$5\\%$ of the knotted loops have more than $280{,}000$', sim)
lk = R['linking']; c(math.log(lk[-1][1] / lk[0][1]) / math.log(lk[-1][0] / lk[0][0]), 'grow on average like $L^{0.20}$', sim); c(lk[0][:3], '$0.568\\pm0.005$ at $L=703$', sim); c(lk[-1][:3], '$1.53\\pm0.06$ at $L=90{,}661$', sim); c(lk[-1][3:], '$0.595\\pm0.008$', sim); c((L['A'], L['B'], L['chi2'], L['dof']), '$A=-0.30$ and $B=0.32$ with $\\chi^2=4.1$ for $6$', sim); c(2 - 3 / 1.624, '0.153', sim, intro, '10-linking.tex')
ex = {'4': 0.084783, '6': 0.051409, '8': 0.033810, '10': 0.025010}
for k, v in ex.items(): m, e = R['short loops'][k]; c((m, e, 'z=%.1f' % ((m - v) / e)), '%s & %.6f & $%.6f\\pm%.6f$' % (k, v, m, e), chk)
c(R['steps with short loops counted (A+B)'], '$31\\cdot10^9$ steps', chk)
c(row[.003]['N0'], '$N_0=289\\pm4$', li); c((row[.1]['N0'], row[.1]['err']), '$3{,}514\\pm41$', li); c((row[.3]['N0'], row[.3]['err']), '$120{,}000\\pm5{,}000$', li); c((row[.003]['share31'], row[.3]['share31']), '$42\\%$', li); c(row[.3]['share31'], '$93\\%$', li)
c(T['N005'], 'of the order of $10^3$ steps', li); c(T['N005'] * 100 / .34, 'a few hundred thousand base pairs', li); c((100 * 100 / .34), '$3\\cdot10^4$ to $10^6$ base pairs', li)
rel = {q.split()[0]: float(re.search(r'relative ([\d.]+)', q)[1]) for q in relax.splitlines() if 'relative' in q and 'moves' in q}
c([rel[k] for k in ('10', '30', '100', '300')], '$96\\%$, $92\\%$, $88\\%$ and $81\\%$', li); c('0.2584', '$0.258$ edges per step', li)
for a, b in (('300 edges, force 0 ', '$0.988\\pm0.001$'), ('2048 edges, force 0', '$1.200\\pm0.006$'), ('free ends, 80 moves per step', '$450\\pm10$'), ('held ends  ', 'about $400$ knots'), ('free ends, 80 moves   ', 'about $350$')): c([q.strip() for q in relax.splitlines() if a in q][:2], b, li)
# numbers from run3.json: the macros must have the values that the file gives now
com = lambda n: '{:,}'.format(int(round(n))).replace(',', '{,}')
N, e, el = R3['N0, all runs']; c((N, e), '%s\\pm%s' % (com(round(N, -3)), com(round(e, -2))), sim, intro); c(N * math.log(2), com(round(N * math.log(2), -4)), sim); c(R3['all steps'], '$%.1f\\cdot10^{11}$ steps' % (R3['all steps'] / 1e11), sim, ab, intro)
a, b, r, er, _ = R3['ratio, all runs']; c((a, b, r, er), '$%.1f\\pm%.1f$' % (r, er), sim, intro); c((a, b), '$%s$ to $%s$ summands' % (com(a), com(b)), sim); c(r, 'by about $%d$ to $1$' % round(r), ab)
for (lo, t, f, r, er), nm in zip(R3['size table'], ('any', 'at least 256 edges', 'at least 1{,}024 edges', 'at least 4{,}096 edges')): c((t, f, round(r, 2), round(er, 2)), '%s & %s & %s & $%s' % (nm, com(t), com(f), ('%.0f' if er >= 1.45 else '%.1f') % r), sim)
c(R3['frequency of loops of length >= L times L^(2/beta), L from 4096 to 65536'], '%.3f' % R3['frequency of loops of length >= L times L^(2/beta), L from 4096 to 65536'][0], sim)
c(R3['slope of the predicted median in units of N0'], 'only $%.2f\\,N_0$' % R3['slope of the predicted median in units of N0']['28'], sim)
print('\n%d numbers not found' % bad)
