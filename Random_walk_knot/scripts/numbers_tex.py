"""Writes ../numbers.tex: the simulation numbers of the paper as LaTeX macros, taken from run3.json.  Usage: python3 numbers_tex.py"""
import json, math, os
H = os.path.dirname(os.path.abspath(__file__)); R = json.load(open(os.path.join(H, 'run3.json'))); M = []
def com(n): return '{:,}'.format(int(round(n))).replace(',', '{,}')
def r(x, d): return com(round(x / 10 ** d) * 10 ** d)
def m(name, val, src): M.append('\\newcommand{\\%s}{%s}%% %s' % (name, val, src))
for k, nm in (('run 1', 'One'), ('run 2', 'Two'), ('run 3', 'Three')):
    N, e, el = R['N0, ' + k]; m('Nrun' + nm, r(N, 3), 'N0, %s: %s' % (k, R['N0, ' + k])); m('Nrun%sErr' % nm, r(e, 3), '')
    a, b, q, e, el = R['ratio, ' + k]; m('Rrun' + nm, '%.1f' % q, 'ratio, %s: %s' % (k, R['ratio, ' + k])); m('Rrun%sErr' % nm, '%.1f' % e, '')
N, e, el = R['N0, all runs']; m('Nzero', r(N, 3), 'N0, all runs: %s' % R['N0, all runs']); m('NzeroErr', r(e, 2), ''); m('NzeroLoopErr', r(el, 2), ''); m('HalfLength', r(N * math.log(2), 4), 'N0 ln 2 = %.0f' % (N * math.log(2)))
a, b, q, e, el = R['ratio, all runs']; m('Rall', '%.1f' % q, 'ratio, all runs: %s' % R['ratio, all runs']); m('RallRound', '%.0f' % q, ''); m('RallErr', '%.1f' % e, ''); m('Trefoils', com(a), ''); m('Eights', com(b), '')
W3 = R['run 3: walks']; m('WalksThree', com(W3), ''); m('WalksAll', com(W3 + 795), '')
S = R['all steps']; m('StepsAll', '%.1f\\cdot10^{11}' % (S / 1e11), 'all steps: %s' % S); m('KnotsAll', com(R['knotted loops of at least 1024 edges, all runs']), '')
f, e = R['run 3: knotted loops per walk, variance / mean']; m('Fano', '%.2f' % f, 'variance / mean of the number of knotted loops per walk: %s' % [f, e]); m('FanoErr', '%.2f' % e, '')
_, x, e, el = R['exponent of L in the fit, all runs: N0, exponent, error from walks, from loops']; m('ExpFit', '%.3f' % x, 'exponent %s' % [x, e, el]); m('ExpFitErr', '%.3f' % e, '')
s = R['knotted share of the longest loop']
for k, nm in (('20', 'Twenty'), ('24', 'TwentyFour'), ('28', 'TwentyEight')): m('Share' + nm, '%.0f' % (100 * s[k]), 'knotted share of the longest loop at 2^%s: %s' % (k, s[k]))
rec = {q[0]: q for q in R['records']}[28]; m('MedU', r(rec[2], 4), 'median of U at 2^28: %.0f' % rec[2]); m('MedM', '$%.1f$ million' % (rec[5] / 1e6), 'median of M at 2^28: %.0f' % rec[5]); m('PredU', r(rec[8], 4), 'predicted median: %.0f' % rec[8])
c = R['frequency of loops of length >= L times L^(2/beta), L from 4096 to 65536']; m('TailAmp', '%.3f' % c[0], '%s' % c)
sl = R['slope of the predicted median in units of N0']; m('SlopeTwentyEight', '%.2f' % sl['28'], '%s' % sl); m('SlopeNinety', '%d' % R['log2 of the number of steps at which the slope is 0.9 N0'], '')
q = R['ratio by length']; a = q['1024-4096']; m('Rshort', '%.0f' % a[2], '1024-4096: %s' % a); m('RshortErr', '%.0f' % a[3], '')
o = sorted(((v[2], v[3], k) for k, v in q.items() if k != '1024-4096' and not k.endswith('inf'))); m('RoctMin', '%.0f' % o[0][0], '%s' % (o[0],)); m('RoctMinErr', '%.0f' % o[0][1], ''); m('RoctMax', '%.0f' % o[-1][0], '%s' % (o[-1],)); m('RoctMaxErr', '%.0f' % o[-1][1], '')
a = [v for k, v in q.items() if k.endswith('inf')][0]; m('Rlong', '%.0f' % a[2], '1048576-inf: %s' % a); m('RlongErr', '%.0f' % a[3], '')
for row, L in zip(R['size table'], 'ABCD'): m('Sz%sa' % L, com(row[1]), '%s' % row); m('Sz%sb' % L, com(row[2]), ''); m('Sz%sr' % L, ('%.0f' if row[4] >= 1.45 else '%.1f') % row[3], ''); m('Sz%se' % L, ('%.0f' if row[4] >= 1.45 else '%.1f') % row[4], '')
m('MedianPiece', r(R['median size of a trefoil piece'], 0), '%s' % R['median size of a trefoil piece']); m('QuantilePiece', r(R['95% quantile of trefoil size'], 2), '%s' % R['95% quantile of trefoil size'])
for k, L, d in (('64-256', 'A', 3), ('256-1024', 'B', 3), ('1024-8000', 'C', 2)): v = R['power of the size law ' + k]; m('Pow' + L, '%.*f' % (d, v[0]), '%s: %s' % (k, v)); m('Pow%se' % L, '%.*f' % (d, v[1]), '')
v = R['size density 3_1']['4096']; m('OneIn', r(1 / v[0], 2), '1 / %s' % v)
open(os.path.join(H, '..', 'numbers.tex'), 'w').write('%% written by scripts/numbers_tex.py from scripts/run3.json; do not edit by hand\n' + '\n'.join(M) + '\n'); print(open(os.path.join(H, '..', 'numbers.tex')).read())
