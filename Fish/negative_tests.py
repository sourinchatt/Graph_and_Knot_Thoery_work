"""Both verifiers must reject altered certificates.  Each test changes one certificate; the controls must be accepted.
Usage: python3 negative_tests.py   (needs the compiled program ./verify_certificates; takes a few minutes)"""
import copy, os, subprocess, sys, tempfile
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import second_verifier as sv
D = sv.Data(); DIM = [len(B['fl']) for B in D.blocks]; LDIM = [len(B['fl']) for B in D.loc]
def parse(name):
    L = [l.split() for l in open(os.path.join(HERE, 'certificates', name + '.txt')) if l.strip()]; h = L[0]; nn, nc, ul = int(h[2]), int(h[3]), int(h[4]); k = 1
    I = lambda a, b: [list(map(int, l)) for l in L[a:b]]
    cases = I(k, k + nc); k += nc; piv = I(k, k + len(DIM)); k += len(DIM); lpiv = I(k, k + len(LDIM)) if ul else []; k += len(lpiv); nodes = I(k, k + nn); k += nn
    return dict(fam=h[0], cases=cases, piv=piv, lpiv=lpiv, nodes=nodes, segs=L[k:])
def write(c, fn):
    with open(fn, 'w') as o:
        for l in [[c['fam'], 0, len(c['nodes']), len(c['cases']), int(bool(c['lpiv']))]] + c['cases'] + c['piv'] + c['lpiv'] + c['nodes'] + c['segs']: o.write(' '.join(map(str, l)) + '\n')
tri = lambda m: m * (m + 1) // 2
def layout(c):
    """positions (in a node line) of the reduced matrices and of the case multipliers: [(first nu, end of nu, end of the case)]"""
    o = 1 + len(D.L3); R = []
    for n, p in zip(DIM, c['piv']): m = n - p[0]; R.append((o, m)); o += tri(m)
    cs = []
    for _ in c['cases']: a = o; o += len(D.L4); b = o; o += sum(tri(n - p[0]) for n, p in zip(LDIM, c['lpiv'])); cs.append((a, b, o))
    assert all(len(n) == o for n in c['nodes']); return R, cs
TESTS = []
def test(name):
    def deco(f): TESTS.append((name, f)); return f
    return deco
@test('control: sigma2_case unchanged')
def a0(): return parse('sigma2_case')
@test('control: sigma3_case unchanged')
def a1(): return parse('sigma3_case')
@test('sigma3_case with the case sign reversed')
def t1(): c = parse('sigma3_case'); c['cases'] = [[-s, q] for s, q in c['cases']]; return c
@test('sigma3_case without its case constraint')
def t2():
    c = parse('sigma3_case'); a, b, e = layout(c)[1][0]; c['nodes'] = [n[:a] + n[e:] for n in c['nodes']]; c['cases'] = []; c['lpiv'] = []; return c
@test('sigma3_case without its localizing matrices')
def t3(): c = parse('sigma3_case'); a, b, e = layout(c)[1][0]; c['nodes'] = [n[:b] + n[e:] for n in c['nodes']]; c['lpiv'] = []; return c
@test('sigma2_case with the threshold 17/20 moved to 9/10')
def t4(): c = parse('sigma2_case'); c['cases'] = [[s, q if s > 0 else round(.9 * 2 ** 40)] for s, q in c['cases']]; return c
@test('eta_case1 with the threshold 13/20 moved to 17/20')
def t5(): c = parse('eta_case1'); c['cases'] = [[s, round(.85 * 2 ** 40)] for s, q in c['cases']]; return c
@test('eta_case2 with the threshold 11/50 moved to 1/10')
def t6(): c = parse('eta_case2'); c['cases'] = [[s, round(.1 * 2 ** 40)] for s, q in c['cases']]; return c
@test('beta_case with the threshold 11/50 moved to 2/5')
def t7(): c = parse('beta_case'); c['cases'] = [[s, round(.4 * 2 ** 40)] for s, q in c['cases']]; return c
@test('a negative case multiplier')
def t8():
    c = parse('sigma2_case'); a, b, e = layout(c)[1][0]
    for n in c['nodes']: n[max(range(a, b), key=lambda i: n[i])] = -1
    return c
@test('a nonzero case multiplier on a graph that occurs in the block graph')
def t9(): c = parse('eta_case1'); a, b, e = layout(c)[1][0]; c['nodes'][0][a + min(sv.Family('H', D).supp4)] = 5; return c
@test('a moment matrix that is not positive semidefinite')
def t10():
    c = parse('eta_case1'); piv = {int(v) for l in c['segs'][::2] for v in l[1:]}   # (pivot entries are recomputed by the verifiers)
    i = next(o + tri(j + 1) - 1 for o, m in layout(c)[0] for j in range(m) if o + tri(j + 1) - 2 not in piv)
    for n in c['nodes']: n[i] = -abs(n[i]) - 1000                                    # a diagonal entry
    return c
@test('sigma3 without case constraint continued to x = 0.0048, where sigma_3 < Y')
def t11():
    c = parse('sigma3'); c['nodes'] = c['nodes'][-2:]; c['segs'] = c['segs'][-2:]; c['nodes'][1][0] = round((3 / 7) * (1 + (1 + 8 * .0048 * 7 / 3) ** .5) * 2 ** 50); return c
if __name__ == '__main__':
    good = True
    for name, f in TESTS:
        fn = os.path.join(tempfile.mkdtemp(), 'c.txt'); write(f(), fn); want = name.startswith('control')
        first = 'ALL VERIFIED' in subprocess.run([os.path.join(HERE, 'verify_certificates'), fn, '1e-10'], capture_output=True, text=True).stdout
        try:
            sys.stdout = open(os.devnull, 'w'); second = sv.run(fn, D, quiet=True)
        except AssertionError: second = False
        finally: sys.stdout = sys.__stdout__
        t = first == want and second == want; good &= t; word = lambda v: 'accepted' if v else 'rejected'
        print(f'{name}: first verifier {word(first)}, second verifier {word(second)}' + ('' if t else '   <-- UNEXPECTED'), flush=True)
    print('ALL NEGATIVE TESTS BEHAVE AS EXPECTED' if good else 'SOME TEST FAILED'); raise SystemExit(0 if good else 1)
