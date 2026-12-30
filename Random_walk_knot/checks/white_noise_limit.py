"""Test of Corollary 9.7 (white noise): the sum over all erased loops of |j(k)|^2 per step is 2/3 for almost every wave vector k.
A finite walk lacks the longest loops.  For loops much longer than the wavelength, the sum of |j(k)|^2 over the loops of a given length is a fixed multiple of
the number of their edges.  (By Corollary 5.2 the loops with at least 4 edges take 2/3 of all steps; the other third consists of steps back and forth.)  So the partial sum over the loops with at most Lmax edges is a linear function of the share T of the steps that belong to longer loops,
and its value at T = 0 is an estimate of the full sum.  One line is fitted for every walk, to Lmax = 2^10, ..., 2^16; the error is the standard error over the walks.
Usage: python3 white_noise_limit.py [walks, default 6] [steps per walk, default 10^8]   (needs bin/white_noise; about 12 seconds per walk and core)"""
import os, re, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np

B = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'bin', 'white_noise')
K = ['(pi,0,0)', '(pi/2,0,0)', '(pi/4,0,0)', '(pi/8,0,0)', '(pi/2,pi/2,0)', '(pi/3,pi/5,pi/7)']

def walk(seed, steps):
    out = subprocess.run([B, str(seed), '1', str(steps)], capture_output=True, text=True, check=True).stdout
    return {int(l.split()[0]): np.array(l.split()[1:7] + [l.split()[-1]], float) for l in out.splitlines() if re.match(r' *\d+ ', l) and 'share' in l}

if __name__ == '__main__':
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 6; steps = int(float(sys.argv[2])) if len(sys.argv) > 2 else 10**8
    with ThreadPoolExecutor(os.cpu_count()) as ex:
        W = list(ex.map(lambda s: walk(s, steps), range(1, n + 1)))
    L = [2**j for j in range(10, 17)]
    lim = []; part = []
    for w in W:
        T = 2 / 3 - np.array([w[l][6] for l in L]); S = np.array([w[l][:6] for l in L])
        lim.append(np.linalg.lstsq(np.c_[np.ones(len(T)), T], S, rcond=None)[0][0]); part.append(S[-1])
    lim = np.array(lim); part = np.array(part); e = 1 / np.sqrt(n)
    print('%d walks of %.0e steps; share of the steps in loops longer than %d: %.4f' % (n, steps, L[-1], 2 / 3 - np.mean([w[L[-1]][6] for w in W])))
    for i, k in enumerate(K):
        print('k = %-17s partial sum up to %d: %.4f +- %.4f   estimate of the full sum: %.4f +- %.4f   (%.1f standard errors from 2/3)' % (
            k, L[-1], part[:, i].mean(), part[:, i].std(ddof=1) * e, lim[:, i].mean(), lim[:, i].std(ddof=1) * e, (lim[:, i].mean() - 2 / 3) / (lim[:, i].std(ddof=1) * e)))
