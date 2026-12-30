"""The example of Section 9: a network of three wires between two points and a ring that passes between the first two wires.
The formula of Theorem 9.2 gives (y + z) / (l (x y + y z + z x)) for wires of lengths x, y, z and a ring of length l.
Here the wires are polygonal paths, their length is the number of links, and linking numbers come from the Gauss integral.
Usage: python3 two_windows_example.py"""
import numpy as np
import os, sys; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'scripts'))
from entanglement import linking_index


def wires(heights, links):
    """three arcs in the plane z = 0 from (0,0) to (4,0); arc k has the given height and number of links"""
    P, E = [(0., 0., 0.), (4., 0., 0.)], []
    for h, n in zip(heights, links):
        t = np.linspace(0, 1, n + 1)[1:-1]; first = len(P); P += [(4 * u, h * np.sin(np.pi * u), 0.) for u in t]; idx = [0] + list(range(first, len(P))) + [1]; E += list(zip(idx[:-1], idx[1:]))
    return np.array(P), np.array(E)


def ring(centre, n):
    """a ring in the plane x = 2 that goes through the plane z = 0 once at (2, centre) and once outside of all wires"""
    a = 2 * np.pi * np.arange(n) / n; r = 4.; P = np.c_[np.full(n, 2.), centre + r * (1 - np.cos(a)), r * np.sin(a)]; return P, np.array([(k, (k + 1) % n) for k in range(n)])


for x, y, z, l in ((3, 4, 5, 8), (6, 3, 7, 12), (4, 9, 4, 10)):
    net = wires((2., 0., -2.), (x, y, z)); value = linking_index(*net, *ring(1., l))[0]; exact = (y + z) / (l * (x * y + y * z + z * x))
    print('wires %d %d %d, ring %2d: %.12f   formula %.12f' % (x, y, z, l, value, exact)); assert abs(value - exact) < 1e-9
