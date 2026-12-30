"""Compares the exact law of the loops of a random spanning tree with the frequencies counted in the walk (Table in Appendix B).
Usage: python3 identity_check.py   (reads ../data, takes about a minute)"""
import glob,math,collections,os
HERE=os.path.dirname(os.path.abspath(__file__));DATA=os.path.join(HERE,'..','data')
n=collections.Counter();N=0
for f in glob.glob(DATA+'/walks_all/stat_*.txt'):
    L=open(f).read().split('\n');N+=int(L[0].split()[1])
    for i,v in enumerate(L[1].split()[1:]): n[2*(i+1)]+=int(v)
N1=N;n1=dict(n)
for f in glob.glob(DATA+'/walks_long/stat_sc*.txt'):
    for l in open(f):
        p=l.split()
        if p[0]=='small':
            N+=int(p[1])
            for L in range(2,65): n[L]+=int(p[1+L])
print('steps used %.3g'%N)
# exact P(|g_e|=L) by enumerating polygons on Z^3 with the lattice Green function
import numpy as np
from scipy.integrate import quad
from scipy.special import ive
memo={}
def G(x):
    x=tuple(sorted(map(abs,x)))
    if x not in memo:
        f=lambda t:ive(x[0],t/3)*ive(x[1],t/3)*ive(x[2],t/3)
        a=quad(f,0,60,limit=600,epsabs=1e-13)[0];b=quad(lambda u:f(u**-2)*2*u**-3,0 if False else 1e-7,60**-.5,limit=600,epsabs=1e-13)[0];memo[x]=a+b
    return memo[x]
D=[(1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1)]
print('G0 =',G((0,0,0)),' G0-G1 =',G((0,0,0))-G((1,0,0)))
def polys(L):
    out=collections.Counter()
    def rec(p,used):
        x=p[-1]
        if len(p)==L:
            if sum(map(abs,x))==1: yield tuple(p)
            return
        r=L-len(p)
        for d in D:
            y=(x[0]+d[0],x[1]+d[1],x[2]+d[2])
            if y in used or sum(map(abs,y))>r+0: continue
            used.add(y);p.append(y);yield from rec(p,used);p.pop();used.discard(y)
    # first step fixed to e1: count directed rooted polygons through edge (0,e1)
    p=[(0,0,0),(1,0,0)];yield from rec(p,set(p))
def canon(p):
    # canonical form under translations + 48 symmetries via sorted distance multiset and full matrix invariants (cheap key)
    P=np.array(p);D2=np.sort(((P[:,None]-P[None])**2).sum(-1),axis=1);return tuple(map(tuple,D2[np.lexsort(D2.T[::-1])])) 
for L in (4,6,8,10):
    tot=0;cache={};c=0
    for p in polys(L):
        c+=1;P=np.array(p);M=np.array([[G(tuple(a-b)) for b in P] for a in P]);s,ld=np.linalg.slogdet(M);tot+=6.0**-(L-1)*math.exp(ld)*np.linalg.solve(M,np.ones(L)).sum()
    r=n[L]/N;e=math.sqrt(n[L])/N
    print('L=%d polygons through a fixed edge %d  P=%.7f  L*r(L)=%.7f +- %.7f  z=%.2f'%(L,c,tot,L*r,L*e,(L*r-tot)/(L*e)))
