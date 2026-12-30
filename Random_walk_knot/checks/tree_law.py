"""Tests of Theorem 5.1 (law of the loop that an edge closes with a random spanning tree).
1. Exact rational arithmetic on the 2x2x2 box with wired boundary, against the sum over all spanning trees.
2. The lattice Green function.
3. Exact values of P(|g_e| = L) for L <= 10 on Z^3 and for the central edge of the 5x5x5 box; the program tree_law_sampling estimates the second ones by simulation.
Usage: python3 tree_law.py"""
import itertools, math, random, collections, sys
from fractions import Fraction as F
import numpy as np
from scipy.special import ive
D6=[(1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1)]
add=lambda p,q:(p[0]+q[0],p[1]+q[1],p[2]+q[2]); sub=lambda p,q:(p[0]-q[0],p[1]-q[1],p[2]-q[2])
# ---------- 1. exact rational check of P(g_e=g) on the 2x2x2 wired box, against enumeration of all spanning trees
V=list(itertools.product((0,1),repeat=3)); ix={v:i for i,v in enumerate(V)}
E=[(ix[a],ix[b]) for a in V for b in V if a<b and sum(abs(s) for s in sub(a,b))==1]
def inv_det(M):
    n=len(M);A=[r[:]+[F(int(i==j)) for j in range(n)] for i,r in enumerate(M)];d=F(1)
    for c in range(n):
        p=next(r for r in range(c,n) if A[r][c]!=0)
        if p!=c:A[c],A[p]=A[p],A[c];d=-d
        d*=A[c][c];q=A[c][c];A[c]=[x/q for x in A[c]]
        for r in range(n):
            if r!=c and A[r][c]!=0:
                f=A[r][c];A[r]=[x-f*y for x,y in zip(A[r],A[c])]
    return [r[n:] for r in A],d
M=[[F(int(i==j)) for j in range(8)] for i in range(8)]
for a,b in E: M[a][b]-=F(1,6);M[b][a]-=F(1,6)
GV,_=inv_det(M)
forests={};Z=0
for m in range(1<<12):
    par=list(range(8));ok=True
    def f(x):
        while par[x]!=x:x=par[x]
        return x
    for k in range(12):
        if m>>k&1:
            a,b=f(E[k][0]),f(E[k][1])
            if a==b:ok=False;break
            par[a]=b
    if ok:
        w=1
        for c in collections.Counter(f(i) for i in range(8)).values():w*=3*c   # each component has 3|C| edges to the boundary
        forests[m]=w;Z+=w
eid={frozenset(e):k for k,e in enumerate(E)};nb=collections.defaultdict(list)
for a,b in E:nb[a].append(b);nb[b].append(a)
cyc=set()
def dfs(p):
    for u in nb[p[-1]]:
        if u==p[0] and len(p)>=4:cyc.add(frozenset(eid[frozenset((p[i],p[(i+1)%len(p)]))] for i in range(len(p))))
        elif u not in p and u>p[0]:dfs(p+[u])
for s in range(8):dfs([s])
bad=0;n=0;tab=collections.Counter()
for g in cyc:
    vs=sorted({x for k in g for x in E[k]});L=len(vs);I,d=inv_det([[GV[a][b] for b in vs] for a in vs]);cap=sum(sum(r) for r in I)
    form=d*cap/F(6)**(L-1)
    for e in g:
        mask=sum(1<<k for k in g if k!=e);ex=F(sum(w for m,w in forests.items() if m&mask==mask),Z);n+=1;bad+=(ex!=form)
    tab[L]+=1
print("1. 2x2x2 wired: trees",Z,"cycles by length",dict(tab),"pairs (e,g) tested",n,"exact mismatches",bad)
# ---------- 2. Green's function on Z^3
xs,ws=np.polynomial.legendre.leggauss(120);cuts=[0,1,3,10,30,1e2,3e2,1e3,3e3,1e4,3e4,1e5,3e5,1e6];memo={}
T=np.concatenate([(b-a)/2*xs+(a+b)/2 for a,b in zip(cuts,cuts[1:])]);Wt=np.concatenate([(b-a)/2*ws for a,b in zip(cuts,cuts[1:])])
IV=[ive(k,T/3) for k in range(40)]
def G(p):
    k=tuple(sorted(map(abs,p)))
    if k not in memo:
        c=sum((4*n*n-1)*3/8. for n in k);B=1e6;memo[k]=float((IV[k[0]]*IV[k[1]]*IV[k[2]]*Wt).sum()+(2*math.pi/3)**-1.5*(2*B**-.5-c*2/3*B**-1.5))
    return memo[k]
def mat(A):return np.array([[G(sub(a,b)) for b in A] for a in A])
def ld(A):return np.linalg.slogdet(mat(list(A)))[1]
print("2. G0 %.6f G0-G1 %.8f"%(G((0,0,0)),G((0,0,0))-G((1,0,0))), "P(e in T)=%.8f"%(np.linalg.det(mat([(0,0,0),(1,0,0)]))*np.linalg.inv(mat([(0,0,0),(1,0,0)])).sum()/6))
# ---------- 3. P(|g_e|=L): Z^3 and the 5x5x5 wired box, e = central edge
def polys(L,ok):
    a=(2,2,2);b=(3,2,2);out=[]
    def go(p,s):
        q=p[-1];r=L-len(p)
        if r==0:
            if sum(map(abs,sub(q,a)))==1:out.append(tuple(p))
            return
        for d in D6:
            t=add(q,d)
            if t not in s and ok(t) and sum(map(abs,sub(t,a)))<=r:s.add(t);p.append(t);go(p,s);p.pop();s.discard(t)
    go([a,b],{a,b});return out
bx=list(itertools.product(range(5),repeat=3));bi={p:i for i,p in enumerate(bx)};PP=np.zeros((125,125))
for p in bx:
    for d in D6:
        if add(p,d) in bi:PP[bi[p],bi[add(p,d)]]=1/6
GB=np.linalg.inv(np.eye(125)-PP);e=[bi[(2,2,2)],bi[(3,2,2)]];m=GB[np.ix_(e,e)]
print("3. box: P(e in T) %.6f"%(np.linalg.det(m)*np.linalg.inv(m).sum()/6))
for L in (4,6,8,10):
    A=polys(L,lambda t:True);s=0;c=[]
    for g in A:
        m=mat(g);k=np.linalg.inv(m).sum();c.append(k);s+=np.linalg.det(m)*k/6**(L-1)
    Bx=[g for g in A if all(p in bi for p in g)];sb=0
    for g in Bx:
        i=[bi[p] for p in g];m=GB[np.ix_(i,i)];sb+=np.linalg.det(m)*np.linalg.inv(m).sum()/6**(L-1)
    print("   L=%d polygons through e: Z^3 %d, box %d;  P(|g_e|=L): Z^3 %.6f, box %.6f; cap range %.3f..%.3f"%(L,len(A),len(Bx),s,sb,min(c),max(c)),flush=True)
