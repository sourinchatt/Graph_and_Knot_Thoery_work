"""Level cycles of the dual distance (Lemmas on level cycles and on short paths) on real curves; faces are built from the rotation system.
Edge e = part of curve after passage e-1.. : edge e runs from passage e to passage e+1 (mod 2n)."""
import sys,numpy as np
from collections import deque

from curves import gauss
from annular import annular_exact
from lib import torus
def build(X):
    n=len(X); pas=sorted([(c[0],k,0) for k,c in enumerate(X)]+[(c[1],k,1) for k,c in enumerate(X)])
    P=np.zeros((n,2),int)
    for i,(x,k,w) in enumerate(pas): P[k,w]=i
    tau=[c[2] for c in X]; N=2*n
    # sides: (e,0)=left,(e,1)=right. At a crossing, a=first strand, b=second; tau=+1: b goes from right of a to left of a
    par=list(range(2*N))
    def f(x):
        while par[x]!=x: par[x]=par[par[x]]; x=par[x]
        return x
    def u(x,y): par[f(x)]=f(y)
    for k in range(n):
        a,b=P[k] if tau[k]>0 else P[k][::-1]     # now b crosses a from right to left
        ai,ao,bi,bo=(a-1)%N,a,(b-1)%N,b
        L=lambda e:2*e; R=lambda e:2*e+1
        u(L(ao),R(bo)); u(L(ai),L(bo)); u(R(ai),L(bi)); u(R(ao),R(bi))
    ids={}; F=np.array([ids.setdefault(f(x),len(ids)) for x in range(2*N)]).reshape(N,2)
    return n,P,tau,F,len(ids)
def analyse(nm,X):
    n,P,tau,F,nf=build(X); N=2*n
    assert nf==n+2,(nm,nf,n)      # planarity (Euler)
    adj=[[] for _ in range(nf)]
    for e in range(N): a,b=F[e]; adj[a].append((b,e)); adj[b].append((a,e))
    o=F[N-1][0]; r=np.full(nf,-1); r[o]=0; par=np.full(nf,-1); q=deque([o]); order=[o]
    while q:
        x=q.popleft()
        for y,e in adj[x]:
            if r[y]<0: r[y]=r[x]+1; par[y]=x; q.append(y); order.append(y)
    # components of {r>=k}; boundary lengths; complement connected; boundary cycle simple in gamma
    ends=[None]*N; own=np.zeros(N,int); own[P[:,0]]=range(n); own[P[:,1]]=range(n)
    tot=0; bad=0; ncomp=0; comp={}
    for k in range(1,r.max()+1):
        c=np.full(nf,-1); m=0
        for x in range(nf):
            if r[x]>=k and c[x]<0:
                c[x]=m; st=[x]
                while st:
                    y=st.pop()
                    for z,e in adj[y]:
                        if r[z]>=k and c[z]<0: c[z]=m; st.append(z)
                m+=1
        comp[k]=c
        for x in range(m):
            ed=[e for e in range(N) if (c[F[e][0]]==x)!=(c[F[e][1]]==x)]
            tot+=len(ed); ncomp+=1
            deg={}
            for e in ed:
                for v in (own[e],own[(e+1)%N]): deg[v]=deg.get(v,0)+1
            if any(d!=2 for d in deg.values()): bad+=1
            # connected?
            nb={}
            for e in ed: a,b=own[e],own[(e+1)%N]; nb.setdefault(a,[]).append(b); nb.setdefault(b,[]).append(a)
            s=[next(iter(nb))]; seen=set(s)
            while s:
                a=s.pop()
                for b in nb[a]:
                    if b not in seen: seen.add(b); s.append(b)
            if len(seen)!=len(nb): bad+=1
    # chosen levels, tree nodes, (b): nodes of x,x' at W passages share ancestor within two chosen levels
    W=int(np.ceil(np.sqrt(n))); lev=[]
    l=1
    while (l-1)*W+1<=r.max():
        ks=range((l-1)*W+1,min((l-1)*W+W//2,r.max())+1)
        ln=[sum(r[F[e][0]]!=r[F[e][1]] and max(r[F[e][0]],r[F[e][1]])==k for e in range(N)) for k in ks]
        lev.append((ks[int(np.argmin(ln))],min(ln))); l+=1
    left=F[:,0]; viol=0
    dep=np.array([sum(r[f]>=k for k,_ in lev) for f in left])
    for e in range(N):
        for w in range(1,W+1):
            e2=(e+w)%N; d=dep[e]
            if d>=3 and comp[lev[d-3][0]][left[e]]!=comp[lev[d-3][0]][left[e2]]: viol+=1
    # hyperbolicity defect of dual distance on sampled faces, scaled by sqrt n
    # winding-number test of (iii): |omega(J x B)|/(dist(ends of J)+...) 
    print(f"{nm:16s} n={n:5d} rmax={r.max():4d} total cycle length={tot} (2n={N}) comps={ncomp} non-simple={bad} levels={len(lev)} max level length/(4n/W)={max(a for _,a in lev)/(4*n/W):.2f} (b)-violations={viol}")
if __name__=="__main__":
    rng=np.random.default_rng(int(sys.argv[1]) if len(sys.argv)>1 else 0)
    def walk(m):  # closed random walk polygon: large dual diameter
        s=rng.normal(size=(m,2)); s-=s.mean(0); return np.cumsum(s,0)
    analyse('torus 14,15',gauss(torus(14,15)))
    analyse('torus 25,26',gauss(torus(25,26,8000)))
    for m in (20,40): analyse(f'polygon {m}',gauss(rng.random((m,2))))
    for m in (100,300,600): analyse(f'walk {m}',gauss(walk(m)))
    for s in (10,40,100): analyse(f'annular x{s}',annular_exact(s*np.array([0,1,-.6,.3]),rng.random(4)*6.28))
    for s in (20,60): analyse(f'annular6 x{s}',annular_exact(s*rng.uniform(-1,1,6),rng.random(6)*6.28))
    analyse('double spiral',annular_exact(300*np.array([0,1.]),rng.random(2)*6.28))
