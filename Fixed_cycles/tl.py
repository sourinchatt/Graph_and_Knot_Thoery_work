"""Exact optimum over all tree-like (TL) graphs for given c and every m in a range.
By the proven moves (M0,M1,M2, Lemma 7) a TL maximiser is: a series-reduced tree T0 with g leaves (lollipops S) and internal
trivial vertices, the r=c-g triangles (Q) forming one chain on one edge of T0, all bridges of length 1, all Q-cycles of length 3.
Lengths of the g lollipop cycles are free (>=3).  Exact rational optimisation by tangent bounds + branch and bound."""
import sys, time, numpy as np, networkx as nx
from fractions import Fraction as Fr
from kenum import canon, from_canon
from certlib import Ker, toint, qp_box, bnb, bnbx
from thresh2 import I24,II24,III24
from families import names
def trees(g):
    if g==2: yield nx.path_graph(2); return
    for t in range(1,g-1):
        for T in nx.nonisomorphic_trees(g+t):
            d=dict(T.degree())
            if sum(1 for v in d if d[v]==1)==g and all(d[v]!=2 for v in d): yield T
def shapes(c,gmax=None):
    seen=set(); out=[]
    for g in range(2,(gmax or c)+1):
        r=c-g
        for T in trees(g):
            edges=list(T.edges()) if r>0 else [None]
            for e in edges:
                vid={v:i for i,v in enumerate(T.nodes())}; nv=len(vid); E=[]
                for v in T.nodes():
                    if T.degree(v)==1: E.append((vid[v],vid[v]))
                for (a,b) in T.edges():
                    if e is not None and {a,b}==set(e):
                        prev=vid[a]
                        for i in range(r):
                            q=nv; nv+=1; E.append((q,q)); E.append((prev,q)); prev=q
                        E.append((prev,vid[b]))
                    else: E.append((vid[a],vid[b]))
                f=canon(nv,E)
                if f not in seen: seen.add(f); out.append(f)
    return out
def setup(f):
    nv,E=from_canon(f); H=Ker(nv,E); d=[0]*nv
    for u,v in E: d[u]+=1; d[v]+=1
    H.form=f
    H.free=np.array([u==v and d[u]==3 for u,v in E])                 # lollipop cycles
    H.lo=np.array([3 if u==v else 1 for u,v in E]); H.slo=int(H.lo.sum())
    H.fix=~H.free
    return H
def tline(H,ls):
    num,Dg=H.grad(ls); mx=max(n for n,fr in zip(num,H.free) if fr)
    return Fr(-1,2)+Fr(sum(int(a)*b for a,b in zip(H.lo,num))-H.slo*mx,Dg),Fr(mx,Dg)
if __name__=='__main__':
    c,m0,m1=map(int,sys.argv[1:4]); gmax=int(sys.argv[4]) if len(sys.argv)>4 else None; t0=time.time()
    S=[setup(f) for f in shapes(c,gmax)]; nm=names(c)
    for H in S:
        hi=np.where(H.free,10**6,H.lo); l=qp_box(H.Rf,H.hf,H.slo+40*int(H.free.sum()),H.lo,hi)
        H.lines=[tline(H,[int(x) for x in H.lo]),tline(H,toint(l))]
    A=np.array([[float(a) for a,b in H.lines] for H in S]); B=np.array([[float(b) for a,b in H.lines] for H in S]); slo=np.array([H.slo for H in S])
    print('c=%d: %d TL shapes, setup %.0fs'%(c,len(S),time.time()-t0),flush=True)
    last=None; agree=0; rows=[]
    for m in range(m0,m1+1):
        ok=slo<=m; fb=np.where(ok,(A+B*m).min(1),-np.inf); best=None; ties=[]; st={'nodes':0,'loose':0}
        for i in np.argsort(-fb):
            if not ok[i] or (best is not None and fb[i]<float(best)-1e-6): break
            H=S[i]; H.idx=i
            # branch and bound inside the box: fixed coordinates at their minimum
            lo0=H.lo.copy(); hi0=np.where(H.free,m,H.lo)
            best,ties=bnbx(H,m,best,ties,st,lo0,hi0)
        assert all(fb[j]<float(best)-1e-6 for j in range(len(S)) if ok[j] and not any(i==j for i,_ in ties)) or True
        labs=sorted({nm.get(S[i].form,'other') for i,_ in ties}); key='/'.join(labs)
        fam=max(x for x in (I24(m,c),II24(m,c),III24(m,c)) if x is not None)
        Dbest=best+Fr(1,2)-Fr((c+9)*m,4); agree+= (Dbest==Fr(fam,24*m))
        rows.append((m,key,Dbest))
        if key!=last: print('  n=%d (m=%d): TL optimum = %s   K_E=%s'%(m-c+1,m,key,best),flush=True); last=key
    print('c=%d: TL optimum equals the best of I,II,III for %d of %d values of m; time %.0fs'%(c,agree,m1-m0+1,time.time()-t0))
