"""All connected multigraphs with loops, min degree>=3, cyclomatic number c (kernels)."""
import sys, pickle, time
from collections import defaultdict
def canon(nv,E):
    """canonical form by colour refinement + branching (small graphs)"""
    M=[[0]*nv for _ in range(nv)]
    for u,v in E:
        M[u][v]+=1
        if u!=v: M[v][u]+=1
    def refine(col):
        while True:
            sig=[(col[v],tuple(sorted((col[w],M[v][w]) for w in range(nv) if M[v][w] and w!=v)),M[v][v]) for v in range(nv)]
            s=sorted(set(sig)); mp={x:i for i,x in enumerate(s)}; new=[mp[x] for x in sig]
            if len(s)==len(set(col)): return new
            col=new
    best=[None]
    def rec(col):
        col=refine(col); cells=defaultdict(list)
        for v,x in enumerate(col): cells[x].append(v)
        t=[x for x in sorted(cells) if len(cells[x])>1]
        if not t:
            order=sorted(range(nv),key=lambda v:col[v])
            f=tuple(M[order[i]][order[j]] for i in range(nv) for j in range(i+1))
            if best[0] is None or f<best[0]: best[0]=f
            return
        x=t[0]; cell=cells[x]
        # twins: identical rows can be treated once
        seen=set()
        for v in cell:
            key=tuple(M[v][w] for w in range(nv) if w not in cell)+(M[v][v],) if all(M[v][w]==0 for w in cell if w!=v) else (v,)
            if key in seen: continue
            seen.add(key)
            c2=[2*y+1 for y in col]; c2[v]-=1; rec(c2)
    rec([0]*nv)
    return (nv,)+best[0]
def from_canon(f):
    nv=f[0]; E=[]; k=1
    for i in range(nv):
        for j in range(i+1):
            E+= [(j,i)]*f[k]; k+=1
    return nv,E
def cubic_up(nv,E):
    out=[]
    m=len(E)
    for i in range(m):
        u,v=E[i]; rest=E[:i]+E[i+1:]
        a,b=nv,nv+1
        out.append((nv+2,rest+[(u,a),(a,b),(a,b),(b,v)]))       # digon in edge
        out.append((nv+2,rest+[(u,a),(a,v),(a,b),(b,b)]))       # pendant loop
        for j in range(i):
            x,y=E[j]; r=[e for k,e in enumerate(E) if k not in(i,j)]
            out.append((nv+2,r+[(u,a),(a,v),(x,b),(b,y),(a,b)]))
    return out
def cubic(c):
    S={canon(2,[(0,1)]*3),canon(2,[(0,0),(0,1),(1,1)])}
    for _ in range(c-2):
        T=set()
        for f in S:
            for g in cubic_up(*from_canon(f)): T.add(canon(*g))
        S=T
    return S
def contract(nv,E,i):
    u,v=E[i]; 
    if u>v: u,v=v,u
    r=lambda x: u if x==v else (x-1 if x>v else x)
    return nv-1,[(r(a),r(b)) for k,(a,b) in enumerate(E) if k!=i]
def kernels(c,only_cubic=False):
    level=cubic(c); allk=set(level)
    if only_cubic: return allk
    while level:
        nxt=set()
        for f in level:
            nv,E=from_canon(f); done=set()
            for i,(u,v) in enumerate(E):
                if u!=v and (u,v) not in done:
                    done.add((u,v)); g=canon(*contract(nv,E,i)); nxt.add(g)
        allk|=nxt; level=nxt
    return allk
if __name__=='__main__':
    for c in range(2,int(sys.argv[1])+1):
        t=time.time(); K=kernels(c); print(c,'cubic',sum(1 for f in K if f[0]==2*c-2),'all',len(K),'%.1fs'%(time.time()-t),flush=True)
        pickle.dump(sorted(K),open('kern%d.pkl'%c,'wb'))
