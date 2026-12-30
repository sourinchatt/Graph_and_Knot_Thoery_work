# Exact test of Lemma 10.7 (a loop-erased walk carries the same mean current as the walk) on three small boxes with obstacles.
# The chronological loop erasure is run as a Markov chain on self-avoiding paths (no determinant identity used).
import numpy as np, itertools
rng=np.random.default_rng(1)
def run(box,obst,a,b):
    V=[v for v in itertools.product(*[range(k) for k in box]) if v not in obst]
    ix={v:i for i,v in enumerate(V)}
    nb=lambda v:[tuple(np.add(v,s)) for s in ((1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1)) if tuple(np.add(v,s)) in ix]
    # random antisymmetric psi with values in R^3
    psi={}
    for v in V:
        for u in nb(v):
            if (v,u) not in psi:
                x=rng.normal(size=3);psi[(v,u)]=x;psi[(u,v)]=-x
    # states = self-avoiding paths from a
    states={(a,):0};todo=[(a,)];T=[]
    while todo:
        p=todo.pop()
        for u in nb(p[-1]):
            q=p[:p.index(u)+1] if u in p else p+(u,)
            if q not in states: states[q]=len(states);todo.append(q)
            T.append((states[p],states[q],p[-1],u))
    n=len(states);P=np.zeros((n,n));PV=np.zeros((3,n,n));PVV=np.zeros((n,n))
    for i,j,x,u in T:
        P[i,j]+=1/6;PV[:,i,j]+=psi[(x,u)]/6;PVV[i,j]+=psi[(x,u)]@psi[(x,u)]/6
    I=np.eye(n);e0=np.zeros(n);e0[0]=1
    inv=np.linalg.inv(I-P)
    W=e0@inv                                   # total weight of walks with given LE
    M=np.array([W@PV[k]@inv for k in range(3)]) # sum of weight*V(omega)
    S=(W@PVV+2*sum(M[k]@PV[k] for k in range(3)))@inv # sum of weight*|V|^2
    A=np.zeros((len(V),len(V)))
    for v in V:
        for u in nb(v):A[ix[v],ix[u]]=1/6
    G=np.linalg.inv(np.eye(len(V))-A)
    st=[p for p in states if p[-1]==b]
    err=0;errw=0;bad=0
    for p in st:
        i=states[p];VL=sum((psi[(p[k],p[k+1])] for k in range(len(p)-1)),np.zeros(3))
        err=max(err,np.abs(M[:,i]/W[i]-VL).max())
        idx=[ix[v] for v in p]
        errw=max(errw,abs(W[i]-6.0**(-(len(p)-1))*np.linalg.det(G[np.ix_(idx,idx)])))
        bad+= S[i]/W[i]<VL@VL-1e-12
    # mean current formula
    lhs=sum(M[:,states[p]] for p in st)/G[ix[a],ix[b]]
    g=G[ix[a]];h=G[:,ix[b]]
    rhs=sum(psi[(v,u)]*(g[ix[v]]*h[ix[u]]-g[ix[u]]*h[ix[v]])/6 for v in V for u in nb(v) if v<u)/G[ix[a],ix[b]]
    # conditional on an event determined by LE: LE avoids a given vertex c
    c=[v for v in V if v not in(a,b)][3]
    ev=[p for p in st if c not in p]
    l2=sum(M[:,states[p]] for p in ev);r2=sum(W[states[p]]*sum((psi[(p[k],p[k+1])] for k in range(len(p)-1)),np.zeros(3)) for p in ev)
    print("box",box,"obstacles",len(obst),"paths",n,"ending at b",len(st),"| max |E[V|LE]-V(LE)| %.1e | weight formula err %.1e | current formula err %.1e | conditioned on LE-event err %.1e | Jensen violations %d"%(err,errw,np.abs(lhs-rhs).max(),np.abs(l2-r2).max(),bad))
run((3,2,2),set(),(0,0,0),(2,1,1))
run((3,3,2),{(1,1,0),(0,2,1),(2,0,1)},(0,0,0),(2,2,1))
run((4,2,2),{(1,1,1)},(0,0,0),(3,1,0))
