import numpy as np, itertools
import os, sys; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'scripts'))
from entanglement import *
rng=np.random.default_rng(5)
def rand_net(n,m,box):
    while True:
        P=rng.uniform(*box,size=(n,3));allE=list(itertools.combinations(range(n),2));E=[allE[k] for k in rng.choice(len(allE),m,replace=False)]
        A=np.zeros((n,n));
        for i,j in E:A[i,j]=A[j,i]=1
        if (np.linalg.matrix_power(A+np.eye(n),n)>0).all(): return P,E
def trees(n,E):
    out=[]
    for S in itertools.combinations(range(len(E)),n-1):
        p=list(range(n))
        def f(x):
            while p[x]!=x:x=p[x]
            return x
        ok=True
        for e in S:
            a,b=f(E[e][0]),f(E[e][1])
            if a==b: ok=False;break
            p[a]=b
        if ok: out.append(S)
    return out
def loops(n,E,S):
    # loop closed by each missing link, as an edge vector
    D=np.zeros((n,len(E)))
    for e,(i,j) in enumerate(E):D[i,e]-=1;D[j,e]+=1
    T=list(S);res=[]
    for e in range(len(E)):
        if e in S: continue
        x=np.linalg.lstsq(D[:,T],-D[:,e],rcond=None)[0];g=np.zeros(len(E));g[T]=np.rint(x);g[e]=1;res.append(g)
    return res
for trial in range(4):
    n1,m1=(6,10);n2,m2=(6,9);P1,E1=rand_net(n1,m1,(0,1));P2,E2=rand_net(n2,m2,(0,1))
    for lab in ("links","lengths"):
        l1=np.ones(m1) if lab=="links" else np.array([np.linalg.norm(P1[i]-P1[j]) for i,j in E1]);l2=np.ones(m2) if lab=="links" else np.array([np.linalg.norm(P2[i]-P2[j]) for i,j in E2])
        G=gauss_matrix(P1,E1,P2,E2);W=gauss_matrix(P1,E1,P1,E1);np.fill_diagonal(W,0)
        def ens(n,E,l):
            w=[];g=[]
            for S in trees(n,E):
                w.append(np.prod([l[e] for e in range(len(E)) if e not in S]));g.append(loops(n,E,S))
            return np.array(w)/sum(w),g
        w1,g1=ens(n1,E1,l1);w2,g2=ens(n2,E2,l2)
        # second-moment matrix of tree 2, then exact double sum
        tot=0;dev=0
        for a,ga in zip(w1,g1):
            for x in ga:
                v=x@G
                for b,gb in zip(w2,g2):
                    for y in gb:
                        k=v@y;dev=max(dev,abs(k-round(k)));tot+=a*b*round(k)**2/((np.abs(x)*l1).sum()*(np.abs(y)*l2).sum())
        h=sum(a*sum((x@W@x)/(np.abs(x)*l1).sum() for x in ga) for a,ga in zip(w1,g1))
        print("trial %d %-8s trees %d x %d | linking: brute force %.12f formula %.12f | handedness: brute force %.12f formula %.12f | non-integer part %.1e"%(trial,lab,len(w1),len(w2),tot,linking_index(P1,E1,P2,E2,l1,l2)[0],h,handedness(P1,E1,l1),dev))
