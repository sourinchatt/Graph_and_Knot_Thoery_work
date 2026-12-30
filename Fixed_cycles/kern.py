"""Kernel tools.  A kernel H is (nv, edges) with edges a list of pairs (u,v), loops u==v allowed.
Everything exact with fractions.Fraction (small systems)."""
from fractions import Fraction as Fr
import itertools, sys
def degs(nv,E):
    d=[0]*nv
    for u,v in E: d[u]+=1; d[v]+=1
    return d
def solve_inv(L):
    """exact inverse of a nonsingular Fraction matrix"""
    n=len(L); A=[list(map(Fr,r))+[Fr(int(i==j)) for j in range(n)] for i,r in enumerate(L)]
    for i in range(n):
        p=next(k for k in range(i,n) if A[k][i]!=0); A[i],A[p]=A[p],A[i]
        q=A[i][i]; A[i]=[a/q for a in A[i]]
        for k in range(n):
            if k!=i and A[k][i]!=0:
                f=A[k][i]; A[k]=[a-f*b for a,b in zip(A[k],A[i])]
    return [r[n:] for r in A]
def network(nv,E,cut=None):
    """conductance Laplacian on nodes: centres 0..nv-1, edge nodes nv..nv+m-1 ; if cut=i edge i is split, extra node nv+m"""
    m=len(E); d=degs(nv,E); N=nv+m+(cut is not None)
    L=[[Fr(0)]*N for _ in range(N)]
    def add(a,b,g):
        L[a][a]+=g;L[b][b]+=g;L[a][b]-=g;L[b][a]-=g
    for i,(u,v) in enumerate(E):
        gu=1/(Fr(1,2)-Fr(1,d[u])); gv=1/(Fr(1,2)-Fr(1,d[v]))
        add(u,nv+i,gu); add(v,nv+i if cut!=i else nv+m,gv)
    return L
def resistances(L):
    """all pairs effective resistance (network connected)"""
    N=len(L); G=solve_inv([r[1:] for r in L[1:]])
    g=lambda a,b: Fr(0) if a==0 or b==0 else G[a-1][b-1]
    return [[g(a,a)+g(b,b)-2*g(a,b) for b in range(N)] for a in range(N)]
def connected(nv,E,skip=None):
    adj=[[] for _ in range(nv)]
    for i,(u,v) in enumerate(E):
        if i!=skip: adj[u].append(v); adj[v].append(u)
    seen={0}; st=[0]
    while st:
        a=st.pop()
        for b in adj[a]:
            if b not in seen: seen.add(b); st.append(b)
    return len(seen)==nv
def data(nv,E):
    """returns R (edge nodes), half=[1/(2 rho_i)], A(H)"""
    m=len(E); d=degs(nv,E); c=m-nv+1
    R0=resistances(network(nv,E)); R=[[R0[nv+i][nv+j] for j in range(m)] for i in range(m)]
    half=[]
    for i,(u,v) in enumerate(E):
        if u!=v and not connected(nv,E,skip=i): half.append(Fr(0)); continue
        if u==v: half.append(1/(2*(2*(Fr(1,2)-Fr(1,d[u]))))); continue
        Rc=resistances(network(nv,E,cut=i)); half.append(1/(2*Rc[nv+i][nv+m]))
    A=-Fr(c,2)-Fr(m,2)-sum(half)
    for v in range(nv):
        ends=[i for i,(a,b) in enumerate(E) for x in (a,b) if x==v]
        s=sum(R[i][j] for i in ends for j in ends)
        A+=Fr((d[v]-1)**2,d[v]-2)-Fr(d[v],2*(d[v]-2)**2)*s
    return R,half,A
def KE_kernel(nv,E,lens,dat=None):
    R,half,A=dat or data(nv,E); m=sum(lens)
    return m+Fr(sum(R[i][j]*lens[i]*lens[j] for i in range(len(E)) for j in range(len(E))))/m+sum(h*l for h,l in zip(half,lens))+A
def build(nv,E,lens):
    """subdivided graph as networkx graph (must be simple)"""
    import networkx as nx
    G=nx.Graph(); nxt=nv; cnt=0
    for (u,v),l in zip(E,lens):
        prev=u
        for k in range(l-1):
            G.add_edge(prev,nxt); prev=nxt; nxt+=1; cnt+=1
        assert prev!=v and not G.has_edge(prev,v); G.add_edge(prev,v); cnt+=1
    assert G.number_of_edges()==sum(lens)
    return G
