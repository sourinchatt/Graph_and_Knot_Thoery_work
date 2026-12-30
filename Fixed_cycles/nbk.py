import numpy as np, networkx as nx
def arcs(G):
    A=[(u,v) for u,v in G.edges()]; return A+[(v,u) for u,v in A]
def P_nb(G):
    A=arcs(G); ix={a:i for i,a in enumerate(A)}
    P=np.zeros((len(A),)*2)
    for (u,v),i in ix.items():
        for w in G[v]:
            if w!=u: P[i,ix[(v,w)]]=1/(G.degree(v)-1)
    return A,P
def KE(G):
    A,P=P_nb(G); N=len(A)
    Z=np.linalg.inv(np.eye(N)-P+np.ones((N,N))/N)
    return np.trace(Z)-1
def KV(G):
    A,P=P_nb(G); N=len(A); pi={v:G.degree(v)/N for v in G}; tot=0
    for v in G:
        keep=[i for i,a in enumerate(A) if a[1]!=v]
        h=np.zeros(N); h[keep]=np.linalg.solve(np.eye(len(keep))-P[np.ix_(keep,keep)],np.ones(len(keep)))
        for u in G:
            if u!=v: tot+=pi[u]*pi[v]*(1+np.mean([h[i] for i,a in enumerate(A) if a[0]==u]))
    return tot
def resist(Q,a,b):
    """NB scattering resistance 1/t-1 of gadget Q entered by bridges at a and b"""
    G=nx.Graph(Q); G.add_edge('L',a); G.add_edge(b,'R')
    A=[x for x in arcs(G) if x[0] not in('L','R')]; ix={x:i for i,x in enumerate(A)}
    N=len(A); M=np.eye(N); r=np.zeros(N)
    for (u,v),i in ix.items():
        if v=='R': r[i]=1
        elif v=='L': pass
        else:
            for w in G[v]:
                if w!=u: M[i,ix[(v,w)]]-=1/(G.degree(v)-1)
    h=np.linalg.solve(M,r)
    t=np.mean([h[ix[(a,w)]] for w in G[a] if w!='L'])
    return 1/t-1
