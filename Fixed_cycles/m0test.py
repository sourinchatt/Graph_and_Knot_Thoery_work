"""exact test: move M0 strictly increases K_E on random tree-like graphs (S=lollipop, Q=triangle-type vertex, trivial)"""
import random, networkx as nx
from certlib import Ker
random.seed(11); tests=0; bad=0; mind=None
while tests<300:
    N=random.randint(3,9); T=nx.random_labeled_tree(N,seed=random.randrange(10**6)) if hasattr(nx,'random_labeled_tree') else nx.random_tree(N,seed=random.randrange(10**6))
    d=dict(T.degree()); E=[]; L=[]; kind={}
    for v in T:
        if d[v]<=2: E.append((v,v)); L.append(random.randint(3,9)); kind[v]='S' if d[v]==1 else 'Q'
        else: kind[v]='t'
    br={}
    for a,b in T.edges(): br[(a,b)]=len(E); E.append((a,b)); L.append(random.randint(1,4))
    H=Ker(N,E); m=sum(L)
    # candidate elements with excess: bridges >=2, Q-cycles >=4
    cand=[i for i,(a,b) in enumerate(E) if (a!=b and L[i]>=2) or (a==b and kind[a]=='Q' and L[i]>=4)]
    if not cand: continue
    i=random.choice(cand); a,b=E[i]
    if a!=b: T2=T.copy(); T2.remove_edge(a,b); sides=[nx.node_connected_component(T2,a),nx.node_connected_component(T2,b)]
    else:
        nb=list(T[a]); T2=T.copy(); T2.remove_node(a); sides=[nx.node_connected_component(T2,x) for x in nb]
    def mass(side): return sum(L[j] for j,(x,y) in enumerate(E) if x in side and y in side)+sum(L[br[e]] for e in br if (e[0] in side)!=(e[1] in side) and j!=i for j in [br[e]] if not (a!=b and br[e]==i))
    light=min(sides,key=lambda s: sum(L[j] for j,(x,y) in enumerate(E) if (x in s or y in s) and j!=i))
    S=[v for v in light if kind[v]=='S']
    if not S: continue
    s=random.choice(S); j=E.index((s,s))
    L2=L[:]; L2[i]-=1; L2[j]+=1
    v1,v2=H.KE(L),H.KE(L2); tests+=1; bad+= not v2>v1; mind=v2-v1 if mind is None else min(mind,v2-v1)
print('M0 on %d random tree-like graphs: violations of strict increase %d, smallest increase %.4f'%(tests,bad,float(mind)))
