"""Independent check (exact rationals): for graphs whose bridge tree has only S, trivial and Q components, the master
inequality (Prop. master) is an identity.  K_E is computed from the resistor formula in exact arithmetic; the right-hand side
is evaluated from the tree data."""
import random, sys
from fractions import Fraction as F
from certlib import Ker
def rand_tree(rng):
    """random tree with internal nodes 'T' (degree d>=3) or 'Q' (degree 2); leaves are 'S'"""
    adj={0:[]}; typ={}; nxt=1; k=rng.randint(1,4)
    for _ in range(k): adj[nxt]=[rng.choice(range(nxt))]; adj[adj[nxt][0]].append(nxt); nxt+=1
    for v in list(range(nxt)):
        need=max(0,rng.choice([2,3,3,4])-len(adj[v]))
        for _ in range(need): adj[nxt]=[v]; adj[v].append(nxt); nxt+=1
    for v in adj: typ[v]='S' if len(adj[v])==1 else ('Q' if len(adj[v])==2 else 'T')
    return adj,typ
rng=random.Random(int(sys.argv[1]) if len(sys.argv)>1 else 1); bad=0; N=300
for it in range(N):
    adj,typ=rand_tree(rng); E=[]; l=[]; loop={}
    for v in adj:
        if typ[v] in 'SQ': loop[v]=rng.randint(3,40); E.append((v,v)); l.append(loop[v])
    br={}
    for v in adj:
        for w in adj[v]:
            if v<w: br[v,w]=br[w,v]=rng.randint(1,15); E.append((v,w)); l.append(br[v,w])
    c=len(loop); m=sum(l); KE=Ker(len(adj),E).KE(l); D=KE+F(1,2)-F((c+9)*m,4)
    def beyond(v,w):   # edges of G beyond the leg of vw at v
        s=br[v,w]+loop.get(w,0); return s+sum(beyond(w,x) for x in adj[w] if x!=v)
    g=sum(typ[v]=='S' for v in adj); R=-F(m,4)+F(g*m,8)-F(3,2)*sum(br.values())/2
    for v in adj:
        if typ[v]=='S': R-=F((m-2*loop[v])**2,8*m); continue
        d=len(adj[v])+(2 if typ[v]=='Q' else 0); r=F(1,2)-F(1,d)
        R-=sum(2*r*F((m-2*beyond(v,w))**2,4*m) for w in adj[v])
        if typ[v]=='Q': L=loop[v]; R-=F(L,4)+F(L*L,4*m)
    bad+=(R!=D)
print(f"{N} random tree-like graphs without digons: identity fails for {bad}")
