"""Loads the coefficient files written by flaggen and evaluates block graphs in them.
Conventions: a signed graph on ordered vertices is coded by colour bits (1 = plus) followed by edge bits in lexicographic order of pairs.
All coefficient arrays are integers and must be divided by D = V!."""
import numpy as np, os
HERE=os.path.dirname(os.path.abspath(__file__))
from itertools import product, combinations, permutations
class Data:
    def __init__(s,V):
        a=np.fromfile(os.path.join(HERE,f'v{V}.bin'),dtype=np.int32); p=0
        def rd():
            nonlocal p; p+=1; return int(a[p-1])
        def rv():
            nonlocal p; n=int(a[p]); p+=1+n; return a[p-n:p].copy()
        s.V=rd(); assert s.V==V; s.D=rd(); s.H=rv(); s.N=len(s.H); s.obj=rv(); n=rd(); s.rowk=[]; A=[];B=[]
        for _ in range(n): s.rowk.append(rd()); A.append(rv()); B.append(rv())
        s.A=np.array(A); s.B=np.array(B); n=rd(); s.blocks=[]
        for _ in range(n):
            t=rd(); f=rd(); ty=rd(); fl=rv(); e=rv().reshape(-1,4)
            s.blocks.append(dict(t=t,f=f,ty=ty,fl=fl,ix={int(x):i for i,x in enumerate(fl)},ent=e))
        assert p==len(a); s.can=np.fromfile(os.path.join(HERE,f'v{V}.bin.can'),dtype=np.int32); s.ix={int(h):i for i,h in enumerate(s.H)}
        s.NM=len(s.rowk); s.bykey={(B['t'],B['ty']):i for i,B in enumerate(s.blocks)}
def lcode(bl,K,e):
    c=0;k=0
    for v in bl: c|=int(e[v]>0)<<k; k+=1
    for a,b in combinations(bl,2): c|=int(K[a][b])<<k; k+=1
    return c
def fcode(phi,psi,K,e): return min(lcode(tuple(phi)+q,K,e) for q in permutations(psi))
def embeddings(F,K,e):
    """list, per block, of (phi, list of (flag index, psi)) for all embeddings phi of the type into the block graph"""
    out=[[] for _ in F.blocks]; k=len(e)
    for t in sorted({B['t'] for B in F.blocks}):
        f=(F.V+t)//2
        for phi in product(range(k),repeat=t):
            i=F.bykey.get((t,lcode(phi,K,e) if t else 0))
            if i is None: continue
            ix=F.blocks[i]['ix']; out[i].append((phi,[(ix[fcode(phi,psi,K,e)],psi) for psi in product(range(k),repeat=f-t)]))
    return out
def kernel_vectors(F,emb,w,var):
    """numerical flag-density vectors, one row per distinct vector of polynomials (var: index of the mass variable of each block)"""
    out=[]
    for B,L in zip(F.blocks,emb):
        m=len(B['fl']); rows=[]; seen=set()
        for phi,lst in L:
            key=tuple(sorted((i,tuple(sorted(var[a] for a in psi))) for i,psi in lst))
            if key in seen: continue
            seen.add(key); v=np.zeros(m)
            for i,psi in lst: v[i]+=np.prod([w[x] for x in psi])
            rows.append(v)
        out.append(np.array(rows).reshape(-1,m))
    return out
def densities(F,K,e,w):
    p=np.zeros(F.N)
    for bl in product(range(len(e)),repeat=F.V): p[F.ix[int(F.can[lcode(bl,K,e)])]]+=np.prod([w[v] for v in bl])
    return p
def moment(F,p):
    """moment matrices M_sigma(p) for a density vector p"""
    out=[]
    for B in F.blocks:
        m=len(B['fl']); M=np.zeros((m,m)); i,j,h,c=B['ent'].T; np.add.at(M,(i,j),c*p[h]/F.D); out.append((M+M.T)/2)
    return out
