"""Reads the localizing data written by locgen.  All counts are over V! orderings."""
import numpy as np, os
HERE=os.path.dirname(os.path.abspath(__file__))
class Loc:
    def __init__(s,V):
        a=np.fromfile(os.path.join(HERE,f'loc{V}.bin'),dtype=np.int32); p=0
        def rd():
            nonlocal p; p+=1; return int(a[p-1])
        assert rd()==V; n=rd(); s.lin=[]; KQ=[];LA=[]
        from flagdata import Data
        F=Data(V); N=F.N
        for _ in range(n):
            s.lin.append(rd()); KQ.append(a[p:p+N].copy()); p+=N; LA.append(a[p:p+N].copy()); p+=N
        s.KQ=np.array(KQ); s.LA=np.array(LA); n=rd(); s.blocks=[]
        for _ in range(n):
            t=rd(); f=rd(); ty=rd(); m=rd(); fl=a[p:p+m].copy(); p+=m; ne=rd(); e=a[p:p+5*ne].reshape(-1,5).copy(); p+=5*ne
            s.blocks.append(dict(t=t,f=f,ty=ty,fl=fl,ix={int(x):i for i,x in enumerate(fl)},ent=e))
        assert p==len(a)
