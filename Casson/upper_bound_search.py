"""Exact two-sided bound: -floor(c+c-/4) <= v2 <= floor((floor(c+^2/4)+floor(c-^2/4))/2). Hill-climb v2 upward against the bound; also T(2,n)."""
import sys; sys.path.insert(0,'.')
import numpy as np
from curves import gauss as cg, interl
rng=np.random.default_rng(5); viol=tot=eq=0
def U(cp,cm): return (cp*cp//4+cm*cm//4)//2
for _ in range(4000):
    X=cg(rng.random((int(rng.integers(5,14)),2))); n=len(X)
    if n<3: continue
    I=interl(X)[0].astype(np.int64); tau=np.array([x[2] for x in X]); Et=int(tau@I@tau)//2
    e=rng.choice([-1,1],n)
    def val(e): cp=int((e>0).sum()); return (int(e@I@e)//2-Et)//4, U(cp,n-cp)
    for sw in range(5):
        for i in rng.permutation(n):
            v,u=val(e); e[i]*=-1; v2,u2=val(e)
            if v2-u2<=v-u and not (v2-u2==v-u and rng.random()<.5): e[i]*=-1
        v,u=val(e); tot+=1; viol+=v>u; eq+=(v==u and v>0)
print(tot,"diagrams, violations of the upper bound:",viol,"equalities with v2>0:",eq)
