"""End-to-end: v2 from the JONES polynomial (Kauffman bracket) against -floor(c_+ c_-/4), random polygon diagrams."""
import sys, numpy as np
sys.path.insert(0,'.')
from kd import *
from curves import gauss as cg
rng=np.random.default_rng(3); tot=0; tight=0; neg=0
while tot<400:
    P=rng.random((int(rng.integers(5,10)),2)); n=len(cg(P))
    if n<3 or n>11: continue
    cr=diagram(P,rng.random(n)<.5); v2=round(jones_vs(cr)[0]); p=sum(c['eps']>0 for c in cr); q=n-p
    assert v2==v2_pv(cr) and v2>=-(p*q//4); tot+=1; neg+=v2<0; tight+=(v2<0 and v2==-(p*q//4))
print(tot,'diagrams, bound holds; v2<0 in',neg,'; attained with v2<0 in',tight)
