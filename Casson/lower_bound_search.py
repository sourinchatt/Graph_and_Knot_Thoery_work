"""v2 >= -floor(c+ c-/4): own check. For each curve, greedy local search over crossing choices to make v2 + c+c-/4 as small as possible."""
import numpy as np
from curves import gauss as cg, interl
rng=np.random.default_rng(77); viol=0; tight=0; tot=0; mn=9e9; big=0
def run(P):
    global viol,tight,tot,mn,big
    X=cg(P); n=len(X)
    if n<4: return
    I=interl(X)[0].astype(np.int64); tau=np.array([x[2] for x in X]); Et=int(tau@I@tau)//2
    for rep in range(6):
        e=rng.choice([-1,1],n)
        def val(e):
            cp=int((e>0).sum()); return (int(e@I@e)//2-Et)//4, cp*(n-cp)
        for sweep in range(6):
            ch=False
            for i in rng.permutation(n):
                v,p=val(e); e[i]*=-1; v2,p2=val(e)
                if 4*v2+p2<4*v+p: ch=True
                else: e[i]*=-1
            if not ch: break
        v,p=val(e); tot+=1; slack=v+p//4; viol+=slack<0; tight+=(slack==0 and v<0); mn=min(mn,slack); big=max(big,n)
for _ in range(1500): run(rng.random((int(rng.integers(5,14)),2)))
for a,b,r in [(7,1,1.4),(9,1,1.4),(11,1,1.4),(8,1,.6),(10,1,.4),(9,2,1.2),(11,3,1.1)]:
    t=np.arange(1500)/1500; z=np.exp(2j*np.pi*a*t)+r*np.exp(2j*np.pi*b*t)+.01*np.exp(2j*np.pi*(a+b+2)*t); run(np.c_[z.real,z.imag])
print(f"{tot} optimised diagrams (n up to {big}): violations {viol}, attained with v2<0: {tight}, min slack {mn}")
