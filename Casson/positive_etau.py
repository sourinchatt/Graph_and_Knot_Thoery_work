"""Remark 11: prime plane curves with E_tau >= 2 exist. Scans the curves z(t)=exp(2 pi i a t)+c exp(2 pi i b t) (slightly
perturbed) and prints those with at most 40 crossings, no isolated structure (interlacement graph connected) and E_tau >= 2."""
import numpy as np
from math import gcd
from curves import gauss,curve,interl
def connected(I):
    n=len(I); seen={0}; st=[0]
    while st:
        for u in np.where(I[st.pop()])[0]:
            if u not in seen: seen.add(u); st.append(u)
    return len(seen)==n
seen=set()
for a in range(2,8):
    for b in range(-7,8):
        if b==0 or abs(b)>=a or gcd(a,abs(b))!=1: continue
        for c in (.2,.45,.6,.8,1.0,1.3,1.7,2.2,3.):
            X=gauss(curve(lambda t:np.exp(2j*np.pi*(a*t+.013))+c*np.exp(2j*np.pi*b*t)*(1+1e-4*np.cos(2*np.pi*t+.4)),1201)); n=len(X)
            if n<5 or n>40: continue
            I,O=interl(X); tau=np.array([x[2] for x in X]); E=int(tau@I.astype(int)@tau)//2
            bal=((O*tau[None,:]).sum(1)==(O.T*tau[None,:]).sum(1)).all()
            if E>=2 and bal and connected(I) and (a,b,n,E) not in seen:
                seen.add((a,b,n,E)); print(f"a={a} b={b} c={c}: n={n}, E_tau={E}, prime, balance holds",flush=True)
