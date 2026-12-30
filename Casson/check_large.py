"""Independent check (written from the statement, not from check_proof.c) of every step of the proof on LARGE inputs:
(i) random polygons and trochoids with random / adversarial over-under data, with v2 from the Polyak-Viro formula;
(ii) the never-balanced examples of ../okuda; (iii) random height-preserving pairings of random closed +-1 walks."""
import sys, numpy as np
sys.path.insert(0,'.')
from curves import gauss, curve
rng=np.random.default_rng(int(sys.argv[1]) if len(sys.argv)>1 else 0)
def from_curve(P):
    X=gauss(P); ev=sorted([(x[0],i,0) for i,x in enumerate(X)]+[(x[1],i,1) for i,x in enumerate(X)])
    st=np.zeros((len(X),2),int)
    for p,(_,i,j) in enumerate(ev): st[i,j]=p
    return st[:,0],st[:,1],np.array([x[2] for x in X])
def steps(s,t,tau,A):
    """returns T, slack; asserts every step. A: boolean, True = first passage under (d=-1)."""
    n=len(s); O=(s[:,None]<s[None,:])&(s[None,:]<t[:,None])&(t[:,None]<t[None,:]); I=O|O.T
    assert ((O*tau[None,:]).sum(1)==(O.T*tau[None,:]).sum(1)).all(), 'balance'
    d=np.where(A,-1,1); eps=tau*d
    v2=int((O*np.outer(eps*A,eps*~A)).sum())
    T=int((I*np.outer(tau*A,tau*~A)).sum()); assert T==-2*v2
    if tau.sum()<0: tau=-tau
    r=int(tau.sum()); k=r//2; plus=tau>0
    idx=np.where(plus)[0]; E=np.zeros(n,bool); E[idx[np.argsort(t[idx])][:k]]=True; assert E.sum()==k
    al,be,ga,de=[(plus&A).sum(),(plus&~A).sum(),(~plus&A).sum(),(~plus&~A).sum()]
    same=np.equal.outer(plus,plus); loss=np.where(same,~I,I)&np.logical_xor.outer(A,A)
    L=int((loss&A[:,None]).sum()); assert T==al*be+ga*de-L
    k1,k2=(E&A).sum(),(E&~A).sum(); y=k1-k2; x=al-be+ga-de
    assert L>=k1*(be-ga)+k2*(al-de)-2*k1*k2
    assert 2*(k1*(be-ga)+k2*(al-de)-2*k1*k2)==k*(r-k)+y*y-y*x
    assert 8*T<=n*n+n%2 and v2>=-(n*n//16)
    return n,r,T
def improve(s,t,tau,A,it=3):
    n=len(s); O=(s[:,None]<s[None,:])&(s[None,:]<t[:,None])&(t[:,None]<t[None,:]); K=(O|O.T)*np.outer(tau,tau)
    for _ in range(it*n):
        g=np.where(A[:,None]!=A[None,:],K,-K).sum(1) # current cut minus uncut
        i=int(np.argmin(g))
        if g[i]>=0: break
        A=A.copy(); A[i]=~A[i]
    return A
def walk(n,oneband):
    up=np.array([1,0]*n) if oneband else rng.permutation(np.array([1]*n+[0]*n))
    h=0; U={};D={}
    for i,u in enumerate(up):
        if u: U.setdefault(h,[]).append(i); h+=1
        else: h-=1; D.setdefault(h,[]).append(i)
    s=[];t=[];tau=[]
    for l in U:
        m=len(U[l]); sh=int(rng.integers(m)); q=rng.integers(3)
        p=rng.permutation(m) if q==0 else ((np.arange(m)+sh)%m if q==1 else np.argsort(np.arange(m)+rng.random(m)*m*.3))
        for a,b in zip(U[l],[D[l][j] for j in p]): s.append(min(a,b));t.append(max(a,b));tau.append(1 if a<b else -1)
    return np.array(s),np.array(t),np.array(tau)
res={}
def run(name,cv):
    s,t,tau=cv
    if len(s)<2: return
    for j in range(4):
        A=rng.random(len(s))<[.5,.5,.3,.8][j]
        for B in (A,improve(s,t,tau,A)):
            n,r,T=steps(s,t,tau,B); q=res.setdefault(name,[0,0,0,0.,0.]); q[0]+=1; q[1]=max(q[1],n); q[2]+=(r>=2); q[3]=max(q[3],r/n); q[4]=max(q[4],8*T/n**2)
for _ in range(400): run('random polygons',from_curve(rng.random((int(rng.integers(5,45)),2))))
for a in range(3,24):
    for b in (1,2,-1,-2):
        for c in (.3,.7,1.4,2.5): 
            if np.gcd(a,abs(b))==1: run('trochoids',from_curve(curve(lambda t:np.exp(2j*np.pi*(a*t+.013))+c*np.exp(2j*np.pi*b*t)*(1+1e-3*np.cos(2*np.pi*t+.4)),1501)))
def kinky(m,K,sgn):  # random trigonometric curve of degree 3 with K small kinks curling the same way
    c=rng.normal(size=7)+1j*rng.normal(size=7)
    return lambda t: sum(c[j]*np.exp(2j*np.pi*(j-3)*t) for j in range(7))+sgn*0.6*np.exp(2j*np.pi*K*t)
for K in (9,14,20,30):
    for _ in range(12): run('curly curves',from_curve(curve(kinky(3,K,1),2003)))
for fn in ('nb_curves.txt','nbpos.txt'):
    for line in open(fn,encoding='utf-8'):
        f=line.rstrip('\n').split(' '); w=f[1]; pos={}
        for i,ch in enumerate(w): pos.setdefault(ch,[]).append(i)
        run('never-balanced files',(np.array([p[0] for p in pos.values()]),np.array([p[1] for p in pos.values()]),np.array([1 if c=='+' else -1 for c in f[2]])))
for _ in range(400): run('random walks',walk(int(rng.integers(5,301)),False))
for _ in range(400): run('one-band walks',walk(int(rng.integers(5,301)),True))
for k,q in res.items(): print(f'{k}: {q[0]} diagrams, max n={q[1]}, with |S|>=2: {q[2]}, max |S|/n={q[3]:.2f}, max T/(n^2/8)={q[4]:.3f}; all steps OK')
