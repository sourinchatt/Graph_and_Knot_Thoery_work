"""Exact values for Corollary 9.5 on the 8x8x8 box.  E_free(c) of the trefoil, 10.238, is the number that Appendix B compares with 10^6 sampled trees
(data/linking/free8.txt, written by src/linking_wilson.cpp).  The other columns belong to the total linking in Wilson's algorithm.  Usage: python3 inductance_box.py"""
import numpy as np, sys
from curves import *
M=8; N=(M,M,M); n=M**3
C=[square(3,3,3,1,1), square(1,1,3,4,4), trefoil(1,1,2), square(1,2,1,4,4,0)]
names=["plaquette","4x4 square","trefoil(34)","4x4 square, x-normal"]
E=edges(N); ix={v:i for i,v in enumerate(np.ndindex(*N))}; m=len(E)
I=np.array([ix[x] for d,x,y in E]); J=np.array([ix[y] for d,x,y in E])
forms=[one_form(c,N) for c in C]; av=[np.array([a[d][x] for d,x,y in E],float) for a in forms]
# ---- free boundary: E(c)=min |a-dphi|^2, mutual inductances
inc=np.zeros((m,n)); inc[np.arange(m),I]=-1; inc[np.arange(m),J]=1
L=inc.T@inc; Li=np.linalg.pinv(L)
B=[a-inc@(Li@(inc.T@a)) for a in av]
print("FREE box: mutual inductance matrix M_ij = <B_i,B_j>"); print(np.round(np.array([[x@y for x in B] for y in B]),5))
# ---- killed box
P=np.zeros((n,n)); P[I,J]=1/6; P[J,I]=1/6
G=np.linalg.inv(np.eye(n)-P)
def varX(a):
    # sum over oriented edges once: (1/3) a^2 G(x,y) + (1/18) sum a a' [G(x,v)G(y,u)-G(x,u)G(y,v)]
    s=np.nonzero(a)[0]; x,y,b=I[s],J[s],a[s]
    K=G[np.ix_(x,y)]*G[np.ix_(y,x)]-G[np.ix_(x,x)]*G[np.ix_(y,y)]
    return (b*b*G[x,y]).sum()/3+ (b[:,None]*b[None,:]*K).sum()/18
def logdet(a,th):
    Q=np.zeros((n,n),complex); w=np.exp(1j*th*a)/6; Q[I,J]=w; Q[J,I]=np.conj(w)
    s,l=np.linalg.slogdet(np.eye(n)-Q); return l
ld0=np.linalg.slogdet(np.eye(n)-P)[1]
print("KILLED box: G_D(centre)=%.5f"%G[ix[(4,4,4)],ix[(4,4,4)]])
res=[]
for nm,c,a,b in zip(names,C,av,B):
    v=varX(a)
    nth=16; th=2*np.pi*np.arange(nth)/nth
    half=[np.exp(ld0-logdet(a,t)) for t in th[:nth//2+1]]; cf=np.array(half+half[1:-1][::-1])
    pk=np.fft.ifft(cf).real
    # magnetic energy on the killed box (edges inside the box) and the bound Var<= (1/3) max G(f) * E(c)
    print("%-22s len %d  Var X=%.6f  gauge-inv check (harmonic gauge) %.6f  E_free(c)=%.5f  Var/len=%.5f  bound (1/3)sum B^2 G=%.5f"%(nm,len(c),v,varX(b),b@b,v/len(c),(b*b*G[I,J]).sum()/3))
    print("    E exp(i theta X), theta=pi/4,pi/2,pi : %.6f %.6f %.6f ;  P(X=0..5): %s"%(cf[2],cf[4],cf[8]," ".join("%.3e"%x for x in pk[:6])))
