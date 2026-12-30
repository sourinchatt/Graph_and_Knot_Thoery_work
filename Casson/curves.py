import numpy as np
def gauss(P):
    """P: (N,2) closed polygon. Returns array of chords (s,t,tau) with s<t parameters (segment index + frac)."""
    N=len(P); A=P; B=np.roll(P,-1,axis=0); R=B-A; out=[]
    for i in range(N-2):
        j=np.arange(i+2,N)
        if i==0: j=j[:-1]
        C=A[j]; S=R[j]; r=R[i]
        den=r[0]*S[:,1]-r[1]*S[:,0]
        q=C-A[i]
        with np.errstate(divide='ignore',invalid='ignore'):
            t=(q[:,0]*S[:,1]-q[:,1]*S[:,0])/den; u=(q[:,0]*r[1]-q[:,1]*r[0])/den
        ok=(np.abs(den)>1e-14)&(t>0)&(t<1)&(u>0)&(u<1)
        for jj,tt,uu,dd in zip(j[ok],t[ok],u[ok],den[ok]): out.append((i+tt,jj+uu,1 if dd>0 else -1))
    return out
def interl(X):
    s=np.array([x[0] for x in X]); t=np.array([x[1] for x in X])
    I=((s[:,None]<s[None,:])&(s[None,:]<t[:,None])&(t[:,None]<t[None,:]))
    return I|I.T, I   # symmetric interlacement, and directed a->b (s_a<s_b<t_a<t_b)
def Etau(X):
    if not X: return 0
    I,_=interl(X); tau=np.array([x[2] for x in X]); return int(tau@I@tau)//2
def curve(f,N):
    t=np.arange(N)/N; z=f(t); return np.c_[z.real,z.imag]
