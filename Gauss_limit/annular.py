"""Exact combinatorial closed curves crossing an annulus 1<r<2 along m (even) strands theta_i(r)=al_i+2pi w_i (r-1),
traversed alternately in, out; closed up by straight chords in r<1 and by inverted chords in r>2.
Returns chords (s,t,tau); validated by the balance law (exact planarity condition) in t2.py."""
import numpy as np
def cross_chords(ends):
    """ends: list of (a,b) angles of oriented chords of the unit disc -> crossings (i,j,ui,uj,sign)"""
    out=[]; Z=[(np.exp(1j*a),np.exp(1j*b)) for a,b in ends]
    for i in range(len(Z)):
        for j in range(i+1,len(Z)):
            p,r=Z[i][0],Z[i][1]-Z[i][0]; q,s=Z[j][0],Z[j][1]-Z[j][0]; D=(r.conjugate()*s).imag
            u=((q-p).conjugate()*s).imag/D; v=((q-p).conjugate()*r).imag/D
            if 0<u<1 and 0<v<1: out.append((i,j,u,v,1 if D>0 else -1))
    return out
def annular_exact(w,al):
    m=len(w); w=np.array(w,float); al=np.array(al,float); X=[]
    # time: strand i occupies [2i,2i+1]; connector i (after strand i) occupies [2i+1,2i+2]; inner if i even
    e=[-1 if i%2==0 else 1 for i in range(m)]
    T=lambda i,r: 2*i+((2-r) if i%2==0 else (r-1))
    for i in range(m):
        for j in range(i+1,m):
            dw=w[j]-w[i]; a=al[j]-al[i]
            if dw==0: continue
            lo,hi=sorted((a/(2*np.pi),a/(2*np.pi)+dw))
            for k in range(int(np.ceil(lo)),int(np.floor(hi))+1):
                r=1+(k-a/(2*np.pi))/dw
                X.append((T(i,r),T(j,r),int(e[i]*e[j]*np.sign(dw))))
    out=al+2*np.pi*w
    inn=[(i,(al[i],al[i+1])) for i in range(0,m,2)]; ou=[(i,(out[i],out[(i+1)%m])) for i in range(1,m,2)]
    for L,sg in ((inn,1),(ou,-1)):       # inversion reverses orientation
        for a,b,u,v,s in cross_chords([x[1] for x in L]): X.append((2*L[a][0]+1+u,2*L[b][0]+1+v,sg*s))
    return X
