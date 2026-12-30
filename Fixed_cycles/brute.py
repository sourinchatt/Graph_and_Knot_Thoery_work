import os
"""brute force over all connected graphs with min degree>=2 (geng) vs kernel optimiser"""
import subprocess, numpy as np, sys, time
def g6(line):
    b=line.encode(); n=b[0]-63; bits=[(x-63)>>k&1 for x in b[1:] for k in range(5,-1,-1)]; E=[];k=0
    for j in range(1,n):
        for i in range(j):
            if bits[k]: E.append((i,j))
            k+=1
    return n,E
def batch(graphs,m):
    B=len(graphs); N=2*m; Es=np.array([g[1] for g in graphs]); t=np.concatenate([Es[:,:,0],Es[:,:,1]],1); h=np.concatenate([Es[:,:,1],Es[:,:,0]],1)
    n=graphs[0][0]; d=np.zeros((B,n)); 
    for i in range(N): d[np.arange(B),t[:,i]]+=1
    A=(h[:,:,None]==t[:,None,:]); inv=np.concatenate([np.arange(m,N),np.arange(m)]); A[:,np.arange(N),inv]=False
    P=A/(np.take_along_axis(d,h,1)-1)[:,:,None]
    Z=np.linalg.inv(np.eye(N)-P+1/N); return np.trace(Z,axis1=1,axis2=2)-1
t0=time.time()
for c,ns in ((3,range(4,17)),(4,range(5,15)),(5,range(5,13)),(6,range(5,11))):
    for n in ns:
        m=n+c-1
        if m>n*(n-1)//2: continue
        p=subprocess.run([os.environ.get('GENG','geng'),'-cq','-d2',str(n),'%d:%d'%(m,m)],capture_output=True,text=True).stdout.split()
        best=-1;arg=None;ties=0
        for i in range(0,len(p),4000):
            G=[g6(q) for q in p[i:i+4000]]; v=batch(G,m); j=int(np.argmax(v))
            if v[j]>best+1e-9: best=v[j]; arg=p[i+j]; ties=int((v>best-1e-9).sum())
            else: ties+=int((v>best-1e-9).sum())
        print('c=%d n=%d graphs=%d max K_E=%.9f ties=%d %s %.0fs'%(c,n,len(p),best,ties,arg,time.time()-t0),flush=True)
        if time.time()-t0>70: sys.exit()
