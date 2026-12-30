from asym import *
K=pickle.load(open('kern6.pkl','rb')); c=6; res=[]; t=time.time()
for f in K:
    nv,E=from_canon(f); R,h,A=fast(nv,E); v,x=qp(R,h); res.append((v-3/2-(c-1)/4,nv,E,x,A))
res.sort(key=lambda z:-z[0]); print('c=6: max|A+1/2|=%.2e'%max(abs(r[4]+.5) for r in res),'time %.0fs'%(time.time()-t))
for r in res[:12]: print('excess %.8f nv=%d'%(r[0],r[1]),r[2],[str(Fr(y).limit_denominator(300)) for y in r[3]])
print('number with excess = 1/24:',sum(1 for r in res if abs(r[0]-1/24)<1e-9),' next excess: %.8f'%max(r[0] for r in res if r[0]<1/24-1e-9))
