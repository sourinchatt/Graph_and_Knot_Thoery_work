import pickle, time, numpy as np, random
from exact import *
from kenum import from_canon
from asym import fast
import kern
random.seed(1)
for c in (3,4,5):
    K=pickle.load(open('kern%d.pkl'%c,'rb')); t=time.time(); w=0
    for f in K:
        nv,E=from_canon(f); R,h,lo=exact_data(nv,E); Rf,hf,_=fast(nv,E)
        w=max(w,np.abs(np.array(R,float)-Rf).max(),np.abs(np.array(h,float)-hf).max())
    print('c=%d kernels %d: max |exact-float| = %.1e   %.2f ms/kernel'%(c,len(K),w,1000*(time.time()-t)/len(K)))
# against the independent slow exact code (edge-node network, cut networks)
K=pickle.load(open('kern4.pkl','rb')); bad=0
for f in random.sample(K,40):
    nv,E=from_canon(f); R,h,lo=exact_data(nv,E); R2,h2,A=kern.data(nv,E); bad+=(R!=R2) or (h!=h2)
print('40 random c=4 kernels, exact vs independent exact code: mismatches',bad)
K=pickle.load(open('kern6.pkl','rb')); t=time.time()
for f in K[:300]: exact_data(*from_canon(f))
print('c=6: %.2f ms/kernel'%(1000*(time.time()-t)/300))
