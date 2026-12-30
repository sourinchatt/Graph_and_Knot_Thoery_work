import sys
from excl2 import *
for c in range(int(sys.argv[1]),int(sys.argv[2])+1):
    T=list(types(c))
    for m in range(30*c,4*c-2,-1):
        f=fails(m,c,T)
        if f: break
    print('c=%d m_0=%d n_0=%d first failure %s'%(c,m+1,m+2-c,f[:2]),flush=True)
