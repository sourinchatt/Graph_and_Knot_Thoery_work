"""exact switch points (integers only) for 4<=c<=C, scanning m from 4c-1 (n=3c) to 36c+60"""
import sys, time
from thresh2 import *
from collections import Counter
C=int(sys.argv[1]); t=time.time(); rows=[]
def best(m,c):
    v=[(I24(m,c),'I'),(II24(m,c),'II'),(III24(m,c),'III')]; v=[x for x in v if x[0] is not None]; b=max(x[0] for x in v)
    return '='.join(x[1] for x in v if x[0]==b)
for c in range(4,C+1):
    seq=[];last=None
    lo=4*c-1 if c<=60 else 36*c-160
    for m in range(lo,36*c+61):
        k=best(m,c)
        if k!=last: seq.append((k,m)); last=k
    rows.append((c,seq))
print('time %.0fs'%(time.time()-t))
for c,seq in rows[:20]: print(c,[(k,m-c+1) for k,m in seq])
irr=[(c,seq) for c,seq in rows if c>=7 and [k for k,_ in seq][-2:]!=['II','I']]
print('c>=7 whose last two phases are not II then I:',irr[:5])
offI=Counter(seq[-1][1]-36*c for c,seq in rows if c>=7); print('start of I: m-36c ->',sorted(offI.items()))
offII=Counter([m for k,m in seq if k=='II'][0]-36*c for c,seq in rows if c>=23); print('start of II (c>=23): m-36c ->',sorted(offII.items()))
print('c>=7 with any tie or other phase pattern than (III,)II,I:',[(c,seq) for c,seq in rows if c>=7 and [k for k,_ in seq] not in (['III','II','I'],['II','I'])][:8])
