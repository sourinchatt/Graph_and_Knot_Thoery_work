"""for 9<=c<=26: exact optimum over tree-like graphs with g<=4 (shapes I,II,III,(b),(c) and all others with g<=4)
for n_0(c)<=n<=29c; report any maximiser that is not I, II or III, and the switch points of the families"""
import subprocess, sys
from thresh2 import I24,II24,III24
n0={7:107,8:117,9:119,10:124,11:130,12:138,13:145,14:154,15:163,16:172,17:181,18:190,19:199,20:208,21:218,22:228,23:237,24:247,25:257,26:266}
def sw(c):
    seq=[];last=None
    for m in range(4*c-1,36*c+60):
        v=[(I24(m,c),'I'),(II24(m,c),'II'),(III24(m,c),'III')]; v=[x for x in v if x[0] is not None]; b=max(x[0] for x in v)
        k='='.join(x[1] for x in v if x[0]==b)
        if k!=last: seq.append((k,m-c+1)); last=k
    return seq
for c in range(7,27):
    s=sw(c); print(c,'n0',n0[c],'switches',s[1:])
for c in range(9,27):
    out=subprocess.run(['python3','tl.py',str(c),str(n0[c]+c-1),str(30*c),'4'],capture_output=True,text=True).stdout.strip().split('\n')
    other=[l for l in out if 'other' in l]
    print(c,out[-1].split(';')[0].replace('TL optimum equals the best of I,II,III for',''),'non-family maximisers:',other[:2])
