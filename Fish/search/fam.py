"""The four families of block graphs of the paper: matrix K (diagonal: 1 = clique block P, 0 = independent block R), signs e, masses w(t)."""
import numpy as np
FAM={'S3':([[0,1,1,1],[1,1,0,0],[1,0,1,0],[1,0,0,1]],[1,-1,-1,-1]),
 'S2':([[0,1,1],[1,1,0],[1,0,1]],[1,-1,-1]),
 'H':([[1,0,0],[0,0,1],[0,1,0]],[1,1,-1]),
 'B':([[0,1,0,0],[1,1,1,0],[0,1,0,1],[0,0,1,0]],[1,1,1,-1])}
def w_S3(q): return [1-q,q/3,q/3,q/3]
def w_S2(q): return [1-q,q/2,q/2]
def w_H(a):
    A=5*a+1;B=1+4*a-a*a;C=a*(1-a*a); b=(B-np.sqrt(B*B-4*A*C))/(2*A); return [a,b,1-a-b]
def w_B(u):
    p=((1+u)-np.sqrt(5*u*u-2*u+1))/2; return [u,p,u,1-2*u-p]
VAR={'S3':(0,1,1,1),'S2':(0,1,1),'H':(0,1,2),'B':(0,1,0,2)}   # blocks with the same variable have equal mass
W={'S3':w_S3,'S2':w_S2,'H':w_H,'B':w_B}
def xy(f,w):
    """(F2,F3) of a block graph"""
    K,e=FAM[f]; J=np.array(K,float); v=np.array(w)*np.array(e); h=J@v; return v@h/8,(3*(v@h**2)-np.trace(np.linalg.matrix_power(J*v,3)))/48
# crossing points (floating point; enclosed rigorously by the verifier)
CROSS={'a':('S3',0.872935961335385928468413089659,'S2',0.815773108018532179142708741775),
       'b':('S2',0.816291784465144203025525001315,'H',0.419551994356705732514862470135),
       'c':('H',0.550964523282142488264876724337,'B',0.334415913110765205169814289347)}
